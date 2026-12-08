panelcat_db_connect <- function(path) {
  if (length(path) != 1L || is.na(path) || !file.exists(path)) {
    stop("Reference database missing. Copy prepared databases or run the maintenance app.", call. = FALSE)
  }
  DBI::dbConnect(RSQLite::SQLite(), dbname = path, flags = RSQLite::SQLITE_RO)
}

panelcat_query <- function(path, sql, params = NULL) {
  con <- panelcat_db_connect(path)
  on.exit(DBI::dbDisconnect(con))
  if (is.null(params)) DBI::dbGetQuery(con, sql) else DBI::dbGetQuery(con, sql, params = params)
}

panelcat_variant_ranges <- function(data, kind) {
  if (kind == "clinvar") {
    GenomicRanges::GRanges(data$CHROM, IRanges::IRanges(data$POS, width = nchar(data$REF)))
  } else {
    GenomicRanges::GRanges(data$chr, IRanges::IRanges(data$start, data$end))
  }
}

panelcat_gene_variants <- function(con, kind, genes) {
  stopifnot(kind %in% c("clinvar", "cosmic"))
  field <- if (kind == "clinvar") "gene" else "GENE_NAME"
  # Quote values through DBI, including symbols containing apostrophes.
  values <- if (length(genes)) paste(DBI::dbQuoteString(con, genes), collapse = ",") else "NULL"
  predicate <- if (kind == "clinvar") {
    "(clnsig LIKE 'Pathogenic%' OR clnsig LIKE 'Likely\\_pathogenic%' ESCAPE '\\')"
  } else {
    "MUTATION_SIGNIFICANCE_TIER != 'Other'"
  }
  DBI::dbGetQuery(con, paste0(
    "SELECT * FROM ", kind, " WHERE ", predicate,
    " AND ", field, " IN (", values, ") ORDER BY rowid"
  ))
}

panelcat_references <- function(directory) {
  directory <- normalizePath(directory, mustWork = TRUE)
  patterns <- c(
    refseq = "^txdb_[0-9]{8}_[0-9]{6}\\.rds$",
    exons = "^exdb_[0-9]{8}_[0-9]{6}\\.rds$",
    clinvar = "^sqldb_clinvar_[0-9]{8}_[0-9]{6}$",
    cosmic = "^sqldb_cosmic_[0-9]{8}_[0-9]{6}$",
    clinvar_md5 = "^clvmd5_[0-9]{8}_[0-9]{6}\\.rds$"
  )
  cache <- new.env(parent = emptyenv())
  paths <- list()
  refresh <- function() {
    files <- list.files(directory, full.names = TRUE)
    files <- files[!dir.exists(files)]
    paths <<- lapply(patterns, function(pattern) tail(files[grepl(pattern, basename(files))], 1L))
    rm(list = ls(cache), envir = cache)
    invisible(NULL)
  }
  checksums <- new.env(parent = emptyenv())
  fingerprint <- function(file) {
    info <- file.info(file)
    paste(file, info$size, as.numeric(info$mtime), as.numeric(info$ctime), sep = ":")
  }
  checksum <- function(file) {
    key <- fingerprint(file)
    if (!exists(key, checksums, inherits = FALSE)) checksums[[key]] <- panelcat_file_hash(file)
    checksums[[key]]
  }
  path <- function(kind, reference = NULL) {
    if (is.null(reference)) {
      result <- paths[[kind]]
      if (length(result) == 1L && file.exists(result)) return(result)
      stop("The ", kind, " reference is unavailable. Saved panel metrics remain available.", call. = FALSE)
    }
    # Never substitute the newest database for a historical analysis.
    result <- file.path(directory, basename(reference$filename))
    if (file.exists(result)) {
      if (is.na(reference$sha256) || identical(checksum(result), reference$sha256)) return(result)
      stop("The recorded ", kind, " reference has a different checksum: ", reference$filename,
           ". Restore the matching file to view these details.", call. = FALSE)
    }
    # A renamed prepared reference is acceptable only if its bytes match.
    if (!is.na(reference$sha256)) {
      candidates <- list.files(directory, pattern = patterns[[kind]], full.names = TRUE)
      for (file in candidates) if (identical(checksum(file), reference$sha256)) return(file)
    }
    stop("The recorded ", kind, " reference is unavailable: ", reference$filename,
         ". Restore it to view these details. Saved panel metrics remain available.", call. = FALSE)
  }
  cached <- function(kind, loader, reference = NULL, purpose = kind) {
    file <- path(kind, reference)
    key <- paste(purpose, fingerprint(file), sep = ":")
    if (!exists(key, cache, inherits = FALSE)) cache[[key]] <- list(kind = kind, value = loader(file))
    cache[[key]]$value
  }
  read <- function(kind, reference = NULL) cached(kind, readRDS, reference)
  variants <- function(kind, reference = NULL) {
    stopifnot(kind %in% c("clinvar", "cosmic"))
    cached(kind, function(file) {
      columns <- if (kind == "clinvar") "CHROM, POS, REF" else "chr, start, end"
      data <- panelcat_query(file, paste0("SELECT rowid AS panelcat_rowid, ", columns, " FROM ", kind, " ORDER BY rowid"))
      list(ranges = panelcat_variant_ranges(data, kind), rowids = data$panelcat_rowid)
    }, reference)
  }
  manifest <- function(kind) {
    file <- path(kind)
    list(filename = basename(file), sha256 = checksum(file), release = NA_character_, status = "recorded_at_analysis")
  }
  exon_metadata <- function(reference) cached("refseq", function(file) panelcat_exon_metadata(readRDS(file)),
                                               reference, purpose = "exon_metadata")

  refresh()
  list(
    directory = directory, path = path, read = read, variants = variants, refresh = refresh,
    manifest = manifest, exon_metadata = exon_metadata,
    available = function(kind, reference = NULL) tryCatch({ path(kind, reference); TRUE }, error = function(e) FALSE),
    cached = function() unique(vapply(as.list(cache), `[[`, character(1), "kind"))
  )
}

panelcat_covered_variants <- function(panel, kind, hide_masked, refs) {
  reference <- panel$provenance$references[[kind]]
  index <- refs$variants(kind, reference)
  bed <- panel$inputs$targets
  ranges <- GenomicRanges::reduce(GenomicRanges::GRanges(bed$V1, IRanges::IRanges(bed$V2, bed$V3)))
  if (isTRUE(hide_masked) && panelcat_has_mask(panel$inputs$mask)) {
    mask <- panel$inputs$mask
    ranges <- GenomicRanges::setdiff(ranges, GenomicRanges::GRanges(mask$V1, IRanges::IRanges(mask$V2, mask$V3)))
  }
  hits <- unique(S4Vectors::queryHits(GenomicRanges::findOverlaps(index$ranges, ranges, type = "within")))
  ids <- index$rowids[hits]
  # rowids are read from SQLite rather than inferred from row positions.
  sql_ids <- if (length(ids)) paste(ids, collapse = ",") else "NULL"
  panelcat_query(refs$path(kind, reference), paste0("SELECT * FROM ", kind, " WHERE rowid IN (", sql_ids, ") ORDER BY rowid"))
}

# Metadata is derived from exactly the RefSeq ranges used for calculation. The
# separate legacy exdb timestamp was never recorded, so it is not guessed here.
panelcat_exon_metadata <- function(exons) {
  data <- panelcat_plain_table(data.table::as.data.table(exons))
  exon_name <- as.character(data$exon_name)
  if (length(exon_name) != nrow(data)) stop("RefSeq exon identifiers are missing.")
  identified <- !is.na(exon_name) & grepl("^exon-(.*)-[0-9]+$", exon_name)
  data$transcript <- ifelse(identified, sub("^exon-(.*)-[0-9]+$", "\\1", exon_name), NA_character_)
  data$exon <- ifelse(identified, suppressWarnings(as.numeric(sub("^.*-([0-9]+)$", "\\1", exon_name))), NA_real_)
  unique(data[, c("group_name", "seqnames", "start", "end", "strand", "width", "exon_id", "transcript", "exon")])
}

panelcat_exon_details <- function(panel, refs) {
  metadata <- panel$results$exon_metadata
  if (is.null(metadata)) metadata <- refs$exon_metadata(panel$provenance$references$refseq)
  keys <- c("group_name", "seqnames", "start", "end", "strand", "width")
  dplyr::left_join(panel$results$exon_coverage, metadata, by = keys, relationship = "many-to-many")
}

# Enrich legacy exports only from their named RefSeq; mark the provenance as
# observed now, since no historical hash exists. Stored metrics never change.
panelcat_prepare_export <- function(panel, refs) {
  if (!is.null(panel$results$exon_metadata)) return(panel)
  reference <- panel$provenance$references$refseq
  if (!refs$available("refseq", reference)) return(panel)
  details <- panelcat_exon_details(panel, refs)
  metadata <- details[, c("group_name", "seqnames", "start", "end", "strand", "width", "exon_id", "transcript", "exon")]
  if (anyNA(metadata$exon_id)) return(panel)
  # This is an enriched derivative, linked to the unchanged imported snapshot.
  panel$provenance$parent_analysis_id <- panel$metadata$analysis_id
  panel$provenance$exon_metadata_source <- list(filename = reference$filename,
    sha256 = panelcat_file_hash(refs$path("refseq", reference)), status = "observed_on_export_not_originally_verified")
  panel$results$exon_metadata <- unique(metadata)
  panel$completeness$exons <- "embedded"
  panel$metadata$analysis_id <- panelcat_analysis_id(panel)
  panelcat_seal(panel)
}
