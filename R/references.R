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
  path <- function(kind) {
    result <- paths[[kind]]
    if (length(result) != 1L || !file.exists(result)) {
      stop("The ", kind, " reference is unavailable. Copy prepared reference files into ", directory,
        " or use app_full.R to prepare them. Saved panel metrics remain available.",
        call. = FALSE
      )
    }
    result
  }
  cached <- function(kind, loader) {
    file <- path(kind)
    info <- file.info(file)
    key <- paste(file, info$size, as.numeric(info$mtime), sep = ":")
    if (!exists(kind, cache, inherits = FALSE) || !identical(cache[[kind]]$key, key)) {
      cache[[kind]] <- list(key = key, value = loader(file))
    }
    cache[[kind]]$value
  }
  read <- function(kind) cached(kind, readRDS)
  variants <- function(kind) {
    stopifnot(kind %in% c("clinvar", "cosmic"))
    cached(kind, function(file) {
      columns <- if (kind == "clinvar") "CHROM, POS, REF" else "chr, start, end"
      data <- panelcat_query(file, paste0("SELECT rowid AS panelcat_rowid, ", columns, " FROM ", kind, " ORDER BY rowid"))
      list(ranges = panelcat_variant_ranges(data, kind), rowids = data$panelcat_rowid)
    })
  }
  refresh()
  list(
    directory = directory, path = path, read = read, variants = variants, refresh = refresh,
    available = function(kind) length(paths[[kind]]) == 1L,
    cached = function() ls(cache)
  )
}

panelcat_covered_variants <- function(panel, kind, hide_masked, refs) {
  index <- refs$variants(kind)
  bed <- panel$panelBed_input
  ranges <- GenomicRanges::reduce(GenomicRanges::GRanges(bed$V1, IRanges::IRanges(bed$V2, bed$V3)))
  if (isTRUE(hide_masked) && panelcat_has_mask(panel$blacklist)) {
    mask <- panel$blacklist
    ranges <- GenomicRanges::setdiff(ranges, GenomicRanges::GRanges(mask$V1, IRanges::IRanges(mask$V2, mask$V3)))
  }
  hits <- unique(S4Vectors::queryHits(GenomicRanges::findOverlaps(index$ranges, ranges, type = "within")))
  ids <- index$rowids[hits]
  # rowids are read from SQLite rather than inferred from row positions.
  sql_ids <- if (length(ids)) paste(ids, collapse = ",") else "NULL"
  panelcat_query(refs$path(kind), paste0("SELECT * FROM ", kind, " WHERE rowid IN (", sql_ids, ") ORDER BY rowid"))
}
