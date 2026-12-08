# All network access and reference writes are explicit maintenance operations.
# Atomic renames keep partially written files out of reference discovery.
panelcat_write_reference <- function(directory, prefix, writer, extension = "") {
  destination <- file.path(directory, paste0(prefix, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), extension))
  if (file.exists(destination)) stop("Reference timestamp already exists: ", destination)
  tmp <- tempfile(".reference-", tmpdir = directory)
  on.exit(unlink(tmp), add = TRUE)
  writer(tmp)
  if (!file.rename(tmp, destination)) stop("Could not save reference: ", destination)
  invisible(destination)
}

panelcat_write_database <- function(file, table, data, gene_column) {
  con <- DBI::dbConnect(RSQLite::SQLite(), file)
  on.exit(DBI::dbDisconnect(con))
  DBI::dbWithTransaction(con, {
    DBI::dbWriteTable(con, table, data, row.names = FALSE)
    DBI::dbExecute(con, paste0("CREATE INDEX gene_idx ON ", table, " (", gene_column, ")"))
  })
}

panelcat_prepare_refseq <- function(refs, force = FALSE) {
  if (force || !refs$available("refseq")) {
    message("Downloading and preparing GRCh37 RefSeq annotations...")
    url <- "https://ftp.ncbi.nlm.nih.gov/refseq/H_sapiens/annotation/GRCh37_latest/refseq_identifiers/GRCh37_latest_genomic.gff.gz"
    txdb <- txdbmaker::makeTxDbFromGFF(url, dataSource = url)
    report <- read.delim("https://ftp.ncbi.nlm.nih.gov/genomes/refseq/vertebrate_mammalian/Homo_sapiens/annotation_releases/105.20220307/GCF_000001405.25_GRCh37.p13/GCF_000001405.25_GRCh37.p13_assembly_report.txt",
      header = FALSE, comment.char = "#", quote = "", stringsAsFactors = FALSE
    )
    map <- setNames(report$V10, report$V7)
    keep <- names(map)[map %in% paste0("chr", c(1:22, "X", "Y"))]
    keep <- intersect(GenomeInfoDb::seqlevels(txdb), keep)
    if (length(keep) != 24L) stop("RefSeq assembly report does not map all 24 GRCh37 chromosomes.")
    GenomeInfoDb::seqlevels(txdb) <- keep
    GenomeInfoDb::seqlevels(txdb) <- unname(map[keep])
    exons <- GenomicFeatures::exonsBy(txdb, by = "gene")
    panelcat_write_reference(refs$directory, "txdb", function(path) saveRDS(exons, path), ".rds")
    refs$refresh()
  }
  if (force || !refs$available("exons")) {
    exons <- refs$read("refseq")
    table <- data.table::as.data.table(unlist(exons))
    split <- stringr::str_split_fixed(table$exon_name, "-", 3)
    colnames(split) <- c("name", "transcript", "exon")
    table <- cbind(table, split)
    table$exon_name <- NULL
    table$name <- NULL
    table$exon <- as.numeric(table$exon)
    panelcat_write_reference(refs$directory, "exdb", function(path) saveRDS(table, path), ".rds")
    refs$refresh()
  }
}

panelcat_prepare_clinvar <- function(refs, force = FALSE) {
  if (!force && refs$available("clinvar")) {
    return(invisible(NULL))
  }
  base <- "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/weekly/clinvar.vcf.gz"
  checksum_file <- tempfile()
  download_file <- tempfile(fileext = ".gz")
  on.exit(unlink(c(checksum_file, download_file)), add = TRUE)
  utils::download.file(paste0(base, ".md5"), checksum_file, mode = "wb", quiet = TRUE)
  checksum <- readLines(checksum_file)
  if (refs$available("clinvar") && refs$available("clinvar_md5") &&
    identical(checksum, refs$read("clinvar_md5"))) {
    return(invisible(NULL))
  }
  message("Downloading and preparing GRCh37 ClinVar...")
  utils::download.file(base, download_file, mode = "wb")
  expected <- strsplit(trimws(checksum[1]), "[[:space:]]+")[[1]][1]
  if (!identical(tolower(unname(tools::md5sum(download_file))), tolower(expected))) {
    stop("The ClinVar download failed its checksum. Please retry.")
  }
  connection <- gzfile(download_file)
  on.exit(close(connection), add = TRUE)
  data <- data.table::as.data.table(read.table(connection,
    sep = "\t", quote = "", comment.char = "#",
    col.names = c("CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")
  ))
  info <- function(key) stringr::str_match(data$INFO, paste0("(?:^|;)", key, "=([^;]*)"))[, 2]
  data$CHROM <- paste0("chr", data$CHROM)
  data$clnsig <- info("CLNSIG")
  data$clnrevstat <- info("CLNREVSTAT")
  data$gene <- strsplit(info("GENEINFO"), "|", fixed = TRUE)
  data <- tidyr::unnest(data[!is.na(data$clnsig), ], gene)
  data$gene <- sub(":.*$", "", data$gene)
  data <- data[, c("gene", "CHROM", "POS", "ID", "REF", "ALT", "clnsig", "clnrevstat")]
  panelcat_write_reference(refs$directory, "sqldb_clinvar", function(path) panelcat_write_database(path, "clinvar", data, "gene"))
  # The checksum is published only after the database was successfully written.
  panelcat_write_reference(refs$directory, "clvmd5", function(path) saveRDS(checksum, path), ".rds")
  refs$refresh()
}

panelcat_cosmic_source <- function(directory) {
  override <- Sys.getenv("PANELCAT_COSMIC_FILE")
  if (nzchar(override)) {
    if (!file.exists(override)) stop("PANELCAT_COSMIC_FILE does not exist: ", override)
    return(override)
  }
  candidates <- list.files(file.path(directory, "db_ori"), pattern = "^cmc_export.*\\.tsv$", full.names = TRUE)
  if (length(candidates) > 1L) stop("Multiple COSMIC exports found. Set PANELCAT_COSMIC_FILE to the desired GRCh37 export.")
  candidates
}

panelcat_prepare_cosmic <- function(refs, force = FALSE) {
  if (!force && refs$available("cosmic")) {
    return(invisible(NULL))
  }
  source <- panelcat_cosmic_source(refs$directory)
  if (!length(source)) {
    if (refs$available("cosmic")) {
      return(invisible(NULL))
    }
    stop("Download a licensed GRCh37 COSMIC Cancer Mutation Census TSV into db_ori/ before preparing references.")
  }
  message("Preparing COSMIC Cancer Mutation Census...")
  data <- data.table::fread(source)
  required <- c(
    "GENE_NAME", "GENOMIC_MUTATION_ID", "Mutation CDS", "Mutation AA", "Mutation genome position GRCh37",
    "COSMIC_SAMPLE_MUTATED", "COSMIC_SAMPLE_TESTED", "Mutation Description CDS", "Mutation Description AA",
    "MUTATION_SIGNIFICANCE_TIER", "CGC_TIER"
  )
  if (!all(required %in% names(data))) stop("The COSMIC export does not contain the expected CMC GRCh37 columns.")
  unknown <- setdiff(unique(data$GENE_NAME), names(refs$read("refseq")))
  if (length(unknown)) {
    # One local mapping pass replaces Seurat's per-gene network requests.
    checked <- HGNChelper::checkGeneSymbols(unknown, unmapped.as.na = TRUE)
    usable <- !is.na(checked$Suggested.Symbol) & !grepl("///", checked$Suggested.Symbol, fixed = TRUE)
    mapping <- setNames(checked$Suggested.Symbol[usable], checked$x[usable])
    changed <- data$GENE_NAME %in% names(mapping)
    data$GENE_NAME[changed] <- unname(mapping[data$GENE_NAME[changed]])
  }
  position <- data[["Mutation genome position GRCh37"]]
  data <- data[!is.na(position) & nzchar(position), ]
  coords <- stringr::str_match(data[["Mutation genome position GRCh37"]], "^([^:]+):([0-9]+)-([0-9]+)$")
  if (anyNA(coords)) stop("Unrecognised COSMIC GRCh37 coordinates.")
  chromosome <- coords[, 2]
  chromosome[chromosome == "23"] <- "X"
  chromosome[chromosome == "24"] <- "Y"
  chromosome[chromosome == "25"] <- "MT"
  data$chr <- paste0("chr", chromosome)
  data$start <- as.numeric(coords[, 3])
  data$end <- as.numeric(coords[, 4])
  data$COSMIC_SAMPLE_POSRATE <- data$COSMIC_SAMPLE_MUTATED / data$COSMIC_SAMPLE_TESTED
  columns <- c(
    "GENE_NAME", "GENOMIC_MUTATION_ID", "Mutation CDS", "Mutation AA", "chr", "start", "end",
    "COSMIC_SAMPLE_POSRATE", "Mutation Description CDS", "Mutation Description AA", "MUTATION_SIGNIFICANCE_TIER", "CGC_TIER"
  )
  data <- data[, columns, with = FALSE]
  panelcat_write_reference(refs$directory, "sqldb_cosmic", function(path) panelcat_write_database(path, "cosmic", data, "GENE_NAME"))
  refs$refresh()
}

panelcat_prepare_references <- function(refs, force = FALSE) {
  previous_timeout <- getOption("timeout")
  options(timeout = max(3600, previous_timeout))
  on.exit(options(timeout = previous_timeout))
  panelcat_prepare_refseq(refs, force)
  panelcat_prepare_clinvar(refs, force)
  panelcat_prepare_cosmic(refs, force)
  invisible(refs)
}
