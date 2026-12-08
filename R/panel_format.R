# Portable panels contain base R lists, data.frames and compressed raw attachments.
# Schema versions describe storage; calculation versions describe numerical results.
PANELCAT_SCHEMA_VERSION <- 1L
PANELCAT_CALCULATION_VERSION <- "2.0.0"
PANELCAT_APP_VERSION <- "0.3.0"

panelcat_hash <- function(value) digest::digest(serialize(value, NULL, version = 2), algo = "sha256", serialize = FALSE)
panelcat_file_hash <- function(path) digest::digest(file = path, algo = "sha256")
panelcat_plain_table <- function(x) {
  columns <- lapply(x, function(col) if (is.factor(col)) as.character(col) else unname(col))
  as.data.frame(columns, stringsAsFactors = FALSE, check.names = FALSE)
}
panelcat_coordinates <- function(x) {
  if (!is.data.frame(x) || !nrow(x)) return(data.frame(V1 = character(), V2 = numeric(), V3 = numeric()))
  data.frame(V1 = as.character(x[[1]]), V2 = as.numeric(as.character(x[[2]])), V3 = as.numeric(as.character(x[[3]])))
}
panelcat_design_id <- function(inputs, assembly) {
  normalise <- function(x) {
    x <- x[order(x$V1, x$V2, x$V3, method = "radix"), , drop = FALSE]
    n <- nrow(x)
    if (n > 1L) {
      duplicate <- x$V1[-1L] == x$V1[-n] & x$V2[-1L] == x$V2[-n] & x$V3[-1L] == x$V3[-n]
      x <- x[c(TRUE, !duplicate), , drop = FALSE]
    }
    x
  }
  x <- lapply(inputs, normalise)
  x <- lapply(x, function(tab) { rownames(tab) <- NULL; tab })
  panelcat_hash(list(assembly = assembly, coordinates = "1-based-closed", inputs = x))
}
panelcat_time <- function(time) format(as.POSIXct(time, tz = "UTC"), "%Y-%m-%dT%H:%M:%OS6Z", tz = "UTC")
panelcat_raw_file <- function(file) readBin(file, "raw", n = file.info(file)$size)
panelcat_attachment <- function(file = NULL, value = NULL, name = NULL) {
  original <- if (is.null(file)) serialize(value, NULL, version = 2) else panelcat_raw_file(file)
  # Legacy archives are already compressed; text inputs benefit from compression.
  compressed <- is.null(file) || !identical(name, "legacy.panel")
  bytes <- if (compressed) memCompress(original, "gzip") else original
  list(name = if (is.null(name)) if (is.null(file)) "source.rds" else basename(file) else basename(name),
       encoding = if (is.null(file)) "gzip-r-serialization" else if (compressed) "gzip-file" else "original-file",
       sha256 = digest::digest(original, algo = "sha256", serialize = FALSE),
       storage_sha256 = digest::digest(bytes, algo = "sha256", serialize = FALSE), bytes = bytes)
}
panelcat_extract_attachment <- function(panel, which, destination) {
  panelcat_validate_panel(panel)
  attachment <- panel$sources[[which]]
  if (is.null(attachment)) stop("This panel has no attachment named ", which, ".")
  if (file.exists(destination)) stop("Destination already exists: ", destination)
  bytes <- if (attachment$encoding == "original-file") attachment$bytes else memDecompress(attachment$bytes, "gzip")
  if (!identical(attachment$sha256, digest::digest(bytes, algo = "sha256", serialize = FALSE))) stop("Original source checksum does not match.")
  writeBin(bytes, destination)
  invisible(destination)
}
panelcat_seal <- function(panel) {
  panel$integrity_sha256 <- NULL
  panel$integrity_sha256 <- panelcat_hash(panel)
  panel
}
panelcat_analysis_id <- function(panel) {
  panelcat_hash(list(metadata = panel$metadata[setdiff(names(panel$metadata), c("analysis_id", "name", "full_name"))],
                    provenance = panel$provenance, inputs = panel$inputs, results = panel$results))
}
panelcat_is_bundle <- function(panel) is.list(panel) && identical(panel$format, "PanelCat")

panelcat_upgrade_panel <- function(panel, source_path = NULL) {
  if (panelcat_is_bundle(panel)) {
    panelcat_validate_panel(panel)
    return(panel)
  }
  panelcat_validate_legacy(panel)
  inputs <- list(targets = panelcat_coordinates(panel$panelBed_input), mask = panelcat_coordinates(panel$blacklist))
  rates <- c("cmcNcovPosRate", "cmcNcovPosRate_bl", "cmcNcovPosRateTotal", "cmcNcovPosRateTotal_bl")
  fields <- c(refseq = "txdbv", clinvar = "clvv", cosmic = "cmcv")
  result <- list(
    format = "PanelCat", schema_version = PANELCAT_SCHEMA_VERSION,
    metadata = list(
      # Version 29 had only a name for identity. This is a documented best effort.
      panel_id = panelcat_hash(list(legacy_name = panel$panelName)),
      design_id = panelcat_design_id(inputs, "GRCh37"),
      name = panel$panelName, full_name = panel$panelFullName,
      created_at = panelcat_time(panel$sysTimeCreated), assembly = "GRCh37",
      assembly_status = "inferred_from_legacy_app", coordinates = "1-based-closed",
      coordinate_status = "legacy_unverified", calculation_version = "legacy-29-unidentified",
      app_version = NA_character_, origin = "legacy"
    ),
    provenance = list(
      parameters = list(zero_index = panel$zeroIndex, target_rows = NA_character_, target_columns = NA_character_,
                        mask_rows = NA_character_, mask_columns = NA_character_),
      references = lapply(fields, function(field) list(filename = basename(panel[[field]]), sha256 = NA_character_,
                                                       release = NA_character_, status = "legacy_filename_only")),
      parent_analysis_id = NA_character_, runtime = NULL
    ),
    inputs = inputs,
    sources = list(legacy_archive = panelcat_attachment(file = source_path, value = panel, name = "legacy.panel")),
    results = list(gene_metrics = panelcat_plain_table(panel$panelTable),
                   exon_coverage = panelcat_plain_table(panel$exon_coverage), exon_metadata = NULL,
                   mutation_rates = unlist(panel[rates], use.names = TRUE)),
    completeness = list(gene_metrics = "embedded", exons = "requires_recorded_refseq", variants = "requires_recorded_databases")
  )
  result$metadata$analysis_id <- panelcat_analysis_id(result)
  result <- panelcat_seal(result)
  panelcat_validate_panel(result)
  result
}

panelcat_validate_legacy <- function(panel) {
  if (!is.list(panel)) stop("The file does not contain a processed panel.", call. = FALSE)
  panelcat_validate_name(panel$panelName)
  if (!identical(as.numeric(panel$panelCatVersion), 29)) stop("Unsupported legacy panel version.", call. = FALSE)
  required <- c("panelFullName", "panelTable", "panelBed_ori", "panelBed_input", "zeroIndex", "blacklist",
                "exon_coverage", "sysTimeCreated", "txdbv", "clvv", "cmcv", "cmcNcovPosRate",
                "cmcNcovPosRate_bl", "cmcNcovPosRateTotal", "cmcNcovPosRateTotal_bl")
  if (!all(required %in% names(panel)) || !is.data.frame(panel$panelTable) ||
      !all(panelcat_metrics()$code %in% names(panel$panelTable)) || !is.data.frame(panel$panelBed_input) ||
      !all(c("V1", "V2", "V3") %in% names(panel$panelBed_input)) || !is.data.frame(panel$exon_coverage)) {
    stop("The processed panel is missing required fields or metric columns.", call. = FALSE)
  }
}

# Numerical issues in historical snapshots are warnings; only newly calculated
# results must satisfy all invariants. No historic value is repaired on import.
panelcat_quality <- function(panel) {
  issues <- character()
  add <- function(message, bad) {
    n <- sum(bad, na.rm = TRUE)
    if (n) issues <<- c(issues, paste0(message, " (", n, " rows)"))
  }
  table <- panel$results$gene_metrics
  for (prefix in c("pcb", "cmc", "clv")) {
    cols <- lapply(c("ncov", "covt", "bl", "cov", "tot"), function(s) table[[paste0(prefix, "_", s)]])
    names(cols) <- c("ncov", "covt", "bl", "cov", "tot")
    add(paste(prefix, "has unknown counts"), Reduce(`|`, lapply(cols, is.na)))
    add(paste(prefix, "has invalid counts"), Reduce(`|`, lapply(cols, function(x) !is.finite(x) & !is.na(x) | x < 0 | x != floor(x))))
    add(paste(prefix, "covered != unmasked + masked"), cols$covt != cols$cov + cols$bl)
    add(paste(prefix, "total != covered + not covered"), cols$tot != cols$covt + cols$ncov)
    add(paste(prefix, "coverage exceeds total"), cols$cov > cols$covt | cols$covt > cols$tot)
    for (suffix in c("covp", "covtp")) {
      actual <- table[[paste0(prefix, "_", suffix)]]
      expected <- ifelse(cols$tot == 0, NA_real_, cols[[if (suffix == "covp") "cov" else "covt"]] / cols$tot * 100)
      add(paste(prefix, suffix, "is inconsistent or not applicable"),
          xor(is.na(actual), is.na(expected)) | (!is.na(actual) & !is.na(expected) & abs(actual - expected) > 1e-7))
    }
  }
  ex <- panel$results$exon_coverage
  add("Exon coverage is invalid", is.na(ex$cov_width) | is.na(ex$covt_width) | ex$cov_width < 0 |
        ex$cov_width > ex$covt_width | ex$covt_width > ex$width | ex$width != ex$end - ex$start + 1)
  issues
}

panelcat_panel_warnings <- function(panel) {
  c(if (identical(panel$metadata$coordinate_status, "legacy_unverified"))
      "Historical coordinates and assembly are inferred; verify original inputs before reanalysis.",
    if (any(vapply(panel$provenance$references, function(ref) is.na(ref$sha256), logical(1))))
      "Historical reference checksums were not recorded. Detail views can match filenames only.",
    panelcat_quality(panel))
}

panelcat_validate_panel <- function(panel) {
  fail <- function(message) stop(message, call. = FALSE)
  if (!panelcat_is_bundle(panel)) return(panelcat_validate_legacy(panel))
  if (!identical(panel$schema_version, PANELCAT_SCHEMA_VERSION)) fail("Unsupported panel schema version.")
  m <- panel$metadata
  panelcat_validate_name(m$name)
  scalar_text <- function(x, missing = FALSE) is.character(x) && length(x) == 1L && (missing || !is.na(x))
  if (!all(vapply(m[c("panel_id", "design_id", "analysis_id", "full_name", "created_at", "assembly", "coordinates",
                      "assembly_status", "coordinate_status", "calculation_version", "origin")], scalar_text, logical(1))) ||
      !all(c("panel_id", "design_id", "analysis_id", "full_name", "created_at", "assembly", "coordinates",
             "assembly_status", "coordinate_status", "calculation_version", "origin") %in% names(m))) fail("Invalid panel metadata.")
  if (!grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}\\.[0-9]{6}Z$", m$created_at) ||
      is.na(as.POSIXct(m$created_at, format = "%Y-%m-%dT%H:%M:%OS", tz = "UTC"))) fail("Invalid analysis creation time.")
  if (!identical(m$assembly, "GRCh37") || !identical(m$coordinates, "1-based-closed")) fail("Unsupported assembly or coordinate system.")
  if (!m$origin %in% c("legacy", "analysis")) fail("Invalid analysis origin.")
  if (!all(c("targets", "mask") %in% names(panel$inputs))) fail("Missing panel coordinates.")
  for (kind in c("targets", "mask")) {
    bed <- panel$inputs[[kind]]
    if (!is.data.frame(bed) || !identical(names(bed), c("V1", "V2", "V3")) || !is.character(bed$V1) ||
        !is.numeric(bed$V2) || !is.numeric(bed$V3) || anyNA(bed) ||
        any(!grepl("^chr[[:alnum:]_.]+$", bed$V1)) || any(!is.finite(bed$V2) | !is.finite(bed$V3)) ||
        any(bed$V2 != floor(bed$V2) | bed$V3 != floor(bed$V3) | bed$V2 < 1 | bed$V3 < bed$V2)) fail("Invalid stored coordinates.")
  }
  if (!nrow(panel$inputs$targets)) fail("Panel targets are empty.")
  table <- panel$results$gene_metrics
  if (!is.data.frame(table) || !identical(names(table), panelcat_metrics()$code) || !is.character(table$gene) ||
      anyNA(table$gene) || any(!nzchar(table$gene)) || anyDuplicated(table$gene) ||
      !all(vapply(table[-1], is.numeric, logical(1)))) fail("Invalid gene metrics.")
  ex <- panel$results$exon_coverage
  excols <- c("group_name", "seqnames", "start", "end", "strand", "width", "covt_width", "cov_width")
  if (!is.data.frame(ex) || !identical(names(ex), excols) ||
      !all(vapply(ex[c("start", "end", "width", "covt_width", "cov_width")], is.numeric, logical(1))) ||
      !all(ex$group_name %in% table$gene)) fail("Invalid exon coverage.")
  metadata <- panel$results$exon_metadata
  if (!is.null(metadata) && (!is.data.frame(metadata) ||
      !identical(names(metadata), c(excols[1:6], "exon_id", "transcript", "exon")))) fail("Invalid exon metadata.")
  if (!is.numeric(panel$results$mutation_rates) ||
      !identical(names(panel$results$mutation_rates), c("cmcNcovPosRate", "cmcNcovPosRate_bl", "cmcNcovPosRateTotal", "cmcNcovPosRateTotal_bl"))) fail("Invalid mutation rates.")
  references <- panel$provenance$references
  if (!identical(names(references), c("refseq", "clinvar", "cosmic"))) fail("Missing reference provenance.")
  for (ref in references) {
    if (!scalar_text(ref$filename) || basename(ref$filename) != ref$filename || !nzchar(ref$filename) ||
        !scalar_text(ref$sha256, TRUE) || (!is.na(ref$sha256) && !grepl("^[0-9a-f]{64}$", ref$sha256))) fail("Invalid reference provenance.")
    if (m$origin == "analysis" && is.na(ref$sha256)) fail("New analyses require reference checksums.")
  }
  if (!is.list(panel$sources)) fail("Invalid source attachments.")
  for (source in panel$sources) {
    if (!is.list(source) || !is.raw(source$bytes) || !scalar_text(source$name) || basename(source$name) != source$name ||
        !scalar_text(source$sha256) || !grepl("^[0-9a-f]{64}$", source$sha256) ||
        !source$encoding %in% c("original-file", "gzip-file", "gzip-r-serialization") ||
        !identical(source$storage_sha256, digest::digest(source$bytes, algo = "sha256", serialize = FALSE))) fail("Invalid source attachment or checksum.")
  }
  expected <- panel$integrity_sha256
  unsigned <- panel
  unsigned$integrity_sha256 <- NULL
  if (!identical(expected, panelcat_hash(unsigned))) fail("Panel integrity checksum does not match its contents.")
  if (!identical(m$design_id, panelcat_design_id(panel$inputs, m$assembly)) ||
      !identical(m$analysis_id, panelcat_analysis_id(panel))) fail("Panel identity does not match its contents.")
  if (m$origin == "analysis") {
    issues <- panelcat_quality(panel)
    if (length(issues)) fail(paste("Invalid analysis results:", paste(issues, collapse = "; ")))
    if (is.null(metadata)) fail("New analyses require embedded exon metadata.")
  }
  invisible(panel)
}

panelcat_field <- function(panel, field) {
  switch(field,
    panelTable = panel$results$gene_metrics,
    exon_coverage = panel$results$exon_coverage,
    panel$results$mutation_rates[[field]]
  )
}
