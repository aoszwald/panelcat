# A new calculation always creates a new snapshot; parent links retain lineage.
panelcat_analyse <- function(name, full_name, original, trget, blacklist, zero_index, refs,
                            sources = NULL, parameters = NULL, parent = NULL) {
  panelcat_validate_name(name)
  references <- setNames(lapply(c("refseq", "clinvar", "cosmic"), refs$manifest), c("refseq", "clinvar", "cosmic"))
  ex_by_ge <- refs$read("refseq", references$refseq)
  clv_path <- refs$path("clinvar", references$clinvar)
  cmc_path <- refs$path("cosmic", references$cosmic)
  gr_test <- GenomicRanges::reduce(GenomicRanges::GRanges(trget$V1, IRanges::IRanges(trget$V2, trget$V3)), ignore.strand = TRUE)
  gr_blacklist <- if (panelcat_has_mask(blacklist)) {
    GenomicRanges::reduce(GenomicRanges::GRanges(blacklist$V1, IRanges::IRanges(blacklist$V2, blacklist$V3)), ignore.strand = TRUE)
  } else GenomicRanges::GRanges()
  gr_test_bl <- GenomicRanges::setdiff(gr_test, gr_blacklist, ignore.strand = TRUE)
  incProgress(0.1, detail = "Find targeted exons")
  hits <- GenomicRanges::findOverlaps(gr_test, ex_by_ge, ignore.strand = TRUE)
  genes <- names(ex_by_ge)[sort(unique(S4Vectors::subjectHits(hits)))]
  if (!length(genes)) stop("No RefSeq exons overlap these target regions. Check the genome build and coordinates.")
  gl_exp <- data.frame(refseq = genes)
  exons <- ex_by_ge[genes]
  exon_coverage <- unique(panelcat_exon_metadata(exons)[, c("group_name", "seqnames", "start", "end", "strand", "width")])
  exon_ranges <- GenomicRanges::GRanges(exon_coverage$seqnames, IRanges::IRanges(exon_coverage$start, exon_coverage$end))
  exon_coverage$covt_width <- panelcat_covered_width(exon_ranges, gr_test)
  exon_coverage$cov_width <- panelcat_covered_width(exon_ranges, gr_test_bl)
  rownames(exon_coverage) <- NULL
  incProgress(0.2, detail = "Calculate gene coverage")
  reduced <- GenomicRanges::reduce(exons, ignore.strand = TRUE)
  flat <- unlist(reduced, use.names = FALSE)
  groups <- rep(genes, lengths(reduced))
  per_gene <- function(values) as.numeric(tapply(values, factor(groups, levels = genes), sum))
  total <- per_gene(BiocGenerics::width(flat))
  covt <- per_gene(panelcat_covered_width(flat, gr_test))
  cov <- per_gene(panelcat_covered_width(flat, gr_test_bl))
  table_refseq <- data.frame(gene = genes, pcb_ncov = total - covt, pcb_covt = covt, pcb_bl = covt - cov,
    pcb_cov = cov, pcb_tot = total, pcb_covp = cov / total * 100, pcb_covtp = covt / total * 100)

  # Query each gene subset once, keeping coordinates and identifiers aligned.
  incProgress(0.1, detail = "Create ClinVar table")
  sqldb_clinvar <- panelcat_db_connect(clv_path)
  on.exit(DBI::dbDisconnect(sqldb_clinvar), add = TRUE)
  clinvar <- panelcat_gene_variants(sqldb_clinvar, "clinvar", gl_exp$refseq)
  clv <- panelcat_variant_summary(clinvar, "clinvar", gr_test, gr_test_bl, gl_exp$refseq)

  incProgress(0.3, detail = "Create COSMIC table")
  sqldb_cosmic <- panelcat_db_connect(cmc_path)
  on.exit(DBI::dbDisconnect(sqldb_cosmic), add = TRUE)
  cosmic <- panelcat_gene_variants(sqldb_cosmic, "cosmic", gl_exp$refseq)
  cmc <- panelcat_variant_summary(cosmic, "cosmic", gr_test, gr_test_bl, gl_exp$refseq)
  all_cosmic <- DBI::dbGetQuery(
    sqldb_cosmic,
    "SELECT GENOMIC_MUTATION_ID, COSMIC_SAMPLE_POSRATE FROM cosmic WHERE MUTATION_SIGNIFICANCE_TIER != 'Other'"
  )
  outside <- function(covered) sum(all_cosmic$COSMIC_SAMPLE_POSRATE[!all_cosmic$GENOMIC_MUTATION_ID %in% covered])

  inputs <- list(targets = panelcat_coordinates(trget), mask = panelcat_coordinates(blacklist))
  design_id <- panelcat_design_id(inputs, "GRCh37")
  if (is.null(sources)) sources <- list(target = panelcat_attachment(value = original))
  if (is.null(parameters)) parameters <- list(zero_index = zero_index, target_rows = NA_character_,
    target_columns = NA_character_, mask_rows = NA_character_, mask_columns = NA_character_)
  result <- list(
    format = "PanelCat", schema_version = PANELCAT_SCHEMA_VERSION,
    metadata = list(panel_id = if (is.null(parent)) panelcat_hash(list(name = name, design_id = design_id)) else parent$metadata$panel_id,
      design_id = design_id, name = name, full_name = full_name, created_at = panelcat_time(Sys.time()),
      assembly = "GRCh37", assembly_status = if (is.null(parent)) "declared" else parent$metadata$assembly_status,
      coordinates = "1-based-closed", coordinate_status = if (is.null(parent)) "declared" else parent$metadata$coordinate_status,
      calculation_version = PANELCAT_CALCULATION_VERSION, app_version = PANELCAT_APP_VERSION, origin = "analysis"),
    provenance = list(parameters = parameters, references = references,
      code_sha256 = PANELCAT_CODE_SHA256,
      parent_analysis_id = if (is.null(parent)) NA_character_ else parent$metadata$analysis_id,
      runtime = list(R = as.character(getRversion()), packages = vapply(c("GenomicRanges", "IRanges", "S4Vectors", "DBI", "RSQLite", "dplyr"),
        function(package) as.character(utils::packageVersion(package)), character(1)))),
    inputs = inputs, sources = sources,
    results = list(gene_metrics = panelcat_plain_table(full_join(full_join(table_refseq, cmc$table, by = "gene"), clv$table, by = "gene")),
      exon_coverage = exon_coverage, exon_metadata = panelcat_exon_metadata(exons),
      mutation_rates = c(cmcNcovPosRate = cmc$uncovered_rate, cmcNcovPosRate_bl = cmc$uncovered_masked_rate,
        cmcNcovPosRateTotal = outside(cmc$covered_ids), cmcNcovPosRateTotal_bl = outside(cmc$covered_unmasked_ids))),
    completeness = list(gene_metrics = "embedded", exons = "embedded", variants = "requires_recorded_databases")
  )
  result$metadata$analysis_id <- panelcat_analysis_id(result)
  result <- panelcat_seal(result)
  panelcat_validate_panel(result)
  result
}

# Summaries keep the original version-29 column meanings and order. Explicit
# column names also handle a zero-row variant subset without table() name quirks.
panelcat_variant_summary <- function(data, kind, target, unmasked, genes) {
  is_clinvar <- kind == "clinvar"
  gene_column <- if (is_clinvar) "gene" else "GENE_NAME"
  id_column <- if (is_clinvar) "ID" else "GENOMIC_MUTATION_ID"
  fields <- c(gene_column, id_column, if (!is_clinvar) "COSMIC_SAMPLE_POSRATE")
  keys <- unique(data[, fields, drop = FALSE])
  identity <- function(x) paste(x[[gene_column]], x[[id_column]], sep = "\r")
  keys <- keys[!duplicated(identity(keys)), , drop = FALSE]
  ranges <- panelcat_variant_ranges(data, kind)
  covered <- function(target) {
    hits <- unique(S4Vectors::queryHits(GenomicRanges::findOverlaps(ranges, target, type = "within")))
    covered_keys <- unique(data[hits, fields, drop = FALSE])
    keys[identity(keys) %in% identity(covered_keys), , drop = FALSE]
  }
  covt <- covered(target)
  cov <- covered(unmasked)
  masked <- covt[!identity(covt) %in% identity(cov), , drop = FALSE]
  ncov <- keys[!identity(keys) %in% identity(covt), , drop = FALSE]
  ncov_masked <- keys[!identity(keys) %in% identity(cov), , drop = FALSE]
  counts <- function(x) tabulate(match(x[[gene_column]], genes), nbins = length(genes))
  table <- data.frame(
    gene = genes, ncov = counts(ncov), covt = counts(covt),
    bl = counts(masked), cov = counts(cov), tot = counts(keys)
  )
  table$covp <- ifelse(table$tot == 0, NA_real_, table$cov / table$tot * 100)
  table$covtp <- ifelse(table$tot == 0, NA_real_, table$covt / table$tot * 100)
  names(table)[-1] <- paste0(if (is_clinvar) "clv_" else "cmc_", names(table)[-1])
  list(
    table = table, covered_ids = covt[[id_column]], covered_unmasked_ids = cov[[id_column]],
    uncovered_rate = if (!is_clinvar) sum(ncov$COSMIC_SAMPLE_POSRATE) else NULL,
    uncovered_masked_rate = if (!is_clinvar) sum(ncov_masked$COSMIC_SAMPLE_POSRATE) else NULL
  )
}

# Target ranges are reduced/disjoint. Each intersected base is counted once.
panelcat_covered_width <- function(ranges, target) {
  result <- numeric(length(ranges))
  hits <- GenomicRanges::findOverlaps(ranges, target, ignore.strand = TRUE)
  if (length(hits)) {
    query <- S4Vectors::queryHits(hits)
    widths <- BiocGenerics::width(GenomicRanges::pintersect(ranges[query], target[S4Vectors::subjectHits(hits)], ignore.strand = TRUE))
    totals <- rowsum(as.numeric(widths), query, reorder = FALSE)
    result[as.integer(rownames(totals))] <- totals[, 1]
  }
  result
}
