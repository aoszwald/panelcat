# Returns the existing version-29 list format; this is not a data migration.
panelcat_analyse <- function(name, full_name, original, trget, blacklist, zero_index, refs) {
  panelcat_validate_name(name)
  ex_by_ge <- refs$read("refseq")
  txdb_path <- refs$path("refseq")
  clv_path <- refs$path("clinvar")
  cmc_path <- refs$path("cosmic")

  gr_test <- GenomicRanges::reduce(GenomicRanges::GRanges(trget$V1, IRanges::IRanges(trget$V2, trget$V3)))

  if (panelcat_has_mask(blacklist)) {
    blacklist$V2 <- as.numeric(blacklist$V2)
    blacklist$V3 <- as.numeric(blacklist$V3)
    names(blacklist) <- c("V1", "V2", "V3")
    gr_blacklist <- GenomicRanges::GRanges(blacklist$V1, IRanges::IRanges(blacklist$V2, blacklist$V3))
  } else {
    gr_blacklist <- GenomicRanges::GRanges()
  }

  gr_test_bl <- GenomicRanges::reduce(unlist(GenomicRanges::subtract(gr_test, gr_blacklist)))

  incProgress(0.1, detail = "Find targeted exons")

  ### RefSeq
  # find target genes
  gl_exp <- data.frame("refseq" = unique(names(unlist(ex_by_ge)[GenomicRanges::findOverlaps(gr_test, unlist(ex_by_ge))@to])))

  if (!nrow(gl_exp)) stop("No RefSeq exons overlap these target regions. Check the genome build and coordinates.")

  # identify unique exons and their coverage
  incProgress(0.1, detail = "Find unique exon coverage (optional)")
  exons <- ex_by_ge[names(ex_by_ge) %in% gl_exp$refseq]
  ex_fo <- GenomicRanges::findOverlaps(gr_test, exons)
  ex_fo_bl <- GenomicRanges::findOverlaps(gr_test_bl, exons)
  ex_by_ge_all_df <- subset(
    left_join(as.data.table(exons), left_join(
      as.data.table(GenomicRanges::pintersect(gr_test[S4Vectors::queryHits(ex_fo)], exons[S4Vectors::subjectHits(ex_fo)])) %>%
        filter(hit == T) %>%
        group_by(exon_id) %>%
        summarise(covt_width = sum(width)),
      as.data.table(GenomicRanges::pintersect(gr_test_bl[S4Vectors::queryHits(ex_fo_bl)], exons[S4Vectors::subjectHits(ex_fo_bl)])) %>%
        filter(hit == T) %>%
        group_by(exon_id) %>%
        summarise(cov_width = sum(width)),
      by = "exon_id"
    ),
    by = "exon_id"
    ),
    select = c(group_name, seqnames, start, end, strand, width, covt_width, cov_width)
  ) %>%
    distinct() %>%
    replace(is.na(.), 0)

  # reduce exon ranges
  incProgress(0.1, detail = "Reducing exon GRanges")
  exons_red <- GenomicRanges::reduce(ex_by_ge[names(ex_by_ge) %in% gl_exp$refseq])

  ex_fo1 <- GenomicRanges::findOverlaps(gr_test, exons_red)
  ex_fo_pint1 <- GenomicRanges::pintersect(gr_test[S4Vectors::queryHits(ex_fo1)], exons_red[S4Vectors::subjectHits(ex_fo1)])
  table_refseq_cov <- as.data.table(ex_fo_pint1) %>%
    group_by(group_name) %>%
    summarise(pcb_covt = sum(width))

  ex_fo2 <- GenomicRanges::findOverlaps(gr_test_bl, exons_red)
  ex_fo_pint2 <- GenomicRanges::pintersect(gr_test_bl[S4Vectors::queryHits(ex_fo2)], exons_red[S4Vectors::subjectHits(ex_fo2)])
  table_refseq_covbl <- as.data.table(ex_fo_pint2) %>%
    group_by(group_name) %>%
    summarise(pcb_cov = sum(width))

  ex_fo3 <- GenomicRanges::findOverlaps(IRanges::intersect(gr_blacklist, gr_test), exons_red)
  ex_fo_pint3 <- GenomicRanges::pintersect(IRanges::intersect(gr_blacklist, gr_test)[S4Vectors::queryHits(ex_fo3)], exons_red[S4Vectors::subjectHits(ex_fo3)])
  table_refseq_bl <- as.data.table(ex_fo_pint3) %>%
    group_by(group_name) %>%
    summarise(pcb_bl = sum(width))

  table_refseq <- left_join(
    left_join(table_refseq_cov, table_refseq_bl, by = "group_name"),
    table_refseq_covbl,
    by = "group_name"
  ) %>% mutate(pcb_tot = sum(BiocGenerics::width(exons_red)), pcb_ncov = pcb_tot - pcb_covt, pcb_covp = (pcb_cov / pcb_tot) * 100, pcb_covtp = (pcb_covt / pcb_tot) * 100)
  colnames(table_refseq)[1] <- "gene"
  table_refseq <- table_refseq[, c("gene", "pcb_ncov", "pcb_covt", "pcb_bl", "pcb_cov", "pcb_tot", "pcb_covp", "pcb_covtp")]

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

  list(
    panelName = name,
    panelFullName = full_name,
    panelTable = as_tibble(full_join(full_join(table_refseq, cmc$table, by = "gene"), clv$table, by = "gene")),
    panelBed_ori = original,
    panelBed_input = trget,
    zeroIndex = zero_index,
    blacklist = blacklist,
    cmcNcovPosRate = cmc$uncovered_rate,
    cmcNcovPosRate_bl = cmc$uncovered_masked_rate,
    cmcNcovPosRateTotal = outside(cmc$covered_ids),
    cmcNcovPosRateTotal_bl = outside(cmc$covered_unmasked_ids),
    sysTimeCreated = Sys.time(),
    exon_coverage = ex_by_ge_all_df,
    txdbv = txdb_path,
    clvv = clv_path,
    cmcv = cmc_path,
    panelCatVersion = PANELCAT_VERSION
  )
}

# Summaries keep the original version-29 column meanings and order. Explicit
# column names also handle a zero-row variant subset without table() name quirks.
panelcat_variant_summary <- function(data, kind, target, unmasked, genes) {
  is_clinvar <- kind == "clinvar"
  gene_column <- if (is_clinvar) "gene" else "GENE_NAME"
  id_column <- if (is_clinvar) "ID" else "GENOMIC_MUTATION_ID"
  fields <- c(gene_column, id_column, if (!is_clinvar) "COSMIC_SAMPLE_POSRATE")
  keys <- data[, fields, drop = FALSE]
  ranges <- panelcat_variant_ranges(data, kind)
  covered <- function(target) {
    hits <- unique(S4Vectors::queryHits(GenomicRanges::findOverlaps(ranges, target, type = "within")))
    unique(keys[hits, , drop = FALSE])
  }
  covt <- covered(target)
  cov <- covered(unmasked)
  masked <- covt[!covt[[id_column]] %in% cov[[id_column]], , drop = FALSE]
  ncov <- keys[!keys[[id_column]] %in% covt[[id_column]], , drop = FALSE]
  ncov_masked <- keys[!keys[[id_column]] %in% cov[[id_column]], , drop = FALSE]
  counts <- function(x) tabulate(match(x[[gene_column]], genes), nbins = length(genes))
  table <- data.frame(
    gene = genes, ncov = counts(ncov), covt = counts(covt),
    bl = counts(masked), cov = counts(cov), tot = counts(keys)
  )
  table$covp <- ifelse(table$tot == 0, 0, table$cov / table$tot * 100)
  table$covtp <- ifelse(table$tot == 0, 0, table$covt / table$tot * 100)
  names(table)[-1] <- paste0(if (is_clinvar) "clv_" else "cmc_", names(table)[-1])
  list(
    table = table, covered_ids = covt[[id_column]], covered_unmasked_ids = cov[[id_column]],
    uncovered_rate = if (!is_clinvar) sum(ncov$COSMIC_SAMPLE_POSRATE) else NULL,
    uncovered_masked_rate = if (!is_clinvar) sum(ncov_masked$COSMIC_SAMPLE_POSRATE) else NULL
  )
}
