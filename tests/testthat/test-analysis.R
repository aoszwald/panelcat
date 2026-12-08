test_that("new snapshots embed exons, provenance and correct masked coverage", {
  directory <- fixture_directory()
  fixture_variants(directory)
  exons <- GenomicRanges::GRangesList(A = GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 10),
    exon_id = 1L, exon_name = "exon-NM_001-1"
  ))
  saveRDS(exons, file.path(directory, "txdb_20260101_000000.rds"))
  cosmic <- data.frame(
    GENE_NAME = "A", GENOMIC_MUTATION_ID = c("one", "masked", "outside"),
    chr = "chr1", start = c(2L, 5L, 9L), end = c(2L, 5L, 9L),
    COSMIC_SAMPLE_POSRATE = c(0.1, 0.2, 0.3), MUTATION_SIGNIFICANCE_TIER = "1"
  )
  code$panelcat_write_database(file.path(directory, "sqldb_cosmic_20260101_000000"), "cosmic", cosmic, "GENE_NAME")
  refs <- code$panelcat_references(directory)
  bed <- data.frame(V1 = "chr1", V2 = 0, V3 = 6)
  target <- code$panelcat_bed(bed)
  mask <- code$panelcat_bed(data.frame(V1 = "chr1", V2 = 4, V3 = 5))
  result <- NULL
  shiny::testServer(function(input, output, session) {
    observeEvent(input$go, {
      withProgress(message = "Testing analysis", {
        result <<- code$panelcat_analyse("Synthetic", "Synthetic test", bed, target, mask, TRUE, refs)
      })
    })
  }, {
    session$setInputs(go = 1L)
  })
  expect_silent(code$panelcat_validate_panel(result))
  expect_equal(result$results$gene_metrics$pcb_covt, 6)
  expect_equal(result$results$gene_metrics$pcb_cov, 5)
  expect_equal(unname(result$results$gene_metrics$pcb_tot), 10)
  expect_equal(result$results$gene_metrics$clv_covt, 2)
  expect_equal(result$results$gene_metrics$clv_cov, 1)
  expect_equal(result$results$gene_metrics$clv_bl, 1)
  expect_equal(result$results$gene_metrics$cmc_cov, 1)
  expect_equal(result$results$mutation_rates[["cmcNcovPosRate_bl"]], 0.5)
  expect_identical(result$schema_version, 1L)
  expect_equal(nrow(result$results$exon_metadata), 1)
  expect_identical(result$results$exon_metadata$transcript, "NM_001")
  expect_identical(result$metadata$calculation_version, code$PANELCAT_CALCULATION_VERSION)
  expect_true(all(vapply(result$provenance$references, function(ref) nchar(ref$sha256) == 64L, logical(1))))
  expect_length(code$panelcat_quality(result), 0)
  invalid <- result
  invalid$results$gene_metrics$clv_bl <- 0
  invalid$metadata$analysis_id <- code$panelcat_analysis_id(invalid)
  invalid <- code$panelcat_seal(invalid)
  expect_error(code$panelcat_validate_panel(invalid), "covered != unmasked")
  # Whole-panel masking must yield known zero, not NA, for all covered bases.
  shiny::testServer(function(input, output, session) {
    observeEvent(input$go, {
      withProgress(message = "Testing reanalysis", {
        result <<- code$panelcat_analyse("Synthetic", "Synthetic test", bed, target, target, TRUE, refs, parent = result)
      })
    })
  }, { session$setInputs(go = 1L) })
  expect_identical(result$results$gene_metrics$pcb_cov, 0)
  expect_equal(result$results$gene_metrics$pcb_bl, 6)
  expect_false(is.na(result$provenance$parent_analysis_id))
  expect_false(identical(result$metadata$analysis_id, result$provenance$parent_analysis_id))
})

test_that("variant summaries distinguish missing denominators and deduplicate identifiers", {
  target <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 10))
  empty <- data.frame(gene = character(), ID = character(), CHROM = character(), POS = integer(), REF = character())
  result <- code$panelcat_variant_summary(empty, "clinvar", target, target, "A")$table
  expect_equal(result$clv_tot, 0)
  expect_equal(result$clv_cov, 0)
  expect_true(is.na(result$clv_covp))
  data <- data.frame(gene = c("A", "A", "B"), ID = "shared", CHROM = "chr1", POS = 2L, REF = "A")
  result <- code$panelcat_variant_summary(data, "clinvar", target, target, c("A", "B"))$table
  expect_equal(result$clv_tot, c(1, 1))
  expect_equal(result$clv_cov, c(1, 1))
  expect_equal(result$clv_bl, c(0, 0))
})
