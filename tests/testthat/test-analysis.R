test_that("new analyses retain the panel format and count masked variants", {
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
  expect_equal(result$panelTable$pcb_covt, 6)
  expect_equal(result$panelTable$pcb_cov, 5)
  expect_equal(unname(result$panelTable$pcb_tot), 10)
  expect_equal(result$panelTable$clv_covt, 2)
  expect_equal(result$panelTable$clv_cov, 1)
  expect_equal(result$panelTable$clv_bl, 1)
  expect_equal(result$panelTable$cmc_cov, 1)
  expect_equal(result$cmcNcovPosRate_bl, 0.5)
  expect_identical(names(result), names(fixture_panel()))
})
