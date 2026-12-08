test_that("same-panel scatter produces one row per gene", {
  panel <- fixture_panel()
  data <- code$panelcat_scatter(panel, panel, "pcb_cov", "pcb_tot")
  expect_equal(nrow(data), nrow(panel$results$gene_metrics))
  expect_equal(data$x, panel$results$gene_metrics$pcb_cov[match(data$gene, panel$results$gene_metrics$gene)])
})

test_that("BED parsing normalises target and mask coordinates consistently", {
  bed <- data.frame(chr = c("chr1", "chr2"), start = c(0, 10), end = c(10, 20), extra = "ignored")
  parsed <- code$panelcat_bed(bed)
  expect_equal(parsed$V2, c(1, 11))
  expect_equal(parsed$V3, c(10, 20))
  expect_equal(code$panelcat_bed(bed, rows = "2")$V2, 11)
  expect_equal(code$panelcat_bed(bed[c(3, 1, 2)], columns = "2,3,1"), parsed)
  expect_error(code$panelcat_bed(bed, rows = "2,1"), "reverse order")
  expect_error(code$panelcat_bed(bed, columns = "1,2,9"), "present")
  expect_error(code$panelcat_bed(bed, zero_index = FALSE), "valid start/end")
  bed$start[1] <- 10
  expect_error(code$panelcat_bed(bed), "positive width")
})
