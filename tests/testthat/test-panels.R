test_that("latest panel discovery handles underscores, empty folders and bad files", {
  directory <- fixture_directory()
  expect_length(code$panelcat_read_panels(directory)$panels, 0)
  old <- fixture_panel("Panel_with_underscores")
  new <- old
  new$panelFullName <- "Newest"
  saveRDS(old, file.path(directory, "Panel_with_underscores_20240101_000000.panel"))
  saveRDS(new, file.path(directory, "Panel_with_underscores_20250101_000000.panel"))
  writeLines("broken", file.path(directory, "Broken_20250101_000000.panel"))
  writeLines("ignore", file.path(directory, "other.panel.backup"))
  result <- code$panelcat_read_panels(directory)
  expect_named(result$panels, "Panel_with_underscores")
  expect_identical(result$panels[[1]]$panelFullName, "Newest")
  expect_length(result$problems, 1)
  expect_match(result$problems, "Broken")
})

test_that("existing panels retain their contents and invalid uploads fail clearly", {
  files <- code$panelcat_latest_panels(file.path(root, "panels"))
  loaded <- code$panelcat_read_panels(file.path(root, "panels"))
  expect_length(loaded$problems, 0)
  expect_length(loaded$panels, length(files))
  for (file in files) {
    original <- readRDS(file)
    expect_identical(loaded$panels[[original$panelName]], original)
  }
  panel <- fixture_panel()
  expect_error(code$panelcat_add_panel(list(Fixture = panel), panel), "already loaded")
  expect_error(code$panelcat_validate_panel(list()), "panel name")
  panel$panelCatVersion <- 999L
  expect_error(code$panelcat_validate_panel(panel), "Unsupported panel version")
  expect_error(code$panelcat_validate_name("../escape"), "panel name")
  expect_error(code$panelcat_validate_name(""), "panel name")
})

test_that("same-panel scatter produces one row per gene", {
  panel <- fixture_panel()
  data <- code$panelcat_scatter(panel, panel, "pcb_cov", "pcb_tot")
  expect_equal(nrow(data), nrow(panel$panelTable))
  expect_equal(data$x, panel$panelTable$pcb_cov[match(data$gene, panel$panelTable$gene)])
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
