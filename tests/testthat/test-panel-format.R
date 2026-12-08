test_that("legacy imports preserve results and original archive bytes", {
  directory <- fixture_directory()
  original <- fixture_legacy()
  # Include information that must not be discarded by coordinate normalisation.
  original$blacklist <- data.frame(V1 = "chr1", V2 = 10, V3 = 20, annotation = "keep me")
  original$panelTable$pcb_bl[1] <- NA_real_
  file <- file.path(directory, "original.panel")
  saveRDS(original, file)
  panel <- code$panelcat_read_panel(file)
  expect_equal(panel$results$gene_metrics, as.data.frame(original$panelTable))
  expect_equal(panel$inputs$mask, original$blacklist[1:3])
  expect_true(any(grepl("unknown counts", code$panelcat_panel_warnings(panel))))
  extracted <- file.path(directory, "extracted.panel")
  code$panelcat_extract_attachment(panel, "legacy_archive", extracted)
  expect_identical(code$panelcat_file_hash(file), code$panelcat_file_hash(extracted))
  expect_identical(readRDS(extracted), original)
  expect_error(code$panelcat_extract_attachment(panel, "legacy_archive", extracted), "already exists")
  saved <- code$panelcat_save_panel(panel, directory)
  restored <- code$panelcat_read_panel(saved)
  expect_identical(restored, panel)
  expect_identical(code$panelcat_save_panel(panel, directory), saved)
  # Renaming or redownloading a legacy file does not create another analysis.
  expect_identical(code$panelcat_read_panel(extracted), panel)
  input <- file.path(directory, "original.bed")
  writeLines(c("# header", "chr1\t0\t10\textra annotation"), input)
  panel$sources$target <- code$panelcat_attachment(file = input)
  panel <- code$panelcat_seal(panel)
  restored_input <- file.path(directory, "restored.bed")
  code$panelcat_extract_attachment(panel, "target", restored_input)
  expect_identical(code$panelcat_file_hash(input), code$panelcat_file_hash(restored_input))
})

test_that("schema validation detects corruption, missing fields and incompatible versions", {
  panel <- fixture_panel()
  bad <- panel
  bad$results$gene_metrics$pcb_cov[1] <- 99999
  expect_error(code$panelcat_validate_panel(bad), "integrity checksum")
  bad <- panel
  bad$schema_version <- 999L
  expect_error(code$panelcat_validate_panel(bad), "Unsupported panel schema")
  bad <- panel
  bad$results$gene_metrics$gene[2] <- bad$results$gene_metrics$gene[1]
  expect_error(code$panelcat_validate_panel(bad), "Invalid gene metrics")
  bad <- panel
  bad$inputs$targets$V2[1] <- 0
  expect_error(code$panelcat_validate_panel(bad), "coordinates")
  expect_error(code$panelcat_validate_panel(list()), "panel name")
  legacy <- fixture_legacy()
  legacy$panelCatVersion <- 999L
  expect_error(code$panelcat_upgrade_panel(legacy), "Unsupported legacy")
  expect_error(code$panelcat_validate_name("../escape"), "panel name")
})

test_that("catalogue selection uses analysis dates and imports allow named history", {
  directory <- fixture_directory()
  expect_length(code$panelcat_read_panels(directory)$panels, 0)
  old <- fixture_legacy("Panel_with_underscores")
  old$sysTimeCreated <- as.POSIXct("2024-01-01", tz = "UTC")
  new <- old
  new$panelFullName <- "Newest analysis"
  new$sysTimeCreated <- as.POSIXct("2025-01-01", tz = "UTC")
  saveRDS(old, file.path(directory, "downloaded_in_2026.panel"))
  saveRDS(new, file.path(directory, "arbitrary_filename.panel"))
  writeLines("broken", file.path(directory, "Broken.panel"))
  result <- code$panelcat_read_panels(directory)
  expect_named(result$panels, "Panel_with_underscores")
  expect_identical(result$panels[[1]]$metadata$full_name, "Newest analysis")
  expect_length(result$problems, 1)
  expect_match(result$problems, "Broken")
  both <- code$panelcat_add_panel(result$panels, code$panelcat_upgrade_panel(old))
  expect_length(both, 2)
  expect_true(all(grepl("Panel_with_underscores \\[", names(both))))
  expect_length(code$panelcat_add_panel(both, code$panelcat_upgrade_panel(old)), 2)
  expect_identical(both[[1]]$metadata$panel_id, both[[2]]$metadata$panel_id)
  expect_false(identical(both[[1]]$metadata$analysis_id, both[[2]]$metadata$analysis_id))
  invalid <- new
  invalid$sysTimeCreated <- as.POSIXct("2026-01-01", tz = "UTC")
  invalid$panelBed_input$V2[1] <- 0
  saveRDS(invalid, file.path(directory, "invalid-newest.panel"))
  fallback <- code$panelcat_read_panels(directory)
  expect_identical(fallback$panels[[1]]$metadata$full_name, "Newest analysis")
  expect_length(fallback$problems, 2)
})

test_that("all bundled historical panels convert without changing scientific values", {
  files <- list.files(file.path(root, "panels"), pattern = "\\.panel$", full.names = TRUE)
  for (file in files) {
    original <- readRDS(file)
    if (code$panelcat_is_bundle(original)) next
    panel <- code$panelcat_read_panel(file)
    expect_equal(panel$results$gene_metrics, as.data.frame(original$panelTable), info = basename(file))
    expect_identical(panel$results$mutation_rates[["cmcNcovPosRate_bl"]], original$cmcNcovPosRate_bl)
    expect_equal(panel$inputs$targets, code$panelcat_coordinates(original$panelBed_input))
  }
  loaded <- code$panelcat_read_panels(file.path(root, "panels"))
  expect_length(loaded$problems, 0)
  expect_length(loaded$panels, 13)
})

test_that("reference pinning never falls back to newer data", {
  directory <- fixture_directory()
  first <- fixture_variants(directory)
  refs <- code$panelcat_references(directory)
  recorded <- refs$manifest("clinvar")
  newer <- file.path(directory, "sqldb_clinvar_20260102_000000")
  file.copy(first, newer)
  con <- DBI::dbConnect(RSQLite::SQLite(), newer)
  DBI::dbExecute(con, "UPDATE clinvar SET POS = 1000")
  DBI::dbDisconnect(con)
  refs$refresh()
  expect_identical(refs$path("clinvar"), newer)
  expect_identical(refs$path("clinvar", recorded), first)
  renamed <- file.path(directory, "sqldb_clinvar_20250101_000000")
  file.rename(first, renamed)
  expect_identical(refs$path("clinvar", recorded), renamed)
  unlink(renamed)
  expect_error(refs$path("clinvar", recorded), "recorded clinvar reference is unavailable")
  file.copy(newer, first)
  expect_error(refs$path("clinvar", recorded), "different checksum")
  # Filename-only legacy provenance may use that exact file, never another one.
  recorded$sha256 <- NA_character_
  expect_identical(refs$path("clinvar", recorded), first)
  unlink(first)
  expect_error(refs$path("clinvar", recorded), "recorded clinvar reference is unavailable")
})

test_that("exported exon details work without references and retain provenance", {
  directory <- fixture_directory()
  exons <- GenomicRanges::GRangesList(A = GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 10),
    exon_id = 1L, exon_name = "exon-NM_001-1"))
  file <- file.path(directory, "txdb_20260101_000000.rds")
  saveRDS(exons, file)
  old <- fixture_legacy()
  old$txdbv <- file
  old$panelTable <- old$panelTable[1, ]
  old$panelTable$gene <- "A"
  old$exon_coverage <- data.frame(group_name = "A", seqnames = "chr1", start = 1L, end = 10L, strand = "*",
                                 width = 10L, covt_width = 5, cov_width = 4)
  panel <- code$panelcat_upgrade_panel(old)
  refs <- code$panelcat_references(directory)
  enriched <- code$panelcat_prepare_export(panel, refs)
  expect_silent(code$panelcat_validate_panel(enriched))
  expect_identical(enriched$provenance$parent_analysis_id, panel$metadata$analysis_id)
  expect_identical(enriched$metadata$created_at, panel$metadata$created_at)
  expect_identical(enriched$results$gene_metrics, panel$results$gene_metrics)
  expect_identical(code$panelcat_prepare_export(enriched, refs), enriched)
  unlink(file)
  details <- code$panelcat_exon_details(enriched, refs)
  expect_identical(details$transcript, "NM_001")
  expect_equal(details$cov_width, 4)
  expect_error(code$panelcat_exon_details(panel, refs), "recorded refseq reference is unavailable")
  S4Vectors::mcols(exons[[1]])$exon_name <- "id-pseudogene"
  metadata <- code$panelcat_exon_metadata(exons)
  expect_true(is.na(metadata$transcript))
  expect_true(is.na(metadata$exon))
  expect_equal(metadata$exon_id, 1L)
})
