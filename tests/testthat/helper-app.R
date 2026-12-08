root <- Sys.getenv("PANELCAT_TEST_ROOT", unset = normalizePath("../.."))
source(file.path(root, "R", "bootstrap.R"))
code <- panelcat_load_code(root)
code$panelcat_load_packages()

fixture_legacy <- function(name = "Fixture") {
  panel <- readRDS(sort(list.files(file.path(root, "panels"), pattern = "CHPv2.*panel$", full.names = TRUE))[1])
  panel$panelName <- name
  panel
}
fixture_panel <- function(name = "Fixture") code$panelcat_upgrade_panel(fixture_legacy(name))

fixture_directory <- function() {
  path <- tempfile("panelcat-test-")
  dir.create(path)
  withr::defer(unlink(path, recursive = TRUE), envir = parent.frame())
  path
}

fixture_variants <- function(directory) {
  data <- data.frame(
    gene = c("A", "A", "B"), CHROM = "chr1", POS = c(2L, 5L, 20L),
    ID = c("one", "masked", "outside"), REF = "A", ALT = "T",
    clnsig = "Pathogenic", clnrevstat = "reviewed"
  )
  path <- file.path(directory, "sqldb_clinvar_20260101_000000")
  con <- DBI::dbConnect(RSQLite::SQLite(), path)
  DBI::dbWriteTable(con, "clinvar", data)
  # Create non-contiguous rowids to exercise lookup by actual IDs, not positions.
  DBI::dbExecute(con, "UPDATE clinvar SET rowid = 10 WHERE ID = 'masked'")
  DBI::dbDisconnect(con)
  path
}
