#!/usr/bin/env Rscript
# Offline inspection/conversion. Nothing is reanalysed and inputs are never overwritten.
file_arg <- grep("^--file=", commandArgs(), value = TRUE)
root <- dirname(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
source(file.path(root, "R", "bootstrap.R"))
code <- panelcat_load_code(root)
args <- commandArgs(trailingOnly = TRUE)
usage <- function() {
  cat("Usage:\n",
      "  Rscript scripts/panel_files.R audit INPUT_DIRECTORY\n",
      "  Rscript scripts/panel_files.R convert INPUT_DIRECTORY OUTPUT_DIRECTORY [REFERENCE_DIRECTORY]\n",
      "  Rscript scripts/panel_files.R extract INPUT.panel ATTACHMENT OUTPUT_FILE\n",
      "\nConversions retain all history. A reference directory optionally embeds matching legacy exon metadata.\n",
      "Attachment names: legacy_archive (imported panels), target, mask (new analyses).\n", sep = "")
}
if (!length(args) || args[1] %in% c("--help", "-h")) { usage(); quit(status = 0L) }
command <- args[1]
if (command == "extract" && length(args) == 4L) {
  code$panelcat_extract_attachment(code$panelcat_read_panel(args[2]), args[3], args[4])
  cat("Extracted", args[3], "to", args[4], "\n")
  quit(status = 0L)
}
if (!(command == "audit" && length(args) == 2L || command == "convert" && length(args) %in% 3:4)) {
  usage(); stop("Invalid arguments.", call. = FALSE)
}
input <- normalizePath(args[2], mustWork = TRUE)
if (!dir.exists(input)) stop("Input must be a directory.")
files <- list.files(input, pattern = "\\.panel$", full.names = TRUE)
if (!length(files)) stop("No .panel files found.")
refs <- if (length(args) == 4L) code$panelcat_references(args[4]) else NULL
if (command == "convert") {
  dir.create(args[3], recursive = TRUE, showWarnings = FALSE)
  output <- normalizePath(args[3], mustWork = TRUE)
  if (identical(input, output)) stop("Choose a separate output directory. Original panels are never overwritten.")
}
failed <- FALSE
report <- lapply(files, function(file) {
  tryCatch({
    panel <- code$panelcat_read_panel(file)
    if (command == "convert" && !is.null(refs)) panel <- code$panelcat_prepare_export(panel, refs)
    destination <- if (command == "convert") code$panelcat_save_panel(panel, output) else ""
    data.frame(file = basename(file), name = panel$metadata$name, created_at = panel$metadata$created_at,
      analysis_id = panel$metadata$analysis_id, exons = panel$completeness$exons,
      notes = paste(code$panelcat_panel_warnings(panel), collapse = "; "), output = destination)
  }, error = function(e) {
    failed <<- TRUE
    data.frame(file = basename(file), name = "", created_at = "", analysis_id = "", exons = "",
               notes = paste("ERROR:", conditionMessage(e)), output = "")
  })
})
utils::write.table(do.call(rbind, report), stdout(), sep = "\t", row.names = FALSE, quote = TRUE)
if (failed) quit(status = 1L)
