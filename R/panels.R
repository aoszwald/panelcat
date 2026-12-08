PANELCAT_VERSION <- 29L

panelcat_metrics <- function() {
  data.frame(
    code = c(
      "gene", paste0("pcb_", c("ncov", "covt", "bl", "cov", "tot", "covp", "covtp")),
      paste0("cmc_", c("ncov", "covt", "bl", "cov", "tot", "covp", "covtp")),
      paste0("clv_", c("ncov", "covt", "bl", "cov", "tot", "covp", "covtp"))
    ),
    display = c("gene", unlist(lapply(c("coding bases", "cosmic muts", "clinvar muts"), function(label) {
      paste0(label, ", ", c(
        "not covered", "covered", "masked", "covered not masked",
        "total known", "covered not masked  %", "covered %"
      ))
    }))), stringsAsFactors = FALSE
  )
}

panelcat_validate_name <- function(name) {
  if (!is.character(name) || length(name) != 1L || is.na(name) ||
    !grepl("^[A-Za-z0-9][A-Za-z0-9_. -]{0,99}$", name)) {
    stop("Use a panel name of 1–100 letters, numbers, spaces, dots, underscores or hyphens, starting with a letter or number.", call. = FALSE)
  }
  invisible(name)
}

panelcat_validate_panel <- function(panel) {
  if (!is.list(panel)) stop("The file does not contain a processed panel.", call. = FALSE)
  panelcat_validate_name(panel$panelName)
  required <- c(
    "panelFullName", "panelTable", "panelBed_ori", "panelBed_input", "zeroIndex",
    "blacklist", "exon_coverage", "sysTimeCreated", "txdbv", "clvv", "cmcv",
    "cmcNcovPosRate", "cmcNcovPosRate_bl", "cmcNcovPosRateTotal", "cmcNcovPosRateTotal_bl"
  )
  if (!all(required %in% names(panel)) || !is.data.frame(panel$panelTable) ||
    !all(panelcat_metrics()$code %in% names(panel$panelTable)) ||
    !is.data.frame(panel$panelBed_input) || !all(c("V1", "V2", "V3") %in% names(panel$panelBed_input)) ||
    !is.data.frame(panel$exon_coverage)) {
    stop("The processed panel is missing required fields or metric columns.", call. = FALSE)
  }
  if (length(panel$panelCatVersion) != 1L || is.na(panel$panelCatVersion) ||
    panel$panelCatVersion != PANELCAT_VERSION) {
    stop("Unsupported panel version. Reanalyse this panel with PanelCat version ", PANELCAT_VERSION, ".", call. = FALSE)
  }
  invisible(panel)
}

panelcat_latest_panels <- function(directory) {
  files <- list.files(directory, pattern = "_[0-9]{8}_[0-9]{6}\\.panel$", full.names = TRUE)
  # Match the timestamp suffix, so names and parent directories may contain '_'.
  names <- sub("_[0-9]{8}_[0-9]{6}\\.panel$", "", basename(files))
  stamp <- sub("^.*_([0-9]{8}_[0-9]{6})\\.panel$", "\\1", basename(files))
  order <- order(names, stamp, decreasing = TRUE)
  files <- files[order]
  names <- names[order]
  sort(files[!duplicated(names)])
}

panelcat_read_panels <- function(directory) {
  panels <- list()
  problems <- character()
  for (file in panelcat_latest_panels(directory)) {
    tryCatch(
      {
        panel <- readRDS(file)
        panelcat_validate_panel(panel)
        if (panel$panelName %in% names(panels)) stop("Duplicate internal panel name.")
        panels[[panel$panelName]] <- panel
      },
      error = function(e) {
        problems <<- c(problems, paste(basename(file), conditionMessage(e), sep = ": "))
      }
    )
  }
  list(panels = panels, problems = problems)
}

panelcat_genes <- function(panels) {
  sort(unique(unlist(lapply(panels, function(panel) as.character(panel$panelTable$gene)), use.names = FALSE)))
}

panelcat_reference_conflict <- function(panels) {
  any(vapply(c("txdbv", "clvv", "cmcv"), function(field) {
    length(unique(vapply(panels, function(panel) basename(panel[[field]]), character(1)))) > 1L
  }, logical(1)))
}

panelcat_add_panel <- function(panels, panel) {
  panelcat_validate_panel(panel)
  if (panel$panelName %in% names(panels)) stop("A panel with this name is already loaded.", call. = FALSE)
  panels[[panel$panelName]] <- panel
  panels
}

panelcat_save_panel <- function(panel, directory) {
  panelcat_validate_panel(panel)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  destination <- file.path(directory, paste0(panel$panelName, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".panel"))
  if (file.exists(destination)) stop("A panel file with this timestamp already exists. Try again in a second.")
  tmp <- tempfile(".panel-", tmpdir = directory)
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(panel, tmp)
  if (!file.rename(tmp, destination)) stop("Could not save panel in ", directory)
  invisible(destination)
}
