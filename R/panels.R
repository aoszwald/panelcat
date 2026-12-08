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

# Inspect the embedded timestamp; export names and filesystem mtimes are not analysis dates.
panelcat_read_panel <- function(file) panelcat_upgrade_panel(readRDS(file), source_path = file)

panelcat_panel_labels <- function(panels) {
  labels <- vapply(panels, function(p) p$metadata$name, character(1))
  duplicate <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
  for (i in which(duplicate)) labels[i] <- paste0(labels[i], " [", substr(panels[[i]]$metadata$created_at, 1, 10),
                                                " ", substr(panels[[i]]$metadata$analysis_id, 1, 12), "]")
  names(panels) <- labels
  panels
}

panelcat_catalogue <- function(directory) {
  entries <- list()
  problems <- character()
  for (file in sort(list.files(directory, pattern = "\\.panel$", full.names = TRUE))) {
    tryCatch({
      panel <- readRDS(file)
      if (panelcat_is_bundle(panel)) {
        panelcat_validate_panel(panel)
        family <- panel$metadata$panel_id
        created <- panel$metadata$created_at
      } else {
        panelcat_validate_legacy(panel)
        family <- panelcat_hash(list(legacy_name = panel$panelName))
        created <- panelcat_time(panel$sysTimeCreated)
        if (length(created) != 1L || is.na(created)) stop("Invalid analysis creation time.")
      }
      existing <- entries[[family]]
      if (is.null(existing) || created > existing$created ||
          (created == existing$created && panelcat_is_bundle(panel) && !panelcat_is_bundle(existing$panel))) {
        older <- if (is.null(existing)) list() else c(existing$older, list(list(file = existing$file, created = existing$created)))
        entries[[family]] <- list(file = file, panel = panel, created = created, older = older)
      } else {
        entries[[family]]$older <- c(existing$older, list(list(file = file, created = created)))
      }
    }, error = function(e) {
      problems <<- c(problems, paste(basename(file), conditionMessage(e), sep = ": "))
    })
  }
  if (length(entries)) {
    # Convert only the selected legacy snapshots, avoiding compression/hashing
    # of historical versions that will not be used by this worker.
    for (family in names(entries)) {
      candidates <- c(list(entries[[family]]), entries[[family]]$older)
      candidates <- candidates[order(vapply(candidates, `[[`, character(1), "created"), decreasing = TRUE)]
      entries[[family]] <- NULL
      for (candidate in candidates) {
        selected <- tryCatch({
          panel <- if (is.null(candidate$panel)) panelcat_read_panel(candidate$file) else candidate$panel
          if (!panelcat_is_bundle(panel)) panel <- panelcat_upgrade_panel(panel, candidate$file)
          list(file = candidate$file, panel = panel)
        }, error = function(e) {
          problems <<- c(problems, paste(basename(candidate$file), conditionMessage(e), sep = ": "))
          NULL
        })
        if (!is.null(selected)) { entries[[family]] <- selected; break }
      }
    }
    entries <- entries[order(vapply(entries, function(e) e$panel$metadata$name, character(1)))]
  }
  list(entries = entries, problems = problems)
}

panelcat_latest_panels <- function(directory) {
  vapply(panelcat_catalogue(directory)$entries, `[[`, character(1), "file")
}

panelcat_read_panels <- function(directory) {
  catalogue <- panelcat_catalogue(directory)
  list(panels = panelcat_panel_labels(lapply(catalogue$entries, `[[`, "panel")), problems = catalogue$problems)
}

panelcat_genes <- function(panels) {
  sort(unique(unlist(lapply(panels, function(panel) panel$results$gene_metrics$gene), use.names = FALSE)))
}

panelcat_reference_conflict <- function(panels) {
  any(vapply(c("refseq", "clinvar", "cosmic"), function(kind) {
    length(unique(vapply(panels, function(panel) {
      ref <- panel$provenance$references[[kind]]
      if (is.na(ref$sha256)) ref$filename else ref$sha256
    }, character(1)))) > 1L
  }, logical(1)))
}

panelcat_add_panel <- function(panels, panel) {
  panel <- panelcat_upgrade_panel(panel)
  if (any(vapply(panels, function(p) identical(p$metadata$analysis_id, panel$metadata$analysis_id), logical(1)))) return(panels)
  panelcat_panel_labels(c(panels, list(panel)))
}

panelcat_panel_filename <- function(panel) paste0(panel$metadata$name, "_", panel$metadata$analysis_id, ".panel")

panelcat_save_panel <- function(panel, directory) {
  panel <- panelcat_upgrade_panel(panel)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  destination <- file.path(directory, panelcat_panel_filename(panel))
  if (file.exists(destination)) {
    existing <- panelcat_read_panel(destination)
    if (!identical(existing$integrity_sha256, panel$integrity_sha256)) stop("A different bundle already uses this filename.")
    return(invisible(destination))
  }
  tmp <- tempfile(".panel-", tmpdir = directory)
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(panel, tmp, version = 2, compress = "gzip")
  # A hard link publishes a fully written file without overwriting a concurrent writer.
  if (!file.link(tmp, destination)) stop("Could not publish panel without overwriting: ", destination)
  invisible(destination)
}
