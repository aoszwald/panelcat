# Installation-only helpers; deliberately absent from the runtime bootstrap.
panelcat_install_targets <- function(required, installed, status, mode = "missing", outdated = character()) {
  graph <- tools::package_dependencies(required, db = installed, which = c("Depends", "Imports", "LinkingTo"), recursive = TRUE)
  closure <- unique(c(required, unlist(graph, use.names = FALSE)))
  base <- installed[!is.na(installed[, "Priority"]) & installed[, "Priority"] == "base", "Package"]
  closure <- setdiff(closure, c("R", base))
  broken <- closure[is.na(status[closure]) | !status[closure]]
  minimum <- if ("dplyr" %in% rownames(installed) && utils::compareVersion(installed["dplyr", "Version"], "1.1.1") < 0L) "dplyr" else character()
  switch(mode, missing = union(broken, minimum),
         update = unique(c(broken, minimum, intersect(closure, outdated))),
         reinstall = closure, stop("Unknown installation mode."))
}

panelcat_probe_packages <- function(packages) {
  request <- tempfile(fileext = ".rds")
  result <- tempfile(fileext = ".rds")
  on.exit(unlink(c(request, result)))
  saveRDS(list(packages = packages, libraries = .libPaths()), request)
  expression <- paste(
    'a <- commandArgs(TRUE); x <- readRDS(a[1]); .libPaths(x$libraries);',
    'status <- setNames(lapply(x$packages, function(p) tryCatch({',
    'loadNamespace(p); list(ok = TRUE, error = "")',
    '}, error = function(e) list(ok = FALSE, error = conditionMessage(e)))), x$packages);',
    'saveRDS(status, a[2])'
  )
  status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", "-e", shQuote(expression), shQuote(request), shQuote(result)))
  if (status != 0L || !file.exists(result)) stop("Package verification subprocess failed.")
  readRDS(result)
}

panelcat_install_dependencies <- function(root, args = character()) {
  flags <- args[startsWith(args, "--")]
  profile <- args[!startsWith(args, "--")]
  if (length(profile) > 1L || any(!flags %in% c("--update", "--reinstall", "--check")) ||
      sum(c("--update", "--reinstall") %in% flags) > 1L) stop("Use [all|runtime|analysis|maintenance|test] [--update|--reinstall] [--check].")
  if (!length(profile)) profile <- "all"
  source(file.path(root, "R", "dependencies.R"), local = TRUE)
  dependencies <- panelcat_dependencies(profile)
  if (getRversion() < "4.4.0") stop("R >= 4.4 is required. On the server rerun with --update-packages.")
  required <- c(dependencies$cran, dependencies$bioc)
  mode <- if ("--update" %in% flags) "update" else if ("--reinstall" %in% flags) "reinstall" else "missing"
  cores <- suppressWarnings(as.integer(Sys.getenv("PANELCAT_INSTALL_CORES", "1")))
  if (is.na(cores) || cores < 1L) stop("PANELCAT_INSTALL_CORES must be a positive integer.")
  options(repos = c(CRAN = Sys.getenv("PANELCAT_CRAN", "https://cloud.r-project.org")), timeout = 3600, Ncpus = cores)
  installed <- installed.packages()
  graph <- tools::package_dependencies(required, db = installed, which = c("Depends", "Imports", "LinkingTo"), recursive = TRUE)
  closure <- setdiff(unique(c(required, unlist(graph, use.names = FALSE))), "R")
  cat("Checking installed packages in a fresh R process...\n")
  checks <- panelcat_probe_packages(closure)
  healthy <- vapply(checks, `[[`, logical(1), "ok")
  targets <- panelcat_install_targets(required, installed, healthy, mode)
  cat("Package mode:", mode, "\n")
  cat("Already loadable:", sum(healthy), "of", length(healthy), "packages checked.\n")
  if ("--check" %in% flags) {
    cat("Repair/install candidates:", if (length(targets)) paste(targets, collapse = ", ") else "none", "\n")
    if (mode == "update") cat("Updates are checked against repositories only during installation.\n")
    return(invisible(targets))
  }
  # A healthy repeat run makes no repository requests and does no compilation.
  if (!length(targets) && mode == "missing") {
    cat("All required packages are loadable. Nothing to install.\n")
    return(invisible(NULL))
  }
  log_root <- Sys.getenv("PANELCAT_INSTALL_LOG_DIR", file.path(getwd(), "install-logs"))
  log_dir <- file.path(log_root, paste0(format(Sys.time(), "%Y%m%d-%H%M%S"), "-", Sys.getpid()))
  dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
  log_dir <- normalizePath(log_dir, mustWork = TRUE)
  cat("Package build logs:", log_dir, "\n")
  if (length(dependencies$bioc)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", keep_outputs = log_dir)
    if (!requireNamespace("BiocManager", quietly = TRUE)) stop("BiocManager installation failed. See ", log_dir)
    options(repos = BiocManager::repositories())
  }
  if (mode == "update") {
    old <- old.packages()
    targets <- panelcat_install_targets(required, installed, healthy, mode, if (is.null(old)) character() else old[, "Package"])
  }
  if (length(targets)) {
    cat("Installing/repairing:", paste(targets, collapse = ", "), "\n")
    if (length(dependencies$bioc)) {
      BiocManager::install(targets, ask = FALSE, update = FALSE, force = TRUE, Ncpus = cores, dependencies = NA, keep_outputs = log_dir)
    } else install.packages(targets, dependencies = NA, keep_outputs = log_dir)
  }
  # Recheck in a clean process: old namespaces/DLLs must not mask failed repairs.
  checks <- panelcat_probe_packages(required)
  report <- data.frame(package = names(checks), ok = vapply(checks, `[[`, logical(1), "ok"),
                       error = vapply(checks, `[[`, character(1), "error"))
  write.table(report, file.path(log_dir, "package-checks.tsv"), sep = "\t", row.names = FALSE)
  if (any(!report$ok)) {
    for (i in which(!report$ok)) cat(report$package[i], ": ", report$error[i], "\n", sep = "")
    stop("Packages failed to install/load: ", paste(report$package[!report$ok], collapse = ", "),
         ". See package-checks.tsv and package build logs in ", log_dir,
         ". Rerun after correcting the first build error; working packages will be skipped.", call. = FALSE)
  }
  if (utils::packageVersion("dplyr") < "1.1.1") stop("dplyr >= 1.1.1 is required.")
  cat("PanelCat dependencies ready (", profile, ").\n", sep = "")
}
