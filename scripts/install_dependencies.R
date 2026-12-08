#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
profile <- if (length(args)) args[1] else "all"
file_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_file <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else ""
root <- if (basename(script_file) == "install_dependencies.R") dirname(dirname(normalizePath(script_file))) else getwd()
source(file.path(root, "R", "dependencies.R"))
dependencies <- panelcat_dependencies(profile)
repository <- Sys.getenv("PANELCAT_CRAN", "https://cloud.r-project.org")
cores <- suppressWarnings(as.integer(Sys.getenv("PANELCAT_INSTALL_CORES", "2")))
if (is.na(cores) || cores < 1L) stop("PANELCAT_INSTALL_CORES must be a positive integer.")
options(repos = c(CRAN = repository), timeout = 3600, Ncpus = cores)

installed <- rownames(installed.packages())
missing <- setdiff(dependencies$cran, installed)
if ("dplyr" %in% installed && packageVersion("dplyr") < "1.1.1") missing <- union(missing, "dplyr")
if (length(missing)) install.packages(missing, dependencies = NA)
missing_bioc <- setdiff(dependencies$bioc, rownames(installed.packages()))
if (length(missing_bioc)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE, Ncpus = cores)
}
required <- c(dependencies$cran, dependencies$bioc)
failed <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(failed)) stop("Packages failed to install/load: ", paste(failed, collapse = ", "))
if (packageVersion("dplyr") < "1.1.1") stop("dplyr >= 1.1.1 is required.")
cat("PanelCat dependencies ready (", profile, ").\n", sep = "")
