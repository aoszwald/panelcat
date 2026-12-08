# Installation and runtime use the same dependency list. Optional packages are
# loaded only when the corresponding feature is used.
panelcat_dependencies <- function(profile = c("all", "runtime", "analysis", "maintenance", "test")) {
  profile <- match.arg(profile)
  runtime <- c(
    "shiny", "shinyjs", "ggplot2", "plotly", "DT", "shinyalert",
    "data.table", "stringr", "tidyr", "dplyr", "htmltools", "digest"
  )
  cran <- switch(profile,
    runtime = runtime,
    analysis = c(runtime, "DBI", "RSQLite"),
    maintenance = c(runtime, "DBI", "RSQLite", "HGNChelper"),
    test = c(runtime, "DBI", "RSQLite", "testthat", "withr", "jsonlite"),
    all = c(runtime, "DBI", "RSQLite", "HGNChelper", "testthat", "withr", "jsonlite")
  )
  bioc <- if (profile == "runtime") {
    character()
  } else {
    c("GenomicRanges", "IRanges", "S4Vectors", "BiocGenerics")
  }
  if (profile %in% c("all", "maintenance")) {
    bioc <- c(bioc, "GenomicFeatures", "GenomeInfoDb", "txdbmaker")
  }
  list(cran = cran, bioc = bioc)
}

panelcat_load_packages <- function() {
  packages <- panelcat_dependencies("runtime")$cran
  missing <- packages[!vapply(packages, function(p) nzchar(system.file(package = p)), logical(1))]
  if (length(missing)) {
    stop("Missing R packages: ", paste(missing, collapse = ", "),
      ". Run Rscript scripts/install_dependencies.R first.",
      call. = FALSE
    )
  }
  for (package in packages) {
    suppressPackageStartupMessages(library(package, character.only = TRUE))
  }
  if (utils::packageVersion("dplyr") < "1.1.1") {
    stop("PanelCat requires dplyr >= 1.1.1. Run scripts/install_dependencies.R.", call. = FALSE)
  }
}
