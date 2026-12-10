# Source definitions into one private application environment. No downloads or
# database preparation happen here or in the files being sourced.
panelcat_load_code <- function(root = ".") {
  env <- new.env(parent = globalenv())
  files <- c(
    "dependencies.R", "panel_format.R", "panels.R", "helpers.R", "references.R", "analysis.R",
    "maintenance.R", "disclaimer.R", "ui.R", "server_help.R", "server_metrics.R",
    "server_tables.R", "server_analysis.R", "server.R"
  )
  for (file in files) sys.source(file.path(root, "R", file), envir = env)
  code_files <- c("bootstrap.R", files)
  env$PANELCAT_CODE_SHA256 <- env$panelcat_hash(setNames(vapply(file.path(root, "R", code_files), env$panelcat_file_hash, character(1)), code_files))
  env
}

panelcat_app <- function(root = ".", admin = FALSE,
                         data_dir = Sys.getenv("PANELCAT_DATA_DIR", unset = root)) {
  root <- normalizePath(root, mustWork = TRUE)
  code <- panelcat_load_code(root)
  code$panelcat_load_packages()
  loaded <- code$panelcat_read_panels(file.path(data_dir, "panels"))
  refs <- code$panelcat_references(data_dir)
  options(shiny.maxRequestSize = 500 * 1024^2)
  shiny::shinyApp(
    ui = code$panelcat_ui(admin),
    server = code$panelcat_server(loaded, refs, root, admin)
  )
}
