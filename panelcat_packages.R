# Compatibility entry point for explicit, one-time dependency installation.
# Run from the repository root: source("panelcat_packages.R")
local({
  source("scripts/install_dependencies.R", local = TRUE)
})
