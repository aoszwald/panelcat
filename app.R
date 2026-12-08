# Shared application; maintenance is enabled only in app_full.R.
local({
  source("R/bootstrap.R", local = TRUE)
  panelcat_app(admin = FALSE)
})
