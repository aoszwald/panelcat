installation <- new.env(parent = globalenv())
sys.source(file.path(root, "R", "installation.R"), installation)

test_that("repeat installation skips healthy packages and repairs broken dependencies", {
  db <- matrix(NA_character_, nrow = 5, ncol = 6,
    dimnames = list(c("shiny", "fs", "dplyr", "unrelated", "base"),
      c("Package", "Version", "Priority", "Depends", "Imports", "LinkingTo")))
  db[, "Package"] <- rownames(db)
  db[, "Version"] <- "2.0.0"
  db["shiny", "Imports"] <- "fs, base"
  db["base", "Priority"] <- "base"
  healthy <- setNames(rep(TRUE, 5), rownames(db))
  required <- c("shiny", "dplyr")
  expect_length(installation$panelcat_install_targets(required, db, healthy), 0)
  healthy[c("shiny", "fs")] <- FALSE
  expect_setequal(installation$panelcat_install_targets(required, db, healthy), c("shiny", "fs"))
  healthy[] <- TRUE
  expect_setequal(installation$panelcat_install_targets(required, db, healthy, "update", c("fs", "unrelated")), "fs")
  expect_setequal(installation$panelcat_install_targets(required, db, healthy, "reinstall"), c("shiny", "fs", "dplyr"))
  db["dplyr", "Version"] <- "1.0.0"
  expect_identical(installation$panelcat_install_targets(required, db, healthy), "dplyr")
  expect_true("missingPackage" %in% installation$panelcat_install_targets(c(required, "missingPackage"), db, healthy))
})

test_that("package checks distinguish presence from loadability in a fresh process", {
  checks <- installation$panelcat_probe_packages(c("utils", "PanelCatNonexistentPackage"))
  expect_true(checks$utils$ok)
  expect_false(checks$PanelCatNonexistentPackage$ok)
  expect_match(checks$PanelCatNonexistentPackage$error, "there is no package")
})
