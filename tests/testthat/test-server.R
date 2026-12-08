test_that("uploads are reactive, confined to their session, and cannot enable maintenance", {
  directory <- fixture_directory()
  refs <- code$panelcat_references(directory)
  loaded <- list(panels = list(Base = fixture_panel("Base")), problems = character())
  server <- code$panelcat_server(loaded, refs, root, FALSE)
  upload <- file.path(directory, "upload.panel")
  saveRDS(fixture_panel("Private"), upload)
  shiny::testServer(server, {
    session$setInputs(panelUp = list(datapath = upload), panelUpButton = 1L)
    expect_named(panels(), c("Base", "Private"))
    expect_match(output$xpanelsel$html, "Private")
    session$setInputs(updateb = 1L)
    expect_length(refs$cached(), 0)
    expect_identical(list.files(directory), "upload.panel")
  })
  shiny::testServer(server, {
    expect_named(panels(), "Base")
    session$setInputs(
      xpanel = "Base", ypanel = "Base", xcol = "coding bases, covered not masked",
      ycol = "coding bases, total known", tablePanels = "Base",
      tableVars = "coding bases, covered not masked"
    )
    expect_true(jsonlite::validate(output$plot1))
    expect_match(output$stats$html, "Genes shared")
    expect_true(jsonlite::validate(output$table))
  })
  expect_named(loaded$panels, "Base")
})

test_that("an empty installation can render without reference data", {
  directory <- fixture_directory()
  server <- code$panelcat_server(
    list(panels = list(), problems = character()),
    code$panelcat_references(directory), root, FALSE
  )
  shiny::testServer(server, {
    session$flushReact()
    expect_length(panels(), 0)
    expect_match(output$xpanelsel$html, "Panel X")
  })
  ui <- htmltools::renderTags(code$panelcat_ui(FALSE))$html
  expect_false(grepl('id="updateb"', ui, fixed = TRUE))
  expect_true(grepl('id="updateb"', htmltools::renderTags(code$panelcat_ui(TRUE))$html, fixed = TRUE))
})
