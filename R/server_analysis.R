panelcat_analysis_inputs <- function(input, output, session, panels, refs, admin) {
  currentpanel <- reactiveVal()
  panelInput <- reactiveValues(data = NULL, mask = NULL)
  report_error <- function(e) shinyalert(title = "Unable to complete operation", text = conditionMessage(e), type = "error")
  read_target <- function(path) {
    read.table(path,
      sep = "\t", fill = TRUE, header = FALSE,
      quote = "", comment.char = "", stringsAsFactors = FALSE
    )
  }

  observeEvent(input$file1,
    {
      panelInput$data <- NULL
      if (!is.null(input$file1)) tryCatch(panelInput$data <- read_target(input$file1$datapath), error = report_error)
    },
    ignoreNULL = FALSE
  )
  observeEvent(input$blackl,
    {
      panelInput$mask <- NULL
      if (!is.null(input$blackl)) tryCatch(panelInput$mask <- read_target(input$blackl$datapath), error = report_error)
    },
    ignoreNULL = FALSE
  )

  output$contents <- renderTable({
    req(panelInput$data)
    data <- panelcat_bed(panelInput$data, input$pRows, input$pCols, input$zeroIndex)
    rbind(head(data, 3), tail(data, 3))
  })
  output$maskFileContent <- renderTable({
    req(panelInput$mask)
    data <- panelcat_bed(panelInput$mask, input$pmRows, input$pmCols, input$zeroIndex)
    rbind(head(data, 3), tail(data, 3))
  })
  output$save_state <- downloadHandler(
    filename = function() {
      req(currentpanel())
      paste0(currentpanel()$panelName, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".panel")
    },
    content = function(file) {
      req(currentpanel())
      saveRDS(currentpanel(), file)
    }
  )

  observeEvent(input$panelUpButton, {
    tryCatch(
      {
        if (is.null(input$panelUp)) stop("Select a processed .panel file first.")
        panel <- readRDS(input$panelUp$datapath)
        panels(panelcat_add_panel(panels(), panel))
        currentpanel(panel)
        showNotification("Panel uploaded for this session.")
      },
      error = report_error
    )
  })

  observeEvent(input$startb, {
    tryCatch(
      {
        panelcat_validate_name(input$pName)
        if (input$pName %in% names(panels())) stop("A panel with this name is already loaded.")
        target <- panelcat_bed(panelInput$data, input$pRows, input$pCols, input$zeroIndex)
        mask <- if (is.null(panelInput$mask)) {
          NA
        } else {
          panelcat_bed(panelInput$mask, input$pmRows, input$pmCols, input$zeroIndex)
        }
        withProgress(message = "Analysing panel", {
          if (admin) panelcat_prepare_references(refs)
          panel <- panelcat_analyse(input$pName, input$pfName, panelInput$data, target, mask, input$zeroIndex, refs)
          if (admin) panelcat_save_panel(panel, file.path(refs$directory, "panels"))
          panels(panelcat_add_panel(panels(), panel))
          currentpanel(panel)
        })
        for (id in c("pName", "pfName", "file1", "pRows", "pCols", "blackl", "pmRows", "pmCols")) shinyjs::reset(id)
        panelInput$data <- NULL
        panelInput$mask <- NULL
        showNotification("Analysis complete.")
      },
      error = report_error
    )
  })

  # Register the handler only in local maintenance mode, not merely hide its button.
  if (admin) {
    observeEvent(input$updateb, {
      tryCatch(withProgress(message = "Updating references and panels", {
        panelcat_prepare_references(refs, force = TRUE)
        updated <- panels()
        for (name in names(updated)) {
          old <- updated[[name]]
          incProgress(1 / max(1, length(updated)), detail = name)
          panel <- panelcat_analyse(
            old$panelName, old$panelFullName, old$panelBed_ori,
            old$panelBed_input, old$blacklist, old$zeroIndex, refs
          )
          panelcat_save_panel(panel, file.path(refs$directory, "panels"))
          updated[[name]] <- panel
        }
        panels(updated)
        showNotification("References and saved panels updated.")
      }), error = report_error)
    })
  }
}
