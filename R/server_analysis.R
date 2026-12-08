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
  # Enrich a historical export if its recorded RefSeq is installed. This cache
  # also keeps the filename and content tied to the same exported snapshot.
  current_export <- reactive({ req(currentpanel()); panelcat_prepare_export(currentpanel(), refs) })
  selected_export <- reactive({ req(input$panelInspect); panelcat_prepare_export(panels()[[input$panelInspect]], refs) })
  output$save_state <- downloadHandler(
    filename = function() panelcat_panel_filename(current_export()),
    content = function(file) saveRDS(current_export(), file, version = 2, compress = "gzip")
  )
  output$download_panel <- downloadHandler(
    filename = function() panelcat_panel_filename(selected_export()),
    content = function(file) saveRDS(selected_export(), file, version = 2, compress = "gzip")
  )

  observeEvent(input$panelUpButton, {
    tryCatch(
      {
        if (is.null(input$panelUp)) stop("Select a processed .panel file first.")
        panel <- panelcat_read_panel(input$panelUp$datapath)
        panels(panelcat_add_panel(panels(), panel))
        currentpanel(panel)
        notes <- panelcat_panel_warnings(panel)
        showNotification(if (length(notes)) "Panel loaded. Review data quality and provenance notes in Panels." else "Panel uploaded for this session.",
                         type = if (length(notes)) "warning" else "message")
      },
      error = report_error
    )
  })

  observeEvent(input$startb, {
    tryCatch(
      {
        panelcat_validate_name(input$pName)
        target <- panelcat_bed(panelInput$data, input$pRows, input$pCols, input$zeroIndex)
        mask <- if (is.null(panelInput$mask)) {
          NA
        } else {
          panelcat_bed(panelInput$mask, input$pmRows, input$pmCols, input$zeroIndex)
        }
        withProgress(message = "Analysing panel", {
          if (admin) panelcat_prepare_references(refs)
          sources <- list(target = panelcat_attachment(file = input$file1$datapath, name = input$file1$name))
          if (!is.null(panelInput$mask)) sources$mask <- panelcat_attachment(file = input$blackl$datapath, name = input$blackl$name)
          parameters <- list(zero_index = input$zeroIndex, target_rows = input$pRows, target_columns = input$pCols,
                             mask_rows = input$pmRows, mask_columns = input$pmCols)
          panel <- panelcat_analyse(input$pName, input$pfName, panelInput$data, target, mask, input$zeroIndex, refs,
                                   sources = sources, parameters = parameters)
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
            old$metadata$name, old$metadata$full_name, NULL,
            old$inputs$targets, old$inputs$mask, old$provenance$parameters$zero_index, refs,
            sources = old$sources, parameters = old$provenance$parameters, parent = old
          )
          panelcat_save_panel(panel, file.path(refs$directory, "panels"))
          updated[[name]] <- panel
        }
        panels(panelcat_panel_labels(updated))
        showNotification("References and saved panels updated.")
      }), error = report_error)
    })
  }
}
