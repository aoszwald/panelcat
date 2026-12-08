panelcat_table_outputs <- function(input, output, panels, refs) {
  inputxyc <- panelcat_metrics()
  render <- c(
    "function(data, type, row) {",
    "  if (type !== 'display') return data;",
    "  var a = document.createElement('a');",
    "  a.href = 'https://www.ncbi.nlm.nih.gov/nuccore/' + encodeURIComponent(data);",
    "  a.target = '_blank'; a.rel = 'noopener'; a.textContent = data;",
    "  return a.outerHTML;",
    "}"
  )
  # Exon coverage table -----------------------------------------------------

  table_exons <- reactive({
    req(input$expanel)
    panelcat_need_reference(refs, "exons")
    ex_by_ge_df1 <- refs$read("exons")
    left_join(panels()[[input$expanel]][["exon_coverage"]], ex_by_ge_df1) %>%
      mutate(covp = 100 * cov_width / width, covtp = 100 * covt_width / width, group_name = as.factor(group_name), transcript = as.factor(transcript), href = paste0("https://www.ncbi.nlm.nih.gov/nuccore/", transcript)) %>%
      setNames(c("gene", "chromosome", "start", "end", "strand", "width", "covered bases", "covered bases, excluding masked", "exon_id", "transcript", "exon", "covered bases %, excluding masked", "covered bases %", "href"))
  })

  output$exons <- DT::renderDataTable({
    DT::datatable(table_exons(),
      escape = TRUE,
      filter = list(position = "top", clear = F),
      options = list(
        search = list(regex = TRUE, caseInsensitive = T), iDisplayLength = 100,
        columnDefs = list(
          list(targets = 10, render = DT::JS(render)),
          list(targets = 14, visible = F)
        )
      )
    ) %>%
      formatRound(columns = c(12, 13), digits = 5)
  })

  output$exon_data_saved <- downloadHandler(
    filename = function() {
      paste0(input$expanel, "_exons_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")
    },
    content = function(file) {
      fwrite(table_exons()[input[["exons_rows_all"]], ], file)
    }
  )

  # Exon coverage graph -----------------------------------------------------

  exoncovd <- reactive({
    req(input$exoncomp_panel)
    panelcat_bind(panels(), input$exoncomp_panel, "exon_coverage")
  })

  exoncovd1 <- reactive({
    req(input$exoncovg)
    panelcat_need_reference(refs, "exons")
    ex_by_ge_df1 <- refs$read("exons")
    exoncovd() %>%
      filter(group_name == input$exoncovg) %>%
      left_join(ex_by_ge_df1, relationship = "many-to-many")
  })

  exoncovd2 <- reactive({
    exoncovd1() %>%
      filter(transcript == input$exoncovt) %>%
      mutate(covp = (cov_width / width) * 100, covtp = (covt_width / width) * 100, exon = as.factor(exon)) %>%
      transform(exon = factor(exon, levels = rev(sort(unique(exon)))))
  })

  exons_colvec <- reactive({
    setNames(
      c("grey95", panelcat_colors(length(unique(exoncovd2()[["panel"]])))),
      c("total", unique(exoncovd2()[["panel"]]))
    )
  })

  output$exonCompP <- renderPlotly({
    validate(
      need(input$exoncomp_panel, "Please select at least one panel"),
      need(input$exoncovg, "Please select one gene"),
      need(input$exoncovt, "Please select one trx")
    )
    exonplot <- ggplotly(
      ggplot() +
        geom_col(d = exoncovd2() %>%
          group_by(exon) %>%
          summarise(width = max(width)), aes(
          x = exon, y = case_when(
            input$exoncomp_rel == "absolute" ~ width,
            input$exoncomp_rel == "relative" ~ 100
          ),
          fill = "total"
        )) +
        geom_col(d = exoncovd2(), aes(
          x = exon, y = case_when(
            input$exoncomp_rel == "absolute" ~ covt_width,
            input$exoncomp_rel == "relative" ~ covtp
          ),
          fill = panel
        ), position = "dodge", alpha = 0.2, show.legend = F) +
        geom_col(d = exoncovd2(), aes(
          x = exon, y = case_when(
            input$exoncomp_rel == "absolute" ~ cov_width,
            input$exoncomp_rel == "relative" ~ covp
          ),
          fill = panel
        ), color = "black", linewidth = 0.05, position = "dodge") +
        ylab(case_when(
          input$exoncomp_rel == "absolute" ~ "Exon coverage, basepairs",
          input$exoncomp_rel == "relative" ~ "Exon coverage, % bp"
        )) +
        theme_minimal() +
        coord_flip() +
        ggtitle("Coverage (opaque) / masked (shaded)") +
        scale_fill_manual(values = exons_colvec()),
      height = case_when(
        (10 * length(unique(exoncovd2()[["exon"]])) * length(input$exoncomp_panel)) <= 300 ~ 400,
        (10 * length(unique(exoncovd2()[["exon"]])) * length(input$exoncomp_panel)) > 300 ~ (12 * length(unique(exoncovd2()[["exon"]])) * length(input$exoncomp_panel))
      )
    ) %>% remove_alpha_legend(input$exoncomp_panel)
  })

  output$exoncovgsel <- renderUI({
    req(input$test == "Exon graph")
    validate(need(input$exoncomp_panel, "Select at least one panel"))
    selectInput("exoncovg", "Gene", unique(exoncovd()[["group_name"]]), selected = exoncovd()[["group_name"]][1])
  })
  output$exoncovtsel <- renderUI({
    req(input$test == "Exon graph")
    validate(need(input$exoncovg, "Select a gene"))
    selectInput("exoncovt", "Transcript", unique(exoncovd1()[["transcript"]]), selected = exoncovd1()[["transcript"]][1])
  })

  table_muts <- reactive({
    req(input$mutpanel)
    panelcat_need_reference(refs, "cosmic")
    panelcat_covered_variants(panels()[[input$mutpanel]], "cosmic", input$hideCmcBl, refs) %>%
      mutate(
        GENOMIC_MUTATION_ID = panelcat_variant_link(GENOMIC_MUTATION_ID, "https://cancer.sanger.ac.uk/cosmic/search?q="),
        `Mutation Description CDS` = as.factor(`Mutation Description CDS`),
        `Mutation Description AA` = as.factor(`Mutation Description AA`)
      ) %>%
      setNames(c(
        "gene", "Mutation ID", "Mutation CDS", "Mutation AA", "chrom", "start", "end",
        "COSMIC frequency", "Mutation Description CDS", "Mutation Description AA", "CMC Tier", "CGC Tier"
      ))
  })
  output$cmcmuts <- DT::renderDataTable({
    DT::datatable(table_muts(),
      escape = setdiff(seq_len(12), 2), rownames = FALSE,
      filter = list(position = "top", clear = FALSE),
      options = list(search = list(regex = TRUE, caseInsensitive = TRUE), iDisplayLength = 100)
    ) %>%
      DT::formatSignif(columns = "COSMIC frequency", digits = 2)
  })
  table_clvmuts <- reactive({
    req(input$clvpanel)
    panelcat_need_reference(refs, "clinvar")
    panelcat_covered_variants(panels()[[input$clvpanel]], "clinvar", input$hideClvBl, refs) %>%
      mutate(
        gene = as.factor(gene), CHROM = as.factor(CHROM), clnsig = as.factor(clnsig),
        clnrevstat = as.factor(clnrevstat), ID = panelcat_variant_link(ID, "https://www.ncbi.nlm.nih.gov/clinvar/?term=")
      ) %>%
      setNames(c("gene", "chrom", "start", "ID", "REF", "ALT", "ClinSig", "ClnRevStat"))
  })
  output$clvmuts <- DT::renderDataTable({
    DT::datatable(table_clvmuts(),
      escape = setdiff(seq_len(8), 4), rownames = FALSE,
      filter = list(position = "top", clear = FALSE),
      options = list(search = list(regex = TRUE, caseInsensitive = TRUE), iDisplayLength = 100)
    )
  })
  table_output <- reactive({
    req(input$tablePanels, input$tableVars)
    table <- dcast(panelcat_bind(panels(), input$tablePanels, "panelTable"),
      gene ~ panel,
      value.var = inputxyc$code[match(input$tableVars, inputxyc$display)]
    )
    table <- table[rowSums(!is.na(table)) > 1, ]
    table_colnames <- colnames(table)
    for (i in 1:nrow(inputxyc)) {
      table_colnames <- gsub(
        paste0(inputxyc$code[i], "_"),
        paste0(gsub(" ", "_", inputxyc$display[i]) %>% gsub("__", "_", .) %>% gsub(",", "", .) %>% gsub("%", "perc", .), "_"),
        table_colnames
      )
    }
    colnames(table) <- table_colnames
    table
  })

  output$table <- DT::renderDataTable({
    validate(
      need(input$tablePanels, "Select at least one panel"),
      need(input$tableVars, "Select at least one variable")
    )
    DT::datatable(table_output(), rownames = F, options = list(search = list(regex = TRUE, caseInsensitive = T), iDisplayLength = 100))
  })

  output$data_saved <- downloadHandler(
    filename = function() {
      paste0(paste(input$tablePanels, collapse = "_"), "_metrics_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")
    },
    content = function(file) {
      fwrite(table_output()[input[["table_rows_all"]], ], file)
    }
  )
}

panelcat_variant_link <- function(id, base) {
  encoded <- vapply(as.character(id), utils::URLencode, character(1), reserved = TRUE)
  sprintf(
    '<a href="%s%s" target="_blank" rel="noopener">%s</a>',
    base, encoded, htmltools::htmlEscape(as.character(id))
  )
}

panelcat_need_reference <- function(refs, kind) {
  shiny::validate(shiny::need(
    refs$available(kind),
    paste("The", kind, "reference is not installed. Ask the administrator to prepare it; saved panel metrics are available.")
  ))
}
