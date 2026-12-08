panelcat_metric_outputs <- function(input, output, panels) {
  inputxyc <- panelcat_metrics()
  # X/Y ---------------------------------------------------------------------

  # scatter data
  scatter_data <- reactive({
    validate(need(input$xpanel, "Please select panel X"), need(input$ypanel, "Please select panel Y"))
    req(input$xcol, input$ycol)
    panelcat_scatter(
      panels()[[input$xpanel]], panels()[[input$ypanel]],
      inputxyc$code[match(input$xcol, inputxyc$display)],
      inputxyc$code[match(input$ycol, inputxyc$display)]
    )
  })
  # scatter plots
  output$plot1 <- renderPlotly(
    ggplotly(
      ggplot(d = scatter_data(), aes(text = gene, x = x, y = y)) +
        geom_point(size = 1, alpha = 0.3) +
        theme_minimal() +
        xlab(paste(input$xpanel, input$xcol)) +
        ylab(paste(input$ypanel, input$ycol))
    )
  )

  # X/Y overview stats
  setAB <- reactive(
    paste(sort(setdiff(panels()[[input$xpanel]]$results$gene_metrics[["gene"]], panels()[[input$ypanel]]$results$gene_metrics[["gene"]])), collapse = " ")
  )
  isectBA <- reactive(
    paste(sort(intersect(panels()[[input$xpanel]]$results$gene_metrics[["gene"]], panels()[[input$ypanel]]$results$gene_metrics[["gene"]])), collapse = " ")
  )
  setBA <- reactive(
    paste(sort(setdiff(panels()[[input$ypanel]]$results$gene_metrics[["gene"]], panels()[[input$xpanel]]$results$gene_metrics[["gene"]])), collapse = " ")
  )

  output$stats <- renderUI({
    req(input$xpanel, input$ypanel)
    tagList(
      paste0(input$xpanel, ": ", nrow(panels()[[input$xpanel]]$results$gene_metrics), " genes"), tags$br(),
      paste0(input$ypanel, ": ", nrow(panels()[[input$ypanel]]$results$gene_metrics), " genes"), tags$br(), tags$br(),
      paste0("Genes exclusively in Panel ", input$xpanel, ": "), tags$i(setAB()), tags$br(), tags$br(),
      paste0("Genes exclusively in Panel ", input$ypanel, ": "), tags$i(setBA()), tags$br(), tags$br(),
      "Genes shared: ", tags$i(isectBA())
    )
  })

  # Panel infos -------------------------------------------------------------


  output$viewP <- renderText({
    req(input$panelInspect)
    panel <- panels()[[input$panelInspect]]
    m <- panel$metadata
    warnings <- panelcat_panel_warnings(panel)
    paste(c(
      paste("Panel:", m$name), paste("Full name:", m$full_name), paste("Analysis date (UTC):", m$created_at),
      paste("Panel ID:", m$panel_id), paste("Analysis ID:", m$analysis_id), paste("Design ID:", m$design_id),
      paste("Genome:", m$assembly, paste0("(", m$assembly_status, ")")),
      paste("Stored coordinates:", m$coordinates, paste0("(", m$coordinate_status, ")")),
      paste("Mask provided:", panelcat_has_mask(panel$inputs$mask)),
      paste("Schema:", panel$schema_version, " Calculation:", m$calculation_version, " App:", m$app_version),
      vapply(names(panel$provenance$references), function(kind) {
        ref <- panel$provenance$references[[kind]]
        paste(kind, "reference:", ref$filename, " SHA-256:", if (is.na(ref$sha256)) "not recorded" else ref$sha256)
      }, character(1)),
      paste("Exon details:", panel$completeness$exons),
      "Variant details require the recorded databases; they are not included in the download.",
      if (length(warnings)) c("", "Data quality / provenance notes:", paste("-", warnings))
    ), collapse = "\n")
  })

  # panel bars --------------------------------------------------------------

  # bar data
  bars_cov <- reactive({
    validate(
      need(input$panelbar, "Please select at least one panel!"),
    )
    bars_cov1 <- panelcat_bind(panels(), input$panelbar, "panelTable") %>%
      filter(case_when(
        input$dtset == "ClinVar mutations" ~ clv_tot != 0,
        input$dtset == "RefSeq coding bases" ~ !is.na(pcb_tot),
        input$dtset == "COSMIC mutations" ~ cmc_tot != 0
      )) %>%
      as_tibble() %>%
      mutate_at(c("panel", "gene"), as.factor) %>%
      complete(panel, gene)
    bars_cov1 <- left_join(bars_cov1, bars_cov1 %>%
      group_by(gene) %>%
      summarise(
        FC = case_when(
          input$dtset == "RefSeq coding bases" ~ panelcat_max(pcb_covp) / panelcat_min(pcb_covp),
          input$dtset == "ClinVar mutations" ~ panelcat_max(clv_covp) / panelcat_min(clv_covp),
          input$dtset == "COSMIC mutations" ~ panelcat_max(cmc_covp) / panelcat_min(cmc_covp)
        ),
        total = case_when(
          input$dtset == "RefSeq coding bases" ~ panelcat_max(pcb_tot),
          input$dtset == "ClinVar mutations" ~ panelcat_max(clv_tot),
          input$dtset == "COSMIC mutations" ~ panelcat_max(cmc_tot)
        ),
        ratio = case_when(
          input$dtset == "RefSeq coding bases" ~ pcb_covp[panel == input$panelbar[1]] / pcb_covp[panel == input$panelbar[2]],
          input$dtset == "ClinVar mutations" ~ clv_covp[panel == input$panelbar[1]] / clv_covp[panel == input$panelbar[2]],
          input$dtset == "COSMIC mutations" ~ cmc_covp[panel == input$panelbar[1]] / cmc_covp[panel == input$panelbar[2]]
        ),
        max_cov = case_when(
          input$dtset == "RefSeq coding bases" ~ panelcat_max(pcb_cov),
          input$dtset == "ClinVar mutations" ~ panelcat_max(clv_cov),
          input$dtset == "COSMIC mutations" ~ panelcat_max(cmc_cov)
        ),
        max_covp = case_when(
          input$dtset == "RefSeq coding bases" ~ panelcat_max(pcb_covp),
          input$dtset == "ClinVar mutations" ~ panelcat_max(clv_covp),
          input$dtset == "COSMIC mutations" ~ panelcat_max(cmc_covp)
        )
      )) %>%
      filter(FC >= as.numeric(input$diff_filter) | is.na(FC))

    if (input$vsort != "gene") {
      bars_cov1$gene <- reorder(bars_cov1$gene, bars_cov1[[input$vsort]])
    }
    if (input$vsort == "gene") {
      bars_cov1$gene <- factor(bars_cov1$gene, levels = rev(sort(unique(as.character(bars_cov1$gene)))))
    }
    bars_cov1
  })

  bars_tot <- reactive({
    bars_tot <- bars_cov() %>%
      group_by(gene) %>%
      summarise(width = panelcat_max(case_when(
        input$dtset == "RefSeq coding bases" ~ pcb_tot,
        input$dtset == "ClinVar mutations" ~ clv_tot,
        input$dtset == "COSMIC mutations" ~ cmc_tot
      )))
    bars_tot
  })

  bars_colvec <- reactive({
    col_vec <- c("grey95", panelcat_colors(length(input$panelbar)))
    names(col_vec) <- c("total", input$panelbar)
    col_vec
  })

  # bar plot
  output$plot2 <- renderPlot(
    {
      validate(
        need(input$panelbar, "Please select at least one panel!"),
      )
      ggplot() +
        geom_col(d = bars_tot(), aes(
          x = gene, y = case_when(
            input$dtsetrel == "absolute" ~ width,
            input$dtsetrel == "relative" ~ 100
          ),
          fill = "total"
        )) +
        geom_col(d = bars_cov(), aes(
          x = gene, y = case_when(
            input$dtset == "RefSeq coding bases" & input$dtsetrel == "absolute" ~ pcb_covt,
            input$dtset == "ClinVar mutations" & input$dtsetrel == "absolute" ~ clv_covt,
            input$dtset == "COSMIC mutations" & input$dtsetrel == "absolute" ~ cmc_covt,
            input$dtset == "RefSeq coding bases" & input$dtsetrel == "relative" ~ pcb_covtp,
            input$dtset == "ClinVar mutations" & input$dtsetrel == "relative" ~ clv_covtp,
            input$dtset == "COSMIC mutations" & input$dtsetrel == "relative" ~ cmc_covtp
          ),
          fill = panel
        ), position = "dodge", alpha = 0.5) +
        geom_col(d = bars_cov(), aes(
          x = gene, y = case_when(
            input$dtset == "RefSeq coding bases" & input$dtsetrel == "absolute" ~ pcb_cov,
            input$dtset == "ClinVar mutations" & input$dtsetrel == "absolute" ~ clv_cov,
            input$dtset == "COSMIC mutations" & input$dtsetrel == "absolute" ~ cmc_cov,
            input$dtset == "RefSeq coding bases" & input$dtsetrel == "relative" ~ pcb_covp,
            input$dtset == "ClinVar mutations" & input$dtsetrel == "relative" ~ clv_covp,
            input$dtset == "COSMIC mutations" & input$dtsetrel == "relative" ~ cmc_covp
          ),
          fill = panel
        ), color = "black", linewidth = 0.1, position = "dodge") +
        ylab(case_when(
          input$dtset == "RefSeq coding bases" & input$dtsetrel == "absolute" ~ "protein coding bases, absolute",
          input$dtset == "ClinVar mutations" & input$dtsetrel == "absolute" ~ "ClinVar variants, absolute",
          input$dtset == "COSMIC mutations" & input$dtsetrel == "absolute" ~ "COSMIC mutations, absolute",
          input$dtset == "RefSeq coding bases" & input$dtsetrel == "relative" ~ "protein coding bases, relative",
          input$dtset == "ClinVar mutations" & input$dtsetrel == "relative" ~ "ClinVar variants, relative",
          input$dtset == "COSMIC mutations" & input$dtsetrel == "relative" ~ "COSMIC mutations, relative"
        )) +
        theme_minimal(base_size = 15) +
        coord_flip() +
        scale_fill_manual(
          values = bars_colvec(),
          guide = guide_legend(reverse = T)
        ) +
        theme(legend.position = "right", legend.justification = "top") +
        ggtitle("Coverage (opaque) / masked (shaded)")
    },
    height = function() {
      10 * nrow(bars_cov()) + 200
    }
  )


  # Genes -------------------------------------------------------------------

  # bar data
  bars_gene <- reactive({
    req(input$panelgenes, input$genes, input$dtsetgenes)
    panelcat_bind(panels(), input$panelgenes, "panelTable") %>%
      filter(gene %in% input$genes) %>%
      filter(case_when(
        input$dtsetgenes == "ClinVar mutations" ~ clv_tot != 0,
        input$dtsetgenes == "RefSeq coding bases" ~ !is.na(pcb_tot),
        input$dtsetgenes == "COSMIC mutations" ~ cmc_tot != 0
      )) %>%
      as_tibble() %>%
      mutate_at(c("panel", "gene"), as.factor) %>%
      complete(panel, gene) %>%
      transform(panel = reorder(.$panel, rev(order(.$panel))))
  })

  genes_tot <- reactive({
    bars_gene() %>%
      group_by(gene) %>%
      summarise(width = panelcat_max(case_when(
        input$dtsetgenes == "RefSeq coding bases" & input$dtsetrelg == "absolute" ~ pcb_tot,
        input$dtsetgenes == "ClinVar mutations" & input$dtsetrelg == "absolute" ~ clv_tot,
        input$dtsetgenes == "COSMIC mutations" & input$dtsetrelg == "absolute" ~ cmc_tot,
        input$dtsetrelg == "relative" ~ 100
      )))
  })

  genes_colvec <- reactive({
    col_vec <- c("grey95", panelcat_colors(length(input$panelgenes)))
    names(col_vec) <- c("total", input$panelgenes)
    col_vec
  })

  # gene bar plot
  output$plotGenes <- renderPlotly({
    validate(
      need(input$genes, "Please select at least one target gene"),
      need(input$panelgenes, "Please select at least one panel"),
    )
    genegraph <- ggplotly(
      ggplot() +
        geom_col(d = genes_tot(), aes(y = gene, x = width, fill = "total")) +
        geom_col(d = bars_gene(), aes(
          y = gene, x = case_when(
            input$dtsetgenes == "RefSeq coding bases" & input$dtsetrelg == "absolute" ~ pcb_covt,
            input$dtsetgenes == "ClinVar mutations" & input$dtsetrelg == "absolute" ~ clv_covt,
            input$dtsetgenes == "COSMIC mutations" & input$dtsetrelg == "absolute" ~ cmc_covt,
            input$dtsetgenes == "RefSeq coding bases" & input$dtsetrelg == "relative" ~ pcb_covtp,
            input$dtsetgenes == "ClinVar mutations" & input$dtsetrelg == "relative" ~ clv_covtp,
            input$dtsetgenes == "COSMIC mutations" & input$dtsetrelg == "relative" ~ cmc_covtp
          ),
          fill = panel
        ), position = "dodge", alpha = 0.3) +
        geom_col(d = bars_gene(), aes(
          y = gene, x = case_when(
            input$dtsetgenes == "RefSeq coding bases" & input$dtsetrelg == "absolute" ~ pcb_cov,
            input$dtsetgenes == "ClinVar mutations" & input$dtsetrelg == "absolute" ~ clv_cov,
            input$dtsetgenes == "COSMIC mutations" & input$dtsetrelg == "absolute" ~ cmc_cov,
            input$dtsetgenes == "RefSeq coding bases" & input$dtsetrelg == "relative" ~ pcb_covp,
            input$dtsetgenes == "ClinVar mutations" & input$dtsetrelg == "relative" ~ clv_covp,
            input$dtsetgenes == "COSMIC mutations" & input$dtsetrelg == "relative" ~ cmc_covp
          ),
          fill = panel
        ), color = "black", linewidth = 0.05, position = "dodge") +
        xlab(case_when(
          input$dtsetgenes == "RefSeq coding bases" & input$dtsetrelg == "absolute" ~ "protein coding bases, absolute",
          input$dtsetgenes == "ClinVar mutations" & input$dtsetrelg == "absolute" ~ "ClinVar variants, absolute",
          input$dtsetgenes == "COSMIC mutations" & input$dtsetrelg == "absolute" ~ "COSMIC mutations, absolute",
          input$dtsetgenes == "RefSeq coding bases" & input$dtsetrelg == "relative" ~ "protein coding bases, relative",
          input$dtsetgenes == "ClinVar mutations" & input$dtsetrelg == "relative" ~ "ClinVar variants, relative",
          input$dtsetgenes == "COSMIC mutations" & input$dtsetrelg == "relative" ~ "COSMIC mutations, relative"
        )) +
        theme_minimal(base_size = 15) +
        ggtitle("Coverage (opaque) / masked (shaded)") +
        scale_fill_manual(values = genes_colvec()),
      height = case_when(
        (10 * length(input$genes) * length(input$panelgenes)) <= 300 ~ 300,
        (10 * length(input$genes) * length(input$panelgenes)) > 300 ~ (10 * length(input$genes) * length(input$panelgenes))
      )
    ) %>% remove_alpha_legend_genes_reverse()
  })

  unpanelsel <- reactive({
    bars_gene_full <- bars_gene()
    bars_gene_Na <- unique(bars_gene_full$panel[is.na(bars_gene_full$pcb_covt)])
    setdiff(unique(bars_gene_full$panel), bars_gene_Na)
  })

  # union panels text
  output$unpanels <- renderText(c("Panels containing all selected genes: ", paste(unpanelsel(), collapse = " ")))


  # Non-targeted mutation stats -----------------------------------------------

  nCovPosRate_df <- reactive({
    req(length(panels()) > 0, input$ncovSort)
    nCovPosRate <- data.table(
      "panel" = names(panels()),
      "All genes, with mask" = unlist(nameList(panels(), "cmcNcovPosRateTotal_bl")),
      "All genes, without mask" = unlist(nameList(panels(), "cmcNcovPosRateTotal")),
      "Target genes, with mask" = unlist(nameList(panels(), "cmcNcovPosRate_bl")),
      "Target genes, without mask" = unlist(nameList(panels(), "cmcNcovPosRate"))
    )
    if (input$ncovSort != "panel") {
      nCovPosRate$panel <- reorder(nCovPosRate$panel, nCovPosRate[[input$ncovSort]])
    }
    if (input$ncovSort == "panel") {
      nCovPosRate$panel <- reorder(nCovPosRate$panel, rev(order(nCovPosRate$panel)))
    }
    melt(nCovPosRate, id.vars = "panel")
  })

  output$nCovPosRate <- renderPlotly({
    ggplotly(
      ggplot(d = nCovPosRate_df(), aes(y = panel, x = value * 100, fill = variable)) +
        geom_col(position = position_dodge2(preserve = "single")) +
        labs(x = paste0("Estimated number of Tier 1-3 COSMIC census mutations", "\n", "outside of panel target regions, per 100 samples tested")) +
        theme_minimal(base_size = 12),
      height = (10 * nrow(nCovPosRate_df()) + 200)
    ) %>% reverse_legend_labels()
  })
}
