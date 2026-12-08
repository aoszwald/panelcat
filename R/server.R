# Shared panels are read once per R process. Each session gets its own reactive
# list; uploads and new analyses never mutate the shared catalogue.
panelcat_server <- function(loaded, refs, root, admin = FALSE) {
  force(loaded)
  force(refs)
  force(root)
  force(admin)
  function(input, output, session) {
    panels <- reactiveVal(loaded$panels)
    observe({
      shinyalert("DISCLAIMER and user agreement:",
        text = "PanelCAT uses specifications of NGS panels (target region files) and public scientific databases (RefSeq, ClinVar, COSMIC) to visualise and compare target regions of NGS Panels. PanelCAT is intended to inform researchers on panel target regions by providing a visualisation of existing data, and to assist in researchers' choice of NGS panels for experimental purposes. The results of PanelCAT are not suggestions for any specific product or manufacturer. The results of this software are for informational use only, research use only, and come with absolutely no guarantee of any form. The results provided by PanelCAT are highly dependent on the input, and on external databases, which are not controlled by PanelCAT.
      The results of this software are NOT intended for medical purposes, e.g., medical advice, diagnosis, prevention, or treatment decisions. As such, this software is NOT intended to assist in a medical setting in determining, e.g., physiological and pathological states, congenital conditions or predisposition, recipient safety or compatibility, treatment response or interactions, or in monitoring therapeutic measures.
                 Medical tests may only performed by certified and authorised professionals, using devices in accordance with EU 745/2017 (MDR) or EU 746/2017 (IVDR). This software is intended for research-use only and does NOT constitute a medical device according to EU 745/2017 (MDR), and does NOT constitute an in-vitro diagnostic medial device, or an accessory for an in vitro diagnostic medical device, according to EU 746/2017 (IVDR)",
        confirmButtonText = "I understand and agree.", confirmButtonCol = "darkblue", closeOnEsc = F, size = "l"
      )
    })
    session$onFlushed(function() {
      if (length(loaded$problems)) {
        showNotification(paste(loaded$problems, collapse = "\n"), type = "warning", duration = NULL)
      }
      if (!length(loaded$panels)) {
        showNotification("No saved panels found. Upload a processed .panel file or create a new analysis.", duration = NULL)
      }
      if (any(vapply(loaded$panels, function(panel) length(panelcat_panel_warnings(panel)) > 0L, logical(1)))) {
        showNotification("Some saved panels have historical data quality or provenance notes. Review them in Panels before comparing results.", type = "warning", duration = NULL)
      }
      if (panelcat_reference_conflict(loaded$panels)) {
        showNotification("Saved panels were analysed with different reference database versions.", type = "warning", duration = NULL)
      }
    }, once = TRUE)
    panelcat_help_outputs(input, output, admin)
    # define reactive inputs
    output$xpanelsel <- renderUI({
      selectInput("xpanel", "Panel X", names(panels()), selected = names(panels())[1])
    })

    output$ypanelsel <- renderUI({
      selectInput("ypanel", "Panel Y", names(panels()), selected = head(names(panels()), 2)[length(head(names(panels()), 2))])
    })

    output$barpanelsel <- renderUI({
      selectInput("panelbar", "Panels (choose multiple)", names(panels()), selected = head(names(panels()), 1), multiple = T)
    })

    output$genepanelsel <- renderUI({
      selectInput("panelgenes", "Panels (choose multiple)", names(panels()), selected = names(panels()), multiple = T)
    })

    output$expanelsel <- renderUI({
      selectInput("expanel", "Panel", names(panels()), selected = names(panels())[1])
    })

    output$mutpanelsel <- renderUI({
      selectInput("mutpanel", "Panel", names(panels()), selected = head(names(panels()), 2)[length(head(names(panels()), 2))])
    })

    output$clvpanelsel <- renderUI({
      selectInput("clvpanel", "Panel", names(panels()), selected = "")
    })

    output$genesel <- renderUI({
      selectInput("genes", "Genes (choose multiple)", panelcat_genes(panels()), selected = "KRAS", multiple = T)
    })

    output$exoncomp_panelsel <- renderUI({
      selectInput("exoncomp_panel", "Panels (choose multiple)", names(panels()), selected = names(panels())[1], multiple = T)
    })
    output$sel_panelInspect <- renderUI({
      selectInput("panelInspect", "Select Panel", names(panels()), selected = names(panels())[1], size = 25, selectize = F)
    })

    output$sel_tablePanels <- renderUI({
      selectInput("tablePanels", "Panels (choose multiple)", names(panels()), selected = names(panels())[1], multiple = T)
    })

    output$catpic <- renderImage(list(src = file.path(root, "cats.png"), width = 600, height = 400), deleteFile = F)

    panelcat_metric_outputs(input, output, panels)
    panelcat_table_outputs(input, output, panels, refs)
    panelcat_analysis_inputs(input, output, session, panels, refs, admin)
  }
}
