panelcat_ui <- function(admin = FALSE) {
  inputxyc <- panelcat_metrics()
  css <- "div.dataTables_wrapper  div.dataTables_filter {width: 100%; float: none; text-align: center;}"

  fluidPage(
    useShinyjs(),
    tags$head(tags$style(HTML(css, "pre { white-space: pre-wrap; word-break: keep-all; }", panelcat_disclaimer_css()))),
    headerPanel("PanelCat - GrCh37 (Research use only)"),
    sidebarPanel(
      conditionalPanel(
        condition = "input.test=='Gene metrics, X/Y'",
        uiOutput("xpanelsel"),
        selectInput("xcol", "Variable X", inputxyc$display[2:nrow(inputxyc)], selected = "coding bases, covered not masked"),
        uiOutput("ypanelsel"),
        selectInput("ycol", "Variable Y", inputxyc$display[2:nrow(inputxyc)], selected = "coding bases, covered not masked"),
        checkboxInput("showTipXY", "Show tool tips", value = T),
        span(tags$b("Coding bases:"), "RefSeq coding bases per gene, across all transcripts", tags$br(), tags$b("ClinVar muts:"), "counts of likely pathogenic / pathogenic ClinVar variants", tags$br(), tags$b("COSMIC muts:"), "counts of COSMIC Tier 1-3 census mutations", tags$br(), tags$br(), tags$b("Covered:"), "within targeted regions, but prior to applying mask regions (if provided).", tags$br(), tags$b("Not covered:"), "not within panel target regions.", tags$br(), tags$b("Covered, not masked:"), "within targeted regions, after applying the mask regions (if provided).", tags$br(), tags$b("Masked:"), "within mask regions (if provided)", tags$br(), tags$br(), tags$b("%:"), "referring to the total of coding bases / variants / mutations in a specific gene")
      ),
      conditionalPanel(
        condition = "input.test=='Gene metrics, column'",
        uiOutput("barpanelsel"),
        selectInput("dtset", "Dataset", c("RefSeq coding bases", "ClinVar mutations", "COSMIC mutations")),
        textInput("diff_filter", "Filter by fold change between 1st and 2nd selected panels", value = 1),
        selectInput("vsort", "Sort by", c("gene" = "gene", "fold change" = "FC", "total" = "total", "ratio" = "ratio", "max_cov" = "max_cov", "max_covp" = "max_covp")),
        radioButtons("dtsetrel", "display", c("absolute", "relative"), selected = "absolute"),
        checkboxInput("showTipCol", "Show tool tips", value = T),
        span(tags$b("Coding bases:"), "RefSeq coding bases per gene, total of all transcripts", tags$br(), tags$b("ClinVar muts:"), "counts of likely pathogenic / pathogenic ClinVar variants", tags$br(), tags$b("COSMIC muts:"), "counts of COSMIC Tier 1-3 census mutations", tags$br(), tags$b("Filter by fold change:"), "If more than one panel is selected, the FC for each gene is calculated as (maximum coverage / minimum coverage) across all panels. '1' means no difference, and only values >1 will be effective.", tags$br(), tags$b("Sort by:"), "'fold change' refers to the difference between panels described above. 'Ratio' will sort the genes by the ratio of coverage between the first and the second selected panel. 'max_covp' will sort the genes by the maximum relative coverage of coding bases or mutations in any of the selected panels.")
      ),
      conditionalPanel(
        condition = "input.test=='Gene metrics, search'",
        uiOutput("genepanelsel"),
        uiOutput("genesel"),
        selectInput("dtsetgenes", "Dataset", c("RefSeq coding bases", "ClinVar mutations", "COSMIC mutations")),
        radioButtons("dtsetrelg", "display", c("absolute", "relative"), selected = "absolute"),
        checkboxInput("showTipSearch", "Show tool tips", value = T),
        span(tags$b("Coding bases:"), "RefSeq coding bases per gene, total of all transcripts", tags$br(), tags$b("ClinVar muts:"), "counts of likely pathogenic / pathogenic ClinVar variants", tags$br(), tags$b("COSMIC muts:"), "counts of COSMIC Tier 1-3 census mutations")
      ),
      conditionalPanel(
        condition = "input.test == 'Exon table'",
        uiOutput("expanelsel"),
        downloadButton("exon_data_saved", "Download selected data"),
        checkboxInput("showTipExTab", "Show tool tips", value = T)
      ),
      conditionalPanel(
        condition = "input.test == 'Exon graph'",
        uiOutput("exoncomp_panelsel"),
        uiOutput("exoncovgsel"),
        uiOutput("exoncovtsel"),
        radioButtons("exoncomp_rel", "display", c("absolute", "relative"), selected = "absolute"),
        checkboxInput("showTipExGr", "Show tool tips", value = T)
      ),
      conditionalPanel(
        condition = "input.test == 'COSMIC table'",
        uiOutput("mutpanelsel"),
        checkboxInput("hideCmcBl", "Hide masked", value = T),
        checkboxInput("showTipCosTab", "Show tool tips", value = T),
        span(tags$b("CDS: "), "Coding sequence", tags$br(), tags$br(), tags$b("AA: "), "Amino acid", tags$br(), tags$br(), tags$b("CMC Tier: "), "COSMIC cancer mutation census Tier", tags$br(), tags$br(), tags$b("CGC Tier: "), "COSMIC cancer gene census Tier")
      ),
      conditionalPanel(
        condition = "input.test == 'ClinVar table'",
        uiOutput("clvpanelsel"),
        checkboxInput("hideClvBl", "Hide masked", value = T),
        checkboxInput("showTipClvTab", "Show tool tips", value = T),
        span(tags$b("REF: "), "Reference allele", tags$br(), tags$br(), tags$b("ALT: "), "Alternate allele", tags$br(), tags$br(), tags$b("ClnSig: "), "Clinical significance", tags$br(), tags$br(), tags$b("ClnRevStat: "), "Clinical review status")
      ),
      conditionalPanel(
        condition = "input.test=='Non-covered mutation rate'",
        selectInput("ncovSort", "Sort by", c("panel", "Target genes, with mask", "Target genes, without mask", "All genes, with mask", "All genes, without mask"), selected = "panel"),
        checkboxInput("showTipNonCov", "Show tool tips", value = T),
        span(tags$b("Target genes, without mask:"), " Considering only genes that are actually targeted by a panel, and without applying masking regions", tags$br(), tags$br(), tags$b("Target genes, with mask:"), "Considering only genes that are actually targeted by a panel, after applying masking regions (if provided)", tags$br(), tags$br(), tags$b("All genes, without mask: "), "Considering all genes in the COSMIC CMC database (including those that are not target genes of a panel), and without applying masking regions.", tags$br(), tags$br(), tags$b("All genes, with masking: "), "Considering all genes in the COSMIC CMC database (including those that are not target genes of a panel), after applying masking regions (if provided.")
      ),
      conditionalPanel(
        condition = "input.test=='Gene metrics, table'",
        uiOutput("sel_tablePanels"),
        selectInput("tableVars", "Variables (choose multiple)", inputxyc$display[2:nrow(inputxyc)], selected = c("coding bases, covered not masked"), multiple = T),
        verbatimTextOutput("tableInfo2"),
        downloadButton("data_saved", "Download selected data"),
        checkboxInput("showTipTable", "Show tool tips", value = T),
        span(tags$b("Coding bases:"), "RefSeq coding bases per gene, across all transcripts", tags$br(), tags$b("ClinVar muts:"), "counts of likely pathogenic / pathogenic ClinVar variants", tags$br(), tags$b("COSMIC muts:"), "counts of COSMIC Tier 1-3 census mutations", tags$br(), tags$br(), tags$b("Covered:"), "within targeted regions, but prior to applying mask regions (if provided).", tags$br(), tags$b("Not covered:"), "not within panel target regions.", tags$br(), tags$b("Covered, not masked:"), "within targeted regions, after applying the mask regions (if provided).", tags$br(), tags$b("Masked:"), "within mask regions (if provided)", tags$br(), tags$br(), tags$b("%:"), "referring to the total of coding bases / variants / mutations in a specific gene")
      ),
      conditionalPanel(
        condition = "input.test=='Panels'",
        uiOutput("sel_panelInspect"),
        downloadButton("download_panel", "Download panel")
      ),
      conditionalPanel(
        condition = "input.test=='New analysis'",
        fileInput("file1", "1: Panel target file (tab delimited, bed file)"),
        checkboxInput("zeroIndex", "2: Zero-Indexed (.bed convention)?", value = T),
        textInput("pName", "3: Panel Name (abbreviation)"),
        textInput("pfName", "4: Panel Name (full)"),
        textInput("pRows", "5: start row, end row"),
        textInput("pCols", "6: Column order: Chr, Start, Stop"),
        fileInput("blackl", "7: Panel mask file"),
        textInput("pmRows", "8: Mask start row, end row"),
        textInput("pmCols", "9: Mask column order: Chr, Start, Stop"),
        actionButton("startb", "10: Start!"),
        downloadButton("save_state", "11: Save to file"),
        fileInput("panelUp", "12: processed panel file", accept = ".panel"),
        actionButton("panelUpButton", "12: upload"),
        checkboxInput("showTipAnalysis", "Show tool tips", value = TRUE),
        if (admin) actionButton("updateb", "13: UPDATE ALL")
      ),
      width = 3
    ),
    mainPanel(
      tabsetPanel(
        id = "test",
        tabPanel(
          "Gene metrics, X/Y",
          htmlOutput("textXY"),
          plotlyOutput("plot1"),
          uiOutput("stats")
        ),
        tabPanel(
          "Gene metrics, column",
          htmlOutput("textCol"),
          plotOutput("plot2")
        ),
        tabPanel(
          "Gene metrics, search",
          htmlOutput("textSearch"),
          verbatimTextOutput("unpanels"),
          plotlyOutput("plotGenes")
        ),
        tabPanel(
          "Gene metrics, table",
          htmlOutput("textTable"),
          DT::dataTableOutput("table", width = 100)
        ),
        tabPanel(
          "Exon graph",
          htmlOutput("textExGra"),
          plotlyOutput("exonCompP")
        ),
        tabPanel(
          "Exon table",
          htmlOutput("textExTab"),
          DT::dataTableOutput("exons", width = 100)
        ),
        tabPanel(
          "ClinVar table",
          htmlOutput("textClvTab"),
          DT::dataTableOutput("clvmuts", width = 100)
        ),
        tabPanel(
          "COSMIC table",
          htmlOutput("textCosTab"),
          DT::dataTableOutput("cmcmuts", width = 100)
        ),
        tabPanel(
          "Non-covered mutation rate",
          htmlOutput("textNonCov"),
          plotlyOutput("nCovPosRate")
        ),
        tabPanel(
          "Panels", span("Inspect analysis dates, reference versions, and data quality notes. Download a panel to keep or share it."),
          verbatimTextOutput("viewP")
        ),
        tabPanel(
          "New analysis",
          htmlOutput("textAnalysis"),
          tableOutput("contents"),
          tableOutput("maskFileContent")
        ),
        tabPanel(
          "Info",
          span("PanelCat is an open-soure application designed to analyse and visualise NGS panel target regions, and store the analyses for quick access.", tagList(a("See GitHub repository.", href = "https://github.com/aoszwald/panelcat", target = "blank")), tags$br(), "Research use only. PanelCat is released under AGPL-3 License. Author: André Oszwald."),
          imageOutput("catpic")
        )
      )
    )
  )
}
