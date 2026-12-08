panelcat_help_outputs <- function(input, output, admin = FALSE) {
  output$textXY <- renderText({
    if (isTRUE(input$showTipXY)) {
      HTML("Compare target region metrics of panels in an X/Y point graph (scatterplot). Each datapoint represents a gene and the corresponding coverage of total coding (exonic) bases, or known mutations from ClinVar or COSMIC databases. You can compare metrics between two different panels, or different metrics within the same panel.</br>Below the graph, you will find a text box contrasting the different sets of target genes.</br>The RefSeq metrics refer to the sum of all exon-coding bases of all transcripts of a gene. The ClinVar or COSMIC metrics include only pathogenic/likely pathogenic ClinVar variants and Tier 1-3 COSMIC census mutations (unlike the tabs 'ClinVar table' and 'COSMIC table').")
    } else {
      ""
    }
  })
  output$textCol <- renderText({
    if (isTRUE(input$showTipCol)) {
      HTML("Visualize coverage of coding bases, or Clinvar/COSMIC mutations all target genes of one or multiple panels and the extent of variant masking. Each horizontal column (or set of columns, if multiple panels are selected) represents one target gene.</br>The light gray bar represents the sum of all known exon bases of all transcripts, or the total number of known ClinVar / COSMIC mutations, per gene (i.e., the maximum that can be attained). The opaque bar in the foreground represents the coverage of coding bases or mutations by a selected panel. <b>The color mapping will change if panel selection is changed.</b></br>Masked bases or variants are indicated by a lighter shade of same color of the foreground. If you are unsure what this looks like, select the TSO500 and look at the genes <i>KMT2B-D</i>.</br>The ClinVar or COSMIC metrics include only pathogenic/likely pathogenic ClinVar variants and Tier 1-3 COSMIC census mutations (unlike the tabs 'ClinVar table' and 'COSMIC table').</br>You can right-click the graph and save image as a .png image file. Do not select too many panels, or performance will suffer. Consider using the 'Gene Metrics, Search' function instead.")
    } else {
      ""
    }
  })
  output$textSearch <- renderText({
    if (isTRUE(input$showTipSearch)) {
      HTML("Visualize coverage of coding bases, or Clinvar/COSMIC mutations of one or more genes of interest across one or multiple panels. Each horizontal column (or set of columns, if multiple panels are selected) represents one target gene. </br>The light gray shaded bar represents the sum of all known exon bases of all transcripts, or the total number of known ClinVar / COSMIC mutations, per gene (i.e., the maximum that can be attained). The opaque bar in the foreground represents the coverage by a selected panel. <b>The color mapping will change if panel selection is changed.</b></br>Masked bases or variants are indicated by a lighter shade of same color of the foreground. If you are unsure what this looks like, select the TSO500 and look at the genes KMT2B-D</br>The ClinVar or COSMIC metrics include only pathogenic/likely pathogenic ClinVar variants and Tier 1-3 COSMIC census mutations (unlike the tabs 'ClinVar table' and 'COSMIC table').</br>Since only selected genes are displayed at a time, performance is acceptable when comparing large numbers of panels.")
    } else {
      ""
    }
  })
  output$textTable <- renderText({
    if (isTRUE(input$showTipTable)) {
      HTML("View the data used to construct the graphs in tabular form. You can select as many panels and as many metrics as you like to compare (but beware, the table will eventually become very wide).</br>The ClinVar or COSMIC metrics include only pathogenic/likely pathogenic ClinVar variants and Tier 1-3 COSMIC census mutations (unlike the tabs 'ClinVar table' and 'COSMIC table').</br>You may download the currently selected data in tabular form (the export will be filtered based on your input).")
    } else {
      ""
    }
  })
  output$textNonCov <- renderText({
    if (isTRUE(input$showTipNonCov)) {
      HTML("View the estimated rate of tested samples harboring COSMIC Tier 1-3 census mutations that will not be detected with a panel because they lie outside the specified target regions. The estimation is derived from the number of positive samples, and the number of samples tested for this mutation, documented in the COSMIC database. The estimate does not account for different tumor entities, or whether samples were analysed using either genome-wide or targeted screens.")
    } else {
      ""
    }
  })
  output$textExGra <- renderText({
    if (isTRUE(input$showTipExGr)) {
      HTML("Visualise coverage of individual exons of any transcript in one or multiple panels.</br>The light gray shaded bar represents the sum of all known exon bases of all transcripts, or the total number of known ClinVar / COSMIC mutations, per gene (i.e., the maximum that can be attained). The opaque bar in the foreground represents the coverage by a selected panel.</br>Masked bases or variants are indicated by a lighter shade of same color of the foreground. If you are unsure what this looks like, select the TSO500 and look at the genes KMT2B-D.</br> IMPORTANT HINT: select the panels you wish to compare FIRST, because selecting new panels will discard your current gene/transcript selection.")
    } else {
      ""
    }
  })
  output$textExTab <- renderText({
    if (isTRUE(input$showTipExTab)) {
      HTML("For a specific panel, assess the targeted portion of all exons of all transcripts of all genes listed in refseq. Exon coverage % is rounded to five decimals.</br>Hint: Try filtering the columns for specific genes and transcripts, and searching the table for specific mutations. Clicking the transcript accession number will open the corresponding NCBI entry in your browser. You may download the currently selected data in tabular form (the export will be filtered based on your input).")
    } else {
      ""
    }
  })
  output$textCosTab <- renderText({
    if (isTRUE(input$showTipCosTab)) {
      HTML("Inspect coding mutations (from the COSMIC mutation census database) that are targeted by a specific panel. This table includes ALL coding mutations (i.e. not only Tier 1-3 census mutations), unlike the other tabs in PanelCat. The COSMIC frequency is rounded to two significant digits for each entry.</br>Hint: Try filtering the columns for specific genes and transcripts, and searching the table for specific mutations. Clicking the ID will open the corresponding COSMIC entry in your browser.</br>The COSMIC frequency is derived from the number of positive samples, and the number of samples tested for this mutation, documented in the COSMIC database. The estimate does not account for different tumor entities, or whether samples were analysed using either genome-wide or targeted screens.")
    } else {
      ""
    }
  })
  output$textClvTab <- renderText({
    if (isTRUE(input$showTipClvTab)) {
      HTML("Inspect ClinVar mutations that are targeted by a specific panel. This table includes ALL mutations (i.e. not only pathogenic / likely pathogenic), unlike the other tabs in PanelCat.</br>Hint: Try filtering the columns for specific genes and transcripts, and searching the table for specific mutations. Clicking the ID will open the corresponding ClinVar entry in your browser.")
    } else {
      ""
    }
  })
  output$textAnalysis <- renderText({
    if (!isTRUE(input$showTipAnalysis)) return("")
    HTML(paste0(
      "Upload a tab-delimited target region file using GRCh37/hg19 coordinates (1).<br>",
      "Check the file's coordinate convention: BED starts are zero-based. The Zero-Indexed checkbox (2) applies to both the target and mask file.<br>",
      "Choose an abbreviation (3) and an optional full panel name (4).<br>",
      "If the file contains header or footer rows, specify the data rows as start,end (5). ",
      "If its first three columns are not chromosome,start,end, specify their column numbers in that order (6).<br>",
      "Use the same approach for an optional mask file (7–9), then start the analysis (10).<br>",
      "Download the processed panel (11) to keep it, or upload a previously processed panel (12). Uploads are available only in this session. The Panels tab also offers downloads and data quality notes.<br>Gene results and new exon annotations are stored in the file; variant tables require the recorded reference databases.<br>",
      if (admin) paste0(
        "New analyses are saved to the local catalogue. UPDATE ALL (13) prepares references and creates new versions of loaded panels. ",
        "Provide a current licensed GRCh37 COSMIC export before updating COSMIC."
      ) else "New analyses are available only in this session. Download the result before closing the app."
    ))
  })
}
