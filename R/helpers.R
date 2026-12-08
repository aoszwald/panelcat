panelcat_colors <- function(n) grDevices::hcl.colors(n, palette = "Dark 3")
panelcat_max <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
panelcat_min <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
nameList <- function(lst, n) lapply(lst, panelcat_field, field = n)

panelcat_bind <- function(panels, selected, field) {
  data.table::rbindlist(lapply(panels[selected], panelcat_field, field = field), idcol = "panel", fill = TRUE)
}

reverse_legend_labels <- function(plotly_plot) {
  plotly_plot$x$data <- rev(plotly_plot$x$data)
  plotly_plot
}

remove_alpha_legend_genes_reverse <- function(plotly_plot) {
  traces <- plotly_plot$x$data
  if (!length(traces)) {
    return(plotly_plot)
  }
  names <- vapply(traces, function(x) if (is.null(x$name)) "" else x$name, character(1))
  for (i in seq_along(traces)) traces[[i]]$showlegend <- !duplicated(names, fromLast = TRUE)[i]
  if (length(traces) > 1L) {
    traces[-1L] <- traces[rev(order(match(names, unique(names)))[-1L])]
  }
  plotly_plot$x$data <- traces
  plotly_plot
}

remove_alpha_legend <- function(plotly_plot, inputP) {
  for (i in seq_along(plotly_plot$x$data)) {
    plotly_plot$x$data[[i]]$showlegend <- !(i >= 2L && i <= length(inputP) + 1L)
  }
  plotly_plot
}

panelcat_scatter <- function(xpanel, ypanel, xmetric, ymetric) {
  x <- data.frame(gene = xpanel$results$gene_metrics$gene, x = xpanel$results$gene_metrics[[xmetric]])
  y <- data.frame(gene = ypanel$results$gene_metrics$gene, y = ypanel$results$gene_metrics[[ymetric]])
  result <- merge(x, y, by = "gene", all = TRUE, sort = FALSE)
  # Missing/unknown measurements remain NA; they are not zero coverage.
  result
}

panelcat_has_mask <- function(mask) is.data.frame(mask) && nrow(mask) > 0L

panelcat_row_indices <- function(text, n) {
  if (!nzchar(trimws(text))) {
    return(seq_len(n))
  }
  parts <- trimws(strsplit(text, ",", fixed = TRUE)[[1]])
  if (length(parts) > 2L || !all(grepl("^[0-9]+$", parts))) stop("Rows must be a start row or start,end.")
  rows <- as.numeric(parts)
  if (length(rows) == 1L) rows <- c(rows, n)
  if (any(rows < 1 | rows > n) || rows[1] > rows[2]) stop("Selected rows are outside the file or in reverse order.")
  seq.int(rows[1], rows[2])
}

panelcat_column_indices <- function(text, n) {
  if (!nzchar(trimws(text))) {
    return(seq_len(3L))
  }
  parts <- trimws(strsplit(text, ",", fixed = TRUE)[[1]])
  if (length(parts) != 3L || !all(grepl("^[0-9]+$", parts))) stop("Specify three column numbers: chromosome,start,end.")
  cols <- as.numeric(parts)
  if (any(cols < 1 | cols > n) || anyDuplicated(cols)) stop("Selected columns must be distinct and present in the file.")
  cols
}

panelcat_bed <- function(data, rows = "", columns = "", zero_index = TRUE) {
  if (!is.data.frame(data) || ncol(data) < 3L || !nrow(data)) stop("Provide a target file with at least three columns and one row.")
  data <- data[panelcat_row_indices(rows, nrow(data)), panelcat_column_indices(columns, ncol(data)), drop = FALSE]
  names(data) <- c("V1", "V2", "V3")
  data$V1 <- as.character(data$V1)
  data$V2 <- suppressWarnings(as.numeric(as.character(data$V2)))
  data$V3 <- suppressWarnings(as.numeric(as.character(data$V3)))
  if (anyNA(data) || any(!is.finite(data$V2) | !is.finite(data$V3)) ||
    any(data$V2 != floor(data$V2) | data$V3 != floor(data$V3)) ||
    any(!grepl("^chr[[:alnum:]_.]+$", data$V1))) {
    stop("Coordinates must be whole numbers and chromosomes must begin with 'chr'. Check row and column selections.")
  }
  if (isTRUE(zero_index)) data$V2 <- data$V2 + 1
  if (any(data$V2 < 1 | data$V3 < data$V2)) stop("Target intervals must have positive width and valid start/end coordinates.")
  data
}
