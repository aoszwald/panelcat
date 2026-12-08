#!/usr/bin/env Rscript
# Run in a fresh R process. This measures construction of the app, not HTTP,
# first plot rendering, or network/reference preparation.
args <- commandArgs(trailingOnly = TRUE)
file_arg <- grep("^--file=", commandArgs(), value = TRUE)
root <- dirname(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
setwd(root)
entry <- if (length(args)) args[1] else "app.R"
started <- proc.time()
app <- source(entry, local = new.env(parent = globalenv()))$value
elapsed <- (proc.time() - started)[["elapsed"]]
stopifnot(inherits(app, "shiny.appobj"))
cat(sprintf("App construction: %.3f seconds\n", elapsed))
cat("Loaded namespaces:", length(loadedNamespaces()), "\n")
cat("Genomics loaded:", any(c("GenomicFeatures", "GenomicRanges", "txdbmaker", "Seurat") %in% loadedNamespaces()), "\n")
