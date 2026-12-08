#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
file_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_file <- if (length(file_arg)) sub("^--file=", "", file_arg[1]) else ""
root <- if (basename(script_file) == "install_dependencies.R") dirname(dirname(normalizePath(script_file))) else getwd()
source(file.path(root, "R", "installation.R"))
panelcat_install_dependencies(root, args)
