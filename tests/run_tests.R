#!/usr/bin/env Rscript
file_arg <- grep("^--file=", commandArgs(), value = TRUE)
root <- dirname(dirname(normalizePath(sub("^--file=", "", file_arg[1]))))
Sys.setenv(PANELCAT_TEST_ROOT = root)
testthat::test_dir(file.path(root, "tests", "testthat"), reporter = "summary", stop_on_failure = TRUE)
