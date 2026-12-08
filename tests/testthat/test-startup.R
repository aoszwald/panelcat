test_that("a fresh app process starts without loading genomics", {
  output <- system2(file.path(R.home("bin"), "Rscript"),
    shQuote(file.path(root, "scripts", "benchmark_startup.R")),
    stdout = TRUE, stderr = TRUE
  )
  expect_null(attr(output, "status"))
  expect_true(any(grepl("Genomics loaded: FALSE", output, fixed = TRUE)))
})
