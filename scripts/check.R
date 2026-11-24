# Run from the project root: Rscript scripts/check.R
.libPaths(c(normalizePath(".local-library", mustWork = FALSE), .libPaths()))
roxygen2::roxygenise()
testthat::test_local(reporter = "summary")
