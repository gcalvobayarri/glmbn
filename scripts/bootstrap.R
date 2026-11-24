# Run from the project root: Rscript scripts/bootstrap.R
dir.create(".local-library", showWarnings = FALSE)
.libPaths(c(normalizePath(".local-library"), .libPaths()))
packages <- c("bnlearn", "nnet", "lpSolve", "testthat", "roxygen2")
available <- available.packages(repos = "https://cloud.r-project.org")
deps <- tools::package_dependencies(packages, db = available, recursive = TRUE)
wanted <- unique(c(packages, unlist(deps)))
installed <- rownames(installed.packages())
missing <- setdiff(wanted, installed)
if (length(missing)) install.packages(missing, lib = ".local-library",
                                     repos = "https://cloud.r-project.org")
