# From the repository root: Rscript scripts/run-gamma-beta-study.R
.libPaths(c(normalizePath(".local-library", mustWork = FALSE), .libPaths()))
pkgload::load_all(".", quiet = TRUE, helpers = FALSE)

one_seed <- function(seed) {
  result <- run_experiments(experiments = c("H", "I", "J", "K"), seeds = seed,
                            sizes = c(200, 1000, 5000), test_n = 1000, restart = 2)
  rows <- lapply(result$runs, function(run) {
    key <- run$summary[c("experiment", "seed", "n")]
    cmp <- run$comparison
    learned <- bnlearn::arcs(run$learned)
    graph <- paste(paste(learned[, 1], learned[, 2], sep = "->"), collapse = " ")
    summary <- transform(run$summary, skeleton_exact = skeleton_errors == 0,
                         spurious = extra - reversed, graph = graph)
    diagnostics <- run$diagnostics
    list(runs = summary, parameters = cbind(key, run$parameters, row.names = NULL),
         rejections = cbind(key[rep(1L, nrow(diagnostics)), , drop = FALSE], diagnostics))
  })
  tables <- lapply(c("runs", "parameters", "rejections"), function(name)
    do.call(rbind, lapply(rows, `[[`, name)))
  names(tables) <- c("runs", "parameters", "rejections")
  tables$prediction <- result$continuous_evaluation
  message("Completed seed ", seed)
  tables
}

replicates <- lapply(c(11L, 29L, 47L, 101:117), one_seed)
for (table in names(replicates[[1L]])) {
  rows <- do.call(rbind, lapply(replicates, `[[`, table))
  write.csv(rows, file.path("results", "gamma-beta", paste0(table, ".csv")), row.names = FALSE)
}
