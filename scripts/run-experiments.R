# Run from the project root: Rscript scripts/run-experiments.R
.libPaths(c(normalizePath(".local-library", mustWork = FALSE), .libPaths()))
pkgload::load_all(".", quiet = TRUE)
dir.create("results", showWarnings = FALSE)
started <- Sys.time()
warnings_seen <- character()
result <- withCallingHandlers(
  run_experiments(sizes = c(200, 1000, 5000), seeds = c(11, 29, 47), restart = 2),
  warning = function(w) {
    warnings_seen <<- c(warnings_seen, conditionMessage(w))
    message("Experiment diagnostic: ", conditionMessage(w))
    invokeRestart("muffleWarning")
  })
saveRDS(result, "results/experiments.rds")
write.csv(result$summary, "results/summary.csv", row.names = FALSE)
write.csv(result$binomial_evaluation, "results/binomial-holdout.csv", row.names = FALSE)
parameters <- do.call(rbind, lapply(names(result$runs), function(key) {
  run <- result$runs[[key]]
  cbind(run = key, run$summary[c("experiment", "n", "seed")], run$parameters,
        row.names = NULL)
}))
write.csv(parameters, "results/parameters.csv", row.names = FALSE)
arcs <- do.call(rbind, lapply(names(result$runs), function(key) {
  run <- result$runs[[key]]
  do.call(rbind, lapply(c("correct", "missing", "extra", "reversed"), function(status) {
    a <- run$comparison[[status]]
    if (!nrow(a)) return(NULL)
    data.frame(run = key, status = status, from = a[, 1], to = a[, 2])
  }))
}))
write.csv(arcs, "results/arcs.csv", row.names = FALSE)
adjacency <- do.call(rbind, lapply(names(result$runs), function(key) {
  cmp <- result$runs[[key]]$comparison
  a <- cmp$true_adjacency; b <- cmp$learned_adjacency
  grid <- expand.grid(from = rownames(a), to = colnames(a), stringsAsFactors = FALSE)
  data.frame(run = key, grid, truth = as.vector(a), learned = as.vector(b))
}))
write.csv(adjacency, "results/adjacency.csv", row.names = FALSE)
diagnostics <- do.call(rbind, lapply(names(result$runs), function(key) {
  d <- result$runs[[key]]$diagnostics
  if (!nrow(d)) return(NULL)
  data.frame(run = key, d)
}))
if (is.null(diagnostics)) diagnostics <- data.frame(run = character(), node = character(),
                                                  parents = character(), reason = character())
write.csv(diagnostics, "results/rejections.csv", row.names = FALSE)

summary <- result$summary
aggregate <- aggregate(cbind(correct, missing, extra, reversed, directed_errors,
                              skeleton_errors, exact, parameter_rmse, rejected) ~ experiment + n,
                         data = summary, FUN = mean)
aggregate <- aggregate[order(aggregate$experiment, aggregate$n), ]
write.csv(aggregate, "results/aggregate.csv", row.names = FALSE)
arc_text <- function(a) if (!nrow(a)) "none" else paste(paste(a[, 1], "->", a[, 2]), collapse = "; ")
table_text <- function(d, digits = 3) {
  for (j in seq_along(d)) if (is.numeric(d[[j]])) d[[j]] <- format(round(d[[j]], digits), trim = TRUE)
  c(paste0("| ", paste(names(d), collapse = " | "), " |"),
    paste0("| ", paste(rep("---", ncol(d)), collapse = " | "), " |"),
    apply(d, 1, function(row) paste0("| ", paste(row, collapse = " | "), " |")))
}
lines <- c("# Reproducible experiment results", "",
  "The seven experiments use bnlearn hill climbing with two random restarts,",
  "training sizes 200, 1,000 and 5,000, and seeds 11, 29 and 47 (63 searches).",
  "A through F have no arc constraints. In G the binomial denominator requires N -> Y.",
  "Training samples are nested within each seed. Each average describes three replicates.", "",
  sprintf("Runtime: %.1f seconds. R: %s. bnlearn: %s.",
          as.numeric(difftime(Sys.time(), started, units = "secs")),
          getRversion(), as.character(utils::packageVersion("bnlearn"))), "",
  "## Mean results across seeds", "",
  "Reversals count as one missing and one additional directed arc. Skeleton errors",
  "ignore orientation. Exact is the fraction with the entire true directed DAG.", "",
  table_text(aggregate), "",
  "Parameter RMSE compares all coefficients and Gaussian standard deviations fitted",
  "on the true DAG. The experiment runner saves the learned models locally in experiments.rds.", "")
binomial_means <- stats::aggregate(
  cbind(required_found, optional_correct, optional_extra, optional_exact,
        log_loss, baseline_log_loss, count_rmse) ~ n, result$binomial_evaluation, mean)
largest <- subset(result$binomial_evaluation, n == max(n))
lines <- c(lines, "## Grouped binomial prediction on held-out rows", "",
  "In G, X and the noise variable Z are independent standard normal draws.",
  "The trial count N is Poisson with mean exp(0.55 + 0.35 X).",
  "Conditional on N and X, the success count Y is binomial with size N",
  "and per-trial probability plogis(-0.7 + 0.8 X). Zero trials imply zero successes.", "",
  "N -> Y is the single required arc. Only X -> N and X -> Y are true optional arcs.",
  "The optional counts and exact-recovery rate exclude the required arc.",
  "Each seed reserves the same 1,000 independent test rows for all three training sizes.",
  "For each test row, log loss is minus the natural log of the binomial probability",
  "assigned to its observed count. Lower mean loss is better. A zero-trial row contributes zero.",
  "The baseline pools training successes and trials to estimate a constant probability.",
  "Count RMSE compares observed successes with the predicted mean N times p.", "",
  table_text(binomial_means), "",
  sprintf(paste("At n = %d, the search recovered exactly the optional arcs in %d of %d replicates.",
                "Mean test log loss was %.3f for the learned model and %.3f for the baseline."),
          largest$n[1], sum(largest$optional_exact), nrow(largest), mean(largest$log_loss),
          mean(largest$baseline_log_loss)), "",
  "Training and test zero-trial counts and all nine individual evaluations are in",
  "[binomial-holdout.csv](binomial-holdout.csv).", "")
for (experiment in unique(summary$experiment)) {
  runs <- result$runs[vapply(result$runs, function(run)
    run$summary$experiment == experiment && run$summary$n == 5000, logical(1))]
  lines <- c(lines, paste0("## Experiment ", experiment), "",
    paste0("True DAG: `", bnlearn::modelstring(runs[[1]]$simulation$dag), "`."), "")
  for (run in runs) {
    cmp <- run$comparison
    lines <- c(lines, paste0("Seed ", run$summary$seed, ":"), "",
      paste0("- Correct: ", arc_text(cmp$correct), "."),
      paste0("- Missing: ", arc_text(cmp$missing), "."),
      paste0("- Additional: ", arc_text(cmp$extra), "."),
      paste0("- Reversed true arcs: ", arc_text(cmp$reversed), "."), "")
  }
  representative <- result$runs[[paste(experiment, 5000, 11, sep = "_")]]
  lines <- c(lines, "Parameter comparison on the true DAG, n = 5,000, seed = 11:", "",
             table_text(representative$parameters), "")
}
lines <- c(lines, "## Interpretation and files", "",
  "The tests verify implemented conditionals and the search interface. Structural",
  "differences in these runs are statistical/search results, not by themselves proof",
  "of an implementation error. Finite samples, weak edges, greedy local optima,",
  "observational equivalence, and asymmetry between the forward and reverse",
  "conditional model families all matter. These simulations generate data from the fitted",
  "families. Extra-Poisson variation, excess zeros or a misspecified mean can change",
  "the preferred directions in real data. These observational results do not establish causality.", "",
  "For the per-run output, use summary.csv, arcs.csv, adjacency.csv, parameters.csv",
  "and rejections.csv. All three factor levels and both binary and",
  "multinomial categorical children are included. F includes a Poisson node with",
  "Gaussian and categorical parents, and Gaussian and binary categorical children.", "",
  paste0("Aggregate search rejection warnings: ", length(warnings_seen), "."),
  "Inspect rejections.csv for every rejected local parent set.")
writeLines(lines, "results/REPORT.md")

# A compact visual compares true and learned DAGs for a fixed replicate.
grDevices::pdf("results/networks.pdf", width = 11, height = 7)
for (experiment in unique(summary$experiment)) {
  run <- result$runs[[paste(experiment, 5000, 11, sep = "_")]]
  graphics::par(mfrow = c(1, 2), mar = c(1, 1, 3, 1))
  plot_network(run$simulation$dag, run$simulation$families, paste(experiment, "- true"))
  plot_network(run$fitted, main = paste(experiment, "- learned, n = 5000"))
}
grDevices::dev.off()
writeLines(trimws(capture.output(sessionInfo()), which = "right"), "results/session-info.txt")
print(aggregate, row.names = FALSE)
message("Saved results/REPORT.md and full experiment artifacts.")
