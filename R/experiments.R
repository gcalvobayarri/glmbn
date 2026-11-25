experiment_spec <- function(experiment) {
  p <- function(beta) list(family = "poisson", beta = beta)
  g <- function(beta, sd = 1) list(family = "gaussian", beta = beta, sd = sd)
  cat3 <- function(beta) list(family = "categorical", levels = c("a", "b", "c"), beta = beta)
  bin <- function(beta) list(family = "categorical", levels = c("no", "yes"), beta = beta)
  switch(EXPR = experiment,
    A = list(model = "[P][Q|P][R|Q]", nodes = list(
      P = p(c("(Intercept)" = log(1.5))),
      Q = p(c("(Intercept)" = 0.2, P = 0.25)),
      R = p(c("(Intercept)" = -0.1, Q = 0.3)))),
    B = list(model = "[G][P|G]", nodes = list(
      G = g(c("(Intercept)" = 0)), P = p(c("(Intercept)" = 0.3, G = 0.65)))),
    C = list(model = "[C][P|C]", nodes = list(
      C = cat3(matrix(c(log(0.35 / 0.4), log(0.25 / 0.4)), 2, 1,
                       dimnames = list(c("b", "c"), "(Intercept)"))),
      P = p(c("(Intercept)" = 0.3, Cb = 0.6, Cc = -0.5)))),
    D = list(model = "[P][G|P]", nodes = list(
      P = p(c("(Intercept)" = log(2))),
      G = g(c("(Intercept)" = 0.5, P = 0.7), sd = 0.9))),
    E = list(model = "[P][B|P][C|P]", nodes = list(
      P = p(c("(Intercept)" = log(2))),
      B = bin(c("(Intercept)" = -0.8, P = 0.6)),
      C = cat3(matrix(c(-0.3, 0.2, 0.4, -0.35), 2, 2,
                       dimnames = list(c("b", "c"), c("(Intercept)", "P")))))),
    F = list(model = "[C][G][P|C:G][H|P][Q|C:H][B|G:P]", nodes = list(
      C = cat3(matrix(c(log(0.35 / 0.4), log(0.25 / 0.4)), 2, 1,
                       dimnames = list(c("b", "c"), "(Intercept)"))),
      G = g(c("(Intercept)" = 0)),
      P = p(c("(Intercept)" = 0.2, Cb = 0.4, Cc = -0.35, G = 0.45)),
      H = g(c("(Intercept)" = 0.3, P = 0.6), sd = 0.8),
      Q = p(c("(Intercept)" = -0.1, Cb = 0.2, Cc = -0.2, H = 0.3)),
      B = bin(c("(Intercept)" = -0.5, G = 0.3, P = 0.45)))),
    G = list(model = "[X][Z][N|X][Y|X:N]", trials = list(Y = "N"), nodes = list(
      X = g(c("(Intercept)" = 0)), Z = g(c("(Intercept)" = 0)),
      N = p(c("(Intercept)" = 0.55, X = 0.35)),
      Y = list(family = "binomial", beta = c("(Intercept)" = -0.7, X = 0.8)))))
}

with_seed <- function(seed, code) {
  if (length(seed) != 1L || !is.numeric(seed) || !is.finite(seed) ||
      seed < 0 || seed != floor(seed) || seed > .Machine$integer.max)
    stop("seed must be a nonnegative integer.", call. = FALSE)
  existed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (existed) old <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit(if (existed) assign(".Random.seed", old, envir = .GlobalEnv) else
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv), add = TRUE)
  set.seed(seed)
  force(code)
}

#' Simulate one of seven reproducible mixed-network experiments
#'
#' @param experiment Letter A through G: Poisson chain; Gaussian to Poisson;
#'   categorical to Poisson; Poisson to Gaussian; Poisson to both binary and
#'   multinomial categorical; a six-node mixed network; or grouped binomial
#'   successes with a Poisson trial source and an independent noise node.
#' @param n Sample size, at least two.
#' @param seed Nonnegative integer random seed. The caller's RNG state is restored.
#' @return A list with `data`, true `dag`, `families`, `truth` (coefficients,
#'   levels and Gaussian standard deviations), topological `order`, and binomial
#'   `trials` when applicable. The true DAG also retains the trial definitions.
#' @details Data are generated in topological order using treatment contrasts
#'   for nominal factors, regardless of the caller's global contrast options.
#' @export
#' @examples
#' ex <- simulate_experiment("F", 500, seed = 42)
#' bnlearn::arcs(ex$dag)
simulate_experiment <- function(experiment = c("A", "B", "C", "D", "E", "F", "G"),
                                n = 500L, seed = 1L) {
  experiment <- match.arg(experiment)
  if (length(n) != 1L || !is.numeric(n) || !is.finite(n) || n < 2 || n != floor(n))
    stop("n must be an integer of at least two.", call. = FALSE)
  spec <- experiment_spec(experiment)
  dag <- bnlearn::model2network(spec$model)
  attr(dag, "mixedbn_trials") <- spec$trials
  order <- bnlearn::node.ordering(dag)
  families <- vapply(spec$nodes, `[[`, character(1), "family")
  old <- options(contrasts = c("contr.treatment", "contr.poly"))
  on.exit(options(old), add = TRUE)
  data <- with_seed(seed, {
    data <- data.frame(row.names = seq_len(n))
    for (node in order) {
      par <- spec$nodes[[node]]
      parents <- names(spec$nodes)[names(spec$nodes) %in% bnlearn::parents(dag, node)]
      # In experiment G the trial source supplies the size only.
      size_node <- spec$trials[[node]]
      parents <- setdiff(parents, size_node)
      data[[node]] <- 0
      x <- stats::model.matrix(local_formula(node, parents), data)
      if (par$family == "categorical" && length(par$levels) > 2L) {
        eta <- cbind(0, x %*% t(par$beta[, colnames(x), drop = FALSE]))
        prob <- exp(eta - apply(eta, 1, max))
        prob <- prob / rowSums(prob)
        index <- 1L + rowSums(runif(n) > t(apply(prob, 1, cumsum))[, -ncol(prob), drop = FALSE])
        data[[node]] <- factor(par$levels[index], levels = par$levels)
      } else {
        eta <- as.numeric(x %*% par$beta[colnames(x)])
        data[[node]] <- switch(par$family,
          poisson = as.double(stats::rpois(n, exp(eta))),
          binomial = as.double(stats::rbinom(n, data[[size_node]], stats::plogis(eta))),
          gaussian = stats::rnorm(n, eta, par$sd),
          categorical = factor(ifelse(stats::rbinom(n, 1, stats::plogis(eta)) == 1,
                                      par$levels[2], par$levels[1]), levels = par$levels))
      }
    }
    data[names(spec$nodes)]
  })
  list(data = data, dag = dag, families = families, truth = spec$nodes,
       order = order, experiment = experiment, seed = seed, trials = spec$trials)
}

parameter_comparison <- function(fit, truth) {
  do.call(rbind, lapply(names(fit$locals), function(node) {
    local <- fit$locals[[node]]
    estimate <- stats::coef(local$model)
    target <- truth[[node]]$beta
    if (is.matrix(target)) {
      estimate <- estimate[rownames(target), colnames(target), drop = FALSE]
      term <- paste(rep(rownames(target), times = ncol(target)),
                    rep(colnames(target), each = nrow(target)), sep = ":")
    } else {
      estimate <- estimate[names(target)]
      term <- names(target)
    }
    out <- data.frame(node = node, term = term, truth = as.numeric(target),
                       estimate = as.numeric(estimate))
    if (local$family == "gaussian") out <- rbind(out,
      data.frame(node = node, term = "sd", truth = truth[[node]]$sd,
                   estimate = sqrt(sum(stats::residuals(local$model)^2) / local$nobs)))
    out$error <- out$estimate - out$truth
    out
  }))
}

evaluate_binomial_experiment <- function(fit, simulation, comparison, test) {
  train <- simulation$data
  prediction <- conditional_parameters(fit, "Y", test[fit$locals$Y$parents])
  baseline_prob <- sum(train$Y) / sum(train$N)
  required <- trial_arcs(simulation$trials)
  truth <- comparison$true_adjacency
  learned <- comparison$learned_adjacency
  required_found <- sum(learned[required])
  truth[required] <- 0L
  learned[required] <- 0L
  data.frame(
    n = nrow(train), seed = simulation$seed, test_n = nrow(test),
    train_zero = sum(train$N == 0), test_zero = sum(test$N == 0),
    required_found = required_found, required_total = nrow(required),
    optional_true = sum(truth), optional_correct = sum(truth == 1L & learned == 1L),
    optional_missing = sum(truth == 1L & learned == 0L),
    optional_extra = sum(truth == 0L & learned == 1L), optional_exact = all(truth == learned),
    log_loss = -mean(stats::dbinom(test$Y, test$N, prediction$prob, log = TRUE)),
    baseline_log_loss = -mean(stats::dbinom(test$Y, test$N, baseline_prob, log = TRUE)),
    count_rmse = sqrt(mean((test$Y - prediction$mean)^2)))
}

#' Run all seven structure-learning experiments
#'
#' @param sizes Vector of integer sample sizes.
#' @param seeds Vector of replicate seeds, crossed with experiments and sizes.
#' @param restart Number of bnlearn random restarts.
#' @param control Numerical fitting controls.
#' @param test_n Number of independent test rows per seed in experiment G.
#' @return A list with a `summary` data frame, full `runs` (including adjacency
#'   matrices, correct/missing/additional arcs, true-DAG parameter comparisons,
#'   learned fitted models and rejection diagnostics), `binomial_evaluation`
#'   (one row per training size and seed for G), and the settings.
#' @details Parameters are compared on the true DAG to separate estimation error
#'   from structural mistakes. Models fitted on the learned DAG are also retained.
#'   Search starts with the required trial arc in G and an empty graph in A--F.
#'   Within a replicate, smaller samples are prefixes of the largest sample.
#'   Simulation and fitting both use treatment contrasts to compare coefficients
#'   in the same parameterization. The caller's contrast options are restored.
#'   G reserves the last `test_n` independent rows after the largest training
#'   sample for evaluation at every size. It reports required and optional
#'   arcs separately. Binomial log loss is the mean negative log probability
#'   of the observed success count, including zero-trial rows. The baseline
#'   estimates a constant per-trial probability on the training data.
#' @export
run_experiments <- function(sizes = c(200L, 1000L, 5000L), seeds = c(11L, 29L, 47L),
                            restart = 0L, control = mixedbn_control(), test_n = 1000L) {
  if (!length(sizes) || anyNA(sizes) || any(!is.finite(sizes)) ||
      any(sizes < 2 | sizes != floor(sizes)) || !length(seeds))
    stop("Provide valid sizes and at least one seed.", call. = FALSE)
  if (!is.numeric(test_n) || length(test_n) != 1L || !is.finite(test_n) ||
      test_n < 1 || test_n != floor(test_n))
    stop("test_n must be a positive integer.", call. = FALSE)
  control <- check_control(control)
  old <- options(contrasts = c("contr.treatment", "contr.poly"))
  on.exit(options(old), add = TRUE)
  runs <- list()
  binomial_evaluation <- list()
  max_train <- max(sizes)
  for (experiment in LETTERS[1:7]) for (seed in seeds) {
    total <- if (experiment == "G") max_train + as.double(test_n) else max_train
    full <- simulate_experiment(experiment, total, seed)
    if (experiment == "G") test <- full$data[max_train + seq_len(test_n), , drop = FALSE]
    for (n in sizes) {
      ex <- full
      ex$data <- full$data[seq_len(n), , drop = FALSE]
      dag <- with_seed(seed, learn_network(ex$data, ex$families, trials = ex$trials,
                                           restart = restart, control = control))
      comparison <- compare_networks(ex$dag, dag)
      fitted <- fit_network(dag, ex$data, ex$families, control)
      true_fit <- fit_network(ex$dag, ex$data, ex$families, control)
      params <- parameter_comparison(true_fit, ex$truth)
      row <- data.frame(experiment = experiment, n = n, seed = seed,
                          true_arcs = nrow(bnlearn::arcs(ex$dag)),
                          learned_arcs = nrow(bnlearn::arcs(dag)),
                          correct = nrow(comparison$correct), missing = nrow(comparison$missing),
                          extra = nrow(comparison$extra), reversed = nrow(comparison$reversed),
                          directed_errors = comparison$directed_errors,
                          skeleton_errors = comparison$skeleton_errors,
                          exact = comparison$directed_errors == 0,
                          learned_score = fitted$score, true_score = true_fit$score,
                          parameter_rmse = sqrt(mean(params$error^2)),
                          rejected = nrow(attr(dag, "mixedbn_diagnostics")))
      key <- paste(experiment, n, seed, sep = "_")
      if (experiment == "G")
        binomial_evaluation[[key]] <- evaluate_binomial_experiment(fitted, ex, comparison, test)
      runs[[key]] <- list(summary = row, simulation = ex, learned = dag,
                           comparison = comparison, fitted = fitted, true_fit = true_fit,
                           parameters = params,
                           diagnostics = attr(dag, "mixedbn_diagnostics"))
    }
  }
  list(summary = do.call(rbind, lapply(runs, `[[`, "summary")), runs = runs,
       binomial_evaluation = do.call(rbind, binomial_evaluation),
       settings = list(sizes = sizes, seeds = seeds, restart = restart, control = control,
                       test_n = test_n))
}
