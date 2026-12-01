# Keep the documented mixedbn attributes readable by existing scripts and
# accept DAGs serialized before the package rename.
with_dag_attributes <- function(dag, ...) {
  fields <- list(...)
  for (key in names(fields)) {
    attr(dag, paste0("glmbn_", key)) <- fields[[key]]
    attr(dag, paste0("mixedbn_", key)) <- fields[[key]]
  }
  dag
}

dag_attribute <- function(dag, key) {
  attr(dag, paste0("glmbn_", key), exact = TRUE) %||%
    attr(dag, paste0("mixedbn_", key), exact = TRUE)
}

#' Learn a mixed Bayesian network with bnlearn hill climbing
#'
#' @param data Complete data frame.
#' @param families Explicit named family vector.
#' @param start Optional initial `bn` DAG.
#' @param whitelist,blacklist Two-column arc matrices or data frames passed to
#'   `bnlearn::hc()`. Whitelists specify directed arcs.
#' @param control Numerical fitting controls.
#' @param trials Trial counts for binomial nodes, as in [node_families()]. Each
#'   Poisson trial source creates a required directed arc to its binomial node.
#' @param score Scoring criterion for search: `"bic"` (default), `"aic"`, or
#'   `"loglik"`, as in [fit_local()].
#' @param ... Further `bnlearn::hc()` search settings, e.g. `restart`, `maxp`,
#'   `max.iter`, or `optimized`. Do not supply `fun` or `args`.
#' @return A `bn` DAG with `glmbn_families`, `glmbn_score`, and
#'   `glmbn_diagnostics` attributes. Binomial trial definitions are saved in
#'   `glmbn_trials` when supplied.
#' @details Other arcs are unrestricted by node family. The effective initial
#'   graph must have finite local scores. Unscorable candidate parent sets receive
#'   `-Inf`; a summary warning and diagnostics make these failures visible.
#' @export
#' @examples
#' ex <- simulate_experiment("B", n = 200, seed = 4)
#' dag <- learn_network(ex$data, ex$families)
#' bnlearn::arcs(dag)
learn_network <- function(data, families, start = NULL, whitelist = NULL,
                          blacklist = NULL, control = glmbn_control(), ...,
                          trials = NULL, score = "bic") {
  criterion <- score_criterion(score)
  families <- node_families(families, data, trials)
  control <- check_control(control)
  # bnlearn rejects integer storage even for a custom score. Counts retain their
  # numeric values and declared Poisson families when converted to doubles.
  data[] <- lapply(data, function(x) if (is.integer(x) && !is.factor(x)) as.double(x) else x)
  extra <- list(...)
  if (any(c("fun", "args", "x") %in% names(extra)))
    stop("fun, args and x are managed by learn_network.", call. = FALSE)
  initial <- if (is.null(start)) bnlearn::empty.graph(names(data)) else start
  check_dag(initial, names(data))
  # Mirror the directed user constraints before scoring the initial graph.
  for (constraint in list(blacklist, whitelist)) {
    if (!is.null(constraint) &&
        (!(is.matrix(constraint) || is.data.frame(constraint)) ||
         ncol(constraint) != 2L || anyNA(constraint) ||
         any(!as.matrix(constraint) %in% names(data))))
      stop("Arc constraints must have two columns of valid node names.", call. = FALSE)
  }
  required <- trial_arcs(trials)
  if (nrow(required)) {
    for (i in seq_len(nrow(required))) {
      from <- required[i, "from"]
      to <- required[i, "to"]
      if ((!is.null(blacklist) && any(blacklist[, 1] == from & blacklist[, 2] == to)) ||
          (!is.null(whitelist) && any(whitelist[, 1] == to & whitelist[, 2] == from)))
        stop(sprintf("Arc constraints conflict with required binomial trial arc %s -> %s.",
                     from, to), call. = FALSE)
    }
    whitelist <- if (is.null(whitelist)) required else
      unique(rbind(required, unname(as.matrix(whitelist))))
  }
  if (!is.null(blacklist)) for (i in seq_len(nrow(blacklist)))
    initial <- bnlearn::drop.arc(initial, as.character(blacklist[i, 1]),
                                as.character(blacklist[i, 2]))
  if (!is.null(whitelist)) for (i in seq_len(nrow(whitelist)))
    initial <- bnlearn::set.arc(initial, as.character(whitelist[i, 1]),
                               as.character(whitelist[i, 2]))
  score_network(initial, data, families, control = control, trials = trials, score = criterion)
  diagnostics <- new.env(parent = emptyenv())
  dag <- bnlearn::hc(data, start = initial, whitelist = whitelist, blacklist = blacklist,
                     score = "custom-score", fun = local_score,
                     args = list(families = families, control = control, trials = trials,
                                 score = criterion, failure = "reject",
                                 diagnostics = diagnostics), ...)
  # Fail loudly if a search restart ever leaves an invalid final graph.
  score_network(dag, data, families, control = control, trials = trials, score = criterion)
  records <- as.list(diagnostics, all.names = TRUE)
  table <- if (!length(records)) data.frame(node = character(), parents = character(),
                                            reason = character()) else
    do.call(rbind, lapply(records, as.data.frame, stringsAsFactors = FALSE))
  rownames(table) <- NULL
  if (nrow(table)) warning(sprintf(
    paste("Rejected %d unscorable parent sets. A rejection can rule out an arc direction.",
          "Inspect attr(dag, 'glmbn_diagnostics')."),
    nrow(table)), call. = FALSE)
  with_dag_attributes(dag, families = families, trials = trials, score = criterion,
                      diagnostics = table)
}

#' Score a directed network
#'
#' @param dag A fully directed acyclic `bn` graph.
#' @param data Complete data frame.
#' @param families Explicit named family vector.
#' @param by_node Return per-node scores rather than their sum.
#' @param control Numerical fitting controls.
#' @param trials Trial counts as in [node_families()]. Defaults to the trial
#'   definitions saved by [learn_network()], if any.
#' @param score Scoring criterion as in [fit_local()]. Defaults to the criterion
#'   saved by [learn_network()], or `"bic"` for other graphs.
#' @return Numeric score(s) on the scale where higher is better.
#' @export
score_network <- function(dag, data, families, by_node = FALSE,
                          control = glmbn_control(),
                          trials = dag_attribute(dag, "trials"),
                          score = dag_attribute(dag, "score")) {
  criterion <- score_criterion(score)
  families <- node_families(families, data, trials)
  check_dag(dag, names(data))
  scores <- vapply(names(data), function(node)
    fit_local(node, bnlearn::parents(dag, node), data, families, control, trials,
              score = criterion)$score,
    numeric(1))
  if (by_node) scores else sum(scores)
}

#' Fit all node conditionals without using bn.fit
#'
#' @param dag A fully directed acyclic `bn` graph.
#' @param data Complete data frame.
#' @param families Explicit named family vector.
#' @param control Numerical fitting controls.
#' @param trials Trial counts as in [node_families()]. Defaults to the trial
#'   definitions saved by [learn_network()], if any.
#' @param score Criterion for `scores` and `score`, as in [score_network()].
#' @return A `glmbn_fit` list with `dag`, `families`, `locals`, `scores`,
#'   total `score`, `criterion`, `loglik`, `aic`, `bic`, `nobs`, and `trials`.
#'   Use `logLik()`, `AIC()`, or `BIC()` on the result for the corresponding
#'   conventional statistics regardless of the selected criterion.
#' @export
#' @examples
#' ex <- simulate_experiment("D", 200, seed = 2)
#' fit <- fit_network(ex$dag, ex$data, ex$families)
#' coef(fit)
#' conditional_parameters(fit, "G", data.frame(P = c(0, 1, 2)))
fit_network <- function(dag, data, families, control = glmbn_control(),
                        trials = dag_attribute(dag, "trials"),
                        score = dag_attribute(dag, "score")) {
  criterion <- score_criterion(score)
  families <- node_families(families, data, trials)
  check_dag(dag, names(data))
  locals <- setNames(lapply(names(data), function(node)
    fit_local(node, bnlearn::parents(dag, node), data, families, control, trials,
              score = criterion)), names(data))
  scores <- vapply(locals, `[[`, numeric(1), "score")
  structure(list(dag = dag, families = families, locals = locals, scores = scores,
                 score = sum(scores), criterion = criterion, nobs = nrow(data),
                 loglik = sum(vapply(locals, `[[`, numeric(1), "loglik")),
                 aic = sum(vapply(locals, `[[`, numeric(1), "aic")),
                 bic = sum(vapply(locals, `[[`, numeric(1), "bic")), trials = trials),
            class = c("glmbn_fit", "mixedbn_fit"))
}

#' Inspect a fitted conditional distribution
#'
#' @param object A `glmbn_fit` object.
#' @param node Response node name.
#' @param newdata Optional data frame of parent values; omitted means training rows.
#'   For a root node supply any data frame with the desired number of rows.
#'   A zero-row data frame yields zero predictions. For a binomial parent,
#'   its fixed trial limit is enforced. If its size comes from a Poisson node,
#'   supplying that column also checks the row-specific limit.
#' @return A list with `family` and conditional `lambda`, Gaussian `mean` and MLE
#'   `sd`, categorical `levels` and `probabilities`, or binomial `size`, `prob`
#'   and `mean` (the expected number of successes). Gamma returns a row-specific
#'   `mean` and `scale` and one fitted `shape` for the node. Beta returns
#'   row-specific `mean`, `shape1` and `shape2`, with one fitted `precision`.
#' @details Gaussian dispersion is RSS/n, matching the likelihood, rather than
#'   the degrees-of-freedom adjusted residual standard error from `summary.lm()`.
#'   If extrapolation produces a nonfinite parameter, the error identifies the
#'   node, parameter and positions of the affected rows.
#' @export
conditional_parameters <- function(object, node, newdata = NULL) {
  if (!inherits(object, c("glmbn_fit", "mixedbn_fit")) || !is.character(node) || length(node) != 1L ||
      is.na(node) || !node %in% names(object$locals))
    stop("Supply a glmbn_fit object and one valid node name.", call. = FALSE)
  local <- object$locals[[node]]
  if ("." %in% local$parents) {
    predictors <- all.vars(stats::delete.response(stats::terms(local$model)))
    if (any(!predictors %in% local$parents))
      stop(sprintf("Stored model for node '%s' uses undeclared predictors. Refit the network.",
                   node), call. = FALSE)
  }
  if (!is.null(newdata)) {
    if (!is.data.frame(newdata) || any(!local$parents %in% names(newdata)))
      stop("newdata must contain every parent column.", call. = FALSE)
    for (parent in local$parents) {
      x <- newdata[[parent]]
      family <- object$families[[parent]]
      if (anyNA(x)) stop("Missing parent values are not supported.", call. = FALSE)
      if (family == "categorical") {
        if (!is.factor(x) || is.ordered(x) || any(!as.character(x) %in% local$model$xlevels[[parent]]))
          stop("Categorical parents require unordered factors with known levels.", call. = FALSE)
      } else if (!family_specs()[[family]]$validate(x)) {
        stop("Numeric parent values are outside the declared family support.", call. = FALSE)
      } else if (family == "binomial") {
        size <- fitted_trial_size(object$locals[[parent]]$model)
        if (is.character(size)) size <- newdata[[size]]
        if (!is.null(size)) check_success_counts(parent, x, size)
      }
    }
  }
  parameters <- family_specs()[[local$family]]$distribution(local$model, newdata)
  for (name in names(parameters)) {
    value <- parameters[[name]]
    if (local$family %in% c("gamma", "beta") && is.numeric(value)) {
      invalid <- !is.finite(value) | value <= 0
      if (local$family == "beta" && name == "mean") invalid <- invalid | value >= 1
      rows <- which(invalid)
      if (length(rows)) stop(sprintf("Invalid %s %s for node '%s' at prediction rows %s.",
                                     if (local$family == "beta") "Beta" else "Gamma",
                                     name, node, paste(rows, collapse = ", ")), call. = FALSE)
    }
    if (!is.numeric(value) || all(is.finite(value))) next
    if (name == "sd") stop(sprintf("Non-finite fitted sd for node '%s'.", node), call. = FALSE)
    invalid <- !is.finite(value)
    rows <- if (is.matrix(value)) which(rowSums(invalid) > 0) else which(invalid)
    stop(sprintf("Non-finite %s for node '%s' at prediction rows %s.",
                 name, node, paste(rows, collapse = ", ")), call. = FALSE)
  }
  parameters
}

#' @export
coef.glmbn_fit <- function(object, ...) {
  lapply(object$locals, function(local) stats::coef(local$model))
}

#' @export
logLik.glmbn_fit <- function(object, ...) {
  structure(sum(vapply(object$locals, `[[`, numeric(1), "loglik")),
            df = sum(vapply(object$locals, `[[`, numeric(1), "npar")),
            nobs = object$nobs, class = "logLik")
}

#' @export
print.glmbn_fit <- function(x, ...) {
  cat(sprintf("Mixed Bayesian network: %d nodes, %d arcs, %d observations\n",
              length(x$locals), nrow(bnlearn::arcs(x$dag)), x$nobs))
  criterion <- score_criterion(x$criterion)
  label <- switch(criterion, bic = "Full-likelihood BIC score (-BIC/2)",
                  aic = "Full-likelihood AIC score (-AIC/2)", loglik = "Log-likelihood score")
  loglik <- if (is.null(x$loglik)) as.numeric(stats::logLik(x)) else x$loglik
  aic <- if (is.null(x$aic)) stats::AIC(x) else x$aic
  cat(sprintf("%s: %.3f\nLog-likelihood: %.3f; AIC: %.3f; BIC: %.3f\n",
              label, x$score, loglik, aic, x$bic))
  print(data.frame(node = names(x$families), family = unname(x$families),
                   npar = vapply(x$locals, `[[`, numeric(1), "npar"),
                   score = unname(x$scores)), row.names = FALSE)
  invisible(x)
}

#' Compare directed network structures
#'
#' @param truth,learned Two `bn` DAGs with identical nodes.
#' @return A list containing adjacency matrices, `correct`, `missing`, `extra`
#'   arc matrices, `reversed` true arcs, and directed and skeleton error counts.
#'   Reversing one arc adds 2 to `directed_errors` and 0 to `skeleton_errors`.
#' @export
compare_networks <- function(truth, learned) {
  nodes <- bnlearn::nodes(truth)
  check_dag(truth, nodes)
  check_dag(learned, nodes)
  a <- bnlearn::amat(truth)[nodes, nodes, drop = FALSE]
  b <- bnlearn::amat(learned)[nodes, nodes, drop = FALSE]
  arc_subset <- function(mask) {
    ij <- which(mask, arr.ind = TRUE)
    cbind(from = rownames(mask)[ij[, 1]], to = colnames(mask)[ij[, 2]])
  }
  list(true_adjacency = a, learned_adjacency = b,
       correct = arc_subset(a == 1 & b == 1), missing = arc_subset(a == 1 & b == 0),
       extra = arc_subset(a == 0 & b == 1), reversed = arc_subset(a == 1 & t(b) == 1),
       directed_errors = sum(a != b),
       skeleton_errors = sum(((a + t(a)) > 0) != ((b + t(b)) > 0)) / 2)
}

#' Plot a mixed network using base graphics
#'
#' @param dag A `bn` DAG or `glmbn_fit` object.
#' @param families Optional named family vector for coloring nodes. By default
#'   a learned DAG or fitted network uses its stored families.
#' @param main Plot title.
#' @return Invisibly, a matrix of plotting coordinates.
#' @export
plot_network <- function(dag, families = dag_attribute(dag, "families"),
                         main = "Mixed Bayesian network") {
  if (inherits(dag, c("glmbn_fit", "mixedbn_fit"))) {
    if (is.null(families)) families <- dag$families
    dag <- dag$dag
  }
  nodes <- bnlearn::nodes(dag)
  theta <- seq(0, 2 * pi, length.out = length(nodes) + 1L)[seq_along(nodes)] + pi / 2
  xy <- cbind(x = cos(theta), y = sin(theta))
  rownames(xy) <- nodes
  palette <- c(poisson = "#E7AD52", gaussian = "#7CB8DA", categorical = "#96CAA2",
               binomial = "#BE9BD3", gamma = "#DA8F79", beta = "#74C4BC")
  palette <- palette[names(palette) %in% families[nodes]]
  colors <- if (is.null(families)) rep("#B9C8DA", length(nodes)) else palette[families[nodes]]
  graphics::plot(xy, type = "n", xlim = c(-1.4, 1.4), ylim = c(-1.4, 1.4),
                 axes = FALSE, xlab = "", ylab = "", main = main, asp = 1)
  arcs <- bnlearn::arcs(dag)
  for (i in seq_len(nrow(arcs))) {
    from <- xy[arcs[i, 1], ]; to <- xy[arcs[i, 2], ]
    delta <- (to - from) / sqrt(sum((to - from)^2)) * 0.17
    graphics::arrows(from[1] + delta[1], from[2] + delta[2],
                     to[1] - delta[1], to[2] - delta[2], length = 0.1, col = "#4C5563")
  }
  graphics::symbols(xy, circles = rep(0.15, nrow(xy)), inches = FALSE,
                    add = TRUE, bg = colors, fg = "#4C5563")
  graphics::text(xy, labels = nodes, cex = 0.85)
  if (length(palette)) graphics::legend("bottom", names(palette), fill = palette,
                                          horiz = TRUE, bty = "n", cex = 0.8)
  invisible(xy)
}

#' @export
plot.glmbn_fit <- function(x, ...) plot_network(x, ...)

# S3 dispatch on saved objects uses the class name stored in the RDS file.
#' @export
coef.mixedbn_fit <- coef.glmbn_fit
#' @export
logLik.mixedbn_fit <- logLik.glmbn_fit
#' @export
print.mixedbn_fit <- print.glmbn_fit
#' @export
plot.mixedbn_fit <- plot.glmbn_fit
