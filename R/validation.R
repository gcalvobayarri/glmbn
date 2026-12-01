#' Numerical controls for conditional fits
#'
#' @param maxit Maximum iterations for the GLM, multinomial or Beta optimizer.
#' @param epsilon GLM convergence tolerance.
#' @param separation_tol Tolerance for a positive recession-direction LP optimum.
#' @param information_tol Minimum reciprocal condition number of information.
#' @param gradient_tol Maximum absolute per-observation score for gradient checks.
#' @return A named list of validated controls.
#' @details `mixedbn_control()` is the original name of `glmbn_control()`
#' and remains available for scripts written for mixedbn.
#' @export
glmbn_control <- function(maxit = 1000L, epsilon = 1e-10,
                            separation_tol = 1e-8, information_tol = 1e-12,
                            gradient_tol = 1e-5) {
  values <- list(maxit = maxit, epsilon = epsilon,
                 separation_tol = separation_tol,
                 information_tol = information_tol, gradient_tol = gradient_tol)
  if (any(!vapply(values, function(x)
    is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0, logical(1))))
    stop("All controls must be positive finite numeric scalars.", call. = FALSE)
  if (maxit != floor(maxit) || maxit > .Machine$integer.max)
    stop("maxit must be a positive integer.", call. = FALSE)
  values$maxit <- as.integer(maxit)
  values
}

#' @rdname glmbn_control
#' @export
mixedbn_control <- glmbn_control

check_control <- function(control) {
  if (!is.list(control) || is.null(names(control)) || anyDuplicated(names(control)) ||
      any(!names(control) %in% names(glmbn_control())))
    stop("control must be a named list of glmbn_control settings.", call. = FALSE)
  do.call(glmbn_control, control)
}

#' Specify node families explicitly
#'
#' @param families Named character vector with one entry per data column.
#'   Supported values are `poisson`, `gaussian`, `gamma`, `beta`, `categorical` and `binomial`.
#' @param data Complete data frame. Categorical columns must be unordered factors
#'   with at least two levels, all observed. Poisson columns must be nonnegative
#'   integer-valued numeric vectors; Gaussian columns must be finite numeric.
#'   Gamma columns must be finite and strictly positive. Beta observations must
#'   be finite and strictly between zero and one.
#' @param trials Named list (or vector) with one entry per binomial node. Give a
#'   fixed positive integer or the name of a Poisson node whose value is the
#'   number of trials in each row. Use `list(size = "N", predictor = TRUE)` as
#'   the entry to include `N` in the logit predictor as well. Success counts
#'   must be integers between zero and the number of trials, inclusive.
#' @return The family vector, reordered to match the data columns.
#' @details Binary categorical nodes use Bernoulli logistic conditionals.
#' @export
#' @examples
#' d <- data.frame(count = c(0, 1, 3), group = factor(c("a", "b", "a")))
#' node_families(c(count = "poisson", group = "categorical"), d)
node_families <- function(families, data, trials = NULL) {
  if (!is.data.frame(data) || nrow(data) < 2L || ncol(data) < 1L ||
      is.null(names(data)) || anyNA(names(data)) ||
      any(!nzchar(names(data))) || anyDuplicated(names(data)))
    stop("data must be a data frame with at least two rows and unique column names.",
         call. = FALSE)
  if (!is.character(families) || is.null(names(families)) ||
      anyNA(families) || anyNA(names(families)) || anyDuplicated(names(families)) ||
      length(families) != ncol(data) || !setequal(names(families), names(data)))
    stop("families must name every data column exactly once.", call. = FALSE)
  families <- families[names(data)]
  if (any(!families %in% names(family_specs())))
    stop("Supported families: ", paste(names(family_specs()), collapse = ", "), ".", call. = FALSE)
  for (node in names(data)) {
    x <- data[[node]]
    if (!family_specs()[[families[[node]]]]$validate(x))
      stop(sprintf("Invalid %s data for node '%s': %s", families[[node]], node,
                   family_specs()[[families[[node]]]]$support), call. = FALSE)
  }
  check_trials(trials, families, data)
  families
}

check_dag <- function(dag, nodes) {
  if (!inherits(dag, "bn") || !setequal(bnlearn::nodes(dag), nodes))
    stop("dag must be a bn object with exactly the data columns as nodes.", call. = FALSE)
  a <- bnlearn::amat(dag)
  if (any(a * t(a) > 0) || !bnlearn::acyclic(dag, directed = TRUE))
    stop("dag must be fully directed and acyclic.", call. = FALSE)
  invisible(dag)
}

local_error <- function(message, node = NULL, subclass = NULL) {
  prefix <- if (is.null(node)) "" else sprintf("Node '%s': ", node)
  stop(structure(list(message = paste0(prefix, message), call = NULL),
                 class = c(subclass, "glmbn_fit_error", "mixedbn_fit_error", "error", "condition")))
}

local_formula <- function(node, parents, trial_size = NULL) {
  response <- as.name(node)
  if (!is.null(trial_size)) {
    size_term <- if (is.character(trial_size)) as.name(trial_size) else trial_size
    response <- call("cbind", response, call("-", size_term, response))
  }
  rhs <- if (!length(parents)) 1 else
    Reduce(function(a, b) call("+", a, b), lapply(parents, as.name))
  formula <- stats::as.formula(call("~", response, rhs), env = baseenv())
  # Resolve the terms once, before any estimator can expand a node named ".".
  stats::terms(formula, allowDotAsName = TRUE)
}
