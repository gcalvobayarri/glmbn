score_criterion <- function(score) {
  match.arg(score, c("bic", "aic", "loglik"))
}

#' Fit one additive conditional model
#'
#' @param node Name of the response node.
#' @param parents Character vector of parent names; empty means intercept only.
#' @param data Complete data frame.
#' @param families Explicit named family vector; see [node_families()].
#' @param control A list from [glmbn_control()].
#' @param trials Trial counts for binomial nodes, as in [node_families()]. A
#'   Poisson trial source must appear in `parents` for its binomial response.
#' @param score Scoring criterion: `"bic"` (default), `"aic"`, or `"loglik"`.
#'   The corresponding scores are `-BIC/2`, `-AIC/2`, and full log-likelihood.
#' @return A `glmbn_local` list with `model`, `node`, `parents`, `family`,
#'   `loglik`, `npar`, `nobs`, `criterion`, `score` (higher is better), and
#'   conventional `aic` and `bic` (lower is better).
#' @details Fits use all rows and the full log-likelihood, including constants.
#'   Zero-trial binomial rows count towards the BIC sample size, but contribute
#'   zero log-likelihood and no information about the regression coefficients.
#'   Degrees of freedom are design columns for Poisson/binomial/binary logistic, design
#'   columns plus one parameter for Gaussian variance, Gamma shape or Beta precision,
#'   and design columns times K-1 for
#'   K-class multinomial logistic. Invalid fits raise `glmbn_fit_error`.
#' @export
#' @examples
#' set.seed(7)
#' d <- data.frame(x = rnorm(100))
#' d$y <- rpois(100, exp(0.3 + 0.4 * d$x))
#' fit_local("y", "x", d, c(x = "gaussian", y = "poisson"))$score
fit_local <- function(node, parents = character(), data, families,
                      control = glmbn_control(), trials = NULL, score = "bic") {
  criterion <- score_criterion(score)
  families <- node_families(families, data, trials)
  control <- check_control(control)
  if (!is.character(node) || length(node) != 1L || is.na(node) ||
      !node %in% names(data) || !is.character(parents) || anyNA(parents) ||
      anyDuplicated(parents) || any(!parents %in% names(data)) || node %in% parents)
    stop("node and distinct parents must name valid, different data columns.", call. = FALSE)
  # Canonical ordering makes an unordered parent set deterministic.
  parents <- names(data)[names(data) %in% parents]
  family <- families[[node]]
  definition <- if (family == "binomial") trial_definition(trials[[node]]) else NULL
  predictors <- parents
  if (!is.null(definition) && is.character(definition$size)) {
    if (!definition$size %in% parents)
      local_error(sprintf("Poisson trial source '%s' must be a parent.", definition$size),
                  node, subclass = c("glmbn_trial_arc_error", "mixedbn_trial_arc_error"))
    if (!definition$predictor) predictors <- setdiff(parents, definition$size)
  }
  formula <- local_formula(node, predictors, definition$size)
  spec <- family_specs()[[family]]
  tryCatch({
    x <- stats::model.matrix(formula, data = data)
    if (qr(x)$rank != ncol(x)) local_error("Rank-deficient design: model is not identifiable.")
    y <- data[[node]]
    model <- withCallingHandlers(
      if (is.null(definition)) spec$fit(formula, data, x, y, control) else
        spec$fit(formula, data, x, y, control, definition),
      warning = function(w) local_error(paste("Estimation warning:", conditionMessage(w))))
    ll <- stats::logLik(model)
    npar <- spec$parameters(ncol(x), y)
    if (any(!is.finite(stats::coef(model))) || !is.finite(ll))
      local_error("Non-finite coefficients or log-likelihood.")
    if (attr(ll, "df") != npar || nrow(stats::model.frame(model)) != nrow(data))
      stop(sprintf("Unexpected likelihood degrees of freedom or row count for node '%s'.", node),
           call. = FALSE)
    loglik <- as.numeric(ll)
    nobs <- nrow(data)
    bic_score <- loglik - npar * log(nobs) / 2
    aic_score <- loglik - npar
    value <- switch(criterion, bic = bic_score, aic = aic_score, loglik = loglik)
    structure(list(node = node, parents = parents, family = families[[node]],
                   model = model, loglik = loglik, npar = npar, nobs = nobs,
                   criterion = criterion, score = value,
                   aic = -2 * aic_score, bic = -2 * bic_score),
              class = c("glmbn_local", "mixedbn_local"))
  }, glmbn_fit_error = function(e) {
    e$message <- sprintf("Node '%s': %s", node, conditionMessage(e))
    stop(e)
  })
}

#' Local score callback for bnlearn
#'
#' @param node,parents,data Arguments supplied by `bnlearn`.
#' @param args List containing `families` and optional `control`, `trials`,
#'   `score` (as in [fit_local()]), and `failure` (`"error"` or `"reject"`).
#' @return Numeric score on the scale where higher is better. In rejection
#'   mode failed fits return `-Inf`, with a warning, and hence cannot be selected
#'   from a finite-score starting network.
#' @details [learn_network()] records rejected parent sets in a diagnostic table
#'   and emits one aggregate warning. Direct use with `bnlearn::hc()` is supported.
#' @export
local_score <- function(node, parents, data, args) {
  if (!is.list(args) || is.null(args$families))
    stop("args must include an explicit families vector.", call. = FALSE)
  failure <- if (is.null(args$failure)) "error" else
    match.arg(args$failure, c("error", "reject"))
  control <- if (is.null(args$control)) glmbn_control() else args$control
  criterion <- score_criterion(args$score)
  # Invalid inputs are programming errors, never rejected statistical models.
  families <- node_families(args$families, data, args$trials)
  control <- check_control(control)
  tryCatch(fit_local(node, parents, data, families, control, trials = args$trials,
                     score = criterion)$score,
           glmbn_fit_error = function(e) {
    if (failure == "error") stop(e)
    if (is.environment(args$diagnostics)) {
      # hc can evaluate parent sets that its whitelist prevents it from selecting.
      if (inherits(e, "glmbn_trial_arc_error")) return(-Inf)
      key <- paste(c(match(node, names(data)), sort(match(parents, names(data)))),
                   collapse = ":")
      args$diagnostics[[key]] <- list(node = node, parents = paste(sort(parents), collapse = ", "),
                                       reason = conditionMessage(e))
    } else warning(conditionMessage(e), call. = FALSE)
    -Inf
  })
}
