# Family-specific callbacks are the extension point for subsequent phases.
# The search and graph code never switches on family labels.
family_specs <- function() {
  list(
    poisson = list(
      validate = is_count,
      support = "finite, nonnegative integer-valued numeric values required",
      fit = fit_poisson, parameters = function(q, y) q,
      distribution = function(model, newdata) list(
        family = "poisson", lambda = stats::predict(model, newdata, type = "response"))),
    beta = list(
      validate = function(x) is.numeric(x) && is.null(dim(x)) && all(is.finite(x) & x > 0 & x < 1),
      support = "finite numeric values strictly between zero and one required",
      fit = fit_beta, parameters = function(q, y) q + 1L,
      distribution = beta_distribution),
    gamma = list(
      validate = function(x) is.numeric(x) && is.null(dim(x)) && all(is.finite(x) & x > 0),
      support = "finite, strictly positive numeric values required",
      fit = fit_gamma, parameters = function(q, y) q + 1L,
      distribution = gamma_distribution),
    gaussian = list(
      validate = function(x) is.numeric(x) && is.null(dim(x)) && all(is.finite(x)),
      support = "finite numeric values required",
      fit = fit_gaussian, parameters = function(q, y) q + 1L,
      distribution = function(model, newdata) list(
        family = "gaussian", mean = stats::predict(model, newdata),
        sd = sqrt(sum(stats::residuals(model)^2) / stats::nobs(model)))),
    categorical = list(
      validate = function(x) is.factor(x) && !is.ordered(x) &&
        !anyNA(x) && nlevels(x) >= 2L && all(tabulate(x, nlevels(x)) > 0),
      support = "unordered factor with at least two levels, all observed, required",
      fit = fit_categorical, parameters = function(q, y) q * (nlevels(y) - 1L),
      distribution = categorical_distribution),
    binomial = list(
      validate = is_count,
      support = "finite, nonnegative integer-valued success counts required",
      fit = fit_binomial, parameters = function(q, y) q,
      distribution = binomial_distribution))
}

# Check whether a likelihood increases along a nonzero recession direction.
# b = b_plus - b_minus; ||b||_1 <= 1 makes the linear program bounded.
recession_exists <- function(a, equal = NULL, tol) {
  if (!nrow(a)) return(FALSE)
  a <- unique(a)
  q <- ncol(a)
  objective <- colMeans(a)
  mat <- rbind(cbind(a, -a), rep(1, 2L * q))
  direction <- c(rep(">=", nrow(a)), "<=")
  rhs <- c(rep(0, nrow(a)), 1)
  if (!is.null(equal) && nrow(equal)) {
    equal <- unique(equal)
    mat <- rbind(mat, cbind(equal, -equal))
    direction <- c(direction, rep("=", nrow(equal)))
    rhs <- c(rhs, rep(0, nrow(equal)))
  }
  solution <- lpSolve::lp("max", c(objective, -objective), mat, direction, rhs)
  if (solution$status != 0L) local_error("Separation linear program failed.")
  solution$objval > tol
}

scaled_design <- function(x) {
  sweep(x, 2, pmax(apply(abs(x), 2, max), .Machine$double.xmin), "/")
}

check_information <- function(info, control) {
  if (any(!is.finite(info)) || rcond(info) < control$information_tol)
    local_error("Singular or ill-conditioned observed information.")
}

fit_gaussian <- function(formula, data, x, y, control) {
  if (length(unique(y)) < 2L) local_error("Gaussian variance has no positive interior MLE.")
  model <- stats::lm(formula, data = data, na.action = stats::na.fail)
  rss <- sum(stats::residuals(model)^2)
  if (nrow(x) <= ncol(x) || !is.finite(rss) ||
      rss <= .Machine$double.eps * max(sum((y - mean(y))^2), .Machine$double.xmin))
    local_error("Gaussian variance has no positive interior MLE (perfect fit).")
  model
}

fit_poisson <- function(formula, data, x, y, control) {
  z <- scaled_design(x)
  if (any(y == 0) && recession_exists(-z[y == 0, , drop = FALSE],
      z[y > 0, , drop = FALSE], control$separation_tol))
    local_error("Poisson separation: no finite coefficient MLE.")
  model <- stats::glm(formula, data = data, family = stats::poisson("log"),
                      control = stats::glm.control(maxit = control$maxit,
                                                   epsilon = control$epsilon),
                      na.action = stats::na.fail)
  if (!isTRUE(model$converged) || isTRUE(model$boundary))
    local_error("Poisson GLM failed to converge to an interior optimum.")
  check_information(crossprod(z * sqrt(model$weights)), control)
  model
}

categorical_margins <- function(x, y) {
  k <- nlevels(y)
  q <- ncol(x)
  # Reference-class coefficients are fixed at zero.
  blocks <- lapply(seq_len(k), function(observed) {
    xx <- x[as.integer(y) == observed, , drop = FALSE]
    do.call(rbind, lapply(setdiff(seq_len(k), observed), function(other) {
      out <- matrix(0, nrow(xx), q * (k - 1L))
      if (observed > 1L) out[, ((observed - 2L) * q + 1L):((observed - 1L) * q)] <- xx
      if (other > 1L) out[, ((other - 2L) * q + 1L):((other - 1L) * q)] <- -xx
      out
    }))
  })
  do.call(rbind, blocks)
}

fit_categorical <- function(formula, data, x, y, control) {
  z <- scaled_design(x)
  if (recession_exists(categorical_margins(z, y), tol = control$separation_tol))
    local_error("Complete or quasi-complete categorical separation: no finite MLE.")
  if (nlevels(y) == 2L) {
    model <- stats::glm(formula, data = data, family = stats::binomial("logit"),
                        control = stats::glm.control(maxit = control$maxit,
                                                     epsilon = control$epsilon),
                        na.action = stats::na.fail)
    if (!isTRUE(model$converged) || isTRUE(model$boundary))
      local_error("Logistic GLM failed to converge to an interior optimum.")
    check_information(crossprod(z * sqrt(model$weights)), control)
  } else {
    model <- nnet::multinom(formula, data = data, trace = FALSE, Hess = TRUE,
    model = TRUE, decay = 0, maxit = control$maxit,
                            reltol = 1e-12, abstol = 1e-12,
                            MaxNWts = max(1000L, (ncol(x) + 1L) * nlevels(y) + 1L),
                            na.action = stats::na.fail)
    if (model$convergence != 0L) local_error("Multinomial model failed to converge.")
    check_information(model$Hessian, control)
    indicator <- diag(nlevels(y))[as.integer(y), , drop = FALSE]
    gradient <- crossprod(x, indicator - stats::fitted(model)) / nrow(x)
    if (max(abs(gradient)) > control$gradient_tol)
      local_error("Multinomial score equations did not converge sufficiently.")
  }
  model
}

categorical_distribution <- function(model, newdata) {
  multinomial <- inherits(model, "multinom")
  lev <- if (multinomial) model$lev else
    levels(stats::model.response(stats::model.frame(model)))
  if (!is.null(newdata) && nrow(newdata) == 0L) {
    probs <- matrix(numeric(), 0L, length(lev), dimnames = list(NULL, lev))
  } else if (multinomial) {
    probs <- if (is.null(newdata)) stats::predict(model, type = "probs") else
      stats::predict(model, newdata, type = "probs")
    if (is.null(dim(probs))) probs <- matrix(probs, nrow = 1L,
                                            dimnames = list(NULL, model$lev))
  } else {
    p <- stats::predict(model, newdata, type = "response")
    probs <- cbind(1 - p, p)
    colnames(probs) <- lev
  }
  list(family = "categorical", levels = lev, probabilities = probs)
}
