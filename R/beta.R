# Remove leading terms analytically when the precision is large.
beta_log_shape_gap <- function(k) {
  large <- k > 1e4
  gap <- numeric(length(k))
  gap[!large] <- log(k[!large]) - digamma(k[!large])
  gap[large] <- (0.5 + 1 / (12 * k[large])) / k[large]
  gap
}

beta_shape_curvature <- function(k) {
  large <- k > 1e4
  curvature <- numeric(length(k))
  curvature[!large] <- k[!large]^2 * trigamma(k[!large]) - k[!large]
  curvature[large] <- 0.5 + 1 / (6 * k[large])
  curvature
}

# The mean coefficients and log(phi) are optimized jointly on a scaled design.
fit_beta <- function(formula, data, x, y, control) {
  scales <- pmax(apply(abs(x), 2, max), .Machine$double.xmin)
  z <- sweep(x, 2, scales, "/")
  q <- ncol(z)
  logit_y <- stats::qlogis(y)
  initial <- stats::lm.fit(z, logit_y)
  if (max(abs(initial$residuals)) <= 32 * .Machine$double.eps * max(1, abs(logit_y)))
    local_error("Beta precision has no finite interior MLE (perfect fit).")

  initial_mu <- stats::plogis(initial$fitted.values)
  precision <- mean(initial_mu * (1 - initial_mu)) / mean((y - initial_mu)^2) - 1
  # A feasible intercept-only start also works for strongly skewed data.
  start <- if (!is.finite(precision) || precision <= 0 ||
               any(initial_mu <= 0 | initial_mu >= 1)) {
    c(stats::qlogis(mean(y)), rep(0, q - 1L), 0)
  } else c(initial$coefficients, log(precision))

  evaluate <- function(par, derivative = 0L) {
    mu <- stats::plogis(drop(z %*% par[seq_len(q)]))
    phi <- exp(par[q + 1L])
    a <- mu * phi
    b <- (1 - mu) * phi
    if (!is.finite(phi) || any(!is.finite(a) | !is.finite(b) | a <= 0 | b <= 0)) {
      if (derivative == 0L) return(Inf)  # BFGS backtracks from this trial.
      local_error("Beta parameters exceed numerical precision.")
    }
    if (derivative == 0L) return(-mean(stats::dbeta(y, a, b, log = TRUE)))

    # Accurate log ratios near the fitted mean and near either support bound.
    delta <- y - mu
    log_ratio <- log(y) - log(mu)
    close <- abs(delta) < mu / 2
    log_ratio[close] <- log1p(delta[close] / mu[close])
    log_tail_ratio <- log1p(-y) - log1p(-mu)
    close <- abs(delta) < (1 - mu) / 2
    log_tail_ratio[close] <- log1p(-delta[close] / (1 - mu[close]))
    gap <- beta_log_shape_gap(phi)
    da <- log_ratio + (beta_log_shape_gap(a) - gap)
    db <- log_tail_ratio + (beta_log_shape_gap(b) - gap)
    slope <- a * (1 - mu)
    score_eta <- slope * (da - db)
    score_phi <- a * da + b * db  # score with respect to log(phi)
    if (derivative == 1L) {
      gradient <- -c(crossprod(z, score_eta) / length(y), mean(score_phi))
      if (any(!is.finite(gradient))) local_error("Non-finite Beta likelihood gradient.")
      return(gradient)
    }
    # Observed information, including cross derivatives with log precision.
    ca <- beta_shape_curvature(a)
    cb <- beta_shape_curvature(b)
    w <- slope + (1 - mu)^2 * ca + mu^2 * cb - (1 - 2 * mu) * score_eta
    cross <- crossprod(z, (1 - mu) * ca - mu * cb - score_eta)
    diag_phi <- sum(ca + cb - beta_shape_curvature(phi) - score_phi)
    rbind(cbind(crossprod(z, z * w), cross), c(t(cross), diag_phi)) / length(y)
  }
  gradient <- function(par) evaluate(par, 1L)
  if (!is.finite(evaluate(start))) local_error("Non-finite initial Beta log-likelihood.")
  opt <- stats::optim(start, evaluate, gradient, method = "BFGS",
                      control = list(maxit = control$maxit, reltol = min(control$epsilon, 1e-12)))
  if (opt$convergence != 0L) local_error("Beta likelihood optimization did not converge.")
  # Relative likelihood convergence can precede score convergence for precise
  # responses. Polish at a positive-definite optimum and recheck both criteria.
  for (iteration in 0:3) {
    info <- evaluate(opt$par, 2L)
    check_information(info, control)
    if (min(eigen(info, symmetric = TRUE, only.values = TRUE)$values) <= 0)
      local_error("Beta observed information is not positive definite.")
    score <- gradient(opt$par)
    if (max(abs(score)) <= control$gradient_tol) break
    if (iteration == 3L) local_error("Beta score equations did not converge sufficiently.")
    candidate <- opt$par - drop(solve(info, score))
    value <- evaluate(candidate)
    if (!is.finite(value) || value > opt$value + control$epsilon * max(1, abs(opt$value)))
      local_error("Beta likelihood refinement did not converge.")
    opt$par <- candidate
    opt$value <- value
  }

  frame <- stats::model.frame(formula, data = data)
  structure(list(coefficients = stats::setNames(opt$par[seq_len(q)] / scales, colnames(x)),
                 precision = unname(exp(opt$par[q + 1L])), loglik = -opt$value * length(y),
                 model = frame, terms = attr(frame, "terms"), contrasts = attr(x, "contrasts"),
                 xlevels = lapply(Filter(is.factor, frame), levels)),
            class = c("glmbn_beta", "mixedbn_beta"))
}

#' @export
logLik.glmbn_beta <- function(object, ...) {
  structure(object$loglik, df = length(object$coefficients) + 1L,
            nobs = nrow(object$model), class = "logLik")
}

#' @export
logLik.mixedbn_beta <- logLik.glmbn_beta

beta_distribution <- function(model, newdata) {
  terms <- stats::delete.response(model$terms)
  frame <- if (is.null(newdata)) model$model else
    stats::model.frame(terms, newdata, xlev = model$xlevels, na.action = stats::na.fail)
  x <- stats::model.matrix(terms, frame, contrasts.arg = model$contrasts)
  mu <- stats::plogis(drop(x %*% model$coefficients))
  list(family = "beta", mean = mu, precision = model$precision,
       shape1 = mu * model$precision, shape2 = (1 - mu) * model$precision)
}
