# Half the unit deviance expressed in terms of log(y / mu).
gamma_loss <- function(log_ratio) {
  loss <- expm1(log_ratio) - log_ratio
  small <- abs(log_ratio) < 1e-4
  r <- log_ratio[small]
  loss[small] <- r^2 * (0.5 + r * (1/6 + r/24))
  loss
}

gamma_shape <- function(loss) {
  # log(k) - digamma(k) is strictly decreasing, between 1/(2k) and 1/k.
  equation <- function(log_k) {
    k <- exp(log_k)
    gap <- if (k > 1e4) (0.5 + 1/(12*k))/k else log_k - digamma(k)
    gap / loss - 1
  }
  exp(stats::uniroot(equation, log(c(0.25, 2)) - log(loss), tol = 1e-12)$root)
}

gamma_unit_deviance <- function(y, mu, wt) 2 * wt * gamma_loss(log(y) - log(mu))
gamma_deferred_aic <- function(...) NA_real_
gamma_working_variance <- function(mu) {
  variance <- mu^2
  if (any(!is.finite(variance) | variance == 0))
    local_error("Gamma working variance exceeds numerical precision.")
  variance
}

fit_gamma <- function(formula, data, x, y, control) {
  # Gamma shape and relative residuals are invariant to the response unit.
  # IRLS squares the mean when computing weights, even for the log link.
  log_y <- log(y)
  unit <- exp(mean(range(log_y)))
  working_y <- y / unit
  if (any(!is.finite(working_y) | working_y <= 0))
    local_error("Gamma response range exceeds numerical precision.")
  initial <- stats::lm.fit(x, log(working_y))
  if (max(abs(initial$residuals)) <= 32 * .Machine$double.eps * max(1, abs(log(working_y))))
    local_error("Gamma shape has no finite interior MLE (perfect fit).")
  data[[as.character(formula[[2L]])]] <- working_y
  start <- initial$coefficients
  # With slopes fixed, the intercept score has a closed-form root.
  peak <- max(initial$residuals)
  start[1L] <- start[1L] + peak + log(mean(exp(initial$residuals - peak)))

  family <- stats::Gamma(link = "log")
  family$linkinv <- family$mu.eta <- exp
  family$variance <- gamma_working_variance
  family$dev.resids <- gamma_unit_deviance
  # glm's default Gamma AIC estimates dispersion from deviance. Set the
  # model's AIC after profiling the shape so logLik.glm uses the full MLE.
  family$aic <- gamma_deferred_aic
  model <- stats::glm(formula, data = data, family = family, start = start,
                      control = stats::glm.control(maxit = control$maxit, epsilon = control$epsilon),
                      na.action = stats::na.fail)
  if (!isTRUE(model$converged) || isTRUE(model$boundary))
    local_error("Gamma GLM failed to converge to an interior optimum.")
  log_ratio <- log(working_y) - model$linear.predictors
  loss <- mean(gamma_loss(log_ratio))
  if (!is.finite(loss) || loss <= 0) local_error("Gamma shape is not estimable.")
  z <- scaled_design(x)
  check_information(crossprod(z * sqrt(exp(log_ratio))), control)
  if (max(abs(crossprod(z, expm1(log_ratio)))) / length(y) > control$gradient_tol)
    local_error("Gamma mean score equations did not converge sufficiently.")
  shape <- gamma_shape(loss)
  # Restore the original response units in the stored GLM and its QR effects.
  model$model[[1L]] <- model$y <- y
  model$coefficients[1L] <- model$coefficients[1L] + log(unit)
  model$effects[1L] <- model$effects[1L] + qr.R(model$qr)[1L, 1L] * log(unit)
  model$linear.predictors <- model$linear.predictors + log(unit)
  model$fitted.values <- exp(model$linear.predictors)
  scale <- stats::fitted(model) / shape
  if (any(!is.finite(scale) | scale <= 0)) local_error("Invalid fitted Gamma scale.")
  ll <- sum(stats::dgamma(y, shape, scale = scale, log = TRUE))
  model$family$variance <- stats::Gamma()$variance
  model$glmbn_shape <- model$mixedbn_shape <- shape
  model$aic <- 2 * (ncol(x) + 1L - ll)
  model
}

gamma_distribution <- function(model, newdata) {
  mu <- exp(stats::predict(model, newdata, type = "link"))
  shape <- model$glmbn_shape %||% model$mixedbn_shape
  list(family = "gamma", mean = mu, shape = shape, scale = mu / shape)
}
