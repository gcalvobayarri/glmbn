source(test_path("fixtures-gamma-beta.R"), local = TRUE)

test_that("Gamma accepts finite positive observations and rejects zero", {
  check_support(gamma_case, c(1e-12, .5, 3), c(0, -1, Inf, -Inf, NA_real_, NaN))
})

test_that("a Gamma root repeats its mean and retains one shape", {
  check_node_fit(gamma_case, parent = FALSE)
})

test_that("a Gamma child varies its mean and scale with its parent", {
  check_node_fit(gamma_case, parent = TRUE)
})

test_that("exact Gamma fits are rejected while nearby interior fits are scored", {
  d <- gamma_case$data
  f <- c(X = "gaussian", Y = "gamma")
  d$Y <- 3
  expect_error(fit_local("Y", character(), d, f), "perfect fit", class = "mixedbn_fit_error")
  d$Y <- exp(.3 + .7 * d$X)
  expect_error(fit_local("Y", "X", d, f), "perfect fit", class = "mixedbn_fit_error")
  d$Y <- d$Y * rep(c(1.00001, .99999), 4)
  fit <- fit_local("Y", "X", d, f)
  expect_equal(fit$model$mixedbn_shape / 1e10, 1, tolerance = 1e-5)
  expect_true(is.finite(fit$loglik))
})

test_that("Gamma extrapolation identifies underflow and overflow rows", {
  dag <- bnlearn::set.arc(bnlearn::empty.graph(c("X", "Y")), "X", "Y")
  fit <- fit_network(dag, gamma_case$data, c(X = "gaussian", Y = "gamma"))
  expect_error(conditional_parameters(fit, "Y", data.frame(X = c(0, -2000, 2000))),
               "mean.*'Y'.*rows 2, 3")
  # Smallest subnormal mean divided by the estimated shape rounds to zero.
  x <- (log(2^-1074) - log(2)) / log(2)
  expect_error(conditional_parameters(fit, "Y", data.frame(X = c(0, x))),
               "scale.*'Y'.*rows 2")
})

test_that("Gamma shape and slopes are invariant to the response unit", {
  case <- gamma_case
  for (unit in c(1e-200, 1e200)) {
    d <- case$data
    d$Y <- d$Y * unit
    local <- fit_local("Y", "X", d, c(X = "gaussian", Y = "gamma"))
    expect_equal(local$model$mixedbn_shape, case$child$shape, tolerance = 1e-7)
    expect_equal(unname(coef(local$model)), c(log(2 * unit), log(2)), tolerance = 1e-7)
    expect_identical(unname(model.response(model.frame(local$model))), d$Y)
    expect_equal(unname(fitted(local$model)) / unit, case$child$mu[d$X + 1])
    expect_equal(local$loglik, case$child$ll - nrow(d) * log(unit))
  }
})

test_that("unrepresentable Gamma IRLS weights give a typed fitting failure", {
  d <- gamma_case$data
  d$Y <- d$Y * ifelse(d$X == 0, 1e-200, 1e200)
  expect_error(fit_local("Y", "X", d, c(X = "gaussian", Y = "gamma")),
               "Gamma working variance", class = "mixedbn_fit_error")
})
