source(test_path("fixtures-gamma-beta.R"), local = TRUE)

test_that("Beta accepts interior observations and rejects either endpoint", {
  check_support(beta_case, c(1e-12, .5, 1 - 1e-12),
                c(0, 1, -.1, 1.1, Inf, -Inf, NA_real_, NaN))
})

test_that("a Beta root repeats its mean and retains one precision", {
  check_node_fit(beta_case, parent = FALSE)
})

test_that("a Beta child varies its two shape parameters with its parent", {
  check_node_fit(beta_case, parent = TRUE)
})

test_that("perfect Beta fits are rejected and nearby fits have finite precision", {
  d <- beta_case$data
  f <- c(X = "gaussian", Y = "beta")
  d$Y <- .6
  expect_error(fit_local("Y", character(), d, f), "perfect fit", class = "mixedbn_fit_error")
  d$Y <- ifelse(d$X == 0, .2, .6)
  expect_error(fit_local("Y", "X", d, f), "perfect fit", class = "mixedbn_fit_error")
  d$Y <- d$Y + rep(c(-1, 1) * 1e-5, 4)
  local <- fit_local("Y", "X", d, f)
  expect_true(is.finite(local$model$precision) && local$model$precision > 1e8)
  expect_true(is.finite(local$score))
})

test_that("interior observations near the bounds keep their original density", {
  for (y in list(c(1e-12, 2e-12, 3e-12, 4e-12),
                 c(1e-12, .001, .12, .35, .45, .67, .999, 1 - 1e-12))) {
    d <- data.frame(Y = y)
    fit <- fit_network(bnlearn::empty.graph("Y"), d, c(Y = "beta"))
    p <- conditional_parameters(fit, "Y")
    expect_true(all(p$mean > 0 & p$mean < 1))
    expect_equal(fit$loglik, sum(dbeta(y, p$shape1, p$shape2, log = TRUE)))
    expect_identical(model.frame(fit$locals$Y$model)$Y, y)
  }
})

test_that("Beta extrapolation reports all rows rounded to a boundary", {
  dag <- bnlearn::set.arc(bnlearn::empty.graph(c("X", "Y")), "X", "Y")
  fit <- fit_network(dag, beta_case$data, c(X = "gaussian", Y = "beta"))
  expect_error(conditional_parameters(fit, "Y", data.frame(X = c(0, 1e4, 1, -1e4))),
               "Beta mean.*'Y'.*rows 2, 4")
})

test_that("Beta scores and factor predictions use the declared parent only", {
  d <- beta_case$data
  d[["."]] <- factor(d$X, levels = c(0, 1))
  f <- c(X = "gaussian", Y = "beta", "." = "categorical")
  dag <- bnlearn::set.arc(bnlearn::empty.graph(names(d)), ".", "Y")
  fit <- fit_network(dag, d, f)
  p <- conditional_parameters(fit, "Y", d[c(8, 1), ".", drop = FALSE])
  expect_equal(unname(p$mean), rev(beta_case$child$mu), tolerance = 1e-6)
  ll <- beta_case$child$ll
  expected <- c(bic = ll - 3 * log(8) / 2, aic = ll - 3, loglik = ll)
  for (s in names(expected))
    expect_equal(fit_local("Y", ".", d, f, score = s)$score, unname(expected[s]), tolerance = 1e-6)
  expect_error(fit_local("Y", ".", d, f, control = mixedbn_control(information_tol = .99)),
               "information", class = "mixedbn_fit_error")
})
