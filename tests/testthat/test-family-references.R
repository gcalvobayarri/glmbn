source(test_path("fixtures-gamma-beta.R"), local = TRUE)

# Verify the fixed reference values independently of mixedbn's estimators.
test_that("Gamma reference values solve the mean and shape score equations", {
  data <- gamma_case$data
  for (model in c("root", "child")) {
    ref <- gamma_case[[model]]
    mu <- ref$mu[data$X + 1]
    z <- data$Y / mu
    design <- if (model == "root") model.matrix(~ 1, data) else model.matrix(~ X, data)
    expect_lt(max(abs(crossprod(design, z - 1))), 1e-10)
    expect_lt(abs(log(ref$shape) - digamma(ref$shape) + mean(log(z) + 1 - z)), 1e-10)
    expect_equal(sum(dgamma(data$Y, ref$shape, scale = mu / ref$shape, log = TRUE)),
                 ref$ll, tolerance = 1e-10)
  }
})

test_that("Beta reference values solve the mean and precision score equations", {
  data <- beta_case$data
  for (model in c("root", "child")) {
    ref <- beta_case[[model]]
    mu <- ref$mu[data$X + 1]
    a <- mu * ref$precision
    b <- (1 - mu) * ref$precision
    da <- digamma(ref$precision) - digamma(a) + log(data$Y)
    db <- digamma(ref$precision) - digamma(b) + log1p(-data$Y)
    design <- if (model == "root") model.matrix(~ 1, data) else model.matrix(~ X, data)
    mean_score <- ref$precision * mu * (1 - mu) * (da - db)
    expect_lt(max(abs(crossprod(design, mean_score))), 1e-10)
    expect_lt(abs(sum(mu * da + (1 - mu) * db)), 1e-10)
    expect_equal(sum(dbeta(data$Y, a, b, log = TRUE)), ref$ll, tolerance = 1e-10)
  }
})
