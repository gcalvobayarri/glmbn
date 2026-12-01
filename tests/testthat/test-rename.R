test_that("DAGs saved by mixedbn retain their scoring criterion and trial source", {
  ex <- simulate_experiment("G", n = 180, seed = 11)
  dag <- learn_network(ex$data, ex$families, trials = ex$trials, score = "aic")
  fit <- fit_network(dag, ex$data, ex$families)
  for (field in c("trials", "score", "families", "diagnostics")) {
    current <- paste0("glmbn_", field)
    original <- paste0("mixedbn_", field)
    expect_identical(attr(dag, current, exact = TRUE), attr(dag, original, exact = TRUE))
    attr(dag, current) <- NULL
  }
  refit <- fit_network(dag, ex$data, ex$families)
  expect_identical(refit$criterion, "aic")
  expect_identical(refit$trials, ex$trials)
  expect_equal(score_network(dag, ex$data, ex$families), fit$score)

  # Earlier fits only have the original S3 class and binomial size field.
  legacy <- fit
  class(legacy) <- "mixedbn_fit"
  legacy$dag <- dag
  legacy$locals$Y$model$glmbn_size <- NULL
  expect_equal(coef(legacy), coef(fit))
  expect_equal(logLik(legacy), logLik(fit))
  expect_output(print(legacy), "Mixed Bayesian network")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_equal(plot(legacy), plot(fit))
  newdata <- ex$data[1:12, ]
  expect_equal(conditional_parameters(legacy, "Y", newdata),
               conditional_parameters(fit, "Y", newdata))
  expect_identical(mixedbn_control(maxit = 20), glmbn_control(maxit = 20))
  err <- tryCatch(fit_local("Y", character(), ex$data, ex$families, trials = ex$trials),
                  error = identity)
  expect_s3_class(err, "glmbn_fit_error")
  expect_s3_class(err, "mixedbn_fit_error")
})

test_that("Gamma and Beta fits from the former development package remain readable", {
  ex <- simulate_experiment("J", n = 160, seed = 11)
  fit <- fit_network(ex$dag, ex$data, ex$families)
  legacy <- fit
  class(legacy) <- "mixedbn_fit"
  class(legacy$locals$B$model) <- "mixedbn_beta"
  legacy$locals$G$model$glmbn_shape <- NULL
  expect_equal(logLik(legacy$locals$B$model), logLik(fit$locals$B$model))
  expect_equal(conditional_parameters(legacy, "G"), conditional_parameters(fit, "G"))
})
