test_that("continuous study compares both fitted families on disjoint test rows", {
  result <- run_experiments(sizes = c(160, 300), seeds = 11, test_n = 83,
                            experiments = c("H", "I", "J", "K"))
  expect_length(result$runs, 8)
  expect_equal(nrow(result$continuous_evaluation), 10)
  expect_null(result$binomial_evaluation)
  expect_error(run_experiments(experiments = c("H", "H")), "distinct")
  for (letter in LETTERS[8:11]) {
    draws <- simulate_experiment(letter, 383, 11)
    test <- draws$data[301:383, , drop = FALSE]
    for (n in c(160, 300)) {
      run <- result$runs[[paste(letter, n, 11, sep = "_")]]
      train <- run$simulation$data
      expect_identical(train, draws$data[seq_len(n), , drop = FALSE])
      base <- fit_network(bnlearn::empty.graph(names(train)), train, draws$families)
      metrics <- result$continuous_evaluation
      metrics <- metrics[metrics$experiment == letter & metrics$n == n, ]
      for (node in metrics$node) {
        row <- metrics[metrics$node == node, ]
        y <- test[[node]]
        mu <- if (node == "B") plogis(-.3 + .65 * test$X) else if (letter == "J")
          exp(-.5 + .3 * test$X + 1.2 * test$B) else exp(.2 + .45 * test$X)
        for (reference in c(FALSE, TRUE)) {
          columns <- if (reference) "baseline_" else ""
          p <- conditional_parameters(if (reference) base else run$fitted, node, test)
          density <- if (node == "B") dbeta(y, p$shape1, p$shape2, log = TRUE) else
            dgamma(y, p$shape, scale = p$scale, log = TRUE)
          expect_equal(row[[paste0(columns, "log_density")]], mean(density))
          expect_equal(row[[paste0(columns, "mean_rmse")]], sqrt(mean((mu - p$mean)^2)))
          expect_equal(row[[paste0(columns, "outcome_rmse")]], sqrt(mean((y - p$mean)^2)))
        }
        term <- if (node == "B") "precision" else "shape"
        dispersion <- run$parameters[run$parameters$node == node & run$parameters$term == term, ]
        expect_equal(nrow(dispersion), 1)
        expect_equal(is.na(dispersion$error), letter == "K")
      }
    }
  }
})

test_that("installed Gamma and Beta examples return three valid distributions", {
  for (family in c("gamma", "beta")) {
    example <- new.env()
    invisible(capture.output(sys.source(system.file("examples", paste0(family, ".R"),
                                                  package = "mixedbn", mustWork = TRUE), example)))
    p <- example[[paste0(family, "_parameters")]]
    expect_length(p$mean, 3)
    expect_true(all(is.finite(p$mean) & p$mean > 0))
    if (family == "beta") expect_true(all(p$mean < 1))
  }
})
