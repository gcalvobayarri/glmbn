test_that("conditional parameters expose valid distributions and MLE dispersion", {
  ex <- simulate_experiment("F", 400, 20)
  fit <- fit_network(ex$dag, ex$data, ex$families)
  expect_equal(dim(conditional_parameters(fit, "C")$probabilities), c(400L, 3L))
  expect_length(conditional_parameters(fit, "P")$lambda, 400L)
  expect_length(conditional_parameters(fit, "H")$mean, 400L)
  expect_equal(dim(conditional_parameters(fit, "B")$probabilities), c(400L, 2L))
  expect_named(coef(fit), names(ex$data))
  expect_output(print(fit), "Full-likelihood BIC")
  p <- conditional_parameters(fit, "P", ex$data[1:4, ])
  expect_equal(p$lambda, predict(fit$locals$P$model, ex$data[1:4, ], type = "response"))
  h <- conditional_parameters(fit, "H", data.frame(P = c(0, 2)))
  expect_length(h$mean, 2)
  expect_equal(h$sd, sqrt(mean(residuals(fit$locals$H$model)^2)))
  b <- conditional_parameters(fit, "B", ex$data[1:4, ])
  expect_equal(rowSums(b$probabilities), rep(1, 4), ignore_attr = TRUE)
  c <- conditional_parameters(fit, "C", data.frame(row.names = 1:3))
  expect_equal(dim(c$probabilities), c(3L, 3L))
  expect_error(conditional_parameters(fit, "H", data.frame(P = -1)), "support")
  expect_error(conditional_parameters(fit, "P", data.frame(G = 1)), "every parent")
  expect_error(conditional_parameters(fit, "P", transform(ex$data[1:2, ], C = ordered(C))),
               "unordered factors")
  expect_error(conditional_parameters(fit, "P", data.frame(G = 1, C = factor("unknown"))),
               "known levels")
  pdf <- tempfile(fileext = ".pdf")
  grDevices::pdf(pdf)
  expect_silent(plot(fit))
  grDevices::dev.off()
  expect_true(file.info(pdf)$size > 0)
})

test_that("multinomial conditional predictions handle one or several rows", {
  ex <- simulate_experiment("E", 500, 20)
  fit <- fit_network(ex$dag, ex$data, ex$families)
  expect_equal(dim(conditional_parameters(fit, "C")$probabilities), c(500L, 3L))
  for (n in c(1, 4)) {
    p <- conditional_parameters(fit, "C", data.frame(P = seq_len(n)))$probabilities
    expect_equal(dim(p), c(as.integer(n), 3L))
    expect_equal(rowSums(p), rep(1, n), ignore_attr = TRUE)
  }
})

test_that("all six simulations are reproducible, topological and preserve RNG", {
  set.seed(99)
  before <- .Random.seed
  for (letter in LETTERS[1:6]) {
    ex <- simulate_experiment(letter, 400, 18)
    expect_identical(.Random.seed, before)
    expect_identical(ex$data, simulate_experiment(letter, 400, 18)$data)
    expect_identical(names(node_families(ex$families, ex$data)), names(ex$data))
    arcs <- bnlearn::arcs(ex$dag)
    expect_true(all(match(arcs[, 1], ex$order) < match(arcs[, 2], ex$order)))
    fit <- fit_network(ex$dag, ex$data, ex$families)
    expect_true(is.finite(fit$score))
  }
})

test_that("the experiment runner executes all cases at multiple sample sizes", {
  previous <- options(contrasts = c("contr.sum", "contr.helmert"))
  on.exit(options(previous), add = TRUE)
  result <- run_experiments(sizes = c(120, 250), seeds = 18)
  expect_identical(unname(getOption("contrasts")), c("contr.sum", "contr.helmert"))
  expect_equal(nrow(result$summary), 12)
  expect_setequal(result$summary$experiment, LETTERS[1:6])
  expect_true(all(is.finite(result$summary$parameter_rmse)))
  expect_named(coef(result$runs$C_120_18$true_fit$locals$P$model),
               c("(Intercept)", "Cb", "Cc"))
  for (letter in LETTERS[1:6]) {
    a <- result$runs[[paste(letter, 120, 18, sep = "_")]]
    b <- result$runs[[paste(letter, 250, 18, sep = "_")]]
    expect_identical(a$simulation$data, b$simulation$data[1:120, , drop = FALSE])
  }
})

test_that("empty prediction batches retain each conditional distribution's shape", {
  ex <- simulate_experiment("F", 200, 22)
  ex$data$Y <- pmin(ex$data$P, 1)
  families <- c(ex$families, Y = "binomial")
  dag <- bnlearn::model2network("[C][G][P|C:G][H|P][Q|C:H][B|G:P][Y|P]")
  fit <- fit_network(dag, ex$data, families, trials = list(Y = "P"))
  empty <- ex$data[FALSE, , drop = FALSE]

  for (node in c("B", "C")) {
    prob <- conditional_parameters(fit, node, empty)$probabilities
    expect_identical(dim(prob), c(0L, nlevels(ex$data[[node]])))
    expect_identical(colnames(prob), levels(ex$data[[node]]))
  }
  expect_length(conditional_parameters(fit, "P", empty)$lambda, 0)
  gaussian <- conditional_parameters(fit, "G", empty)
  expect_length(gaussian$mean, 0)
  expect_equal(gaussian$sd, conditional_parameters(fit, "G")$sd)
  binomial <- conditional_parameters(fit, "Y", empty)
  expect_length(binomial$size, 0)
  expect_length(binomial$prob, 0)
  expect_length(binomial$mean, 0)
})
