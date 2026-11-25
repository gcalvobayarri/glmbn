test_that("grouped binomial likelihood uses each Poisson trial count including zero", {
  set.seed(28)
  d <- data.frame(N = rpois(800, 4), X = rnorm(800))
  d$Y <- rbinom(nrow(d), d$N, plogis(-0.5 + d$X))
  f <- c(N = "poisson", X = "gaussian", Y = "binomial")
  trials <- list(Y = "N")
  fit <- fit_local("Y", c("N", "X"), d, f, trials = trials)
  reference <- glm(cbind(Y, N - Y) ~ X, d, family = binomial())
  expect_true(any(d$N == 0))
  expect_equal(coef(fit$model), coef(reference), tolerance = 1e-7)
  expect_equal(fit$loglik, sum(dbinom(d$Y, d$N, fitted(reference), log = TRUE)))
  expect_equal(fit$npar, 2)
  expect_equal(fit$score, fit$loglik - log(nrow(d)))
  expect_equal(fit$aic, AIC(reference))

  both <- fit_local("Y", c("N", "X"), d, f,
                    trials = list(Y = list(size = "N", predictor = TRUE)))
  reference_both <- glm(cbind(Y, N - Y) ~ N + X, d, family = binomial())
  expect_equal(coef(both$model), coef(reference_both), tolerance = 1e-7)
  expect_equal(both$npar, 3)

  dag <- learn_network(d, f, trials = trials)
  expect_true("N" %in% bnlearn::parents(dag, "Y"))
  expect_true("X" %in% bnlearn::parents(dag, "Y"))
  network <- fit_network(dag, d, f)
  expect_equal(score_network(dag, d, f), network$score)
  expect_equal(network$scores[["Y"]], fit$score)
  expect_equal(BIC(network), network$bic)
  pred <- conditional_parameters(network, "Y", data.frame(N = c(0, 3), X = c(0, 0)))
  expect_equal(pred$size, c(0, 3))
  expect_equal(unname(pred$prob), rep(plogis(coef(reference)[[1]]), 2))
  expect_equal(pred$mean, pred$size * pred$prob)
  expect_error(learn_network(d, f, trials = trials, blacklist = matrix(c("N", "Y"), 1)),
               "conflict.*N -> Y")
  expect_error(score_network(bnlearn::empty.graph(names(d)), d, f, trials = trials),
               "trial source.*must be a parent", class = "mixedbn_fit_error")
})

test_that("binomial nodes work as predictors and responses across families", {
  set.seed(51)
  d <- data.frame(N = rpois(800, 4), P = rpois(800, 2), G = rnorm(800),
                  C = factor(sample(letters[1:3], 800, replace = TRUE)))
  d$Y <- rbinom(nrow(d), d$N, plogis(0.3 * d$G + 0.2 * d$P + 0.3 * (d$C == "b")))
  d$Z <- rbinom(nrow(d), 8, plogis(0.2 * d$Y))
  f <- c(N = "poisson", P = "poisson", G = "gaussian", C = "categorical",
         Y = "binomial", Z = "binomial")
  trials <- list(Y = "N", Z = 8)
  dag <- learn_network(d, f, trials = trials,
                       whitelist = cbind(c("P", "G", "C", "Y"), c("Y", "Y", "Y", "Z")))
  expect_setequal(bnlearn::parents(dag, "Y"), c("N", "P", "G", "C"))
  fit <- fit_network(dag, d, f)
  expect_equal(fit$locals$Y$npar, 5)
  for (node in c("P", "G", "C")) {
    local <- fit_local(node, "Y", d, f, trials = trials)
    expect_true(is.finite(local$score))
  }
  fixed <- fit_local("Z", "Y", d, f, trials = trials)
  expect_equal(fixed$score, -BIC(fixed$model) / 2)
  expect_error(conditional_parameters(fit, "Z", data.frame(Y = 1.5)), "outside")
})

test_that("binomial inputs and nonestimable fits are rejected", {
  d <- data.frame(N = c(0, 3, 3, 3), Y = c(0, 1, 2, 1), X = c(1, 0, 0, 0))
  f <- c(N = "poisson", Y = "binomial", X = "gaussian")
  expect_error(node_families(f, d), "each binomial node")
  expect_error(node_families(f, d, list(Y = "X")), "name of a Poisson node")
  expect_error(node_families(f, d, list(Y = 1)), "cannot exceed")
  expect_error(fit_local("Y", c("N", "X"), d, f, trials = list(Y = "N")),
               "Rank-deficient binomial", class = "mixedbn_fit_error")
  d$Y <- c(0, 3, 3, 3)
  expect_error(fit_local("Y", "N", d, f, trials = list(Y = "N")),
               "binomial separation", class = "mixedbn_fit_error")
})

test_that("predictions respect the available trial counts of binomial parents", {
  set.seed(16)
  d <- data.frame(N = rpois(150, 4), A = rbinom(150, 3, 0.4))
  d$B <- rbinom(nrow(d), d$N, 0.5)
  d$G <- rnorm(nrow(d))
  families <- c(N = "poisson", A = "binomial", B = "binomial", G = "gaussian")
  dag <- bnlearn::model2network("[N][A][B|N][G|A:B]")
  fit <- fit_network(dag, d, families, trials = list(A = 3, B = "N"))
  expect_error(conditional_parameters(fit, "G", data.frame(A = 4, B = 0)), "trials")
  expect_error(conditional_parameters(fit, "G", data.frame(A = 0, B = 2, N = 1)), "trials")
  expect_error(conditional_parameters(fit, "G", data.frame(A = 0, B = 0, N = -1)), "trial")
  parents <- data.frame(A = c(0, 3), B = c(0, 4))
  pred <- conditional_parameters(fit, "G", parents)
  expect_equal(pred$mean, predict(fit$locals$G$model, parents))
  expect_equal(conditional_parameters(fit, "G", transform(parents, N = B))$mean, pred$mean)
  expect_equal(unname(conditional_parameters(fit, "A")$prob), rep(mean(d$A) / 3, nrow(d)))
})
test_that("a trial source named dot retains its size and predictor roles", {
  set.seed(18)
  d <- data.frame(. = rpois(200, 2), Z = rnorm(200))
  d$Y <- rbinom(nrow(d), d[["."]], plogis(-0.4 + 0.2 * d[["."]]))
  f <- c(. = "poisson", Z = "gaussian", Y = "binomial")
  dag <- bnlearn::set.arc(bnlearn::empty.graph(names(d)), ".", "Y")
  reference <- data.frame(N = d[["."]], Y = d$Y)
  for (include_size in c(FALSE, TRUE)) {
    trials <- list(Y = list(size = ".", predictor = include_size))
    fit <- fit_network(dag, d, f, trials = trials)
    form <- if (include_size) cbind(Y, N - Y) ~ N else cbind(Y, N - Y) ~ 1
    ref <- glm(form, family = binomial(), data = reference)
    expect_equal(fit$locals$Y$npar, if (include_size) 2 else 1)
    expect_equal(fit$locals$Y$loglik, as.numeric(logLik(ref)))
    pred <- conditional_parameters(fit, "Y", data.frame(. = c(0, 3)))
    expect_equal(pred$size, c(0, 3))
    expect_equal(pred$prob, predict(ref, data.frame(N = c(0, 3)), type = "response"))
  }
})
