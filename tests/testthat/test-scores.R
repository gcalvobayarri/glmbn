test_that("Poisson scores include factorial constants and correct design df", {
  ex <- simulate_experiment("C", 600, 3)
  local <- fit_local("P", "C", ex$data, ex$families)
  reference <- glm(P ~ C, ex$data, family = poisson())
  expected_ll <- sum(dpois(ex$data$P, fitted(reference), log = TRUE))
  expect_equal(local$loglik, expected_ll, tolerance = 1e-10)
  expect_equal(local$npar, 3)
  expect_equal(local$score, -BIC(reference) / 2, tolerance = 1e-9)
  root <- fit_local("P", character(), ex$data, ex$families)
  expect_equal(root$npar, 1)
  expect_equal(root$loglik, sum(dpois(ex$data$P, mean(ex$data$P), log = TRUE)))
})

test_that("Gaussian scores include an MLE variance parameter and constants", {
  ex <- simulate_experiment("D", 500, 8)
  local <- fit_local("G", "P", ex$data, ex$families)
  ref <- lm(G ~ P, ex$data)
  sigma <- sqrt(mean(residuals(ref)^2))
  expect_equal(local$npar, 3)
  expect_equal(local$loglik, sum(dnorm(ex$data$G, fitted(ref), sigma, log = TRUE)))
  expect_equal(local$score, -BIC(ref) / 2)
  root <- fit_local("G", character(), ex$data, ex$families)
  expect_equal(root$npar, 2)
  expect_equal(root$loglik, sum(dnorm(ex$data$G, mean(ex$data$G),
                                    sqrt(mean((ex$data$G - mean(ex$data$G))^2)), log = TRUE)))
})

test_that("binary logistic uses the second factor level as success", {
  ex <- simulate_experiment("E", 600, 9)
  local <- fit_local("B", "P", ex$data, ex$families)
  ref <- glm(B ~ P, ex$data, family = binomial())
  expect_equal(local$npar, 2)
  expect_equal(local$loglik, sum(dbinom(as.integer(ex$data$B) - 1, 1,
                                      fitted(ref), log = TRUE)))
  expect_equal(local$score, -BIC(ref) / 2)
  root <- fit_local("B", character(), ex$data, ex$families)
  expect_equal(root$npar, 1)
  expect_equal(root$score, -BIC(glm(B ~ 1, ex$data, family = binomial())) / 2)
})

test_that("multinomial uses K-1 coefficient vectors and full likelihood", {
  ex <- simulate_experiment("E", 600, 10)
  local <- fit_local("C", "P", ex$data, ex$families)
  ref <- nnet::multinom(C ~ P, ex$data, trace = FALSE, Hess = TRUE,
                         maxit = 1000, reltol = 1e-12, abstol = 1e-12)
  prob <- predict(ref, type = "probs")
  expect_equal(local$npar, 4)
  expect_equal(local$loglik, sum(log(prob[cbind(seq_len(nrow(ex$data)), as.integer(ex$data$C))])),
               tolerance = 1e-8)
  expect_equal(local$score, -BIC(ref) / 2, tolerance = 1e-8)
  root <- fit_local("C", character(), ex$data, ex$families)
  expect_equal(root$npar, 2)
  counts <- table(ex$data$C)
  expect_equal(root$loglik, sum(counts * log(counts / sum(counts))), tolerance = 1e-7)
})

test_that("mixed parent designs and factor df work for every response family", {
  set.seed(28)
  d <- data.frame(G = rnorm(700), P = rpois(700, 2),
                   C = factor(sample(letters[1:4], 700, replace = TRUE)))
  d$Y <- rpois(700, exp(0.2 + 0.2 * d$G + 0.1 * d$P + 0.2 * (d$C == "b")))
  d$Z <- 0.3 + d$G + 0.2 * d$P + (d$C == "b") + rnorm(700)
  d$B <- factor(rbinom(700, 1, plogis(-0.3 + 0.3 * d$G + 0.2 * d$P)))
  d$M <- factor(sample(letters[1:3], 700, replace = TRUE))
  f <- c(G = "gaussian", P = "poisson", C = "categorical", Y = "poisson",
         Z = "gaussian", B = "categorical", M = "categorical")
  for (node in c("Y", "Z", "B", "M")) {
    local <- fit_local(node, c("G", "P", "C"), d, f)
    expect_equal(local$npar, switch(node, Y = 6, Z = 7, B = 6, M = 12))
    expect_equal(local$score, -BIC(local$model) / 2)
  }
})

test_that("network scores are sums of node scores and agree with bnlearn callback", {
  ex <- simulate_experiment("F", 400, 19)
  scores <- score_network(ex$dag, ex$data, ex$families, by_node = TRUE)
  expect_equal(score_network(ex$dag, ex$data, ex$families), sum(scores))
  ref <- bnlearn::score(ex$dag, ex$data, type = "custom-score", fun = local_score,
                        args = list(families = ex$families), by.node = TRUE)
  expect_equal(scores[names(ref)], ref, ignore_attr = TRUE)
  fit <- fit_network(ex$dag, ex$data, ex$families)
  expect_equal(fit$score, sum(scores))
  expect_equal(fit$bic, sum(vapply(fit$locals, function(x) BIC(x$model), numeric(1))))
})

test_that("AIC and log-likelihood scores match independently computed model statistics", {
  ex <- simulate_experiment("F", 400, 19)
  fit <- fit_network(ex$dag, ex$data, ex$families, score = "aic")
  aic <- vapply(fit$locals, function(x) AIC(x$model), numeric(1))
  loglik <- vapply(fit$locals, function(x) as.numeric(logLik(x$model)), numeric(1))
  expect_equal(fit$scores, -aic / 2)
  expect_equal(fit$aic, sum(aic))
  expect_equal(AIC(fit), sum(aic))
  expect_equal(BIC(fit), fit$bic)
  expect_equal(fit$loglik, sum(loglik))
  expect_equal(as.numeric(logLik(fit)), sum(loglik))
  expect_equal(score_network(ex$dag, ex$data, ex$families, by_node = TRUE,
                             score = "loglik"), loglik)
  expect_equal(bnlearn::score(ex$dag, ex$data, type = "custom-score", fun = local_score,
                             args = list(families = ex$families, score = "aic")), fit$score)
})

test_that("the chosen penalty changes the search and is saved in the learned graph", {
  n <- 200
  angle <- seq_len(n) * 2 * pi / n
  x <- cos(angle)
  z <- sin(angle)
  families <- c(X = "gaussian", Y = "gaussian")
  for (gain in c(0.5, 1.5)) {
    # Set the correlation so adding an arc gains exactly `gain` in log-likelihood.
    rho <- sqrt(-expm1(-2 * gain / n))
    data <- data.frame(X = x, Y = rho * x + sqrt(1 - rho^2) * z)
    bic <- learn_network(data, families)
    aic <- learn_network(data, families, score = "aic")
    loglik <- learn_network(data, families, score = "loglik")
    expect_equal(nrow(bnlearn::arcs(bic)), 0)
    expect_equal(nrow(bnlearn::arcs(aic)), as.integer(gain > 1))
    expect_equal(nrow(bnlearn::arcs(loglik)), 1)
    expect_identical(fit_network(aic, data, families)$criterion, "aic")
    expect_equal(score_network(loglik, data, families),
                 as.numeric(logLik(fit_network(loglik, data, families))))
  }
})
test_that("a dot names one parent in scores, graph search and predictions", {
  set.seed(17)
  d <- data.frame(. = rnorm(240), Z = rnorm(240))
  d$Y <- 0.8 * d[["."]] + 2 * d$Z + rnorm(nrow(d))
  f <- c(. = "gaussian", Z = "gaussian", Y = "gaussian")
  ref <- lm(Y ~ X, data = data.frame(Y = d$Y, X = d[["."]]))
  local <- fit_local("Y", ".", d, f)
  expect_identical(colnames(model.matrix(local$model)), c("(Intercept)", "."))
  expect_equal(local$score, -BIC(ref) / 2)
  expect_equal(local_score("Y", ".", d, list(families = f)), local$score)
  expect_equal(fit_local("Y", ".", transform(d, Z = 0), f)$score, local$score)

  edges <- matrix(c(".", "Y"), 1)
  dag <- learn_network(d, f, whitelist = edges,
                       blacklist = rbind(c("Z", "Y"), c("Y", ".")))
  fit <- fit_network(dag, d, f)
  expect_identical(fit$locals$Y$parents, ".")
  expect_equal(conditional_parameters(fit, "Y", data.frame(. = c(-1, 1)))$mean,
               predict(ref, data.frame(X = c(-1, 1))))
  expect_equal(fit_local(".", "Z", d, f)$npar, 3)
  # Older stored fits could have expanded the dot at fit time.
  fit$locals$Y$model <- lm(Y ~ ., d)
  expect_error(conditional_parameters(fit, "Y", d), "undeclared predictors.*Refit")
})

test_that("categorical fits use a factor named dot as a literal predictor", {
  set.seed(93)
  n <- 240
  d <- data.frame(. = factor(rep(letters[1:3], length.out = n)), Z = rnorm(n),
                  B = factor(rbinom(n, 1, 0.4)), M = factor(sample(LETTERS[1:3], n, TRUE)))
  f <- c(. = "categorical", Z = "gaussian", B = "categorical", M = "categorical")
  dag <- bnlearn::empty.graph(names(d))
  dag <- bnlearn::set.arc(bnlearn::set.arc(dag, ".", "B"), ".", "M")
  fit <- fit_network(dag, d, f)
  ref <- d
  names(ref)[1] <- "group"
  names(f)[1] <- "group"
  for (node in c("B", "M")) {
    expect_equal(fit$locals[[node]]$score, fit_local(node, "group", ref, f)$score)
    probs <- conditional_parameters(fit, node, d[1:3, ".", drop = FALSE])$probabilities
    expect_equal(dim(probs), c(3L, nlevels(d[[node]])))
    expect_equal(unname(rowSums(probs)), rep(1, 3))
  }
})
