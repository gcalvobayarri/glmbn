test_that("rank deficiency and zero Gaussian variance are rejected", {
  d <- data.frame(X = 1:40, Z = 1:40, Y = rep(c(1, 2), 20))
  f <- c(X = "gaussian", Z = "gaussian", Y = "poisson")
  expect_error(fit_local("Y", c("X", "Z"), d, f), "Rank-deficient",
               class = "mixedbn_fit_error")
  expect_error(fit_local("Z", "X", d, f), "variance")
  d$X <- 1
  expect_error(fit_local("X", character(), d, f), "variance")
})

test_that("binary complete and quasi-complete separation are detected", {
  for (d in list(
    data.frame(X = rep(0:3, each = 20), B = factor(rep(c(0, 0, 1, 1), each = 20))),
    data.frame(X = c(rep(-1, 20), rep(0, 40), rep(1, 20)),
                 B = factor(c(rep(0, 20), rep(0:1, 20), rep(1, 20)))))) {
    expect_error(fit_local("B", "X", d, c(X = "gaussian", B = "categorical")),
                 "separation", class = "mixedbn_fit_error")
  }
})

test_that("multinomial complete and quasi separation are detected", {
  d <- data.frame(X = rep(-1:1, each = 40), C = factor(rep(letters[1:3], each = 40)))
  expect_error(fit_local("C", "X", d, c(X = "gaussian", C = "categorical")), "separation")
  d <- data.frame(X = c(rep(-1, 30), rep(0, 90), rep(1, 30)),
                   C = factor(c(rep("a", 30), rep(letters[1:3], 30), rep("c", 30))))
  expect_error(fit_local("C", "X", d, c(X = "gaussian", C = "categorical")), "separation")
})

test_that("Poisson boundary MLEs and forced nonconvergence are detected", {
  d <- data.frame(X = rep(0:1, each = 30), P = rep(0:1, each = 30))
  f <- c(X = "gaussian", P = "poisson")
  expect_error(fit_local("P", "X", d, f), "Poisson separation")
  d$P <- 0
  expect_error(fit_local("P", character(), d, f), "Poisson separation")
  expect_error(learn_network(d, f), "Poisson separation")
  ex <- simulate_experiment("E", 300, 5)
  expect_error(fit_local("B", "P", ex$data, ex$families, mixedbn_control(maxit = 1)),
               "converge|warning")
  expect_error(fit_local("C", "P", ex$data, ex$families, mixedbn_control(maxit = 1)),
               "converge|warning")
  ex <- simulate_experiment("B", 300, 5)
  expect_error(fit_local("P", "G", ex$data, ex$families, mixedbn_control(maxit = 1)),
               "converge|warning")
})

test_that("rejected candidates stay visible and hc returns a finite valid DAG", {
  d <- data.frame(P = rep(0:3, each = 30), B = factor(rep(c(0, 0, 1, 1), each = 30)))
  f <- c(P = "poisson", B = "categorical")
  expect_error(local_score("B", "P", d, list(families = f)), "separation")
  expect_warning(value <- local_score("B", "P", d, list(families = f, failure = "reject")),
                 "separation")
  expect_equal(value, -Inf)
  expect_warning(dag <- learn_network(d, f), "Rejected")
  expect_true(is.finite(score_network(dag, d, f)))
  expect_true(any(grepl("separation", attr(dag, "mixedbn_diagnostics")$reason)))
  expect_equal(bnlearn::amat(dag)["P", "B"], 0)
  expect_error(learn_network(d, f, whitelist = matrix(c("P", "B"), 1)), "separation")
  # Nonidentifiable candidate parent sets must not break cached deltas.
  set.seed(8)
  d <- data.frame(X = rnorm(100), Z = 0, Y = 0)
  d$Z <- d$X
  d$Y <- rpois(100, exp(0.3 + d$X))
  expect_warning(dag <- learn_network(d, c(X = "gaussian", Z = "gaussian", Y = "poisson")),
                 "Rejected")
  expect_true(is.finite(score_network(dag, d, c(X = "gaussian", Z = "gaussian", Y = "poisson"))))
})

test_that("invalid specifications are never converted into statistical rejections", {
  d <- data.frame(P = c(1, 2, -1))
  expect_error(local_score("P", character(), d,
                            list(families = c(P = "poisson"), failure = "reject")), "Invalid")
})
test_that("unexpected errors propagate in search rejection mode", {
  ex <- simulate_experiment("C", 120, 5)
  diagnostics <- new.env(parent = emptyenv())
  old <- options(contrasts = c("mixedbn_missing_contrast", "contr.poly"))
  on.exit(options(old), add = TRUE)
  err <- tryCatch(local_score("P", "C", ex$data, list(families = ex$families,
                  failure = "reject", diagnostics = diagnostics)), error = identity)
  expect_s3_class(err, "error")
  expect_false(inherits(err, "mixedbn_fit_error"))
  expect_length(ls(diagnostics), 0L)
  expect_error(learn_network(ex$data, ex$families), "mixedbn_missing_contrast")
})
