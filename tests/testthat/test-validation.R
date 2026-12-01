test_that("families are explicit and input support is enforced", {
  d <- data.frame(P = c(0, 1, 2), G = c(0.2, -1, 0.4), C = factor(c("a", "b", "a")))
  f <- c(C = "categorical", P = "poisson", G = "gaussian")
  expect_named(node_families(f, d), names(d))
  expect_error(node_families(NULL, d), "name every")
  expect_error(node_families(c(P = "poisson"), d), "name every")
  expect_error(node_families(c(P = "unknown", G = "gaussian", C = "categorical"), d), "Supported")
  for (bad in list(c(0, 1.2, 2), c(-1, 1, 2), c(NA, 1, 2), c(Inf, 1, 2))) {
    dd <- d; dd$P <- bad
    expect_error(node_families(f, dd), "Invalid poisson")
  }
  for (bad in list(c("a", "b", "a"), ordered(d$C),
                  factor(d$C, levels = c("a", "b", "unused")))) {
    dd <- d; dd$C <- bad
    expect_error(node_families(f, dd), "Invalid categorical")
  }
  dd <- d; dd$G[1] <- NA
  expect_error(node_families(f, dd), "Invalid gaussian")
  # Integer-valued numbers are still Gaussian when explicitly declared so.
  expect_equal(node_families(c(P = "gaussian", G = "gaussian", C = "categorical"), d)[[1]],
               "gaussian")
  expect_error(mixedbn_control(maxit = 1.5), "integer")
  expect_error(mixedbn_control(epsilon = 0), "positive")
})

test_that("invalid parent and graph specifications fail clearly", {
  ex <- simulate_experiment("B", 80, 1)
  expect_error(fit_local("P", "P", ex$data, ex$families), "distinct parents")
  expect_error(fit_local("P", c("G", "G"), ex$data, ex$families), "distinct parents")
  expect_error(fit_local("P", "unknown", ex$data, ex$families), "distinct parents")
  expect_error(score_network(bnlearn::empty.graph(c("X", "P")), ex$data, ex$families), "exactly")
  partial <- bnlearn::set.edge(bnlearn::empty.graph(names(ex$data)), "G", "P")
  expect_error(fit_network(partial, ex$data, ex$families), "fully directed")
  expect_error(local_score("P", "G", ex$data, list()), "explicit families")
  expect_error(learn_network(ex$data, ex$families, score = "bde"), "should be one of")
})
