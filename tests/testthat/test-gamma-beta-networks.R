test_that("unconstrained mixed-family searches fit, score and predict in both directions", {
  set.seed(97)
  n <- 320
  g <- rgamma(n, 2, rate = 1.5)
  mu <- plogis(-1 + .7 * g)
  forward <- data.frame(G = g, B = rbeta(n, 20 * mu, 20 * (1 - mu)))
  b <- rbeta(n, 1.4, 2.3)
  reverse <- data.frame(G = rgamma(n, 6, scale = exp(-.6 + 3 * b) / 6), B = b)
  families <- c(G = "gamma", B = "beta")

  for (child in c("B", "G")) {
    data <- if (child == "B") forward else reverse
    parent <- setdiff(names(data), child)
    dag <- learn_network(data, families)
    expect_identical(bnlearn::parents(dag, child), parent)
    expect_equal(nrow(attr(dag, "mixedbn_diagnostics")), 0L)
    for (criterion in c("bic", "aic", "loglik")) {
      fit <- fit_network(dag, data, families, score = criterion)
      local <- score_network(dag, data, families, by_node = TRUE, score = criterion)
      expect_equal(fit$scores, local)
      expect_equal(score_network(dag, data, families, score = criterion), sum(local))
      expect_equal(fit$score, sum(local))
    }
    expect_equal(attr(logLik(fit), "df"), 5L)
    newdata <- data[c(7, 2), parent, drop = FALSE]
    coefficients <- coef(fit)[[child]]
    eta <- coefficients[1] + coefficients[2] * newdata[[parent]]
    expected <- if (child == "B") plogis(eta) else exp(eta)
    p <- conditional_parameters(fit, child, newdata)
    expect_equal(unname(p$mean), unname(expected))
    newdata[1, parent] <- if (parent == "B") 1 else 0
    expect_error(conditional_parameters(fit, child, newdata), "outside.*support")

    # A literal dot factor and a continuous parent also enter the same conditional.
    data[["."]] <- factor(rep(c("low", "high"), length.out = n))
    data$N <- rpois(n, 2)
    data$Y <- rbinom(n, data$N, plogis(-1 + .2 * data$G + data$B))
    mixed <- c(families, "." = "categorical", N = "poisson", Y = "binomial")
    graph <- bnlearn::empty.graph(names(data))
    for (node in c(parent, ".")) graph <- bnlearn::set.arc(graph, node, child)
    for (node in c("G", "B", ".", "N")) graph <- bnlearn::set.arc(graph, node, "Y")
    fit <- fit_network(graph, data, mixed, trials = list(Y = "N"))
    model <- fit$locals[[child]]$model
    expect_identical(model$xlevels[["."]], levels(data[["."]]))
    expect_setequal(all.vars(delete.response(terms(model))), c(parent, "."))
    expect_identical(rownames(model.frame(model)), rownames(data))
    held <- data[c(3, 8), c(parent, "."), drop = FALSE]
    held[["."]] <- factor(held[["."]], levels = rev(levels(data[["."]])))
    expect_equal(unname(conditional_parameters(fit, child, held)$mean),
                 unname(conditional_parameters(fit, child)$mean[c(3, 8)]))
    empty <- conditional_parameters(fit, child, data[FALSE, c(parent, "."), drop = FALSE])
    expect_length(empty$mean, 0L)
    trial_rows <- match(c(0, 2), data$N)
    pred <- conditional_parameters(fit, "Y", data[trial_rows, c("N", "G", "B", ".")])
    expect_equal(unname(pred$mean), c(0, 2) * unname(pred$prob))
    expect_error(node_families(mixed, data, list(Y = parent)), "Poisson node")
    data$copy <- data[[parent]]
    expect_error(fit_local(child, c(parent, "copy"), data, c(mixed, copy = unname(mixed[parent])),
                           trials = list(Y = "N")), "Rank-deficient", class = "mixedbn_fit_error")
  }
})

test_that("unexpected configuration errors propagate during Gamma and Beta scoring", {
  old <- options(contrasts = c("mixedbn_missing_contrast", "contr.poly"))
  on.exit(options(old), add = TRUE)
  data <- data.frame(C = factor(rep(c("a", "b"), 10)), Y = seq(.1, .9, length.out = 20))
  for (family in c("gamma", "beta")) {
    families <- c(C = "categorical", Y = family)
    diagnostics <- new.env(parent = emptyenv())
    err <- tryCatch(local_score("Y", "C", data, list(families = families, failure = "reject",
                                                    diagnostics = diagnostics)), error = identity)
    expect_s3_class(err, "error")
    expect_match(conditionMessage(err), "mixedbn_missing_contrast")
    expect_false(inherits(err, "mixedbn_fit_error"))
    expect_length(ls(diagnostics), 0L)
    expect_error(learn_network(data, families), "mixedbn_missing_contrast")
  }
})

test_that("search records the specific Gamma or Beta direction ruled out by a perfect fit", {
  f <- c(G = "gamma", B = "beta")
  for (child in names(f)) {
    g <- seq(.1, 2, length.out = 90)
    b <- seq(.1, .9, length.out = 90)
    if (child == "G") g <- exp(.3 + .7 * b) else b <- plogis(-.4 + .7 * g)
    data <- data.frame(G = g, B = b)
    parent <- setdiff(names(f), child)
    expect_warning(dag <- learn_network(data, f), "Rejected")
    diagnostics <- attr(dag, "mixedbn_diagnostics")
    expect_true(any(diagnostics$node == child & diagnostics$parents == parent &
                    grepl("perfect fit", diagnostics$reason)))
    expect_equal(bnlearn::amat(dag)[parent, child], 0)
    expect_true(is.finite(score_network(dag, data, f)))
  }
})

test_that("a plotting key identifies both continuous families on learned and fitted graphs", {
  set.seed(37)
  data <- data.frame(G = rgamma(80, 3), B = rbeta(80, 3, 5))
  families <- c(G = "gamma", B = "beta")
  dag <- learn_network(data, families)
  draw <- function(object, file) {
    grDevices::postscript(file)
    on.exit(grDevices::dev.off())
    if (inherits(object, "bn")) plot_network(object) else plot(object)
  }
  file <- tempfile(fileext = ".ps")
  on.exit(unlink(file), add = TRUE)
  for (object in list(dag, fit_network(dag, data, families))) {
    xy <- draw(object, file)
    expect_setequal(rownames(xy), names(data))
    lines <- readLines(file)
    expect_true(any(grepl("(gamma)", lines, fixed = TRUE)))
    expect_true(any(grepl("(beta)", lines, fixed = TRUE)))
    expect_false(any(grepl("(gaussian)", lines, fixed = TRUE)))
  }
})
