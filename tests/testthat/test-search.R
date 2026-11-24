test_that("hc accepts every required directed family relationship", {
  cases <- list(A = c("P", "Q"), B = c("G", "P"), C = c("C", "P"),
                D = c("P", "G"), E = c("P", "B"))
  for (experiment in names(cases)) {
    ex <- simulate_experiment(experiment, 400, 42)
    edge <- matrix(cases[[experiment]], nrow = 1, dimnames = list(NULL, c("from", "to")))
    dag <- learn_network(ex$data, ex$families, whitelist = edge)
    expect_s3_class(dag, "bn")
    expect_true(bnlearn::amat(dag)[edge[1, 1], edge[1, 2]] == 1)
    expect_true(is.finite(score_network(dag, ex$data, ex$families)))
  }
  ex <- simulate_experiment("E", 400, 43)
  dag <- learn_network(ex$data, ex$families, whitelist = matrix(c("P", "C"), 1))
  expect_equal(bnlearn::amat(dag)["P", "C"], 1)
})

test_that("unconstrained hc and direct custom callback genuinely run", {
  ex <- simulate_experiment("B", 1000, 33)
  direct <- bnlearn::hc(ex$data, score = "custom-score", fun = local_score,
                         args = list(families = ex$families))
  dag <- learn_network(ex$data, ex$families)
  expect_equal(bnlearn::amat(dag), bnlearn::amat(direct))
  expect_equal(bnlearn::amat(dag)["G", "P"], 1)
  expect_null(dag$learning$illegal)
  dag2 <- learn_network(ex$data, ex$families, optimized = FALSE)
  expect_equal(bnlearn::amat(dag2), bnlearn::amat(dag))
  blocked <- learn_network(ex$data, ex$families, blacklist = matrix(c("G", "P"), 1))
  expect_equal(bnlearn::amat(blocked)["G", "P"], 0)
})

test_that("hc permits simultaneous numeric and categorical parents", {
  ex <- simulate_experiment("F", 600, 44)
  dag <- learn_network(ex$data, ex$families, whitelist = bnlearn::arcs(ex$dag))
  expect_true(all(c("C", "G") %in% bnlearn::parents(dag, "P")))
  expect_true(all(c("G", "P") %in% bnlearn::parents(dag, "B")))
  expect_s3_class(fit_network(dag, ex$data, ex$families), "mixedbn_fit")
})

test_that("reversed edges are reported as missing plus additional arcs", {
  truth <- bnlearn::model2network("[A][B|A][C|B]")
  learned <- bnlearn::model2network("[B][A|B][C]")
  cmp <- compare_networks(truth, learned)
  expect_equal(nrow(cmp$correct), 0)
  expect_equal(nrow(cmp$missing), 2)
  expect_equal(nrow(cmp$extra), 1)
  expect_equal(nrow(cmp$reversed), 1)
  expect_equal(cmp$directed_errors, 3)
  expect_equal(cmp$skeleton_errors, 1)
})

test_that("graph comparisons preserve node names and align node order", {
  nodes <- c("shots on target", "goal-count", "home team")
  truth <- bnlearn::set.arc(bnlearn::empty.graph(nodes), nodes[1], nodes[2])
  learned <- bnlearn::set.arc(bnlearn::empty.graph(rev(nodes)), nodes[2], nodes[1])

  cmp <- compare_networks(truth, learned)
  expect_identical(dimnames(cmp$learned_adjacency), dimnames(cmp$true_adjacency))
  expect_equal(unname(cmp$reversed), matrix(nodes[1:2], nrow = 1))
  expect_equal(cmp$directed_errors, 2)
  expect_equal(cmp$skeleton_errors, 0)
})
