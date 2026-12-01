# The fixed samples have a numeric X and two groups of equal size.
# The means below are the MLEs at X = 0 and X = 1, in that order.
gamma_case <- list(
  family = "gamma",
  data = data.frame(X = rep(c(0, 1), each = 4), Y = c(1, 2, 2, 3, 2, 4, 4, 6)),
  root = list(mu = c(3, 3), shape = 3.98130666596549, ll = -13.90099578624590),
  child = list(mu = c(2, 4), shape = 7.11465924997655, ll = -11.43244265233765)
)

beta_case <- list(
  family = "beta",
  data = data.frame(X = rep(c(0, 1), each = 4),
                    Y = c(.1, .2, .3, .4, .9, .8, .7, .6)),
  root = list(mu = c(.5, .5), precision = 2.78111420289884, ll = .264917559374666),
  child = list(mu = c(.249053506146447, .750946493853553),
               precision = 13.5586829654382, ll = 6.40196488924515)
)

check_predictions <- function(case, ref, prediction, mu) {
  expected <- if (case$family == "gamma") {
    list(mean = mu, shape = ref$shape, scale = mu / ref$shape)
  } else {
    list(mean = mu, precision = ref$precision, shape1 = mu * ref$precision,
         shape2 = (1 - mu) * ref$precision)
  }
  expect_setequal(names(prediction), c("family", names(expected)))
  expect_identical(prediction$family, case$family)
  for (field in names(expected)) {
    expect_equal(unname(prediction[[field]]), expected[[field]], tolerance = 1e-6)
  }
}

check_node_fit <- function(case, parent) {
  data <- case$data
  families <- c(X = "gaussian", Y = case$family)
  dag <- bnlearn::empty.graph(names(data))
  if (parent) dag <- bnlearn::set.arc(dag, "X", "Y")
  fit <- fit_network(dag, data, families)
  local <- fit$locals$Y
  ref <- if (parent) case$child else case$root
  d <- if (parent) 3L else 2L
  expect_equal(local$npar, d)
  expect_equal(local$loglik, ref$ll, tolerance = 1e-6)
  expect_equal(local$score, ref$ll - d * log(nrow(data)) / 2, tolerance = 1e-6)
  expect_equal(local$aic, 2 * (d - ref$ll), tolerance = 1e-6)
  check_predictions(case, ref, conditional_parameters(fit, "Y"), ref$mu[data$X + 1])

  # Interpolate at X = 1/4 on the link scale, also off the Beta symmetry point.
  weights <- c(.75, .25)
  interior <- if (case$family == "gamma") exp(sum(weights * log(ref$mu))) else
    plogis(sum(weights * qlogis(ref$mu)))
  x <- c(1, .25, 0)
  expected_mu <- c(ref$mu[2], interior, ref$mu[1])
  for (rows in list(1L, seq_along(x), integer())) {
    newdata <- if (parent) data.frame(X = x[rows]) else data.frame(row.names = seq_along(rows))
    check_predictions(case, ref, conditional_parameters(fit, "Y", newdata), expected_mu[rows])
  }
}

check_support <- function(case, inside, outside) {
  families <- c(Y = case$family)
  data <- data.frame(Y = inside)
  original <- unserialize(serialize(data, NULL))
  expect_equal(node_families(families, data), families)
  expect_identical(data, original)
  for (value in outside) {
    invalid <- data
    invalid$Y[1] <- value
    expect_error(node_families(families, invalid), paste0("Invalid ", case$family, " data for node 'Y'"))
  }
}
