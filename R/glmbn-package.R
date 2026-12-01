#' Learning additive Bayesian networks with mixed node families
#'
#' Declare a family for each column with [node_families()]. Supported families
#' are Poisson, grouped binomial, Gaussian, Gamma, Beta and categorical.
#' A Poisson parent can supply the number of binomial trials in each row.
#' Gamma models positive continuous measurements. Beta models continuous
#' fractions strictly between zero and one.
#'
#' Use [learn_network()] to search for a graph with `bnlearn` using BIC, AIC
#' or log-likelihood. Use [fit_network()] to estimate its local models and
#' [conditional_parameters()] to predict from observed parent values.
#' @examples
#' ex <- simulate_experiment("J", n = 200, seed = 11)
#' fit <- fit_network(ex$dag, ex$data, ex$families)
#' conditional_parameters(fit, "G", data.frame(X = 0, B = c(0.25, 0.75)))
#' @importFrom stats coef logLik runif setNames
#' @importFrom graphics plot
#' @keywords internal
"_PACKAGE"
