# A continuous fraction strictly between zero and one.
library(mixedbn)
sample_beta <- simulate_experiment("I", n = 500, seed = 11)
beta_fit <- fit_network(sample_beta$dag, sample_beta$data, sample_beta$families)
beta_parameters <- conditional_parameters(beta_fit, "B", data.frame(X = c(-1, 0, 1)))
print(data.frame(X = c(-1, 0, 1), mean = beta_parameters$mean,
                 precision = beta_parameters$precision, shape1 = beta_parameters$shape1,
                 shape2 = beta_parameters$shape2))
