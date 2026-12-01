# A positive response conditional on a continuous predictor.
library(mixedbn)
sample_gamma <- simulate_experiment("H", n = 500, seed = 11)
gamma_fit <- fit_network(sample_gamma$dag, sample_gamma$data, sample_gamma$families)
gamma_parameters <- conditional_parameters(gamma_fit, "G", data.frame(X = c(-1, 0, 1)))
print(data.frame(X = c(-1, 0, 1), mean = gamma_parameters$mean,
                 shape = gamma_parameters$shape, scale = gamma_parameters$scale))
