library(mixedbn)

example <- simulate_experiment("F", n = 1000, seed = 42)
families <- c(C = "categorical", G = "gaussian", P = "poisson",
              H = "gaussian", Q = "poisson", B = "categorical")
dag <- learn_network(example$data, families)
bnlearn::arcs(dag)
bnlearn::amat(dag)
attr(dag, "mixedbn_diagnostics")

fit <- fit_network(dag, example$data, families)
print(fit)
coef(fit)
fit$scores
fit$bic
conditional_parameters(fit, "P", example$data[1:5, , drop = FALSE])
plot(fit)

# Full comparisons and true-DAG parameter estimates for all seven experiments:
small_study <- run_experiments(sizes = c(200, 1000), seeds = 11)
small_study$summary
small_study$runs$F_1000_11$comparison
small_study$runs$F_1000_11$parameters
small_study$binomial_evaluation

# Direct bnlearn integration (use double storage for numeric columns):
direct <- bnlearn::hc(example$data, score = "custom-score", fun = local_score,
                       args = list(families = families))
score_network(direct, example$data, families)
