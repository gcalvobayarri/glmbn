# glmbn

`glmbn` learns additive Bayesian networks in R with Poisson, grouped binomial,
Gaussian, Gamma, Beta and categorical nodes. It uses `bnlearn::hc()` to learn
the graph using BIC, AIC or log-likelihood.

A Poisson parent can supply **the number of binomial trials in each row**.
In the football example, three shots allow zero to three goals, and zero shots
imply zero goals. Shots can also influence the probability of scoring per shot.
[Football example](inst/examples/futbol.R)

## Install and try glmbn

Run this in R 4.4 or later to install the development version from GitHub's
`main` branch and print the expected goals and assists for four match scenarios.

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("gcalvobayarri/glmbn", upgrade = "never")
library(glmbn)

source(system.file("examples", "futbol.R", package = "glmbn", mustWork = TRUE))
```

R installs the required dependencies. Use `packageVersion("glmbn")` to check
your installation and `?glmbn` to open the package overview. The same
`source()` command also works with `"gamma.R"` for a positive measurement,
`"beta.R"` for a continuous fraction, or `"quick-start.R"` for a mixed network.

To reproduce the first tested `glmbn` revision with Gamma and Beta, use
`remotes::install_github("gcalvobayarri/glmbn@89c7992a2e155d56a7ee63275636998d74971465", upgrade = "never")`.
[Checks for that revision](https://github.com/gcalvobayarri/glmbn/actions/runs/46652195659)

The package was named `mixedbn` through [release v0.4.0](https://github.com/gcalvobayarri/glmbn/releases/tag/v0.4.0).
When updating a script, use `library(glmbn)` or replace `mixedbn::` with
`glmbn::`. Previously saved networks and fits from that release can be used
with `glmbn`. The control constructor is now `glmbn_control()`, with
`mixedbn_control()` retained as an alias.

## Use

```r
library(glmbn)

ex <- simulate_experiment("F", n = 1000, seed = 42)
families <- c(C = "categorical", G = "gaussian", P = "poisson",
              H = "gaussian", Q = "poisson", B = "categorical")
node_families(families, ex$data)   # validate declarations and observed support

dag <- learn_network(ex$data, families)  # returns an ordinary bn object
bnlearn::arcs(dag)
bnlearn::amat(dag)
attr(dag, "glmbn_diagnostics")

fit <- fit_network(dag, ex$data, families)
fit$dag                         # the learned bn structure
coef(fit)                       # coefficients, grouped by node
fit$locals$P$model              # standard glm/lm/multinom object
fit$locals$P$npar
fit$scores                      # per-node -BIC/2
fit$score                       # sum of local -BIC/2 scores
fit$bic                         # conventional BIC: lower is better
fit$aic                         # conventional AIC: lower is better
fit$loglik                      # full log-likelihood: higher is better
conditional_parameters(fit, "P", ex$data[1:5, , drop = FALSE])
plot(fit)                       # base graphics; no Graphviz installation needed

# Score an existing DAG, e.g. the true simulation DAG:
score_network(ex$dag, ex$data, families, by_node = TRUE)
compare_networks(ex$dag, dag)

# User constraints and bnlearn search options:
dag2 <- learn_network(ex$data, families,
  whitelist = matrix(c("G", "P"), nrow = 1),
  blacklist = matrix(c("B", "G"), nrow = 1), restart = 2, maxp = 3)
```

Input is a complete data frame with at least two observations. Counts are
numeric, finite, nonnegative integers; Gaussian data are finite numeric;
categorical data are **unordered factors**, with at least two declared levels,
all observed. Numeric 0/1 values do not automatically become categorical or
Bernoulli responses. Missing data, ordered factors and unused levels are rejected
explicitly. The wrapper converts integer storage to doubles because bnlearn's
input checks reject integer columns before invoking the custom score.

## Binomial nodes with Poisson trial counts

Declare a binomial column as the **number of successes** and specify its number
of trials with `trials`. This can be a fixed positive integer or the name of a
Poisson node. In the second case, the value in each row sets that row's size and
the search includes the required arrow from the Poisson node to the binomial
node. Successes must be integers between zero and the trial count, inclusive.

```r
set.seed(28)
d <- data.frame(N = rpois(800, 4), X = rnorm(800))
d$Y <- rbinom(nrow(d), size = d$N, prob = plogis(-0.5 + d$X))
f <- c(N = "poisson", X = "gaussian", Y = "binomial")

dag <- learn_network(d, f, trials = list(Y = "N"))
bnlearn::arcs(dag)   # N -> Y is required
fit <- fit_network(dag, d, f)  # the learned DAG retains the trial definitions
conditional_parameters(fit, "Y", data.frame(N = c(0, 4), X = c(0, 0)))
```

With `trials = list(Y = "N")`, `N` supplies the size only. With
`trials = list(Y = list(size = "N", predictor = TRUE))`, `N` also gets a
coefficient in the logit of the success probability. Other Poisson nodes can
enter the predictor through ordinary arcs. For a binomial node with a fixed
size of ten in every row, use `trials = list(Y = 10)`. A graph constructed by hand
must include any required trial arcs and receive `trials` when fitted or scored.

`conditional_parameters()` returns `size`, `prob` (per-trial success
probability) and `mean` (expected success count, `size * prob`). A row with size
zero has zero successes and contributes zero to the binomial log-likelihood.

See the [football example](inst/examples/futbol.R) for two binomial nodes in one
network. Shots supply the trials for goals and also enter their logit predictor.
Passes supply the trials for assists.

## Conditional models and scores

Use a Gamma response for a positive continuous measurement. Use a Beta
response for a continuous fraction observed strictly between zero and one.
If a fraction comes from successes out of a known number of trials, keep
both counts and use a grouped binomial node. For example, 1/2 and 10/20 have
the same fraction but different binomial likelihoods.

Run the installed Gamma and Beta examples in R.

```r
source(system.file("examples", "gamma.R", package = "glmbn", mustWork = TRUE))
source(system.file("examples", "beta.R", package = "glmbn", mustWork = TRUE))
```

The [Gamma and Beta study](results/gamma-beta/REPORT.md) compares learned and
intercept-only predictions and includes a variable-precision sensitivity analysis.

| Declared family | Conditional model | Number of free parameters |
| --- | --- | --- |
| `poisson` | `glm(..., family = poisson(link = "log"))` | q |
| `binomial` | `glm(cbind(successes, failures) ~ ..., family = binomial("logit"))` | q |
| `gaussian` | `lm(...)`, one common conditional variance | q + 1 |
| `gamma` | Log-linked mean and one common maximum-likelihood shape | q + 1 |
| `beta` | Logit-linked mean and one common maximum-likelihood precision | q + 1 |
| `categorical`, 2 levels | `glm(..., family = binomial(link = "logit"))` | q |
| `categorical`, K > 2 levels | `nnet::multinom(..., decay = 0)` | (K - 1) q |

Here q is the number of columns of the full-rank additive design matrix,
including the intercept. A factor with L levels contributes L-1 columns with
standard full-rank contrasts. Fits respect R's contrast settings; the built-in
simulations use treatment contrasts for reproducible true coefficients. The
first response level is the multinomial reference; the second level is the
binary logistic success. A root uses an intercept-only model. The reported
Gaussian standard deviation is the maximum-likelihood estimate `sqrt(RSS/n)`.

For every local model, let `ll` be the full maximized log-likelihood,
`d` the number of free parameters, and `n` the number of data rows.

| `score` | Local score (higher is better) |
| --- | --- |
| `"bic"` (default) | `ll - d * log(n) / 2`, or `-BIC/2` |
| `"aic"` | `ll - d`, or `-AIC/2` |
| `"loglik"` | `ll`, without a complexity penalty |

The score scales follow [bnlearn's convention](https://www.bnlearn.com/documentation/man/score.html).
Use `score` to choose how to learn a graph, or to rescore an existing graph.
`score_network()` and `fit_network()` default to the criterion used to learn
the graph, or BIC if it has no saved criterion. `fit$score` and `fit$scores`
use that scale. `AIC(fit)`, `BIC(fit)` and `logLik(fit)` report the conventional
statistics for the fitted graph, regardless of the search criterion.

```r
dag_aic <- learn_network(ex$data, ex$families, score = "aic")
fit_aic <- fit_network(dag_aic, ex$data, ex$families)
score_network(dag_aic, ex$data, ex$families, score = "loglik", by_node = TRUE)
AIC(fit_aic)
```

We use `stats::logLik()` with all likelihood constants, check its degrees of
freedom against the explicit design count, and use the same rows for every fit.
Tests independently evaluate the likelihoods and compare the scores against
the fitted models' reference statistics. Total score is the sum
over nodes. Larger scores are better. Full likelihoods define a coherent joint
criterion across candidate DAGs **with the same explicit family assignments**
and the same measurement units and trial definitions. For binomial models, `n`
counts all data rows, including rows with zero trials. R's `BIC(glm_fit)` can
use a different row count when the fit contains zero weights. This does not license comparing a density and
a probability mass to choose a response's family, or changing units between
candidate graphs.

## Integration with bnlearn

The `abn` package also fits additive networks with mixed node families and
supports maximum-likelihood estimation and information criteria. Here the
grouped binomial trial count can come from a Poisson node in the graph.
`glmbn` implements this through a custom score for `bnlearn` and records
which candidate fits fail its estimability checks. [abn model fitting](https://r-bayesian-networks.org/reference/fitAbn.html)
and [abn score cache](https://r-bayesian-networks.org/reference/buildScoreCache.html).

`learn_network()` calls the installed `bnlearn::hc()` with
`score = "custom-score"`, `fun = local_score` and arguments including the
families and selected criterion.
It does not modify bnlearn and does not use `bn.fit()`. Direct use also works:

```r
# Numeric columns must use double storage when calling bnlearn directly.
dag <- bnlearn::hc(ex$data, score = "custom-score", fun = local_score,
                  args = list(families = families))
bnlearn::score(dag, ex$data, type = "custom-score", fun = local_score,
               args = list(families = families), by.node = TRUE)
```

The official [custom score example](https://www.bnlearn.com/examples/custom-score/)
documents the `function(node, parents, data, args)` interface and explicitly
demonstrates additive GLM networks with unrestricted arc types. The built-in
conditional Gaussian family disallows continuous parents of discrete nodes;
these additive conditionals define a different mixed network model. The
[score reference](https://www.bnlearn.com/documentation/man/score.html) and
[hill-climbing reference](https://www.bnlearn.com/documentation/man/hc.html)
describe the callback and search settings. These integration claims are also
checked against the installed bnlearn version by the package tests.

## Invalid fits and numerical policy

See [the full policy](inst/doc/estimation-policy.md). In brief:

- Direct fitting/scoring stops with a `glmbn_fit_error` for rank deficiency,
  Gaussian zero-variance fits, Poisson boundary fits, complete/quasi-complete
  categorical separation, convergence failures, nonfinite estimates or unusable
  information matrices. Estimation warnings are failures rather than ignored.
- Separation is checked by a bounded linear program, for binary and multinomial
  logistic models and for the zero-count recession directions of Poisson models.
- Search assigns such candidates `-Inf`, emits an aggregate warning and records
  every rejected local parent set in `attr(dag, "glmbn_diagnostics")`. Invalid
  data, invalid declarations and unexpected errors stop the search. The effective initial network and
  the returned network must have finite scores.
- If separation excludes a categorical response given a numeric parent, the
  reverse direction may remain estimable and win. Inspect the rejection table
  when interpreting an individual arrow.
- `-Inf` means excluded from the domain of regular, successfully fitted
  models. It is not a fabricated finite likelihood or a claim about the
  likelihood supremum of a separated model. Numerical failure can exclude a
  theoretically estimable graph; diagnostics and controls make that visible.

A Poisson node assumes equal conditional mean and variance given its parents.
When the conditional variance is larger, adding a parent can look more
attractive under the Poisson score, including for an unrelated predictor.
Excess zeros or an incorrect mean relationship can also affect orientation.

**Upgrading from 0.3.0.** If a data column was named exactly `.`, rerun
structure learning and refit saved models. Earlier formulas could include
other columns whenever that node was used as a predictor.

## Tests and experiments

From the project root, the bootstrap script installs development dependencies
into `.local-library` and adds it to the session's library paths.

```r
source("scripts/bootstrap.R")
source("scripts/check.R")
```

GitHub Actions runs `R CMD check` on Windows, macOS and Linux, including
Linux with R 4.4. The tests execute all four installed example scripts.
[Current checks on main](https://github.com/gcalvobayarri/glmbn/actions/workflows/R-CMD-check.yaml?query=branch%3Amain)
· [Historical validation of mixedbn 0.4.0](results/VALIDATION.md)

After bootstrap, run `source("scripts/run-experiments.R")` from the project
root to reproduce scenarios A through G. For the 240 Gamma and Beta searches
in H through K, run `source("scripts/run-gamma-beta-study.R")`.
[Gamma and Beta study protocol](results/gamma-beta/PROTOCOL.md)

The A–G runner executes **63 searches** across seven experiments, three training
sizes (200, 1,000, 5,000) and three seeds (11, 29, 47), with two random restarts.
Within a seed, smaller training samples are prefixes of the largest one.
A–F start with an empty graph. G starts with its required trial arc. For a
smaller interactive run, use the following in R.

```r
study <- run_experiments(sizes = c(200, 1000), seeds = 11)
study$summary
study$binomial_evaluation         # optional arcs and held-out prediction in G
study$runs$F_1000_11$comparison   # adjacency matrices and detailed arc differences
study$runs$F_1000_11$parameters   # true-DAG parameter recovery
```

| Experiment | True relationships |
| --- | --- |
| A | Poisson -> Poisson chain |
| B | Gaussian -> Poisson |
| C | Three-level categorical -> Poisson |
| D | Poisson -> Gaussian |
| E | Poisson -> binary categorical and Poisson -> three-level categorical |
| F | Six-node mixed DAG with simultaneous mixed-type parents and children |
| G | Gaussian X predicts trial count N and success probability for Y. N sets the binomial size. Z is independent. |

G evaluates the learned binomial conditional on 1,000 independent test rows
per seed, including zero-trial rows. Its separate table counts the optional
arcs, compares predictive log loss against a constant probability fitted on
training rows, and reports RMSE for the success count. [Per-run evaluation](results/binomial-holdout.csv)

Read [the generated experiment report](results/REPORT.md) for actual recovery
results, arc errors and coefficient estimates. The `results` directory also
contains summary/parameter/arc/adjacency CSVs, a PDF of true versus learned
DAGs, and session information from that study. Running the study locally also
writes the complete fitted objects to `results/experiments.rds`. A reversal is one
missing plus one additional directed arc; skeleton errors ignore direction.
Coefficients are compared on the true DAG to distinguish parameter estimation
from structural errors; learned-DAG fits are retained as well.

Exact DAG recovery is not guaranteed. Finite samples, observational equivalence,
local search optima, and asymmetry between forward and reverse conditional
families can affect the results. Observationally learned arrows are not causal
identification. Three seeds provide reproducible checks, not a large benchmark.

## Architecture and next phases

- `R/families.R`: family callbacks for support validation, fitting, parameter
  counting and conditional distributions; separation/information checks.
- `R/binomial.R`: trial definitions, grouped binomial fitting and prediction.
- `R/gamma.R` and `R/beta.R` fit the continuous response models and compute their conditional parameters.
- `R/local.R`: common conditional-fitting and decomposable score callback.
- `R/network.R`: bnlearn search, fitted model class, inspection, comparison, plot.
- `R/validation.R`: family/data/graph validation and numerical controls.
- `R/experiments.R`: true DAG specifications, topological simulation, study runner.

Future families can add callbacks without changing the search algorithm. A
public custom-family registration API is deliberately deferred. A negative
binomial conditional with estimated dispersion is the next candidate for
overdispersed counts. Beta nodes model continuous fractions strictly inside (0, 1). A categorical
factor is a class label; its two-level case has a Bernoulli likelihood with one
trial. A binomial response counts successes and requires its trial count.
For Beta nodes, `conditional_parameters()` returns the mean, precision and
the two shape parameters accepted by `dbeta()`. Observed zeros and ones
produce a validation error.

There are no interactions, nonlinear terms, offsets, random effects, alternative
links, Bayesian parameter inference, MCMC, or custom search algorithms in this
release. Prediction returns local conditional distributions; general network
inference and intervention/sampling APIs are outside this phase.
