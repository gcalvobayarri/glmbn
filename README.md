# mixedbn

An R package for additive mixed Bayesian networks with **explicit Poisson,
binomial, Gaussian and categorical node families**, using `bnlearn::hc()` and a
custom, decomposable score based on BIC, AIC or full log-likelihood.

Every directed family pairing is allowed when its conditional model is
estimable. In particular, Poisson nodes can have Gaussian, Poisson and nominal
factor parents and can be parents of Gaussian, Poisson, binary categorical and
multinomial categorical nodes. A node can have parents from several families.
Binomial nodes can be responses and predictors in the same way. The graph must
be a DAG and must respect the user's arc constraints and any required trial arcs.

## Install and try mixedbn

Use R 4.4 or later. On GitHub, choose **Code → Download ZIP** and extract the
archive, or clone the repository. Open `mixedbn.Rproj` or start R in the
directory containing `DESCRIPTION`. Run the following in R.

```r
install.packages("remotes")  # once
remotes::install_local(".", dependencies = NA, upgrade = "never")
library(mixedbn)

# Fit the bundled football example and print four match scenarios
source(system.file("examples", "futbol.R", package = "mixedbn", mustWork = TRUE))
```

The installer reads the runtime dependencies from `DESCRIPTION`, including
`bnlearn`, `nnet` and `lpSolve`. The football example prints the learned arcs,
the fitted coefficients and the expected goals and assists for each scenario.
For an example covering all six simulation experiments, run the installed
`examples/quick-start.R` script in the same way.

## Use

```r
library(mixedbn)

ex <- simulate_experiment("F", n = 1000, seed = 42)
families <- c(C = "categorical", G = "gaussian", P = "poisson",
              H = "gaussian", Q = "poisson", B = "categorical")
node_families(families, ex$data)   # validate declarations and observed support

dag <- learn_network(ex$data, families)  # returns an ordinary bn object
bnlearn::arcs(dag)
bnlearn::amat(dag)
attr(dag, "mixedbn_diagnostics")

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

| Declared family | Conditional model | Number of free parameters |
| --- | --- | --- |
| `poisson` | `glm(..., family = poisson(link = "log"))` | q |
| `binomial` | `glm(cbind(successes, failures) ~ ..., family = binomial("logit"))` | q |
| `gaussian` | `lm(...)`, one common conditional variance | q + 1 |
| `categorical`, 2 levels | `glm(..., family = binomial(link = "logit"))` | q |
| `categorical`, K > 2 levels | `nnet::multinom(..., decay = 0)` | (K - 1) q |

Here q is the number of columns of the full-rank additive design matrix,
including the intercept. A factor with L levels contributes L-1 columns with
standard full-rank contrasts. Fits respect R's contrast settings; the built-in
simulations use treatment contrasts for reproducible true coefficients. The
first response level is the multinomial reference; the second level is the
binary logistic success. A root uses an intercept-only model. Gaussian reported
dispersion is the MLE `sqrt(RSS/n)`, not the adjusted residual standard error.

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

- Direct fitting/scoring stops with a `mixedbn_fit_error` for rank deficiency,
  Gaussian zero-variance fits, Poisson boundary fits, complete/quasi-complete
  categorical separation, convergence failures, nonfinite estimates or unusable
  information matrices. Estimation warnings are failures rather than ignored.
- Separation is checked by a bounded linear program, for binary and multinomial
  logistic models and for the zero-count recession directions of Poisson models.
- Search assigns such candidates `-Inf`, emits an aggregate warning and records
  every rejected local parent set in `attr(dag, "mixedbn_diagnostics")`. Invalid
  data and invalid declarations remain errors. The effective initial network and
  the returned network must have finite scores.
- `-Inf` means excluded from the domain of regular, successfully fitted
  models. It is not a fabricated finite likelihood or a claim about the
  likelihood supremum of a separated model. Numerical failure can exclude a
  theoretically estimable graph; diagnostics and controls make that visible.

## Tests and experiments

From the project root, the bootstrap script installs development dependencies
into `.local-library` and adds it to the session's library paths.

```r
source("scripts/bootstrap.R")
source("scripts/check.R")
```

GitHub Actions runs `R CMD check` on Windows, macOS and Linux on pushes and
pull requests. The suite also runs both installed example scripts. The most
recent local results are in the [validation report](results/VALIDATION.md).

To reproduce the simulation study, run `source("scripts/run-experiments.R")`
from the project root after bootstrap.

The full runner executes **54 unconstrained searches**: six experiments, three
sample sizes (200, 1,000, 5,000), three seeds (11, 29, 47), and two random
restarts per search. Within a seed, smaller samples are prefixes of the largest
sample. The true DAG is never supplied to the search. A smaller interactive run:

```r
study <- run_experiments(sizes = c(200, 1000), seeds = 11)
study$summary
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
- `R/local.R`: common conditional-fitting and decomposable score callback.
- `R/network.R`: bnlearn search, fitted model class, inspection, comparison, plot.
- `R/validation.R`: family/data/graph validation and numerical controls.
- `R/experiments.R`: true DAG specifications, topological simulation, study runner.

Future families can add callbacks without changing the search algorithm. A
public custom-family registration API is deliberately deferred. The planned
order is Gamma, Beta, negative binomial, then user-defined families. A categorical
factor is a class label; its two-level case has a Bernoulli likelihood with one
trial. A binomial response counts successes and requires its trial count.
Gamma/Beta precision and negative-binomial dispersion will need their
own support checks, likelihoods and parameter counts.

There are no interactions, nonlinear terms, offsets, random effects, alternative
links, Bayesian parameter inference, MCMC, or custom search algorithms in this
release. Prediction returns local conditional distributions; general network
inference and intervention/sampling APIs are outside this phase.
