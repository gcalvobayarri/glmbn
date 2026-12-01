# Estimation and score admissibility policy

For a fixed node-family assignment and complete data, define the admissible
local parent sets as those with a full-rank design, a finite interior MLE,
positive dispersion if estimated, and a sufficiently reliable numerical fit.
On this domain the local score is the full maximized log-likelihood minus
`d * log(n) / 2` for BIC, minus `d` for AIC, or the unpenalized log-likelihood.
Outside it the search objective is `-Inf` for all three criteria. The DAG score
is the sum of the local scores.
An acyclic product of these normalized conditional distributions is a valid
joint distribution, independent of the direction of discrete/continuous arcs.

## Structural versus statistical admissibility

A binomial node with a Poisson trial source requires an arc from that source.
Other parent families can enter the additive predictor subject to acyclicity
and user constraints. Whether a local likelihood has an estimable fit also
depends on the data. A finite initial DAG prevents invalid
differences such as -Inf minus -Inf in ordinary search moves. The wrapper
preflights the effective directed initial constraints and checks its final DAG.
Random restarts are delegated to bnlearn; the final finite-score check still
applies if a perturbed start contains an invalid local model.

Direct fits and the default direct score callback throw errors. During wrapper
search, failures are collected once per distinct response/parent set, a summary
warning is emitted, and the table contains the response, parents and reason.
The search handles explicitly classified fitting failures and estimator warnings.
Unexpected software or configuration errors propagate to the caller.
If separation rules out one orientation, a finite fit in the reverse direction
can determine which arrow is returned.
Nothing is silently assigned a finite penalty or fitted using another family.
Direct callback users can request `failure = "reject"` for -Inf plus warnings.

## Identifiability and dispersion

The additive model matrix must have full column rank. Aliased fits are rejected
rather than reducing a model's nominal dimension after fitting. All declared
factor levels must be observed. All models use the same rows; missing values
are rejected at input. Gaussian models require more rows than design columns
and positive residual variance; exact fits have an unbounded likelihood as
variance approaches zero and are not regular BIC candidates. Constant Gaussian
responses are also rejected. A residual sum of squares at machine precision
relative to centered total variation is treated as an exact fit.

## Gamma shape

Gamma responses are finite and strictly positive. The mean has a log link and
the shape is constant across the rows of each node. The mean fit uses a GLM
in rescaled response units. The shape maximizes the profile likelihood given
those means. The reported log-likelihood sums the Gamma log densities in the
original units. With q mean coefficients, all three criteria count q + 1
parameters. A perfect fit on the log scale allows the shape to diverge.
The fit rejects residuals indistinguishable from zero at machine precision.
Predictions report affected rows when the mean or scale overflows or rounds
to zero.

## Beta precision

A Beta response takes values strictly inside (0, 1). The additive predictor
uses a logit link for the mean. Each node has one positive precision shared
by all rows. The optimizer fits mean coefficients and log precision jointly
using the full Beta log density, with q + 1 parameters for q design columns.
If the observed logits lie in the design column space to machine precision,
precision can diverge and the candidate is rejected. The fit checks the
per-row average score and the conditioning and positive definiteness of the
observed information. Prediction identifies rows where the computed mean
rounds to either endpoint or a shape falls outside its numerical support.

## Categorical recession directions

Let x_i include the intercept and fix the first class coefficient vector at zero.
For each observed class y_i and alternative class k, form the linear margin

    a_ik(b) = x_i' (b_yi - b_k).

If every margin is nonnegative and some margin is positive, moving the
coefficients along b increases the log-likelihood without a finite optimum.
This includes complete and quasi-complete separation for binary and nominal
multinomial responses. We maximize the mean of the distinct margins subject to
all margins >= 0 and ||b||_1 <= 1, using split positive and negative variables.
A positive optimum is a recession direction. Columns are scaled before this
test, which does not change existence of a direction. With a full-rank design,
the nonzero improving direction is the relevant obstruction to a finite MLE.

## Poisson recession directions

For the log-link Poisson likelihood, an improving direction b must satisfy

    x_i' b = 0  for positive counts,
    x_i' b <= 0 for zero counts,

with at least one strict inequality among the zero counts. Positive counts
prevent negative predictors from diverging there; zeros can increase their
probability as their rates approach zero. The same bounded LP checks this
condition, maximizing the negative zero-count margins. This includes an
all-zero intercept-only response. Such a model's likelihood supremum can be
finite, but finite coefficients and the usual regular BIC approximation fail.

## Binomial trial counts and separation

Each response is an integer success count between zero and its specified
number of trials. A Poisson trial source defines a required directed arc even
when its value has no coefficient in the logit predictor. The joint likelihood
then includes the Poisson model for that source and the binomial likelihood
conditional on its observed value. Trial definitions stay fixed across the
candidate graphs in a search.

The binomial log-likelihood uses successes and failures with the combinatorial
terms included. Zero-trial rows contribute zero and are ignored by the rank,
separation and information checks. They still count toward the common number of
rows in the BIC penalty. The model must be identifiable on rows with positive
trial counts. A separation direction has a nonnegative margin on rows with only
successes, a nonpositive margin on rows with only failures, and zero margin on
rows with both outcomes. At least one inequality must be strict.

## Numerical safeguards and limitations

GLM convergence and boundary flags, all estimator warnings, nonfinite
coefficients/likelihoods, unexpected model degrees of freedom or row counts, and
multinomial convergence codes are checked. The multinomial optimizer uses no
weight decay, a tight relative tolerance, and a post-fit score-equation check.
Poisson/logistic observed information is checked on a column-scaled design;
the multinomial Hessian returned by nnet is checked directly. Extremely scaled
multinomial predictors may therefore require user rescaling.

Defaults are documented in `glmbn_control()`: 1,000 iterations, GLM tolerance
1e-10, LP improvement tolerance 1e-8, information reciprocal-condition threshold
1e-12, and a per-observation score tolerance of 1e-5 for multinomial, Gamma
and Beta fits. These are numerical
thresholds, not exact symbolic proofs; near-boundary models and extreme scaling
can require investigation. LP solver errors are failures, never evidence of
overlap. The dense LP can be expensive for large samples/classes/parent sets.

Rejecting a numerical failure restricts the implemented search domain; it does
not prove that the theoretical BIC is undefined. Users should inspect the
diagnostics, scale predictors appropriately and adjust controls when justified.
Penalized or bias-reduced fits would define another estimation/scoring scheme
and are not substituted here. No claim is made that ordinary regular BIC is
valid at singular or boundary likelihood optima.
