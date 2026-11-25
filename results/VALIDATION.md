# mixedbn 0.4.0 validation

On 25 November 2026, the same source archive passed both package checks on
Windows x64 with bnlearn 5.2.1, lpSolve 5.6.23 and nnet 7.3-20.

| R version | Command on `mixedbn_0.4.0.tar.gz` | R CMD check | Test expectations |
| --- | --- | --- | --- |
| 4.5.1 | `R CMD check` | OK, including the PDF manual | 304 passed |
| 4.6.0 | `R CMD check --no-manual` | OK | 304 passed |

Both checks finished with zero errors, warnings and notes. The test suite
reported zero failures, warnings and skips and ran both installed examples.
R also displayed a startup warning when loading the testthat binaries, which
had been built under R 4.5.3 and 4.6.1 respectively.

## Regression checks

- A column named `.` contributes only its declared predictor terms. The tests
  compare design columns, scores and predictions with reference fits, vary an
  unrelated column, and exercise the actual graph search. They cover numeric
  and factor predictors and both binomial trial-source roles.
- A Poisson extrapolation that overflowed in 0.3.0 now identifies the node,
  parameter and affected rows. A separate test checks row reporting for a
  class-probability matrix.
- An invalid contrasts function propagates through both rejection-mode scoring
  and structure learning. The existing rank, separation and convergence tests
  still exercise the documented handling of unestimable candidates.
- R generated the package citation from the installed metadata for Gabriel Calvo.

## Simulation study

The full script ran 63 searches. Every existing CSV row for the 54 A–F runs
matched version 0.3.0. Two executions produced identical evaluation rows for
all nine grouped-binomial fits. Tests recompute the binomial log loss, baseline
and count RMSE from disjoint training and test rows.

The three held-out samples each contained 1,000 observations, including
193, 171 and 179 zero-trial rows for seeds 11, 29 and 47. The report counts
required and optional arcs separately and gives the results at each training
size. [Study report](REPORT.md) and [per-run binomial results](binomial-holdout.csv).
