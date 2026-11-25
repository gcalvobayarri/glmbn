# Reproducible experiment results

The seven experiments use bnlearn hill climbing with two random restarts,
training sizes 200, 1,000 and 5,000, and seeds 11, 29 and 47 (63 searches).
A through F have no arc constraints. In G the binomial denominator requires N -> Y.
Training samples are nested within each seed. Each average describes three replicates.

Runtime: 49.7 seconds. R: 4.5.1. bnlearn: 5.2.1.

## Mean results across seeds

Reversals count as one missing and one additional directed arc. Skeleton errors
ignore orientation. Exact is the fraction with the entire true directed DAG.

| experiment | n | correct | missing | extra | reversed | directed_errors | skeleton_errors | exact | parameter_rmse | rejected |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A | 200 | 2.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.053 | 0 |
| A | 1000 | 2.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.023 | 0 |
| A | 5000 | 2.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.011 | 0 |
| B | 200 | 1.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.048 | 0 |
| B | 1000 | 1.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.031 | 0 |
| B | 5000 | 1.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.013 | 0 |
| C | 200 | 1.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.143 | 0 |
| C | 1000 | 1.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.055 | 0 |
| C | 5000 | 1.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.031 | 0 |
| D | 200 | 1.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.088 | 0 |
| D | 1000 | 1.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.028 | 0 |
| D | 5000 | 1.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.012 | 0 |
| E | 200 | 1.667 | 0.333 | 0.000 | 0.000 | 0.333 | 0.333 | 0.667 | 0.200 | 0 |
| E | 1000 | 1.667 | 0.333 | 0.333 | 0.333 | 0.667 | 0.000 | 0.667 | 0.087 | 0 |
| E | 5000 | 2.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.038 | 0 |
| F | 200 | 3.000 | 4.000 | 2.667 | 2.000 | 6.667 | 2.667 | 0.000 | 0.141 | 0 |
| F | 1000 | 6.000 | 1.000 | 0.667 | 0.667 | 1.667 | 0.333 | 0.333 | 0.054 | 0 |
| F | 5000 | 7.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.030 | 0 |
| G | 200 | 1.667 | 1.333 | 0.667 | 0.667 | 2.000 | 0.667 | 0.333 | 0.068 | 0 |
| G | 1000 | 1.667 | 1.333 | 1.000 | 0.667 | 2.333 | 1.000 | 0.333 | 0.031 | 0 |
| G | 5000 | 3.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.013 | 0 |

Parameter RMSE compares all coefficients and Gaussian standard deviations fitted
on the true DAG. The experiment runner saves the learned models locally in experiments.rds.

## Grouped binomial prediction on held-out rows

In G, X and the noise variable Z are independent standard normal draws.
The trial count N is Poisson with mean exp(0.55 + 0.35 X).
Conditional on N and X, the success count Y is binomial with size N
and per-trial probability plogis(-0.7 + 0.8 X). Zero trials imply zero successes.

N -> Y is the single required arc. Only X -> N and X -> Y are true optional arcs.
The optional counts and exact-recovery rate exclude the required arc.
Each seed reserves the same 1,000 independent test rows for all three training sizes.
For each test row, log loss is minus the natural log of the binomial probability
assigned to its observed count. Lower mean loss is better. A zero-trial row contributes zero.
The baseline pools training successes and trials to estimate a constant probability.
Count RMSE compares observed successes with the predicted mean N times p.

| n | required_found | optional_correct | optional_extra | optional_exact | log_loss | baseline_log_loss | count_rmse |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 200 | 1 | 0.667 | 0.667 | 0.333 | 0.841 | 0.881 | 0.731 |
| 1000 | 1 | 0.667 | 1.000 | 0.333 | 0.840 | 0.880 | 0.730 |
| 5000 | 1 | 2.000 | 0.000 | 1.000 | 0.766 | 0.880 | 0.646 |

At n = 5000, the search recovered exactly the optional arcs in 3 of 3 replicates. Mean test log loss was 0.766 for the learned model and 0.880 for the baseline.

Training and test zero-trial counts and all nine individual evaluations are in
[binomial-holdout.csv](binomial-holdout.csv).

## Experiment A

True DAG: `[P][Q|P][R|Q]`.

Seed 11:

- Correct: P -> Q; Q -> R.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Seed 29:

- Correct: P -> Q; Q -> R.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Seed 47:

- Correct: P -> Q; Q -> R.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Parameter comparison on the true DAG, n = 5,000, seed = 11:

| node | term | truth | estimate | error |
| --- | --- | --- | --- | --- |
| P | (Intercept) | 0.405 | 0.399 | -0.007 |
| Q | (Intercept) | 0.200 | 0.232 | 0.032 |
| Q | P | 0.250 | 0.244 | -0.006 |
| R | (Intercept) | -0.100 | -0.116 | -0.016 |
| R | Q | 0.300 | 0.307 | 0.007 |

## Experiment B

True DAG: `[G][P|G]`.

Seed 11:

- Correct: G -> P.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Seed 29:

- Correct: G -> P.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Seed 47:

- Correct: G -> P.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Parameter comparison on the true DAG, n = 5,000, seed = 11:

| node | term | truth | estimate | error |
| --- | --- | --- | --- | --- |
| G | (Intercept) | 0.00 | 0.021 | 0.021 |
| G | sd | 1.00 | 0.989 | -0.011 |
| P | (Intercept) | 0.30 | 0.300 | 0.000 |
| P | G | 0.65 | 0.652 | 0.002 |

## Experiment C

True DAG: `[C][P|C]`.

Seed 11:

- Correct: C -> P.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Seed 29:

- Correct: C -> P.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Seed 47:

- Correct: C -> P.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Parameter comparison on the true DAG, n = 5,000, seed = 11:

| node | term | truth | estimate | error |
| --- | --- | --- | --- | --- |
| C | b:(Intercept) | -0.134 | -0.051 | 0.083 |
| C | c:(Intercept) | -0.470 | -0.482 | -0.012 |
| P | (Intercept) | 0.300 | 0.323 | 0.023 |
| P | Cb | 0.600 | 0.596 | -0.004 |
| P | Cc | -0.500 | -0.497 | 0.003 |

## Experiment D

True DAG: `[P][G|P]`.

Seed 11:

- Correct: P -> G.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Seed 29:

- Correct: P -> G.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Seed 47:

- Correct: P -> G.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Parameter comparison on the true DAG, n = 5,000, seed = 11:

| node | term | truth | estimate | error |
| --- | --- | --- | --- | --- |
| P | (Intercept) | 0.693 | 0.696 | 0.003 |
| G | (Intercept) | 0.500 | 0.527 | 0.027 |
| G | P | 0.700 | 0.697 | -0.003 |
| G | sd | 0.900 | 0.887 | -0.013 |

## Experiment E

True DAG: `[P][B|P][C|P]`.

Seed 11:

- Correct: P -> B; P -> C.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Seed 29:

- Correct: P -> B; P -> C.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Seed 47:

- Correct: P -> B; P -> C.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Parameter comparison on the true DAG, n = 5,000, seed = 11:

| node | term | truth | estimate | error |
| --- | --- | --- | --- | --- |
| P | (Intercept) | 0.693 | 0.696 | 0.003 |
| B | (Intercept) | -0.800 | -0.764 | 0.036 |
| B | P | 0.600 | 0.568 | -0.032 |
| C | b:(Intercept) | -0.300 | -0.314 | -0.014 |
| C | c:(Intercept) | 0.200 | 0.161 | -0.039 |
| C | b:P | 0.400 | 0.395 | -0.005 |
| C | c:P | -0.350 | -0.297 | 0.053 |

## Experiment F

True DAG: `[C][G][P|C:G][B|G:P][H|P][Q|C:H]`.

Seed 11:

- Correct: G -> B; P -> B; P -> H; C -> P; G -> P; C -> Q; H -> Q.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Seed 29:

- Correct: G -> B; P -> B; P -> H; C -> P; G -> P; C -> Q; H -> Q.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Seed 47:

- Correct: G -> B; P -> B; P -> H; C -> P; G -> P; C -> Q; H -> Q.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Parameter comparison on the true DAG, n = 5,000, seed = 11:

| node | term | truth | estimate | error |
| --- | --- | --- | --- | --- |
| C | b:(Intercept) | -0.134 | -0.051 | 0.083 |
| C | c:(Intercept) | -0.470 | -0.482 | -0.012 |
| G | (Intercept) | 0.000 | 0.022 | 0.022 |
| G | sd | 1.000 | 0.986 | -0.014 |
| P | (Intercept) | 0.200 | 0.220 | 0.020 |
| P | Cb | 0.400 | 0.368 | -0.032 |
| P | Cc | -0.350 | -0.364 | -0.014 |
| P | G | 0.450 | 0.467 | 0.017 |
| H | (Intercept) | 0.300 | 0.307 | 0.007 |
| H | P | 0.600 | 0.595 | -0.005 |
| H | sd | 0.800 | 0.807 | 0.007 |
| Q | (Intercept) | -0.100 | -0.131 | -0.031 |
| Q | Cb | 0.200 | 0.189 | -0.011 |
| Q | Cc | -0.200 | -0.165 | 0.035 |
| Q | H | 0.300 | 0.307 | 0.007 |
| B | (Intercept) | -0.500 | -0.540 | -0.040 |
| B | G | 0.300 | 0.287 | -0.013 |
| B | P | 0.450 | 0.449 | -0.001 |

## Experiment G

True DAG: `[X][Z][N|X][Y|N:X]`.

Seed 11:

- Correct: X -> N; N -> Y; X -> Y.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Seed 29:

- Correct: X -> N; N -> Y; X -> Y.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Seed 47:

- Correct: X -> N; N -> Y; X -> Y.
- Missing: none.
- Additional: none.
- Reversed true arcs: none.

Parameter comparison on the true DAG, n = 5,000, seed = 11:

| node | term | truth | estimate | error |
| --- | --- | --- | --- | --- |
| X | (Intercept) | 0.00 | 0.021 | 0.021 |
| X | sd | 1.00 | 0.989 | -0.011 |
| Z | (Intercept) | 0.00 | 0.010 | 0.010 |
| Z | sd | 1.00 | 1.003 | 0.003 |
| N | (Intercept) | 0.55 | 0.561 | 0.011 |
| N | X | 0.35 | 0.355 | 0.005 |
| Y | (Intercept) | -0.70 | -0.720 | -0.020 |
| Y | X | 0.80 | 0.798 | -0.002 |

## Interpretation and files

The tests verify implemented conditionals and the search interface. Structural
differences in these runs are statistical/search results, not by themselves proof
of an implementation error. Finite samples, weak edges, greedy local optima,
observational equivalence, and asymmetry between the forward and reverse
conditional model families all matter. These simulations generate data from the fitted
families. Extra-Poisson variation, excess zeros or a misspecified mean can change
the preferred directions in real data. These observational results do not establish causality.

For the per-run output, use summary.csv, arcs.csv, adjacency.csv, parameters.csv
and rejections.csv. All three factor levels and both binary and
multinomial categorical children are included. F includes a Poisson node with
Gaussian and categorical parents, and Gaussian and binary categorical children.

Aggregate search rejection warnings: 0.
Inspect rejections.csv for every rejected local parent set.
