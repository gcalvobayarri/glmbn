# Reproducible experiment results

All six experiments use unconstrained bnlearn hill climbing, two random restarts,
sample sizes 200, 1,000 and 5,000, and seeds 11, 29 and 47 (54 runs).
Samples are nested within each seed. Reported averages use three replicates;
they describe this small simulation study and are not estimates of general performance.

Runtime: 42.0 seconds. R: 4.5.1. bnlearn: 5.2.1.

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

Parameter RMSE compares all coefficients and Gaussian standard deviations fitted
on the true DAG. The experiment runner saves the learned models locally in experiments.rds.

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

## Interpretation and files

The tests verify implemented conditionals and the search interface. Structural
differences in these runs are statistical/search results, not by themselves proof
of an implementation error. Finite samples, weak edges, greedy local optima,
observational equivalence, and asymmetry between the forward and reverse
conditional model families all matter. A learned orientation is not a causal claim.

For the per-run output, use summary.csv, arcs.csv, adjacency.csv, parameters.csv
and rejections.csv. All three factor levels and both binary and
multinomial categorical children are included. F includes a Poisson node with
Gaussian and categorical parents, and Gaussian and binary categorical children.

Aggregate search rejection warnings: 0.
Inspect rejections.csv for every rejected local parent set.
