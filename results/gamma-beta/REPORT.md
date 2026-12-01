# Gamma and Beta network study

The mixed network J recovered the entire generating DAG in 8 of 20 replicates at 200 training observations, 19 of 20 at 1,000 and 20 of 20 at 5,000. At the smallest size its skeleton was correct in 16 of 20 replicates. Adjacency was easier to learn than direction in this setting. All four scenarios recovered the exact DAG at the largest size. With 20 independent seeds, 20 successes still give a lower 95% confidence limit of about 83%.

The study comprises 240 unconstrained BIC searches. H and I each have a Gaussian parent and one Gamma or Beta response. J has both responses, a shared parent and an independent noise node. K uses the mean model of I and changes the Beta precision with the predictor. Each replicate uses the same 1,000 held-out observations at all three training sizes. [Pre-specified protocol, generators and seeds](PROTOCOL.md)

## Structure

Reversed and spurious columns give mean counts per replicate. A reversed arc preserves its adjacency. A spurious adjacency joins two nodes that are unconnected in the generating graph. The last column counts searches that rejected any candidate parent set. The interval is the exact two-sided binomial interval for directed recovery within each scenario and size. Training samples across sizes are nested.

| Scenario | Training n | Exact DAG | 95% interval (%) | Exact skeleton | Reversed | Spurious | Any rejection |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| H | 200 | 18/20 | 68-99 | 20/20 | 0.10 | 0.00 | 0/20 |
| H | 1000 | 20/20 | 83-100 | 20/20 | 0.00 | 0.00 | 0/20 |
| H | 5000 | 20/20 | 83-100 | 20/20 | 0.00 | 0.00 | 0/20 |
| I | 200 | 16/20 | 56-94 | 20/20 | 0.20 | 0.00 | 0/20 |
| I | 1000 | 20/20 | 83-100 | 20/20 | 0.00 | 0.00 | 0/20 |
| I | 5000 | 20/20 | 83-100 | 20/20 | 0.00 | 0.00 | 0/20 |
| J | 200 | 8/20 | 19-64 | 16/20 | 0.40 | 0.20 | 0/20 |
| J | 1000 | 19/20 | 75-100 | 19/20 | 0.00 | 0.10 | 0/20 |
| J | 5000 | 20/20 | 83-100 | 20/20 | 0.00 | 0.00 | 0/20 |
| K | 200 | 11/20 | 32-77 | 20/20 | 0.45 | 0.00 | 0/20 |
| K | 1000 | 15/20 | 51-91 | 20/20 | 0.25 | 0.00 | 0/20 |
| K | 5000 | 20/20 | 83-100 | 20/20 | 0.00 | 0.00 | 0/20 |

## Prediction on held-out observations

Each pair is **learned / intercept-only**, averaged over seeds. Higher mean log density is better. Outcome RMSE measures error against the observed response. Mean RMSE measures error against the generating mean given the true parents. Predictions use observed values of the learned parents, so reversing an arc changes the information available to predict a node. These are observational conditional predictions.

| Scenario | Node | Training n | Mean log density | Outcome RMSE | Mean RMSE | Log-density wins |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| H | G | 200 | -0.886 / -1.152 | 0.781 / 0.987 | 0.143 / 0.648 | 18/20 |
| H | G | 1000 | -0.848 / -1.145 | 0.751 / 0.985 | 0.027 / 0.644 | 20/20 |
| H | G | 5000 | -0.848 / -1.145 | 0.750 / 0.985 | 0.015 / 0.644 | 20/20 |
| I | B | 200 | 0.718 / 0.299 | 0.123 / 0.182 | 0.038 / 0.147 | 16/20 |
| I | B | 1000 | 0.826 / 0.305 | 0.108 / 0.182 | 0.004 / 0.146 | 20/20 |
| I | B | 5000 | 0.827 / 0.306 | 0.108 / 0.182 | 0.002 / 0.146 | 20/20 |
| J | B | 200 | 0.603 / 0.294 | 0.139 / 0.183 | 0.065 / 0.147 | 12/20 |
| J | B | 1000 | 0.819 / 0.300 | 0.109 / 0.182 | 0.005 / 0.146 | 20/20 |
| J | B | 5000 | 0.821 / 0.301 | 0.109 / 0.182 | 0.002 / 0.146 | 20/20 |
| J | G | 200 | -0.578 / -0.973 | 0.586 / 0.827 | 0.086 / 0.612 | 20/20 |
| J | G | 1000 | -0.569 / -0.967 | 0.579 / 0.825 | 0.038 / 0.609 | 20/20 |
| J | G | 5000 | -0.567 / -0.966 | 0.578 / 0.825 | 0.015 / 0.609 | 20/20 |
| K | B | 200 | 0.536 / 0.256 | 0.145 / 0.185 | 0.073 / 0.147 | 11/20 |
| K | B | 1000 | 0.645 / 0.265 | 0.130 / 0.185 | 0.043 / 0.146 | 15/20 |
| K | B | 5000 | 0.772 / 0.266 | 0.112 / 0.185 | 0.006 / 0.146 | 20/20 |

A win requires a mean log-density improvement greater than 1e-10 on that replicate. At n = 5,000 the average held-out outcome RMSE for the Gamma node in J was 0.578 versus 0.825 for its baseline. For the Beta node it was 0.109 versus 0.182. With 200 observations the learned Beta conditional in J improved log density in only 12 of 20 replicates. [Per-node predictive results](prediction.csv)

Across all 300 node-level comparisons, the learned conditional won 272 times and tied 28 times within the stated tolerance. There were no baseline wins on this metric.

## Parameter recovery on the true graph

Coefficient RMSE pools squared errors over the node's mean coefficients and seeds. The final two columns give the average fitted shape (Gamma) or precision (Beta), and the RMSE of that scalar across seeds. K has row-varying precision and therefore no single true scalar to use as an error target.

| Scenario | Node | Training n | Coefficient RMSE | Mean fitted shape or precision | Scalar RMSE |
| --- | --- | ---: | ---: | ---: | ---: |
| H | G | 200 | 0.042 | 4.125 | 0.336 |
| H | G | 1000 | 0.012 | 4.035 | 0.168 |
| H | G | 5000 | 0.006 | 3.987 | 0.087 |
| I | B | 200 | 0.037 | 18.525 | 1.592 |
| I | B | 1000 | 0.016 | 18.063 | 0.796 |
| I | B | 5000 | 0.007 | 18.077 | 0.416 |
| J | B | 200 | 0.036 | 18.923 | 1.828 |
| J | B | 1000 | 0.020 | 18.020 | 0.725 |
| J | B | 5000 | 0.006 | 17.897 | 0.425 |
| J | G | 200 | 0.132 | 5.216 | 0.426 |
| J | G | 1000 | 0.070 | 5.038 | 0.249 |
| J | G | 5000 | 0.031 | 5.000 | 0.110 |
| K | B | 200 | 0.049 | 16.316 | n/a |
| K | B | 1000 | 0.032 | 15.674 | n/a |
| K | B | 5000 | 0.024 | 15.642 | n/a |

Under the correctly specified model I the estimated precision approached 18. Under K the fitted constant averaged 15.642 at n = 5,000. At n = 1,000 the algorithm reversed the single edge in 5 of 20 K replicates and in none of the I replicates. Both skeletons were correct in every replicate. These frequencies depend on the specified effect sizes, search and generators. [Individual parameter estimates](parameters.csv)

## Reproduction

From the repository root with the development dependencies installed, run `Rscript scripts/run-gamma-beta-study.R`. The recorded study used R 4.5.1 and bnlearn 5.2.1 on Windows. The runner writes [learned graphs and scores](runs.csv), [rejection diagnostics](rejections.csv), [parameter estimates](parameters.csv) and [held-out metrics](prediction.csv). For a single replicate in R:

```r
study <- run_experiments(experiments = c("H", "I", "J", "K"), seeds = 11,
                         sizes = c(200, 1000, 5000), test_n = 1000, restart = 2)
study$continuous_evaluation
```
