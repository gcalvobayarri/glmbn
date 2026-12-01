# Gamma and Beta simulation protocol

The study uses BIC hill climbing with two random restarts. Each of four scenarios uses 20 seeds (11, 29, 47 and 101 through 117). Training sizes are 200, 1,000 and 5,000 nested rows. Each seed reserves the last 1,000 rows of a 6,000-row draw for testing at all three sizes. The total is 240 searches. Use the same generator and seeds for the two Beta dispersion conditions. Report every replicate, including candidate rejections.

| Scenario | Generating distribution |
| --- | --- |
| H | Standard normal X. Gamma G has log mean 0.2 + 0.45 X and shape 4. |
| I | Standard normal X. Beta B has logit mean −0.3 + 0.65 X and precision 18. |
| J | Independent standard normal X and Z. Beta B follows I. Gamma G has log mean −0.5 + 0.3 X + 1.2 B and shape 5. Z is independent of the other nodes. |
| K | Same graph and mean as I. Beta precision varies by row as 18 exp(0.85 tanh(X)). Fit the usual constant-precision model. |

For each training size report exact directed and skeleton recovery, reversals, spurious adjacencies, and the frequency of searches with rejected candidates. Give exact 95% binomial intervals for the exact-DAG rate across seeds. Estimate mean coefficients and shape or precision on the true graph. In K there is no true scalar precision to subtract from the fitted constant.

For each Gamma or Beta response on the learned graph, score its conditional density given its observed learned parents. Compare mean log density (higher is better), RMSE against observed outcomes and RMSE against the generating conditional mean (lower is better) with an intercept-only fit trained on the same rows. The last metric evaluates the specified generating mean even when the learned parent set differs. Report by scenario, node and sample size. Do not select or exclude seeds based on recovery or predictive performance.
