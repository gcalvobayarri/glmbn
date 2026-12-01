# Run with the development version of mixedbn and betareg installed.
library(mixedbn)

set.seed(73)
families <- c(X = "gaussian", G = "categorical", Y = "beta")
dag <- bnlearn::set.arc(bnlearn::empty.graph(names(families)), "X", "Y")
dag <- bnlearn::set.arc(dag, "G", "Y")
for (phi in c(1.8, 8, 40)) {
  d <- data.frame(X = rnorm(400), G = factor(rep(c("a", "b"), 200)))
  mu <- plogis(-.4 + .6 * d$X + .35 * (d$G == "b"))
  d$Y <- rbeta(400, mu * phi, (1 - mu) * phi)
  ref <- betareg::betareg(Y ~ X + G | 1, d, link = "logit", link.phi = "log",
                          type = "ML", dist = "beta")
  fit <- fit_network(dag, d, families)
  local <- fit$locals$Y
  p <- conditional_parameters(fit, "Y", d[c("X", "G")])
  ref_mu <- predict(ref, type = "response")
  ref_phi <- predict(ref, type = "precision")
  ll <- sum(dbeta(d$Y, ref_mu * ref_phi, (1 - ref_mu) * ref_phi, log = TRUE))
  errors <- c(coefficients = max(abs(coef(local$model) - coef(ref, model = "mean"))),
              mean = max(abs(p$mean - ref_mu)), relative_precision = max(abs(p$precision/ref_phi - 1)),
              loglik = abs(local$loglik - ll), aic_score = abs(local$aic - AIC(ref))/2,
              bic_score = abs(local$bic - BIC(ref))/2)
  print(c(generating_precision = phi, errors))
  stopifnot(all(errors < 1e-6))
}
