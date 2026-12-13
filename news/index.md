# Changelog

## cppo 0.1.0

Initial release.

- Continuous cumulative-link partial proportional odds models with
  monotone cubic I-spline baselines, fitted either by penalized
  likelihood and Laplace REML
  ([`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)) or
  by Bayesian Hamiltonian Monte Carlo / NUTS
  ([`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md),
  via `stanli`).
- Flexible model structure shared by both engines: parametric and 2D
  tensor-product `non_po` deviations, 1D `s()` covariate smooths,
  `(1 | group)` / `re()` Gaussian random intercepts,
  exact/left/right/interval censoring via
  [`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md),
  and `window` tail censoring around clinically relevant thresholds.
- Bayesian prior, diagnostic, and model-checking helpers:
  [`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md)
  for weakly informative autoscaled or custom priors,
  [`bcppo_diagnostics()`](https://scjohannes.github.io/cppo/reference/bcppo_diagnostics.md)
  for NUTS convergence and sampling summaries, and
  [`bcppo_log_lik()`](https://scjohannes.github.io/cppo/reference/bcppo_log_lik.md)
  for pointwise log-likelihood matrices compatible with
  [`loo::loo()`](https://mc-stan.org/loo/reference/loo.html).
- Two-part composite responder estimation
  ([`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md))
  combining an intercurrent event model with a continuous outcome model
  under both `"ltfu"` and `"dependent_ae"` strategies, including
  cluster-robust covariance (`vcov = ~site`).
- Native S3 and ecosystem integration
  ([`predict()`](https://rdrr.io/r/stats/predict.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`print()`](https://rdrr.io/r/base/print.html),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`cppo_ranef()`](https://scjohannes.github.io/cppo/reference/cppo_ranef.md),
  `marginaleffects`, `insight`, and `posterior`) for standardized risk
  differences, risk ratios, odds ratios, means, and quantiles with
  Wald/cluster-robust confidence intervals or posterior credible
  intervals.
- Example dataset (`diabetes_trial`) and documentation organized by
  reader: applied guides with paired
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) and
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
  workflows, statistical overviews and simulation study, and technical
  articles covering the likelihood, penalties, composite-endpoint
  theory, and Bayesian sampling.
