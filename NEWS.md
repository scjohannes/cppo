# cppo 0.1.0

Initial release.

* Continuous cumulative-link partial proportional odds models with monotone cubic I-spline
  baselines, fitted either by penalized likelihood and Laplace REML (`cppo()`) or by
  Bayesian Hamiltonian Monte Carlo / NUTS (`bcppo()`, via `stanli`).
* Flexible model structure shared by both engines: parametric and 2D tensor-product
  `non_po` deviations, 1D `s()` covariate smooths, `(1 | group)` / `re()` Gaussian random
  intercepts, exact/left/right/interval censoring via `cens_y()`, and `window` tail
  censoring around clinically relevant thresholds.
* Bayesian prior, diagnostic, and model-checking helpers: `bcppo_priors()` for weakly
  informative autoscaled or custom priors, `bcppo_diagnostics()` for NUTS convergence and
  sampling summaries, and `bcppo_log_lik()` for pointwise log-likelihood matrices
  compatible with `loo::loo()`.
* Two-part composite responder estimation (`two_part_responder()`) combining an intercurrent
  event model with a continuous outcome model under both `"ltfu"` and `"dependent_ae"`
  strategies, including cluster-robust covariance (`vcov = ~site`).
* Native S3 and ecosystem integration (`predict()`, `fitted()`, `coef()`, `vcov()`,
  `confint()`, `summary()`, `print()`, `logLik()`, `cppo_ranef()`, `marginaleffects`,
  `insight`, and `posterior`) for standardized risk differences, risk ratios, odds ratios,
  means, and quantiles with Wald/cluster-robust confidence intervals or posterior credible
  intervals.
* Example dataset (`diabetes_trial`) and documentation organized by reader: applied guides
  with paired `cppo()` and `bcppo()` workflows, statistical overviews and simulation study,
  and technical articles covering the likelihood, penalties, composite-endpoint theory,
  and Bayesian sampling.
