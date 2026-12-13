# Package index

## Fit a model

Fit continuous partial proportional odds models by penalized likelihood
(Laplace REML) or Bayesian Hamiltonian Monte Carlo (NUTS via stanli).

- [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) : Fit
  a continuous proportional odds model
- [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) :
  Fit a Bayesian continuous partial proportional odds model
- [`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md)
  : Prior specification for bcppo()
- [`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md) :
  Describe outcomes with detection limits or ranges

## Use a model

Predictions, parameter summaries, random effects, and MCMC diagnostics.
For risk differences and other comparisons, use avg_comparisons() from
the marginaleffects package.

- [`predict(`*`<cppo>`*`)`](https://scjohannes.github.io/cppo/reference/predict.cppo.md)
  : Predictions from a cppo model
- [`predict(`*`<bcppo>`*`)`](https://scjohannes.github.io/cppo/reference/predict.bcppo.md)
  : Posterior predictions from a Bayesian bcppo model
- [`coef(`*`<cppo>`*`)`](https://scjohannes.github.io/cppo/reference/coef.cppo.md)
  : Coefficients of a cppo model
- [`coef(`*`<bcppo>`*`)`](https://scjohannes.github.io/cppo/reference/coef.bcppo.md)
  : Coefficients of a Bayesian bcppo model
- [`vcov(`*`<cppo>`*`)`](https://scjohannes.github.io/cppo/reference/vcov.cppo.md)
  : Covariance matrix of a cppo model
- [`vcov(`*`<bcppo>`*`)`](https://scjohannes.github.io/cppo/reference/vcov.bcppo.md)
  : Posterior covariance matrix of a bcppo model
- [`confint(`*`<bcppo>`*`)`](https://scjohannes.github.io/cppo/reference/confint.bcppo.md)
  : Posterior credible intervals for a bcppo model
- [`cppo_ranef()`](https://scjohannes.github.io/cppo/reference/cppo_ranef.md)
  : Estimated group effects
- [`bcppo_diagnostics()`](https://scjohannes.github.io/cppo/reference/bcppo_diagnostics.md)
  : Extract MCMC diagnostics from a bcppo model
- [`bcppo_log_lik()`](https://scjohannes.github.io/cppo/reference/bcppo_log_lik.md)
  : Compute pointwise log-likelihood matrix for a bcppo model

## Composite endpoints

- [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
  : Response rates for composite endpoints

## Example data

- [`diabetes_trial`](https://scjohannes.github.io/cppo/reference/diabetes_trial.md)
  : A simulated diabetes trial

## Advanced settings

- [`cppo_control()`](https://scjohannes.github.io/cppo/reference/cppo_control.md)
  : Numerical settings for cppo()
