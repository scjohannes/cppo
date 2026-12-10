# Package index

## Model Fitting

Fit continuous partial proportional odds models and control
optimization.

- [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) : Fit
  a Continuous Partial Proportional Odds (CPPO) Model
- [`cppo_control()`](https://scjohannes.github.io/cppo/reference/cppo_control.md)
  : Control parameters for cppo model fitting

## Censoring

Construct censored continuous outcomes (exact, left, right, interval).

- [`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md) :
  Construct a censored continuous outcome vector

## Methods & Inference

Predictions, covariance matrices, random effects, and S3 summaries.

- [`predict(`*`<cppo>`*`)`](https://scjohannes.github.io/cppo/reference/predict.cppo.md)
  : Predict from a fitted cppo model
- [`vcov(`*`<cppo>`*`)`](https://scjohannes.github.io/cppo/reference/vcov.cppo.md)
  : Extract variance-covariance matrix from a cppo fit
- [`coef(`*`<cppo>`*`)`](https://scjohannes.github.io/cppo/reference/coef.cppo.md)
  : Extract model coefficients from a cppo fit
- [`cppo_ranef()`](https://scjohannes.github.io/cppo/reference/cppo_ranef.md)
  : Extract Gaussian random-intercept estimates from a cppo fit

## Intercurrent Events & Sensitivity

Composite responder estimators and TMLE sensitivity checks.

- [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
  : Two-Part Composite Responder Model for Intercurrent Events
- [`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md)
  : One-Step TMLE Sensitivity Check for Responder Risk Difference
