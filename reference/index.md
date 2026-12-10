# Package index

## Fitting Models

Fit continuous logistic-style responder models and optionally adjust
numerical solver and penalty settings.

- [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) : Fit
  a Continuous Partial Proportional Odds (CPPO) Model
- [`cppo_control()`](https://scjohannes.github.io/cppo/reference/cppo_control.md)
  : Control parameters for cppo model fitting

## Censored & Binned Outcomes

Represent measurements below or above lab detection limits, or recorded
only as ranges, without discarding or imputing data.

- [`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md) :
  Construct a censored continuous outcome vector

## Predictions, Uncertainty & Site Effects

Compute responder probabilities, means, and medians; extract
model-based, uncertainty-adjusted, or cluster-robust standard errors;
and inspect estimated site-level random intercepts.

- [`predict(`*`<cppo>`*`)`](https://scjohannes.github.io/cppo/reference/predict.cppo.md)
  : Predict from a fitted cppo model
- [`vcov(`*`<cppo>`*`)`](https://scjohannes.github.io/cppo/reference/vcov.cppo.md)
  : Extract variance-covariance matrix from a cppo fit
- [`coef(`*`<cppo>`*`)`](https://scjohannes.github.io/cppo/reference/coef.cppo.md)
  : Extract model coefficients from a cppo fit
- [`cppo_ranef()`](https://scjohannes.github.io/cppo/reference/cppo_ranef.md)
  : Extract Gaussian random-intercept estimates from a cppo fit

## Dropouts, Adverse Events & Sensitivity Checks

Estimate composite responder rates when dropouts or side effects count
as non-response, and run a doubly robust sensitivity check at your
cutoff.

- [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
  : Two-Part Composite Responder Model for Intercurrent Events
- [`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md)
  : One-Step TMLE Sensitivity Check for Responder Risk Difference
