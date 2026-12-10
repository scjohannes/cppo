# Package index

## Fit a model

- [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) : Fit
  a continuous proportional odds model
- [`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md) :
  Describe outcomes with detection limits or ranges

## Use a model

For risk differences and other comparisons, use avg_comparisons() from
the marginaleffects package.

- [`predict(`*`<cppo>`*`)`](https://scjohannes.github.io/cppo/reference/predict.cppo.md)
  : Predictions from a cppo model
- [`coef(`*`<cppo>`*`)`](https://scjohannes.github.io/cppo/reference/coef.cppo.md)
  : Coefficients of a cppo model
- [`vcov(`*`<cppo>`*`)`](https://scjohannes.github.io/cppo/reference/vcov.cppo.md)
  : Covariance matrix of a cppo model
- [`cppo_ranef()`](https://scjohannes.github.io/cppo/reference/cppo_ranef.md)
  : Estimated group effects

## Composite endpoints and checks

- [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
  : Response rates for composite endpoints
- [`tmle_responder()`](https://scjohannes.github.io/cppo/reference/tmle_responder.md)
  : Check a risk difference against the observed responders

## Example data

- [`diabetes_trial`](https://scjohannes.github.io/cppo/reference/diabetes_trial.md)
  : A simulated diabetes trial

## Advanced settings

- [`cppo_control()`](https://scjohannes.github.io/cppo/reference/cppo_control.md)
  : Numerical settings for cppo()
