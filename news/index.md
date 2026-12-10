# Changelog

## cppo 0.1.0

First version.

- Rewritten documentation, organized by reader: guides for applied
  researchers, an overview and a simulation study for statisticians, and
  separate technical articles.
- New article, “The parameterization in pictures”, on how `cppo` lets
  effects vary without linear predictors that cross.
- New article, “Intercurrent events in pictures”, on how
  [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
  combines two models, how the integral is computed, and why the result
  is unbiased.
- New example data, `diabetes_trial`, used throughout.
- Removed `tmle_responder()`. In a randomized trial, a logistic
  regression standardized with
  [`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html)
  is an equally robust check and gave practically the same results.

Fixes for results that were wrong without a warning:

- `avg_comparisons(..., vcov = ~site)` and `vcov(..., cluster = ~site)`
  now give clustered standard errors for models from
  [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md).
  Before, the clustering was ignored or applied to only one of the two
  models.
- [`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
  stops if `type = "ltfu"` is used with an event model that contains the
  outcome, and warns if the outcome model was fitted to the wrong
  patients.
- [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) and
  [`predict()`](https://rdrr.io/r/stats/predict.html) warn if a cutoff
  lies outside the observed range of the outcome.
- `summary(fit, cluster = ~site)` names the standard errors it shows.
