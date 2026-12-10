# cppo 0.1.0

First version.

* Rewritten documentation, organized by reader: guides for applied researchers, an overview
  and a simulation study for statisticians, and separate technical articles.
* New example data, `diabetes_trial`, used throughout.

Fixes for results that were wrong without a warning:

* `avg_comparisons(..., vcov = ~site)` and `vcov(..., cluster = ~site)` now give clustered standard errors
  for models from `two_part_responder()`. Before, the clustering was ignored or applied to only one of
  the two models.
* `two_part_responder()` stops if `type = "ltfu"` is used with an event model that contains the outcome, and
  warns if the outcome model was fitted to the wrong patients.
* `cppo()` and `predict()` warn if a cutoff lies outside the observed range of the outcome.
* `summary(fit, cluster = ~site)` names the standard errors it shows.
