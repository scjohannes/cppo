# Articles

### Applied Guides

Start here if you know logistic regression and want to analyze
continuous or threshold-based outcomes right away. Each guide leads with
plain-language intuition and practical R code, and puts the mathematical
and technical details in a dedicated section at the end.

- [Get Started: From Logistic Regression to
  cppo](https://scjohannes.github.io/cppo/articles/getting-started.md):

  An applied introduction to cppo starting from standard logistic
  regression: fitting models, reading responder probabilities and risk
  differences, relaxing constant odds ratios, adding smooth curves, and
  handling multi-center sites.

- [Detection Limits & Focusing Around Your
  Cutoff](https://scjohannes.github.io/cppo/articles/window-censoring.md):

  How to analyze measurements with lab detection limits or range-binned
  values, how local windows (window = c(L, U)) protect your responder
  estimate from extreme tails, and how much sample size continuous
  modeling saves over binary logistic regression.

- [Dropouts, Adverse Events, and Composite
  Responders](https://scjohannes.github.io/cppo/articles/intercurrent-events.md):

  How to estimate responder rates without bias when patients drop out,
  take rescue medication, or experience side effects that disqualify
  them as responders—using right-censoring, two-part models, and a TMLE
  sensitivity check.

### Mathematical & Technical Deep Dive

Open the hood on how cppo guarantees non-crossing probability curves,
penalizes non-proportional odds deviations, chooses smoothness with
Laplace-REML, and builds 2D smooth surfaces.

- [Under the Hood: Math, Splines, Penalties, and 2D
  Smooths](https://scjohannes.github.io/cppo/articles/model-parameterization.md):

  How cppo generalizes logistic regression without ever producing
  intersecting linear predictors or negative probabilities, why
  non-proportional odds penalties combine Ridge and Roughness springs,
  how Laplace-REML and Wood (2016) standard errors work, and how 2D
  smooth surfaces behave.
