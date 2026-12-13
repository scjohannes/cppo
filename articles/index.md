# Articles

### Guides

For anyone who can fit a logistic regression in R. Read the first one,
then pick what matches your study.

- [Get started with
  cppo](https://scjohannes.github.io/cppo/articles/cppo.md):

  A complete responder analysis, from logistic regression to a result
  you can report. Start here.

- [When the effect differs across
  cutoffs](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.md):

  Spot a treatment effect that changes along the outcome, and fit a
  model that allows for it.

- [Detection limits, ranges and
  rounding](https://scjohannes.github.io/cppo/articles/detection-limits.md):

  Use results such as “\<5”, “\>300” or “between 10 and 20” without
  making up numbers.

- [Composite
  endpoints](https://scjohannes.github.io/cppo/articles/composite-endpoints.md):

  Success means reaching the target without rescue medication, dropout
  or a side effect. Combine two simple models to estimate it.

- [Covariates and study
  sites](https://scjohannes.github.io/cppo/articles/covariates-and-sites.md):

  Adjust for baseline, allow curved effects, look at subgroups, and
  account for patients who share a hospital.

- [Planning and
  reporting](https://scjohannes.github.io/cppo/articles/planning-and-reporting.md):

  Sample size, text for protocols and papers, answers to reviewers, and
  what to do when something looks wrong.

### For statisticians

What is estimated, what is assumed, how much there is to gain, and when
the method fails.

- [cppo for
  statisticians](https://scjohannes.github.io/cppo/articles/statistical-overview.md):

  The model, the estimand, where the efficiency comes from, what can go
  wrong, and how cppo relates to methods you already know.

- [The parameterization in
  pictures](https://scjohannes.github.io/cppo/articles/parameterization.md):

  From the traditional proportional odds model to the one in cppo, why
  added deviations can make linear predictors cross, and why they cannot
  cross here.

- [Intercurrent events in
  pictures](https://scjohannes.github.io/cppo/articles/intercurrent-events.md):

  How two models are combined into one success rate, how the integral is
  computed, and why the result is unbiased.

- [How much does cppo gain, and when does it
  fail?](https://scjohannes.github.io/cppo/articles/simulation-study.md):

  A simulation study with a known truth: bias, precision, mean squared
  error, type I error and coverage of cppo, the augmented binary method,
  and logistic regression.

### Technical documentation

Formulas and algorithms, for checking or extending the method.

- [Model and
  likelihood](https://scjohannes.github.io/cppo/articles/model-and-likelihood.md):

  The model equation, the monotone spline, the likelihood for exact and
  censored outcomes, and how predictions are computed.

- [Penalties and
  inference](https://scjohannes.github.io/cppo/articles/penalties-and-inference.md):

  How departures from proportional odds are penalized, how the amount of
  smoothing is estimated, and what each covariance matrix means.

- [Composite endpoints:
  theory](https://scjohannes.github.io/cppo/articles/composite-theory.md):

  The two factorizations behind two_part_responder(), their assumptions,
  and the comparison with logistic regression.

- [Bayesian model and
  sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md):

  The full generative specification of bcppo(), sampling geometry and
  stanli optimizations, prior customization with bcppo_priors(), and
  worked examples with posterior draws and PSIS-LOO.
