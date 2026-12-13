# cppo for statisticians

This page is for readers who are deciding whether `cppo` is appropriate
for an analysis, or who have to defend that decision. It assumes
familiarity with regression modeling and ordinal models. The full
technical specification is in [Model and
likelihood](https://scjohannes.github.io/cppo/articles/model-and-likelihood.md),
[Penalties and
inference](https://scjohannes.github.io/cppo/articles/penalties-and-inference.md),
and [Bayesian model and
sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md).

## In short

`cppo` fits a cumulative logit model to a continuous outcome — by
penalized likelihood and Laplace REML
([`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)), or by
Bayesian Hamiltonian Monte Carlo via `stanli`
([`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)):

``` math
\operatorname{logit} P(Y \ge y \mid x) = \alpha(y) + x^\top\beta,
```

matching the sign convention of
[`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html) and
[`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html) (so
$`P(Y \le y \mid x) = 1 - P(Y \ge y \mid x)`$). It has two parts:

- **$`\alpha(y)`$ describes the shape of the outcome distribution.** It
  can be any smooth decreasing function, so the outcome may be skewed or
  have long tails. `cppo` represents it by a monotone spline. There are
  other ways, and [the next section](#why-a-spline) explains the choice.
- **$`\beta`$ describes the effects of treatment and covariates**, as
  log odds ratios. By default they are the same at every $`y`$
  (proportional odds). For variables in `non_po`, the effect may vary
  smoothly with $`y`$. This variation is shrunk toward zero by a penalty
  (estimated by REML or fixed by you in
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)) or
  the corresponding Gaussian prior (with its scale sampled jointly in
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md), or
  fixed by you).

The model is then used to estimate $`P(Y \le c)`$ at a cutoff $`c`$,
usually standardized over the covariates to give a marginal risk
difference.

Compared with dichotomizing at $`c`$ and fitting a logistic regression,
this is more efficient if the effect is (nearly) the same at all
cutoffs, and biased if the effect varies and the model has no way to
adapt.

## Why a spline?

You do not need a spline to analyze a continuous outcome with a
cumulative logit model. To see the alternatives, write the model as

``` math
-\alpha(Y) = x^\top\beta + \varepsilon, \qquad \varepsilon \sim \text{logistic}.
```

It is a linear model for a *transformed* outcome, where $`-\alpha`$ is
an increasing transformation (so $`\alpha`$ decreases with $`y`$). The
question is how much we want to assume about it.

### The alternatives

**A few categories** with one intercept each, as in
[`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html) or
[`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html). This makes no
assumption about the shape. It loses some information, the categories
are arbitrary, and you only get probabilities at their limits.

**One intercept for every distinct value**, as in
[`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html). $`\alpha`$ is then
a decreasing step function that jumps down at each observed value (Liu
and colleagues 2017). Nothing is assumed about the shape, no information
is lost, and the estimated odds ratio does not change if you transform
the outcome. The price is hundreds of parameters.

**A monotone spline**, as in `cppo`. $`\alpha`$ is a smooth decreasing
curve with a handful of parameters, 8 by default and an intercept. It
adapts to the shape of the distribution, with no need to pick a
transformation.

Here are all three for the urine albumin of the example trial, which is
very skewed and has detection limits. The model adjusts for arm and
baseline, and the target is 30 or lower:

![Estimated alpha of y for urine albumin from 5 to 150. The step
function with one intercept per value falls steeply at first and then
flattens. The spline follows it
closely.](statistical-overview_files/figure-html/alpha-figure-1.png)

| $`\alpha(y)`$ | Parameters for $`\alpha`$ | Log odds ratio (SE) | Control | Drug | Difference |
|:---|---:|---:|---:|---:|---:|
| Four categories (10, 30, 100) | 3 | -0.40 (0.17) | 61.6% | 70.2% | 8.7 |
| One intercept per value | 320 | -0.41 (0.16) | 61.4% | 70.3% | 8.9 |
| Monotone spline | 9 | -0.41 (0.16) | 60.5% | 69.5% | 9.0 |

Observed, without a model, 59.2% on control and 72.0% on the drug
reached the target.

### With one odds ratio, the spline changes little

In the table, the spline gives nearly the same result as one intercept
per value. With a single odds ratio, the estimate depends almost only on
the order of the outcomes, which both keep. **The precision of `cppo`
comes from the [assumption of proportional
odds](#where-the-efficiency-comes-from).** A step function gains just as
much.

If one odds ratio is all you need,
[`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html) is an excellent
choice. It is more mature, and faster with tens of thousands of
patients.

### What the spline makes possible

**Effects that vary with the outcome.** This is the main reason. If the
odds ratio may change with $`y`$, we need a curve $`\beta(y)`$. Without
a penalty, a separate odds ratio at every distinct value would make the
curve mostly noise, and the gain over logistic regression would be gone.
We want a *smooth* curve, pulled toward a constant. A penalty could do
this with a step function too, with one deviation per distinct value.
The spline needs about ten. In `cppo`, the same spline functions that
describe $`\alpha(y)`$ also describe how the effect departs from a
constant, and the penalty acts on their coefficients.

**Valid probabilities.** Once effects vary,
$`\alpha(y) + x^\top\beta(y)`$ has to decrease in $`y`$ for every
patient. Otherwise the model claims that more patients are above 8 than
above 7 (equivalently, fewer are below 8 than below 7). If varying
effects are simply added to separate intercepts, nothing prevents this.
The spline is built from increasing functions subtracted with positive
weights, so it cannot happen. [The parameterization in
pictures](https://scjohannes.github.io/cppo/articles/parameterization.md)
shows how this works.

**A density.** A smooth distribution function has a derivative. Exact
values contribute their density to the likelihood, and censored values
the probability of their range, so exact values, detection limits and
ranges fit into one likelihood. The density is also needed for
[composite
endpoints](https://scjohannes.github.io/cppo/articles/composite-theory.md)
whose event depends on the outcome, where the model averages over all
values up to the cutoff. Step functions can handle censoring too, but
ranges that overlap need special algorithms.

**Few parameters.** Standard errors of risk differences, clustered
covariance matrices, estimation of the penalty, and Hamiltonian Monte
Carlo sampling in
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) all
work with the vector of all parameters. It is small here, and stays
small as the trial grows. `marginaleffects` also recomputes the
predictions for each parameter (or posterior draw), so about ten
parameters are far more convenient than several hundred.

**Any cutoff.** The estimated probability changes smoothly between
observed values.

### What the spline costs

- **The number of basis functions has to be chosen.** It rarely matters
  much. Estimates at the cutoff hardly change beyond a `df` of about 5
  ([example](https://scjohannes.github.io/cppo/articles/model-and-likelihood.html#the-spline)).
- **Smoothness is an assumption.** The spline cannot follow jumps. If
  many patients share the same value, because of coarse rounding or a
  true point mass such as zero, probabilities near that value will be
  off. Enter rounded values [as
  ranges](https://scjohannes.github.io/cppo/articles/detection-limits.html#rounded-values),
  or use `orm()`.
- **Transforming the outcome changes the result slightly**, because a
  smooth curve in $`y`$ is not exactly the same as a smooth curve in
  $`\log y`$. The knots are quantiles, which keeps the difference small.
- **It says nothing beyond the observed range.** The curve is constant
  there. The same is true of the step function.
- **Fitting is harder.** In
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md),
  models with `non_po` sometimes do not converge at the first attempt.
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
  explores the full posterior with HMC and takes longer to run.

## The estimand

**First ask whether you need a cutoff at all.** A contrast on the
original scale, such as a difference in means, is often preferable. It
does not depend on a threshold, and thresholds are often poorly
justified. `cppo` does not make a weak threshold any better. It is for
cases in which a risk difference at $`c`$ is wanted or required, because
the responder endpoint is established or because clinicians find it
easier to use. The aim is then to estimate it without paying the full
price of dichotomization.

The target is the same as that of the dichotomized analysis:

``` math
\Delta(c) = E_X\{P(Y \le c \mid A = 1, X) - P(Y \le c \mid A = 0, X)\}.
```

[`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html)
estimates it by standardization (g-computation): predict for every
patient under both treatments and average. In a randomized trial this is
the unconditional risk difference, whichever covariates are in the
model. Adjustment only affects precision.

The **odds ratio** does depend on the covariates. The coefficient of
treatment is a log odds ratio *conditional on the covariates*. Because
odds ratios are not collapsible, it moves away from zero as prognostic
covariates are added, even in a randomized trial. Two analyses with
different covariates estimate different odds ratios. If you need an odds
ratio that does not depend on the adjustment set, ask for the marginal
one:

``` r

library(cppo)
library(marginaleffects)

fit <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)

exp(-coef(fit)["armdrug"]) # conditional on baseline (for Y <= 7)
#> armdrug 
#>   2.057
avg_comparisons(fit, variables = "arm", comparison = "lnoravg", transform = exp)
#> 
#>  Estimate Pr(>|z|)    S 2.5 % 97.5 %
#>      1.97   <0.001 17.8  1.48   2.64
#> 
#> Term: arm
#> Type: response
#> Comparison: ln(odds(drug) / odds(control))
```

Standard errors from
[`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html)
treat the covariates as fixed.

## Where the efficiency comes from

Under proportional odds and a small effect, the information about the
log odds ratio in an ordinal outcome with category probabilities $`p_k`$
is proportional to $`1 - \sum_k p_k^3`$ (Whitehead 1993). For a
continuous outcome the sum vanishes. For a binary outcome with
proportion $`p`$ at or below the cutoff,
$`1 - p^3 - (1-p)^3 = 3p(1-p)`$. The relative efficiency of keeping the
outcome continuous is therefore

``` math
\mathrm{RE}(p) = \frac{1}{3p(1-p)} .
```

|                                                     |  50% |  40% |  30% |  20% |  10% |
|:----------------------------------------------------|-----:|-----:|-----:|-----:|-----:|
| Relative efficiency                                 | 1.33 | 1.39 | 1.59 | 2.08 | 3.70 |
| Sample size needed, relative to logistic regression |  75% |  72% |  63% |  48% |  27% |

By the percentage of patients at or below the cutoff (symmetric around
50%) {.table}

With covariates, replace $`p(1-p)`$ by the average of $`p_i(1-p_i)`$,
where $`p_i`$ is the response probability of patient $`i`$. The gain is
then at least as large as in the table, and clearly larger with strong
predictors. The efficiency for the risk difference at $`c`$ is close to
that for the log odds ratio when the effect is moderate, because the
risk difference then hardly depends on the pooled response rate. The
response rate in each arm does depend on it, so the gain there is
smaller.

A `window` that cuts off the lowest fraction $`q_1`$ and the highest
fraction $`q_2`$ of outcomes reduces the numerator to
$`1 - q_1^3 - q_2^3`$. Because of the cubes, moderate windows are cheap.
One that keeps the middle 50% retains 97% of the information.

**The gain comes from the assumption of proportional odds.** A model in
which the treatment effect varies freely with $`y`$ is, without
covariates, equivalent to estimating the two distribution functions
separately. At the cutoff that is hardly better than comparing two
proportions. Everything in between, such as `non_po` with a penalty,
trades one for the other.

## When proportional odds fails

With a single odds ratio, the estimate is an average of the log odds
ratios at all cutoffs, with the most weight on the middle of the outcome
distribution. The estimate of $`\Delta(c)`$ is biased to the extent that
the log odds ratio at $`c`$ differs from this average. A robust
covariance matrix does not help with this.

### What a single odds ratio averages

The weights in this average follow from how many patients fall into each
category.

Take two arms without covariates and an outcome with ordered categories
$`k = 1, \dots, K`$, lowest (best) first. For a continuous outcome,
every distinct value is a category. Let $`\hat p_{ak} = n_{ak} / n_a`$
be the observed proportion of arm $`a`$ in category $`k`$, $`\bar p_k`$
the proportion in both arms together, and $`\hat F_{ak}`$ and
$`\bar F_k`$ the corresponding cumulative proportions, with
$`\bar F_0 = 0`$.

**Seen by category: implied utilities.** The score test of
$`\beta = 0`$, which is the Wilcoxon test, compares the mean of a
utility $`u_k`$ between the arms:

``` math
\sum_{k=1}^{K} (\hat p_{1k} - \hat p_{0k})\, u_k = \hat\theta - \tfrac12,
\qquad u_k = 1 - \frac{\bar F_{k-1} + \bar F_k}{2} .
```

The utility of a category is the share of all patients who did worse,
counting ties as half. It is close to 1 for the best and close to 0 for
the worst category. $`\hat\theta`$ is the probability that a treated
patient has a better outcome than a control patient, again counting ties
as half. One step from $`\beta = 0`$ toward the maximum of the
likelihood gives the log odds ratio (for lower values)

``` math
-\hat\beta \approx \frac{6\,(\hat\theta - \tfrac12)}{1 - \sum_k \bar p_k^3} .
```

The step in utility from one category to the next is
$`u_k - u_{k+1} = (\bar p_k + \bar p_{k+1}) / 2`$. So the distance
between two categories depends only on how many patients are in them.
Clinical importance plays no role.

**Seen by cutoff: weights of the odds ratios.** Let
$`\log\widehat{\mathrm{OR}}_k`$ be the observed log odds ratio for being
in category $`k`$ or lower. Summation by parts, and
$`\hat F_{1k} - \hat F_{0k} \approx \bar F_k (1 - \bar F_k) \log\widehat{\mathrm{OR}}_k`$
for moderate effects, turn the same estimate into

``` math
-\hat\beta \approx \frac{\sum_{k=1}^{K-1} w_k \log\widehat{\mathrm{OR}}_k}{\sum_{k=1}^{K-1} w_k},
\qquad w_k = \bar F_k (1 - \bar F_k)(\bar p_k + \bar p_{k+1}) .
```

A cutoff counts for more if it splits the patients evenly, and if many
patients are in the two categories next to it.

Here is glucose in the example trial, where the odds ratio is not
constant, in six categories:

| Glucose    | Control |  Drug | Implied utility | Cutoff | Log odds ratio | Weight |
|:-----------|--------:|------:|----------------:|-------:|---------------:|-------:|
| 6 or lower |    2.4% |  3.6% |            0.98 |      6 |           0.42 |     2% |
| 6 to 7     |   17.2% | 29.6% |            0.85 |      7 |           0.71 |    33% |
| 7 to 8     |   24.0% | 35.2% |            0.59 |      8 |           1.03 |    47% |
| 8 to 10    |   32.8% | 26.4% |            0.29 |     10 |           1.73 |    16% |
| 10 to 12   |   15.2% |  4.4% |            0.09 |     12 |           2.43 |     2% |
| above 12   |    8.4% |  0.8% |            0.02 |        |                |        |

The weighted average of the log odds ratios is 1.05, and the one-step
estimate is 0.98. `-coef(cppo(glucose ~ arm))` (negated to match “at or
below”), which uses the exact values, gives 0.99. At the target of 7,
the observed log odds ratio is only 0.71, but that cutoff has 33% of the
weight, and the others pull the estimate up.

The utilities may not be the ones you would choose. Going from “7 to 8”
to “8 to 10” costs 0.30. Going from “10 to 12” to “above 12” costs 0.07,
simply because few patients are there.

**For a continuous outcome**, the weight at the cutoff with a fraction
$`v`$ of all patients at or below it is proportional to $`v(1 - v)`$.
The middle half of the patients provides 69% of the weight. A `window`
turns each tail into a single category, whose weight moves to the window
limit. If the window keeps the middle 50%, each limit has 15% of the
weight.

**With covariates**, the same holds for patients with the same
covariates. Their outcomes are ranked against what the model expects for
such patients.

Every summary of an outcome implies utilities. A difference in means
uses the measured value itself. $`\Delta(c)`$ uses 1 up to the cutoff
and 0 above it. A single odds ratio uses ranks. `cppo` reports
$`\Delta(c)`$, but with a single odds ratio it lets the rank-based
average decide how large $`\Delta(c)`$ is. If proportional odds holds,
all cutoffs have the same odds ratio and the weights only affect
precision. Otherwise, they determine the answer, which then also depends
on the mix of patients and on the allocation ratio.

The approximations are good for small and moderate effects. For large
ones, the maximum likelihood estimate still is a compromise between the
cutoffs, but with somewhat different weights.

### A false effect at the cutoff

A particularly unpleasant case is a treatment that changes the spread of
the outcome and leaves $`P(Y \le c)`$ alone. If $`c`$ is not in the
center of the distribution, the model will report an effect at $`c`$
that does not exist. In our simulations of this situation with 500
patients, the model with one odds ratio rejected the true null
hypothesis at $`c`$ in 83.5% of trials, and the parametric augmented
binary method (Wason and Seaman 2013) did so in 79.5% of trials.

### Remedies

There are four.

**A penalized departure (`non_po = ~arm`).** The estimator is a
compromise between the efficient and the unbiased one, with weights
determined by the data. Like every shrinkage estimator, it is biased
toward the simpler model when the departure is real but too small to
detect. Its penalty parameter has a point mass at infinity: in many
samples the result *is* the proportional odds fit, with the standard
error to match. Inference is thus conditional on a data-driven choice,
as it is after a pretest, though less abruptly. In the simulations,
coverage of nominal 95% intervals with 500 patients was 94.4% under
proportional odds and 95.0% with an increasing odds ratio. When the log
odds ratio was constant up to the cutoff and faded to zero above it,
coverage was only 87.5%, power was lower and the mean squared error 20%
higher than with logistic regression.

**A fixed, weak penalty (`non_po_sp = 2`).** This avoids the data-driven
choice. In the simulations, coverage was at least 94.0% in all
scenarios. The gain over logistic regression with 500 patients was
equivalent to 20% to 26% more patients.

**A window.** This removes the influence of the exact values in the
tails. The numbers of patients there still count. It helps when
departures are confined to the tails.

**Full Bayesian averaging
([`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)).**
Instead of fixing the smoothing parameter at its REML mode — where a
boundary estimate at $`\lambda = \infty`$ collapses the model onto
proportional odds —
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) places
a prior on the departure scale $`\tau = 1/\sqrt{\lambda}`$ and
integrates over it jointly with the other parameters via Hamiltonian
Monte Carlo. Uncertainty about whether proportional odds holds then
flows directly into posterior credible intervals, and domain priors on
$`\beta`$ or the departure scale can be set with
[`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md).
See [Bayesian model and
sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md).

Avoid testing proportional odds and then choosing the model. The test
has little power against departures that matter for $`\Delta(c)`$, and
the selection invalidates the confidence interval.

Proportional odds is also assumed for each covariate that is not in
`non_po`. Violations there matter less for the treatment contrast in a
randomized trial, but they can affect the standardized response rates.

## What to use when

| Situation | Suggestion |
|:---|:---|
| You want little bias whatever the odds ratio does | `non_po = ~arm, non_po_sp = 2` |
| You expect a similar odds ratio at most cutoffs, and want the model to adapt if it is wrong | `non_po = ~arm` |
| You have strong reasons to expect one odds ratio | The default |
| You want no assumption about other cutoffs | Standardized logistic regression |
| Small trial (under about 100 per arm) | `non_po = ~arm, non_po_sp = 2` (or [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)). The data can hardly show whether one odds ratio applies |
| You want full posterior uncertainty over departures or informative priors | `bcppo(..., non_po = ~arm)` with [`bcppo_priors()`](https://scjohannes.github.io/cppo/reference/bcppo_priors.md) |

Choose the model before you see the outcome data, and report the
logistic regression alongside. These suggestions are based on our
[simulation
study](https://scjohannes.github.io/cppo/articles/simulation-study.md).

## Standard errors and credible intervals

For frequentist
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) fits:

- If no smoothing parameter was estimated, the default is the inverse of
  the observed information, including the penalty if you fixed one.
- Otherwise, it is the matrix of Wood, Pya and Säfken (2016), which
  allows for estimation of the smoothing parameters. When the estimate
  is at the boundary, the allowance is zero.
- `vcov = "HC0"`, `"HC1"` and `vcov = ~cluster` give sandwich versions,
  conditional on the smoothing parameters. There is no small-sample
  correction beyond $`G/(G-1)`$. With few clusters, prefer a random
  intercept.
- Intervals are of Wald type on the scale you ask for. For response
  rates near 0 or 1, transform, as with `lnratioavg` or `lnoravg` above.

For Bayesian
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) fits:

- Uncertainty comes directly from posterior draws rather than a Wald
  approximation.
  [`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html)
  and
  [`avg_predictions()`](https://rdrr.io/pkg/marginaleffects/man/predictions.html)
  propagate every posterior draw through the standardization formula to
  return posterior summaries and credible intervals on any scale (risk
  differences, risk ratios, or odds ratios).
- [`vcov()`](https://rdrr.io/r/stats/vcov.html) returns the posterior
  covariance matrix of $`\theta`$, and
  [`confint()`](https://rdrr.io/r/stats/confint.html) returns posterior
  credible intervals.

## Relation to other methods

| Method | Relation to `cppo` |
|:---|:---|
| Logistic regression at $`c`$ | Same estimand. Uses only $`\mathbb 1(Y \le c)`$ and assumes nothing about other cutoffs |
| [`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html), [`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html) | Same model under proportional odds, with a step function for $`\alpha(y)`$. Estimates agree closely. `orm()` is the more mature software and the better choice if you need neither penalized `non_po` nor `marginaleffects` |
| `VGAM::vglm()`, `ordinal::clm()` | Unpenalized partial proportional odds for ordinal outcomes with few categories. Fitted probabilities can be out of order |
| `rmsb::blrm()` | Bayesian semiparametric partial proportional odds (step-function baseline with priors on cutpoints and departures). Comparable in spirit to [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md), which uses the monotone I-spline slope parameterization. `blrm()`’s argument `cppo` (*constrained* partial proportional odds) is unrelated to this package |
| `mlt`, `tram` | Conditional transformation models (Hothorn, Möst and Bühlmann 2018). A close relative: `cppo` belongs to this class, with I-splines in place of Bernstein polynomials and either a REML penalty ([`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)) or hierarchical prior ([`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)) on the departure |
| Linear regression | Assumes normal errors with constant variance. More efficient if that holds. Response rates derived from it are sensitive to skewness |
| Augmented binary method | Parametric normal model for the continuous outcome, optionally paired with a binary event model for composite endpoints (Wason and Seaman 2013). More efficient under homoscedastic normal errors, but sensitive to skewness, heavy tails, heteroscedasticity, and varying odds ratios. See [Composite endpoints: theory](https://scjohannes.github.io/cppo/articles/composite-theory.md) and the [simulation study](https://scjohannes.github.io/cppo/articles/simulation-study.md) |

## Limitations

- **Logit link only.** Proportional hazards and probit models are not
  available.
- **Random intercepts only.**
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
  estimates them by a Laplace approximation, whereas
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
  samples them jointly via HMC. Standardized estimates use the fitted
  group effects and do not integrate over new groups.
- **No extrapolation.** The model is silent about outcomes outside the
  observed or measurable range.
- **Discrete outcomes** need interval censoring or a different model.
  See [Detection limits, ranges and
  rounding](https://scjohannes.github.io/cppo/articles/detection-limits.html#rounded-values).
- **Convergence** in
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) fails
  in a small percentage of fits with `non_po`. There is a warning, and a
  smaller `df` nearly always helps. For
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md),
  inspect
  [`bcppo_diagnostics()`](https://scjohannes.github.io/cppo/reference/bcppo_diagnostics.md)
  for divergences, $`\hat R`$, and effective sample sizes.
- **Clustered standard errors for composite endpoints** need an event
  model from [`glm()`](https://rdrr.io/r/stats/glm.html).
- **Maturity.** The package is new and was written with AI assistance.
  The likelihood and its derivatives are tested against an independent
  implementation, proportional odds fits against
  [`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html), and
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
  posterior modes against
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md).

## References

Altman DG, Royston P (2006). The cost of dichotomising continuous
variables. *BMJ* 332:1080.
[doi:10.1136/bmj.332.7549.1080](https://doi.org/10.1136/bmj.332.7549.1080)

Hothorn T, Möst L, Bühlmann P (2018). Most likely transformations.
*Scandinavian Journal of Statistics* 45:110–134.
[doi:10.1111/sjos.12291](https://doi.org/10.1111/sjos.12291)

Liu Q, Shepherd BE, Li C, Harrell FE (2017). Modeling continuous
response variables using ordinal regression. *Statistics in Medicine*
36:4316–4335. [doi:10.1002/sim.7433](https://doi.org/10.1002/sim.7433)

Tian Y, Li C, Tu S, James NT, Harrell FE, Shepherd BE (2024). Addressing
multiple detection limits with semiparametric cumulative probability
models. *Journal of the American Statistical Association* 119:864–874.
[doi:10.1080/01621459.2024.2315667](https://doi.org/10.1080/01621459.2024.2315667)

Wason JMS, Seaman SR (2013). Using continuous data on tumour
measurements to improve inference in phase II cancer studies.
*Statistics in Medicine* 32:4639–4650.
[doi:10.1002/sim.5867](https://doi.org/10.1002/sim.5867)

Whitehead J (1993). Sample size calculations for ordered categorical
data. *Statistics in Medicine* 12:2257–2271.
[doi:10.1002/sim.4780122404](https://doi.org/10.1002/sim.4780122404)

Wood SN, Pya N, Säfken B (2016). Smoothing parameter and model selection
for general smooth models. *Journal of the American Statistical
Association* 111:1548–1563.
[doi:10.1080/01621459.2016.1180986](https://doi.org/10.1080/01621459.2016.1180986)
