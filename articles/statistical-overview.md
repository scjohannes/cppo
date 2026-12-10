# cppo for statisticians

This page is for readers who are deciding whether `cppo` is appropriate
for an analysis, or who have to defend that decision. It assumes
familiarity with regression modeling and ordinal models. The full
technical specification is in [Model and
likelihood](https://scjohannes.github.io/cppo/articles/model-and-likelihood.md)
and [Penalties and
inference](https://scjohannes.github.io/cppo/articles/penalties-and-inference.md).

## In short

[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) fits a
cumulative logit model to a continuous outcome,

``` math
\operatorname{logit} P(Y \le y \mid x) = \alpha(y) + x^\top\beta,
```

with $`\alpha(y)`$ an unspecified increasing function, represented by a
monotone spline. For variables in `non_po`, the effect may vary smoothly
with $`y`$. The variation is shrunk toward zero by a penalty whose size
is estimated by REML. The model is then used to estimate $`P(Y \le c)`$
at a cutoff $`c`$, usually standardized over the covariates to give a
marginal risk difference.

Compared with dichotomizing at $`c`$ and fitting a logistic regression,
this is more efficient if the effect is (nearly) the same at all
cutoffs, and biased if it is not and the model is not allowed to find
out.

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
model. Adjustment affects precision and not the estimand.

This is not true of the **odds ratio**. The coefficient of treatment is
a log odds ratio *conditional on the covariates*. Because odds ratios
are not collapsible, it moves away from zero as prognostic covariates
are added, even in a randomized trial. Two analyses with different
covariates estimate different odds ratios. If you need an odds ratio
that does not depend on the adjustment set, ask for the marginal one:

``` r

library(cppo)
library(marginaleffects)

fit <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)

exp(coef(fit)["armdrug"]) # conditional on baseline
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

**The gain comes from the assumption and not from the spline.** A model
in which the treatment effect varies freely with $`y`$ is, without
covariates, equivalent to estimating the two distribution functions
separately. At the cutoff that is hardly better than comparing two
proportions. Everything in between, such as `non_po` with a penalty,
trades one for the other.

## When proportional odds fails

With a single odds ratio, the maximum likelihood estimate converges to
an average of $`\log\mathrm{OR}(y)`$ over the outcome distribution, with
the most weight on the middle. The estimate of $`\Delta(c)`$ is biased
to the extent that the log odds ratio at $`c`$ differs from this
average. A robust covariance matrix does not help with this.

A particularly unpleasant case is a treatment that changes the spread of
the outcome and leaves $`P(Y \le c)`$ alone. If $`c`$ is not in the
center of the distribution, the model will report an effect at $`c`$
that does not exist. In our simulations of this situation with 500
patients, the model with one odds ratio rejected the true null
hypothesis at $`c`$ in 84% of trials.

There are three remedies.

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
coverage was only 87.5%, and power was lower than with logistic
regression.

**A fixed, weak penalty (`non_po_sp = 2`).** This avoids the data-driven
choice. In the simulations, coverage was at least 94.0% in all
scenarios. The gain over logistic regression with 500 patients was
equivalent to 20% to 26% more patients.

**A window.** This removes the influence of the exact values in the
tails but not of the numbers of patients there. It helps when departures
are confined to the tails.

Testing proportional odds and then choosing the model is not a fourth
remedy. The test has little power against departures that matter for
$`\Delta(c)`$, and the selection invalidates the confidence interval.

Proportional odds is also assumed for each covariate that is not in
`non_po`. Violations there matter less for the treatment contrast in a
randomized trial, but they can affect the standardized response rates.

## What to use when

| Setting | Suggestion |
|:---|:---|
| Confirmatory trial, robustness first | Standardized logistic regression as primary analysis, `cppo` as supportive |
| Confirmatory trial, `cppo` as primary analysis | `non_po = ~arm, non_po_sp = 2`, prespecified, with logistic regression as sensitivity analysis |
| Exploratory analysis, secondary endpoints | `non_po = ~arm`, with logistic regression alongside |
| Small trial (under about 100 per arm) | As for confirmatory trials. One odds ratio only if it is tenable on subject-matter grounds, since the data will not tell you |

These are our suggestions and not established guidance. The [simulation
study](https://scjohannes.github.io/cppo/articles/simulation-study.md)
has the numbers behind them.

## Standard errors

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

## Relation to other methods

| Method | Relation to `cppo` |
|:---|:---|
| Logistic regression at $`c`$ | Same estimand. Uses only $`\mathbb 1(Y \le c)`$ and assumes nothing about other cutoffs |
| [`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html), [`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html) | Same model under proportional odds, with a step function for $`\alpha(y)`$. Estimates agree closely. `orm()` is the more mature software and the better choice if you need neither penalized `non_po` nor `marginaleffects` |
| `VGAM::vglm()`, `ordinal::clm()` | Unpenalized partial proportional odds for ordinal outcomes with few categories. Fitted probabilities can be out of order |
| `rmsb::blrm()` | Bayesian partial proportional odds, with priors on the departure. Its argument `cppo`, for *constrained* partial proportional odds, is unrelated to this package |
| `mlt`, `tram` | Conditional transformation models (Hothorn, Möst and Bühlmann 2018). A close relative: `cppo` belongs to this class, with I-splines for Bernstein polynomials and a REML penalty on the departure |
| Linear regression | Assumes normal errors with constant variance. More efficient if that holds. Response rates derived from it are sensitive to skewness |
| Augmented binary method | Composite endpoints with a normal model for the continuous part (Wason and Seaman 2013). See [Composite endpoints: theory](https://scjohannes.github.io/cppo/articles/composite-theory.md) |

## Limitations

- **Logit link only.** Proportional hazards and probit models are not
  available.
- **Random intercepts only**, estimated by a Laplace approximation.
  Standardized estimates use the estimated group effects and do not
  integrate over new groups.
- **No extrapolation.** The model is silent about outcomes outside the
  observed or measurable range.
- **Discrete outcomes** need interval censoring or a different model.
  See [Detection limits, ranges and
  rounding](https://scjohannes.github.io/cppo/articles/detection-limits.html#rounded-values).
- **Convergence** fails in a small percentage of fits with `non_po`.
  There is a warning, and a smaller `df` nearly always helps.
- **Clustered standard errors for composite endpoints** are not
  available.
- **Maturity.** The package is new and was written with AI assistance.
  The likelihood and its derivatives are tested against an independent
  implementation, and proportional odds fits against
  [`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html). Validate it
  yourself before relying on it for a regulatory submission.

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
