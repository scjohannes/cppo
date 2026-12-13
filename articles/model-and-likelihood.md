# Model and likelihood

This article documents the model shared by
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
(penalized likelihood and Laplace REML) and
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
(Bayesian Hamiltonian Monte Carlo via `stanli`). It is written for
readers who want to check, extend or reimplement the method. For
guidance on using the package, see [cppo for
statisticians](https://scjohannes.github.io/cppo/articles/statistical-overview.md).

## The model

Let $`Y`$ be a continuous outcome. `cppo` models its conditional
exceedance probability on the logit scale,

``` math
S(y \mid x, z) = P(Y \ge y \mid x, z) = \operatorname{expit}\{H(y \mid x, z)\}, \qquad
H(y \mid x, z) = x^\top\beta - \sum_{j=1}^{J} w_j(z)\,\tilde I_j(y),
```

so that the cumulative distribution function is
$`F(y \mid x, z) = P(Y \le y \mid x, z) = 1 - S(y \mid x, z) = \operatorname{expit}\{-H(y \mid x, z)\}`$,
with weights that are positive by construction,

``` math
w_j(z) = \exp\Big(\eta_j + \sum_{k=1}^{K} z_k d_{kj}\Big) > 0 .
```

- $`x`$ holds the intercept, the covariates, the basis columns of `s()`
  terms and the group indicators of random intercepts.
- $`\tilde I_1, \dots, \tilde I_J`$ are increasing functions of $`y`$,
  defined below.
- $`\eta_j`$ sets the shape of the distribution at $`z = 0`$.
- $`z`$ holds the covariates named in `non_po`. Their coefficients
  $`d_{kj}`$ describe departures from proportional odds.

The sign convention matches
[`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html) and
[`MASS::polr()`](https://rdrr.io/pkg/MASS/man/polr.html): a positive
$`\beta`$ shifts probability toward *higher* values ($`Y \ge y`$).

### Proportional odds

Without `non_po`, the weights do not depend on covariates and

``` math
\operatorname{logit} P(Y \ge y \mid x) = \alpha(y) + x_{-}^\top\beta_{-},
```

where $`\alpha(y) = \beta_0 - \sum_{j=1}^{J} e^{\eta_j}\tilde I_j(y)`$
is a decreasing function collecting the intercept and the spline, and
$`x_{-}`$ is $`x`$ without the intercept. The log odds ratio between two
covariate values is the same at every $`y`$. This is the cumulative
logit model, with a smooth $`\alpha(y)`$ in place of one intercept per
distinct outcome value.

### Non-proportional odds

Take a treatment coded $`z \in \{0, 1\}`$ that appears in both formulas
with main coefficient $`\beta_1`$. Its log odds ratio for $`Y \ge y`$ is

``` math
\log \mathrm{OR}(y) = \beta_1 - \sum_{j=1}^J e^{\eta_j}\left(e^{d_j} - 1\right)\tilde I_j(y).
```

It is constant if all $`d_j = 0`$. Because the $`\tilde I_j`$ vanish at
the anchor point, which is the `cutoff`, $`\beta_1`$ is the log odds
ratio *at the cutoff* whatever the $`d_j`$ are.

### Why the deviations act on the slopes

The classical partial proportional odds model (Peterson and Harrell
1990) adds covariate effects to the intercepts,
$`\alpha(y) + \gamma(y) z`$. Nothing then keeps the sum decreasing in
$`y`$. For some covariate values the fitted exceedance probability may
increase (equivalently, the distribution function may decrease), which
implies negative probabilities.

Here, covariates multiply the *slopes* of $`H`$ by positive factors, so
$`H`$ remains strictly decreasing. Every parameter value gives a valid
distribution for every $`z`$, so no constraints are needed during
optimization
([`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)) or
Hamiltonian Monte Carlo sampling
([`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)).
Posterior draws, simulated parameter draws, and finite-difference steps
as used by `marginaleffects` are always valid too. The price is that the
log odds ratio is no longer linear in a continuous $`z`$.

[The parameterization in
pictures](https://scjohannes.github.io/cppo/articles/parameterization.md)
compares the two approaches step by step. The illustration below shows
what the $`d_j`$ do.

How the deviations d_(j) shape the treatment effect

On control, the curve falls with slopes `e`^(`η`_(`j`)), on the drug
with `e`^(`η`_(`j`)` + d`_(`j`)). Pick a pattern, or drag the dots in
panel 1. Up makes the drug curve steeper in that part of the outcome
range, down makes it flatter. Schematic example.

Constant odds ratio

Less spread on drug

Different upper tail

Noise

**1. Deviations d_(j)**drag me

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjEtZCIgdmlld2JveD0iMCAwIDMwMCAyMjAiIGNsYXNzPSJjcHBvLXN2ZyI+PC9zdmc+)

**2. P(Y ≥ y)**always decreasing

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjEtY2RmIiB2aWV3Ym94PSIwIDAgMzAwIDIyMCIgY2xhc3M9ImNwcG8tc3ZnIj48L3N2Zz4=)

**3. Log odds ratio (Y ≥ y)**dot = cutoff

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjEtbG9yIiB2aWV3Ym94PSIwIDAgMzAwIDIyMCIgY2xhc3M9ImNwcG8tc3ZnIj48L3N2Zz4=)

## The spline

The $`I_j`$ are the cubic I-splines of Ramsay (1988). Each rises from 0
to 1 over part of the range of $`y`$. Their derivatives are quadratic
M-splines, $`I_j'(y) = M_j(y) \ge 0`$. Because the spline is subtracted
and the weights are positive, $`H`$ is strictly decreasing between the
boundary knots, with

``` math
H'(y \mid z) = -\sum_{j=1}^J w_j(z)\,M_j(y) < 0 .
```

The functions used in the model are shifted so that they vanish at the
anchor $`y_0`$: $`\tilde I_j(y) = I_j(y) - I_j(y_0)`$.

![Two panels over HbA1c. Top: eight I-spline functions, each rising from
0 to 1 over a different part of the range. Bottom: the fitted function
H, a decreasing curve, for a patient on control with a baseline of 8.
Dotted vertical lines mark the knots and a dashed line the cutoff of
7.](model-and-likelihood_files/figure-html/basis-1.png)

**Knots.** There are $`J = {}`$(number of interior knots) $`+\ 3`$ basis
functions, and `df` sets $`J`$, with a default of 8.

- The boundary knots are the smallest and largest finite values in the
  data (including censoring limits), or the limits of `window`.
- The interior knots are equally spaced quantiles of the exact
  observations. The one closest to `cutoff` is moved onto it. Supply
  `knots` to choose them yourself; the cutoff is still added.
- The anchor $`y_0`$ is the cutoff. If there is none, or if it lies
  outside the boundary knots, it is the median.

**Outside the boundary knots** $`H`$ is constant. The model therefore
assigns some probability to the region below the smallest and above the
largest observation, without saying how it is distributed there.

**How many?** With a few hundred observations, estimates at the cutoff
hardly depend on `df` beyond about 5. A larger basis costs little
because weights that are not needed go to zero. Their $`\eta_j`$ then
drift to large negative values such as $`-25`$, which is harmless.

| `df` | Log-likelihood | Coefficient of drug | Standard error |
|-----:|---------------:|--------------------:|---------------:|
|    4 |         -617.7 |              -0.725 |          0.157 |
|    5 |         -614.9 |              -0.721 |          0.157 |
|    6 |         -614.7 |              -0.721 |          0.157 |
|    8 |         -613.2 |              -0.721 |          0.157 |
|   10 |         -612.0 |              -0.719 |          0.157 |
|   12 |         -611.3 |              -0.719 |          0.157 |

### Comparison with the semiparametric estimator

[`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html) fits the same
proportional odds model with a separate intercept for each distinct
outcome value. The smooth version gives practically the same answer:

| Coefficient |    cppo |     SE |     orm |     SE |
|:------------|--------:|-------:|--------:|-------:|
| drug        | -0.7214 | 0.1573 | -0.7189 | 0.1573 |
| baseline    |  0.8090 | 0.0982 |  0.8054 | 0.0980 |

Both owe their advantage over a logistic regression to the proportional
odds structure. The spline adds a density, and with it a natural way to
penalize departures from proportional odds.

## The likelihood

Each observation is an interval $`[a, b]`$. Writing
$`H_a = H(a \mid x, z)`$, $`S_a = \operatorname{expit}(H_a)`$ and
$`F_a = 1 - S_a`$, its contribution to the log-likelihood is:

| Observation | `cens_y(lower, upper)` | Contribution |
|:---|:---|:---|
| Exact, $`Y = a`$ | `(a, a)` | $`\log S_a + \log(1 - S_a) + \log(-H'_a)`$ |
| Below $`b`$ | `(-Inf, b)` | $`\log(1 - S_b) = \log F_b`$ |
| Above $`a`$ | `(a, Inf)` | $`\log S_a`$ |
| Between $`a`$ and $`b`$ | `(a, b)` | $`\log(S_a - S_b) = \log(F_b - F_a)`$ |
| No information | `(-Inf, Inf)` | $`0`$ |

The interval term is evaluated as
$`\log S_a + \log(1 - S_b) + \log\{1 - e^{-(H_a - H_b)}\}`$, where
$`H_a - H_b > 0`$. This identity holds for the logistic distribution and
avoids subtracting nearly equal numbers. Contributions are multiplied by
`weights` if these are given.

The usual condition applies: given the covariates, the censoring
mechanism must carry no further information about the outcome. Fixed
detection limits satisfy it.

### Window

`window = c(L, U)` replaces each observation by what is known about it
relative to the window. Values below $`L`$ become $`(-\infty, L]`$,
values above $`U`$ become $`[U, \infty)`$, and the boundary knots move
to $`L`$ and $`U`$. An exact value inside is untouched.

The score contributions then depend on an outlying value only through
the side of the window on which it falls. This limits the influence of
the tails but does not remove it: the *number* of patients beyond each
limit, and how it depends on covariates, still informs $`\beta`$. If
proportional odds fails between $`L`$ and the cutoff, a window does not
help.

## Parameters

Both [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) and
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
parameterize the model with the same unconstrained vector
$`\theta = (\beta, \eta, d)`$, returned by `coef(fit)` (penalized MLE
for [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md),
posterior summary for
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)):

| Block | Names | Length |
|:---|:---|:---|
| $`\beta`$ | `(Intercept)`, covariate names, `s(age).1`, `re(site).S01`, … | columns of $`x`$ |
| $`\eta`$ | `eta.1`, …, `eta.J` | $`J`$ |
| $`d`$ | `npo:armdrug.1`, …, `npo:armdrug.J`, … | $`J`$ per column of $`z`$ |

Columns of $`z`$ other than 0/1 indicators and the columns of `s()` are
centered and scaled before fitting, so that a given smoothing parameter
means the same for covariates in different units. The transformation is
stored and applied to new data.

The same model and likelihood are estimated in two ways:

- [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
  maximizes the penalized log-likelihood using Newton’s method with
  analytic first and second derivatives, selecting smoothing parameters
  by Laplace REML. The penalties, smoothing parameter selection, and
  covariance matrices are described in [Penalties and
  inference](https://scjohannes.github.io/cppo/articles/penalties-and-inference.md).
- [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
  places Gaussian and half-Student-$`t`$ or half-Normal priors on the
  same parameter blocks and samples the full joint posterior with
  Hamiltonian Monte Carlo (NUTS) via `stanli`. Priors, spectral
  whitening, and sampling diagnostics are described in [Bayesian model
  and
  sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md).

## Predictions

With estimated $`\hat H(y \mid x, z)`$ and boundary knots $`\ell < u`$,
[`predict()`](https://rdrr.io/r/stats/predict.html) returns:

| `type` | Quantity |
|:---|:---|
| `"cdf"` | $`\operatorname{expit}\{-\hat H(c)\}`$ at each `cutoff` $`c`$ |
| `"survival"` | $`\operatorname{expit}\{\hat H(c)\}`$ |
| `"quantile"` | The $`y`$ in $`[\ell, u]`$ that solves $`\hat H(y) = -\operatorname{logit}(p)`$, or `NA` if there is none |
| `"mean"` | $`\ell + \int_\ell^u \hat S(y)\,dy`$ |
| `"lp"` | $`x^\top\hat\beta`$, which equals $`\hat H(y_0)`$ (the log odds of $`Y \ge y_0`$) at the anchor |

The mean is that of $`\min\{\max(Y, \ell), u\}`$. Without censoring,
$`\ell`$ and $`u`$ are the sample extremes and the distinction is
immaterial. With detection limits, it is the mean of the capped outcome.
With a `window`, it is not returned at all.

Random intercepts enter predictions at their estimated values. Unknown
groups, and all groups if `re_form = NA`, get zero.

Averages over a population, risk differences and risk ratios are left to
`marginaleffects`, which calls
[`predict()`](https://rdrr.io/r/stats/predict.html) and applies the
delta method with `vcov(fit)` for
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) fits, or
propagates the posterior draws directly to produce posterior summaries
and credible intervals for
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) fits.

## References

Liu Q, Shepherd BE, Li C, Harrell FE (2017). Modeling continuous
response variables using ordinal regression. *Statistics in Medicine*
36:4316–4335. [doi:10.1002/sim.7433](https://doi.org/10.1002/sim.7433)

Peterson B, Harrell FE (1990). Partial proportional odds models for
ordinal response variables. *Applied Statistics* 39:205–217.
[doi:10.2307/2347760](https://doi.org/10.2307/2347760)

Ramsay JO (1988). Monotone regression splines in action. *Statistical
Science* 3:425–441.
[doi:10.1214/ss/1177012761](https://doi.org/10.1214/ss/1177012761)
