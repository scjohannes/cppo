# Penalties and inference

This article continues [Model and
likelihood](https://scjohannes.github.io/cppo/articles/model-and-likelihood.md)
and uses its notation. The exact same penalty matrices $`S_m`$ serve
both estimation engines in `cppo`: in
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md), they
define the penalized log-likelihood maximized under Laplace REML
(covered below); in
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md), they
define the Gaussian prior precision matrices $`\lambda_m S_m`$ for
Hamiltonian Monte Carlo sampling (covered in [Bayesian model and
sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md)).

In [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md), the
parameters $`\theta = (\beta, \eta, d)`$ maximize a penalized
log-likelihood,

``` math
\ell_p(\theta, \lambda) = \ell(\theta) -
\tfrac12 \sum_m \lambda_m\, \theta^\top S_m\, \theta .
```

Each $`S_m`$ is a fixed matrix that acts on one block of $`\theta`$, and
each $`\lambda_m \ge 0`$ is a smoothing parameter. The baseline weights
$`\eta`$ and ordinary covariates are never penalized. A model without
`non_po`, `s()` or random intercepts is therefore fitted by plain
maximum likelihood.

| Term | Block | Penalty | Limit as $`\lambda \to \infty`$ |
|:---|:---|:---|:---|
| `non_po = ~arm` | $`d_{\text{arm}}`$ | $`S_y`$, below | Proportional odds |
| `s(age)` | spline coefficients | Integrated squared second derivative | Linear effect |
| random intercept for `site` | group effects | Identity matrix | No group differences |
| `non_po = ~s(age)` | $`d`$ on a grid | Two penalties, below | Proportional odds (for $`\lambda_y`$) |

## The penalty on non-proportional odds

For a single `non_po` column, $`d = (d_1, \dots, d_J)`$ holds the log
ratios of the weights. The penalty matrix is

``` math
S_y = \frac{J}{\operatorname{tr}(S^\ast)}\, S^\ast, \qquad
S^\ast = I_J + \kappa\, D^\top D,
```

where $`D`$ takes first differences, so that

``` math
d^\top S^\ast d = \sum_{j} d_j^2 + \kappa \sum_{j} (d_{j+1} - d_j)^2 .
```

The two sums have different jobs.

- **The first sum shrinks toward proportional odds.** Without it, a
  uniform shift $`d_1 = \dots = d_J`$ would be free, since all its
  differences are zero. Such a shift is a change in spread between the
  arms. It is a genuine violation of proportional odds, and the model
  could never return to the simple case.
- **The second sum prefers smooth departures.** Without it, a zigzag
  would cost no more than a trend of the same size.

`cppo_control(penalty_ratio = )` sets $`\kappa`$, 1 by default. The
scaling factor keeps the average diagonal element at 1, so that a value
such as `non_po_sp = 2` means roughly the same for different `df` and
$`\kappa`$.

What the two parts of the penalty do

Think of the penalty as springs. Hollow rings are unpenalized estimates
(drag them), solid dots the penalized ones. **Ridge springs** pull each
d_(j) toward 0, that is, toward proportional odds. **Roughness springs**
pull neighbors together. Schematic: every d_(j) is taken to be estimated
equally well.

Uniform shift

Zigzag

Trend plus noise

κ = 0

κ = 1 (default)

κ = 50

Overall strength **λ** 2.0 Roughness share **κ** 1.0

**Deviations d_(j)**drag the rings

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjItc3ByaW5ncyIgdmlld2JveD0iMCAwIDQ2MCAyNDUiIGNsYXNzPSJjcHBvLXN2ZyI+PC9zdmc+)

**Implied log odds ratio (Y ≥ y)**dashed: unpenalized

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjItbG9yIiB2aWV3Ym94PSIwIDAgMzIwIDI0NSIgY2xhc3M9ImNwcG8tc3ZnIj48L3N2Zz4=)

**The eight eigenvectors of the penalty and their relative cost** smooth
is cheap, jagged is expensive

A factor with several levels contributes one such block per column, all
with the same $`\lambda`$. The result then depends somewhat on which
level is the reference. Different terms have separate $`\lambda`$.

### A Gaussian prior in disguise

The penalty is the log density of $`d \sim N(0, (\lambda S_y)^{-1})`$,
up to a constant. This helps to judge a fixed `non_po_sp`:

``` r

J <- 8
S <- diag(J) + crossprod(diff(diag(J)))
S <- S / mean(diag(S))

sapply(c("0.5" = 0.5, "2" = 2, "10" = 10, "50" = 50), function(sp) {
  sd_d <- sqrt(mean(diag(solve(sp * S))))
  c(sd_of_d = sd_d, typical_slope_ratio = exp(sd_d))
})
#>                       0.5      2     10     50
#> sd_of_d             1.654 0.8268 0.3698 0.1654
#> typical_slope_ratio 5.226 2.2861 1.4474 1.1798
```

With `non_po_sp = 2`, slopes of $`H`$ that differ between the arms by a
factor of 2.3 are only one prior standard deviation from proportional
odds. That is a weak prior. With `non_po_sp = 50`, one standard
deviation is a difference of about 18%.

In [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md),
this correspondence is explicit:
$`d \mid \tau \sim N(0, \tau^2 S_y^{-1})`$ with $`\lambda = 1/\tau^2`$.
Fixing `non_po_sp` sets $`\tau = \text{non\_po\_sp}^{-1/2}`$ identically
to [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md),
while leaving it unset places a prior on $`\tau`$ and samples it jointly
with $`\theta`$ via HMC (see [Bayesian model and
sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md)).

### Smooth terms in `non_po`

`non_po = ~ s(age, k = K + 1)` represents the departure by $`K`$ spline
columns in age, each with $`J`$ deviations along the outcome. The
$`K \times J`$ coefficients are penalized in both directions:

``` math
\lambda_y\,(I_K \otimes S_y) + \lambda_x\,(S_x \otimes I_J),
```

where $`S_x`$ is the penalty of the age spline. The two smoothing
parameters are estimated separately (or given separate scale priors in
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)),
because there is no reason for the surface to be equally smooth along
age and along the outcome.

Three ways for age to enter the model

The surface shows the effect of age on the log odds of being at or above
y, for every age and every y. Drag to rotate it, and move the sliders to
cut through it. Schematic example.

SMOOTH, PROPORTIONAL

y ~ arm + s(age)

Curved in age, the same at every y.

LINEAR, NON-PROPORTIONAL

non_po = ~ age

Straight in age, varies with y.

SMOOTH, NON-PROPORTIONAL

non_po = ~ s(age)

Curved in age, varies with y.

**Effect of age**

Drag to rotate ·

Reset

**Across y, at one age** age 68

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjMtc3kiIHZpZXdib3g9IjAgMCAzMjAgMTEyIiBjbGFzcz0iY3Bwby1zdmciPjwvc3ZnPg==)

**Across age, at one y** y 8

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjMtc2EiIHZpZXdib3g9IjAgMCAzMjAgMTEyIiBjbGFzcz0iY3Bwby1zdmciPjwvc3ZnPg==)

**Coefficients and penalties** 2 penalties (λ_(y), λ_(age))

![](data:image/svg+xml;base64,PHN2ZyBpZD0idjMtbmV0IiB2aWV3Ym94PSIwIDAgMzIwIDk4IiBjbGFzcz0iY3Bwby1zdmciPjwvc3ZnPg==)

Note the size of the last model. With the default $`k = 6`$ and
$`J = 8`$ it has 40 coefficients for the departure alone.

## Estimating the smoothing parameters

Smoothing parameters that are not fixed by the user maximize the Laplace
approximation to the restricted marginal likelihood (REML), as proposed
by Wood (2011). In terms of $`\rho = \log\lambda`$,
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
minimizes

``` math
\mathcal V(\rho) = -\ell_p(\hat\theta_\rho, \rho)
+ \tfrac12 \log\left|\mathcal H_\rho\right|
- \tfrac12 \log\left|S_\rho\right|_+ ,
```

where $`S_\rho = \sum_m e^{\rho_m} S_m`$, $`\mathcal H_\rho`$ is the
Hessian of $`-\ell_p`$ at $`\hat\theta_\rho`$, and $`|\cdot|_+`$ is the
product of the nonzero eigenvalues. Seen as an empirical Bayes method,
this picks the prior variance under which the data are most likely.

With one free parameter, the search uses a coarse grid followed by
Brent’s method. With several, it uses a quasi-Newton method with
gradients from implicit differentiation. The bounds are
`cppo_control(sp_min = )` ($`10^{-4}`$) below and `sp_max` above, where
`Inf` means $`10^8`$.

**Estimates at the upper bound are common and harmless.** When the data
show no more departure from proportional odds than chance would produce,
the criterion decreases all the way to $`\lambda = \infty`$. For HbA1c
in the example trial this happens, and for glucose it does not:

``` r

for (y in c("hba1c", "glucose")) {
  f <- cppo(reformulate(c("arm", "baseline"), y),
    non_po = ~arm, data = diabetes_trial, cutoff = 7)
  cat(sprintf("%-8s lambda = %-8.3g  edf of the departure = %.2f\n",
    y, f$lambdas, f$edf_per_term))
}
#> hba1c    lambda = 1e+08     edf of the departure = 0.00
#> glucose  lambda = 13.9      edf of the departure = 2.68
```

If proportional odds holds, expect this in more than half of all
samples, as for other variance components whose true value is zero. By
contrast,
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) does
not fix $`\lambda`$ at a single point estimate; it places a continuous
prior on $`\tau_m = \lambda_m^{-1/2}`$ and integrates over it jointly
with $`\theta`$, so uncertainty about the departure scale is carried
into the posterior (see [Bayesian model and
sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md)).

## Effective degrees of freedom and AIC

Penalized coefficients count for less than one parameter each. The
effective degrees of freedom are

``` math
\mathrm{edf} = \operatorname{tr}\left(I - \mathcal H^{-1} S_\lambda\right),
```

which lies between the number of unpenalized parameters and the total.
[`logLik()`](https://rdrr.io/r/stats/logLik.html) reports this number as
`df`, and [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`BIC()`](https://rdrr.io/r/stats/AIC.html) use it.

Two cautions. First, this is the *conditional* AIC without a correction
for the estimation of $`\lambda`$ (Wood, Pya and Säfken 2016 discuss
one). It strongly favors the more complex model: whenever the estimated
penalty is finite, it nearly always prefers `non_po` or the random
intercept. In a small simulation with proportional odds true, it did so
in more than a third of samples. Do not use it to decide whether
proportional odds holds or whether a random intercept is needed. Second,
likelihoods are only comparable between models for the same data.
Changing `window` changes the data.

## Covariance matrices

For frequentist
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) fits,
`vcov(fit, type = )` offers the following (for
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) fits,
[`vcov()`](https://rdrr.io/r/stats/vcov.html) returns the posterior
sample covariance of $`\theta`$ and `marginaleffects` propagates
posterior draws directly without a Wald approximation). In
`marginaleffects`, the `vcov` argument accepts `"model"`, `"HC0"`,
`"HC1"` and a cluster formula. The type `"unconditional"` is already the
default there when a smoothing parameter was estimated. Do not ask for
it by name: `marginaleffects` uses the word for something else and stops
with an error.

| `type` | Formula | Accounts for |
|:---|:---|:---|
| `"model"` | $`\mathcal H^{-1}`$ | Sampling variation, $`\lambda`$ taken as known |
| `"unconditional"` | $`\mathcal H^{-1}`$ + two corrections | Also estimation of $`\lambda`$ |
| `"HC0"`, `"HC1"` | Sandwich | Misspecification of the likelihood, $`\lambda`$ as known |
| `cluster = ~site` | Clustered sandwich | Correlation within groups, $`\lambda`$ as known |

The default is `"unconditional"` if any smoothing parameter was
estimated and `"model"` otherwise.

**Model-based.** $`\mathcal H^{-1}`$ is the posterior covariance matrix
under the prior above. For penalized terms, the resulting intervals make
an allowance for smoothing bias on average over the function (Nychka
1988; Marra and Wood 2012). They do not guarantee coverage at any single
point.

**Unconditional.** Following Wood, Pya and Säfken (2016),

``` math
V = \mathcal H^{-1}
+ \frac{\partial\hat\theta}{\partial\rho}\, V_\rho \left(\frac{\partial\hat\theta}{\partial\rho}\right)^{\!\top}
+ V_R .
```

The second term reflects that $`\hat\theta`$ moves with $`\rho`$. The
third reflects that the *width* of the posterior moves with it, and is
computed from the derivative of the matrix square root of
$`\mathcal H^{-1}`$, ignoring that the likelihood part of $`\mathcal H`$
also depends on $`\rho`$. $`V_\rho`$ is the inverse Hessian of
$`\mathcal V`$, with its eigenvalues kept from exceeding 25, since the
criterion is flat near the upper bound.

At the bound itself the corrections vanish and the standard errors equal
those of the proportional odds model. They then describe the precision
*if proportional odds is true* and leave out the uncertainty about that
assumption. The [simulation
study](https://scjohannes.github.io/cppo/articles/simulation-study.md)
shows what this means for coverage.

**Sandwich.** With per-observation scores $`s_i`$,

``` math
V = \mathcal H^{-1} \Big(\sum_g u_g u_g^\top\Big) \mathcal H^{-1}, \qquad
u_g = \sum_{i \in g} s_i - \frac{S_\lambda\hat\theta}{G} .
```

Here $`g`$ runs over the $`G`$ clusters, or over single observations
without clustering. The subtraction is needed because at a penalized
maximum the scores sum to $`S_\lambda\hat\theta`$. HC1 multiplies by
$`n / (n - \mathrm{edf})`$. Clustered versions multiply by
$`G / (G - 1)`$ unless `cadjust = FALSE`.

With two or more clustering variables, `cluster = ~ site + physician`,
the matrices for each variable and their intersections are added and
subtracted as in Cameron, Gelbach and Miller (2011). The result can have
negative eigenvalues, which are set to zero unless `fix = FALSE`.

Sandwich matrices repair the standard errors for the wrong likelihood.
They do not repair the estimate. If proportional odds fails, the
estimate at the cutoff stays biased.

### What marginal estimates add

[`avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html)
passes the chosen matrix through the delta method. It treats the
observed covariates as fixed, so the interval refers to the average
effect *among patients like those in the study*. Adding the sampling
variation of the covariates usually changes little.

## Random intercepts

A random intercept for $`G`$ groups adds $`G`$ indicator columns to
$`x`$ with penalty $`\lambda\, u^\top u`$, which is the prior
$`u_g \sim N(0, 1/\lambda)`$. The reported standard deviation is
$`\hat\lambda^{-1/2}`$, and
[`cppo_ranef()`](https://scjohannes.github.io/cppo/reference/cppo_ranef.md)
returns the modes $`\hat u_g`$.

In [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md), the
marginal likelihood is computed by a Laplace approximation, as
`lme4::glmer()` does by default. This works well when groups are
reasonably large. With two or three observations per group, variance
estimates can be too small. The solver uses dense matrices, so fitting
becomes slow beyond a few hundred groups. For small cluster sizes or
full uncertainty over $`\tau_{\text{re}}`$,
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
samples $`u_g`$ and $`\tau_{\text{re}}`$ jointly via HMC using a
non-centered parameterization, without a Laplace approximation.

## Numerical notes

The notes below apply to
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)’s
Newton/REML solver; for
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)’s HMC
sampler and
[`bcppo_diagnostics()`](https://scjohannes.github.io/cppo/reference/bcppo_diagnostics.md),
see [Bayesian model and
sampling](https://scjohannes.github.io/cppo/articles/bayesian-model.md).

- `fit$converged` is `TRUE` if the Newton iterations reached the
  tolerance at the selected $`\lambda`$. The search for $`\lambda`$
  itself is not monitored. Otherwise there is a warning, and neither
  standard errors nor effective degrees of freedom should be used.
- The usual culprit is a likelihood that is nearly flat in some
  $`\eta_j`$: a weight heads for zero, $`\eta_j \to -\infty`$. The
  solver detects and removes such directions in most cases. When it does
  not, a smaller `df` (6 or 5) nearly always solves the problem.
- The C++ code is checked against a separate R implementation of the
  likelihood and its derivatives in the package tests.

## References

Cameron AC, Gelbach JB, Miller DL (2011). Robust inference with multiway
clustering. *Journal of Business & Economic Statistics* 29:238–249.
[doi:10.1198/jbes.2010.07136](https://doi.org/10.1198/jbes.2010.07136)

Marra G, Wood SN (2012). Coverage properties of confidence intervals for
generalized additive model components. *Scandinavian Journal of
Statistics* 39:53–74.
[doi:10.1111/j.1467-9469.2011.00760.x](https://doi.org/10.1111/j.1467-9469.2011.00760.x)

Nychka D (1988). Bayesian confidence intervals for smoothing splines.
*Journal of the American Statistical Association* 83:1134–1143.
[doi:10.1080/01621459.1988.10478711](https://doi.org/10.1080/01621459.1988.10478711)

Wood SN (2011). Fast stable restricted maximum likelihood and marginal
likelihood estimation of semiparametric generalized linear models.
*Journal of the Royal Statistical Society B* 73:3–36.
[doi:10.1111/j.1467-9868.2010.00749.x](https://doi.org/10.1111/j.1467-9868.2010.00749.x)

Wood SN, Pya N, Säfken B (2016). Smoothing parameter and model selection
for general smooth models. *Journal of the American Statistical
Association* 111:1548–1563.
[doi:10.1080/01621459.2016.1180986](https://doi.org/10.1080/01621459.2016.1180986)
