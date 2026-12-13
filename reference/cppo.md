# Fit a continuous proportional odds model

`cppo()` works like a logistic regression for the question "is the
outcome at or below the cutoff?", but it uses the measured outcome
instead of a yes/no version of it. It models all cutoffs at once, which
usually gives a more precise answer at the one you care about.

## Usage

``` r
cppo(
  formula,
  data = NULL,
  non_po = NULL,
  cutoff = NULL,
  window = NULL,
  df = 8L,
  knots = NULL,
  non_po_sp = NULL,
  sp_max = Inf,
  weights = NULL,
  subset = NULL,
  na.action = stats::na.omit,
  control = cppo_control()
)
```

## Arguments

- formula:

  The outcome and covariates, as in `y ~ arm + age`. Besides ordinary
  terms you can use:

  - `s(age)` or `s(age, k = 6)` for a smooth, possibly curved effect.
    `k` limits its flexibility (default 8, at least 4).

  - `(1 | site)` for a random intercept, and `(1 | hospital/ward)` for
    nested ones. Random slopes are not supported.

  The outcome must be numeric, or a
  [`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md)
  object if some values are censored.
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) and
  [`rms::Ocens()`](https://rdrr.io/pkg/rms/man/Ocens.html) objects also
  work.

- data:

  A data frame.

- non_po:

  A one-sided formula with the variables whose odds ratio may change
  with the cutoff, such as `~ arm`. These variables should normally also
  appear in `formula`. The amount of change is penalized, so the model
  stays close to proportional odds unless the data suggest otherwise.

- cutoff:

  The cutoff of interest on the scale of the outcome. It becomes the
  default for predictions and makes coefficients refer to this point. It
  should lie inside the range of the data. You can still ask for other
  cutoffs after fitting.

- window:

  Two numbers, `c(lower, upper)`, on either side of `cutoff`. Outcomes
  outside the window are only used as "below `lower`" or "above
  `upper`". This protects the result at the cutoff from odd values far
  away, at some cost in precision.

- df:

  Number of basis functions for the shape of the outcome distribution,
  at least 3. The default of 8 suits most data. Try 6 or 5 if the model
  does not converge.

- knots:

  Interior knots of the spline, to replace the automatic choice based on
  `df`. Rarely needed.

- non_po_sp:

  Strength of the penalty on `non_po` terms. `NULL`, the default,
  estimates it by restricted maximum likelihood (REML). A positive
  number fixes it: small values such as 2 allow a lot of change across
  cutoffs, large values enforce proportional odds. Use a named vector
  for different values per term. `NA` means "estimate this one".

- sp_max:

  Upper limit for estimated penalties. Rarely needed.

- weights:

  Optional non-negative case weights, a column of `data`.

- subset:

  Optional condition that selects rows of `data`.

- na.action:

  What to do with missing values. By default, incomplete rows are
  dropped.

- control:

  Numerical settings, see
  [`cppo_control()`](https://scjohannes.github.io/cppo/reference/cppo_control.md).

## Value

An object of class `cppo`. Useful next steps:

- `marginaleffects::avg_comparisons(fit, variables = "arm")` for the
  difference in response rates, and
  [`avg_predictions()`](https://rdrr.io/pkg/marginaleffects/man/predictions.html)
  for the rates.

- [`summary()`](https://rdrr.io/r/base/summary.html) for coefficients. A
  **positive** coefficient means that **higher** outcomes are more
  likely (matching
  [`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html)). With `non_po`,
  the coefficient refers to the cutoff.

- [predict()](https://scjohannes.github.io/cppo/reference/predict.cppo.md)
  for probabilities, means and quantiles.

- [vcov()](https://scjohannes.github.io/cppo/reference/vcov.cppo.md) for
  robust and clustered covariance matrices.

- [`AIC()`](https://rdrr.io/r/stats/AIC.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html),
  [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`update()`](https://rdrr.io/r/stats/update.html) work as usual.

## Details

By default, each covariate has one odds ratio that applies at every
cutoff (proportional odds). Variables named in `non_po` may have odds
ratios that change with the cutoff.

New to the package? Start with
[`vignette("cppo")`](https://scjohannes.github.io/cppo/articles/cppo.md),
also at <https://scjohannes.github.io/cppo/>.

## If the model does not converge

`cppo()` warns if it did not converge. Do not use such a fit: its
standard errors can be badly wrong. Refit with a smaller `df`, for
example `df = 6`.

## The model

\$\$\mathrm{logit}\\P(Y \ge y \mid x, z) = x^\top\beta - \sum\_{j=1}^J
\exp\Big(\eta_j + \sum_k z_k d\_{kj}\Big)\\\tilde I_j(y),\$\$ where the
\\\tilde I_j\\ are increasing spline functions that are zero at
`cutoff`, and \\z\\ holds the `non_po` variables. The weights are
positive for any parameter value, so fitted exceedance functions always
decrease (and fitted distribution functions always increase). See
[`vignette("model-and-likelihood")`](https://scjohannes.github.io/cppo/articles/model-and-likelihood.md)
and
[`vignette("penalties-and-inference")`](https://scjohannes.github.io/cppo/articles/penalties-and-inference.md).

## See also

[`vignette("varying-odds-ratios")`](https://scjohannes.github.io/cppo/articles/varying-odds-ratios.md)
on `non_po` and `window`,
[`vignette("covariates-and-sites")`](https://scjohannes.github.io/cppo/articles/covariates-and-sites.md)
on smooth terms and random intercepts,
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
for composite endpoints.

## Examples

``` r
# How many more patients reach an HbA1c of 7.0 or lower on the drug?
fit <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)
summary(fit)
#> Continuous Partial Proportional Odds (cppo) Model Summary
#> Formula: hba1c ~ arm + baseline
#> Cutoff:  7
#> 
#> Linear predictor coefficients (vcov = 'model'):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  -5.2734     0.7945  -6.637 3.19e-11 ***
#> armdrug      -0.7214     0.1573  -4.586 4.53e-06 ***
#> baseline      0.8090     0.0982   8.238  < 2e-16 ***
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Obs: 500 | Basis J: 8 | EDF: 11.0000 | LogLik: -613.2071 | Converged: TRUE

if (requireNamespace("marginaleffects", quietly = TRUE)) {
  marginaleffects::avg_comparisons(fit, variables = "arm")
}
#> 
#>  Estimate Std. Error    z Pr(>|z|)    S  2.5 % 97.5 %
#>      0.14     0.0302 4.64   <0.001 18.1 0.0808  0.199
#> 
#> Term: arm
#> Type: response
#> Comparison: drug - control
#> 

# Let the drug's odds ratio change with the cutoff
fit_npo <- cppo(
  glucose ~ arm + baseline,
  non_po = ~ arm,
  data = diabetes_trial,
  cutoff = 7
)
fit_npo
#> Continuous Partial Proportional Odds (cppo) Model
#> Formula: glucose ~ arm + baseline
#> Non-PO:  ~arm
#> Obs: 500 | Basis J: 8 | EDF: 13.6817 | LogLik: -847.9042
#> Cutoff:  7
#> Smoothing parameters (REML):
#> npo:arm 
#> 13.9391 
#> Linear predictor coefficients:
#> (Intercept)     armdrug    baseline 
#>     -4.6311     -0.7381      0.7534 

# Use exact values only between 6 and 8
cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7, window = c(6, 8))
#> Continuous Partial Proportional Odds (cppo) Model
#> Formula: hba1c ~ arm + baseline
#> Non-PO:  <none> (strict proportional odds)
#> Obs: 500 | Basis J: 8 | EDF: 11.0000 | LogLik: -487.4381
#> Cutoff:  7
#> Window:  [6, 8]
#> Linear predictor coefficients:
#> (Intercept)     armdrug    baseline 
#>     -5.5057     -0.7226      0.8385 

# A smooth effect of age and a random intercept for hospital
# \donttest{
cppo(
  hba1c ~ arm + baseline + s(age) + (1 | site),
  data = diabetes_trial,
  cutoff = 7
)
#> Continuous Partial Proportional Odds (cppo) Model
#> Formula: hba1c ~ arm + baseline + s(age) + (1 | site)
#> Non-PO:  <none> (strict proportional odds)
#> Obs: 500 | Basis J: 8 | EDF: 22.0226 | LogLik: -594.3710
#> Cutoff:  7
#> Random effects (Gaussian intercepts):
#>   site (20 levels): sd = 0.3156
#> Smoothing parameters (REML):
#>  s(age) re:site 
#> 32.3880 10.0403 
#> Linear predictor coefficients:
#> (Intercept)     armdrug    baseline 
#>     -5.6096     -0.7612      0.8558 
# }
```
