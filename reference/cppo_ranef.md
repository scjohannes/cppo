# Estimated group effects

For models with random intercepts, such as `(1 | site)`, returns the
estimated effect of each group on the log odds scale. Positive values
mean that higher outcomes are more likely in that group than on average.

## Usage

``` r
cppo_ranef(object, summary = TRUE, prob = 0.95, ...)
```

## Arguments

- object:

  A fitted
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) or
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
  model.

- summary:

  Logical (for
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md) fits
  only); if `TRUE` (default), returns posterior summaries (mean, SD, and
  equal-tailed credible interval) per group level. If `FALSE`, returns
  raw posterior draw matrices.

- prob:

  Credible interval probability for
  [`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
  summaries (default `0.95`).

- ...:

  Not used.

## Value

For [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
models, a list with one named numeric vector per grouping variable and
attribute `"sd"` holding the estimated standard deviations between
groups. For
[`bcppo()`](https://scjohannes.github.io/cppo/reference/bcppo.md)
models, a list with one posterior summary matrix (or draw matrix when
`summary = FALSE`) per grouping variable, with attribute `"sd"` holding
the posterior mean group standard deviations (or draw matrix) and
`"sd_summary"` holding their summaries.

## See also

[`vignette("covariates-and-sites")`](https://scjohannes.github.io/cppo/articles/covariates-and-sites.md)

## Examples

``` r
fit <- cppo(hba1c ~ arm + baseline + (1 | site), data = diabetes_trial, cutoff = 7)
effects <- cppo_ranef(fit)
sort(effects$site)
#>           S16           S01           S20           S17           S02 
#> -0.3703444004 -0.2910904527 -0.2395517088 -0.2278414512 -0.1527183033 
#>           S12           S14           S08           S07           S10 
#> -0.0989139676 -0.0916980126 -0.0725649241 -0.0667854068 -0.0389918445 
#>           S05           S15           S18           S06           S13 
#> -0.0242104429 -0.0005052413  0.1238459547  0.1446630176  0.1469275165 
#>           S09           S03           S11           S19           S04 
#>  0.1732886279  0.2324691143  0.2432191483  0.2906385575  0.3201642195 
attr(effects, "sd")
#>      site 
#> 0.3053031 
```
