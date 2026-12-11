# Coefficients of a cppo model

Returns all parameters of the model. The ones you are likely to want
come first and carry the names of the covariates. A positive value means
that higher outcomes are more likely (matching
[`rms::orm()`](https://rdrr.io/pkg/rms/man/orm.html)). Exponentiate it
to get an odds ratio for higher outcomes. For variables in `non_po`, the
coefficient is the log odds ratio at the cutoff.

## Usage

``` r
# S3 method for class 'cppo'
coef(object, ...)
```

## Arguments

- object:

  A fitted
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) model.

- ...:

  Not used.

## Value

A named numeric vector.

## Details

Further entries describe smooth terms (`s(age).1`, ...), group effects
(`re(site).S01`, ...), the shape of the outcome distribution (`eta.1`,
...) and departures from proportional odds (`npo:armdrug.1`, ...). They
have no simple interpretation.

## See also

[`cppo_ranef()`](https://scjohannes.github.io/cppo/reference/cppo_ranef.md)
for group effects,
[`vignette("model-and-likelihood")`](https://scjohannes.github.io/cppo/articles/model-and-likelihood.md)
for the definition of each parameter.

## Examples

``` r
fit <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)
exp(coef(fit)["armdrug"]) # exceedance odds ratio (Y >= y)
#> armdrug 
#> 0.48605 
```
