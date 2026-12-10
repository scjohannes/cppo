# Covariance matrix of a cppo model

Returns the covariance matrix of the coefficients. To get robust or
clustered standard errors for a risk difference, you do not need this
function. Use the `vcov` argument of
[`marginaleffects::avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html)
instead, for example `vcov = ~site` or `vcov = "HC1"`.

## Usage

``` r
# S3 method for class 'cppo'
vcov(object, type = NULL, cluster = NULL, cadjust = NULL, fix = TRUE, ...)
```

## Arguments

- object:

  A fitted
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) model.

- type:

  Which matrix to return:

  - `"model"`: the usual model-based one.

  - `"unconditional"`: model-based, with an allowance for having
    estimated the amount of smoothing (Wood, Pya and Säfken 2016).

  - `"HC0"`, `"HC1"`: robust (sandwich) versions. `"HC1"` includes a
    small-sample correction.

  - `"cluster"`: the same as `"HC0"` with `cluster`.

  The default is `"HC0"` if `cluster` is given. Otherwise it is
  `"unconditional"` if any smoothing parameter was estimated and
  `"model"` if not.

- cluster:

  Groups of observations that may be correlated, as a formula
  (`~ site`), a vector, or column names of the data. With several
  variables (`~ site + physician`), multiway clustering is used
  (Cameron, Gelbach and Miller 2011).

- cadjust:

  Whether to multiply by \\G / (G - 1)\\, where \\G\\ is the number of
  groups. On by default if `cluster` is given.

- fix:

  Whether to set negative eigenvalues to zero, which can occur with
  multiway clustering.

- ...:

  Not used.

## Value

A matrix with one row and column per coefficient.

## References

Cameron AC, Gelbach JB, Miller DL (2011). Robust inference with multiway
clustering. *Journal of Business & Economic Statistics* 29:238-249.
[doi:10.1198/jbes.2010.07136](https://doi.org/10.1198/jbes.2010.07136)

Wood SN, Pya N, Säfken B (2016). Smoothing parameter and model selection
for general smooth models. *Journal of the American Statistical
Association* 111:1548-1563.
[doi:10.1080/01621459.2016.1180986](https://doi.org/10.1080/01621459.2016.1180986)

## See also

[`vignette("penalties-and-inference")`](https://scjohannes.github.io/cppo/articles/penalties-and-inference.md)

## Examples

``` r
fit <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)

se <- function(...) sqrt(diag(vcov(fit, ...)))["armdrug"]
se()
#>   armdrug 
#> 0.1573312 
se(type = "HC1")
#>   armdrug 
#> 0.1584588 
se(cluster = ~ site)
#>   armdrug 
#> 0.1350346 
```
