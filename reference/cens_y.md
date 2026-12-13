# Describe outcomes with detection limits or ranges

Some results are not single numbers: "\<5" from an analyzer that cannot
measure lower, "\>300", or "between 10 and 20". `cens_y()` describes
each result by the lowest and highest value it could stand for. Use it
as the outcome in
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md).

## Usage

``` r
cens_y(lower, upper = lower)
```

## Arguments

- lower, upper:

  Numeric vectors with the lowest and highest possible value for each
  observation. If `upper` is omitted, all values are exact.

## Value

An object of class `cppo_cens`, a two-column matrix that can be used on
the left-hand side of a
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) formula
or stored in a data frame.

## Details

|                   |         |         |
|-------------------|---------|---------|
| Result            | `lower` | `upper` |
| 23.4              | 23.4    | 23.4    |
| \<5               | `-Inf`  | 5       |
| \>300             | 300     | `Inf`   |
| between 10 and 20 | 10      | 20      |
| missing           | `NA`    | `NA`    |

## See also

[`vignette("detection-limits")`](https://scjohannes.github.io/cppo/articles/detection-limits.md)

## Examples

``` r
cens_y(lower = c(23.4, -Inf, 300, 10), upper = c(23.4, 5, Inf, 20))
#> [1] 23.4     <=5      >=300    [10, 20]

# The urine test in the example trial is reported between 5 and 300
trial <- diabetes_trial
value <- suppressWarnings(as.numeric(trial$uacr))
trial$lower <- ifelse(trial$uacr == "<5", -Inf, ifelse(trial$uacr == ">300", 300, value))
trial$upper <- ifelse(trial$uacr == "<5", 5, ifelse(trial$uacr == ">300", Inf, value))

cppo(cens_y(lower, upper) ~ arm + baseline, data = trial, cutoff = 30)
#> Warning: `cppo()` did not fully converge (grad_norm = 2.12e-13, iter = 200).
#> Continuous Partial Proportional Odds (cppo) Model
#> Formula: cens_y(lower, upper) ~ arm + baseline
#> Non-PO:  <none> (strict proportional odds)
#> Obs: 500 | Basis J: 8 | EDF: 11.0000 | LogLik: -2122.5486
#> Cutoff:  30
#> Linear predictor coefficients:
#> (Intercept)     armdrug    baseline 
#>     -4.2851     -0.4113      0.4709 
```
