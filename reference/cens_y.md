# Construct a censored continuous outcome vector

Creates an S3 vector of class `"cppo_cens"` representing exact,
left-censored, right-censored, interval-censored, or uninformative
observations for use on the left-hand side of a
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) formula.

## Usage

``` r
cens_y(lower, upper = lower)
```

## Arguments

- lower:

  Numeric vector of lower bounds. Use `-Inf` for left-censored
  observations and `NA` (in both `lower` and `upper`) for missing
  observations.

- upper:

  Numeric vector of upper bounds (defaults to `lower` for exact
  observations). Use `Inf` for right-censored observations.

## Value

An object of class `"cppo_cens"` (a 2-column numeric matrix with columns
`"lower"` and `"upper"`).

## Examples

``` r
y <- cens_y(c(110, -Inf, 140, 120, NA), c(110, 100, Inf, 130, NA))
y
#> [1] 110        <=100      >=140      [120, 130] NA        
```
