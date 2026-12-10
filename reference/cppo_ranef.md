# Extract Gaussian random-intercept estimates from a cppo fit

Returns the estimated random-intercept modes (BLUPs) and standard
deviations (\\\hat{\sigma}\_g = \hat{\lambda}\_{\text{re}, g}^{-1/2}\\)
for each `(1 | g)` or `re(g)` grouping factor in `object`.

## Usage

``` r
cppo_ranef(object, ...)
```

## Arguments

- object:

  A `"cppo"` object.

- ...:

  Unused.

## Value

A named list of named numeric vectors (one per grouping factor), with
attribute `"sd"` giving the estimated random-effect standard deviations.
