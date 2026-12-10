# Extract model coefficients from a cppo fit

Returns the named unconstrained parameter vector \\\theta\\.

## Usage

``` r
# S3 method for class 'cppo'
coef(object, ...)
```

## Arguments

- object:

  A `"cppo"` object.

- ...:

  Unused.

## Value

A named numeric vector of length `object$P`.
