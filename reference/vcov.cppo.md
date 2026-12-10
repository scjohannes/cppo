# Extract variance-covariance matrix from a cppo fit

Computes the model-based, Wood (2016) unconditional (smoothing-parameter
uncertainty adjusted), heteroskedasticity-consistent (`"HC0"`, `"HC1"`),
or single-/multi-way cluster-robust (`"cluster"` or `cluster = ~ ...`)
variance-covariance matrix on the unconstrained \\\theta\\ scale.

## Usage

``` r
# S3 method for class 'cppo'
vcov(object, type = NULL, cluster = NULL, cadjust = NULL, fix = TRUE, ...)
```

## Arguments

- object:

  A `"cppo"` object.

- type:

  Variance estimator type: `NULL` (defaults to `"HC0"` when `cluster` is
  supplied, else `"unconditional"` when any smoothing parameter was
  estimated by REML, else `"model"`), `"unconditional"`, `"model"`,
  `"HC0"`, `"HC1"`, or `"cluster"`.

- cluster:

  Optional clustering specification: a vector of length
  `nrow(model.frame(object))`, a one-sided formula (`~ id` or multi-way
  `~ site + physician`), column name(s) in `object$data`, or a
  list/data.frame of cluster vectors.

- cadjust:

  Logical; whether to apply the cluster finite-sample factor \\G / (G -
  1)\\. Defaults to `!is.null(cluster)`.

- fix:

  Logical; for multi-way clustering (`K >= 2`), floor any negative
  eigenvalues arising from inclusion-exclusion subtraction at `0` so the
  resulting matrix is guaranteed positive semi-definite. Defaults to
  `TRUE`.

- ...:

  Unused.

## Value

A symmetric named numeric matrix of dimension `P x P`.

## Details

Robust and clustered estimators exclude zero-weight observations,
subtract the exact analytic penalized score share
\\S\_{\text{total}}(\lambda)\hat{\theta}/G\\ per represented sandwich
unit, use the exact PSD Gram form \\(U V_b)^\top (U V_b)\\, and support
Cameron-Gelbach-Miller (2011) multi-way clustering via
inclusion-exclusion with optional PSD eigenvalue flooring
(`fix = TRUE`).
