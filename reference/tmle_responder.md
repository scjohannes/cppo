# One-Step TMLE Sensitivity Check for Responder Risk Difference

Performs a one-step logistic fluctuation targeted maximum likelihood
estimation (TMLE) sensitivity check on the initial responder probability
predictions \\Q^0(r, X_0)\\ from a fitted
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) or
[`two_part_responder()`](https://scjohannes.github.io/cppo/reference/two_part_responder.md)
model against the observed binary responder indicator \\S_i =
\mathbb{I}(Y_i \le c \land D_i = 0)\\.

## Usage

``` r
tmle_responder(
  object,
  trt,
  cutoff = object$cutoff,
  data = NULL,
  ice_var = NULL,
  ps_fit = NULL
)
```

## Arguments

- object:

  A fitted `"cppo"` or `"two_part_responder"` object.

- trt:

  Character string naming the binary treatment variable in `data`.

- cutoff:

  Numeric scalar responder threshold. Defaults to `object$cutoff`.

- data:

  Optional data frame on which to perform targeting. Defaults to
  `object$data`.

- ice_var:

  Optional character string naming the binary intercurrent event column
  (`1` = ICE occurred, `0` = ICE-free). Automatically inferred for
  `"two_part_responder"` objects when available.

- ps_fit:

  Optional fitted propensity score model supporting
  `predict(ps_fit, newdata = data, type = "response")` for
  \\P(\text{trt} = 1 \mid X_0)\\. When `NULL`, uses the empirical
  treatment proportion (appropriate for randomized controlled trials).

## Value

An S3 object of class `"tmle_responder"` containing the TMLE risk
difference (`rd_tmle`), EIF-based standard error (`se_tmle`), 95%
confidence interval (`ci_lower`, `ci_upper`), plug-in g-computation
estimate (`rd_plugin`), difference (`diff_vs_plugin`), arm-specific
estimates, fluctuation parameters (`epsilon`), and EIF vector
(`eif_rd`).

## Details

Targeting solves the efficient influence function (EIF) score equations
at threshold `cutoff`, providing a zero-bias verification check against
any parametric/semiparametric misspecification of the continuous outcome
model. Note that TMLE targeting trades away the efficiency gain from
borrowing continuous-outcome information across \\Y\\ in exchange for
doubly robust, asymptotically unbiased inference strictly at `cutoff`.
