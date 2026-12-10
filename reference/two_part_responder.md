# Two-Part Composite Responder Model for Intercurrent Events

Combines a fitted intercurrent-event (ICE) probability model `ice_fit`
with a continuous outcome
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) fit
`cont_fit` to estimate the composite responder probability \\P(Y \le c
\land D = 0 \mid R, X_0)\\, where \\D = 1\\ indicates an intercurrent
event (treatment failure / non-responder) and \\D = 0\\ indicates
ICE-free status.

## Usage

``` r
two_part_responder(
  ice_fit,
  cont_fit,
  cutoff = cont_fit$cutoff,
  type = c("ltfu", "dependent_ae"),
  y_var = NULL,
  n_quad = 24L
)
```

## Arguments

- ice_fit:

  A fitted binary model for the intercurrent event indicator \\P(D = 1
  \mid \dots)\\ (e.g., `glm(D ~ trt + x0, family = binomial)`),
  supporting [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html), and
  `predict(..., type = "response")`.

- cont_fit:

  A fitted `"cppo"` object for the continuous outcome \\Y\\.

- cutoff:

  Numeric scalar responder threshold. Defaults to `cont_fit$cutoff`.

- type:

  Factorization type: `"ltfu"` (default) or `"dependent_ae"`.

- y_var:

  Character name of the continuous outcome variable appearing in
  `ice_fit` when `type = "dependent_ae"`. If `NULL`, inferred from
  `cont_fit`'s response when unambiguous.

- n_quad:

  Positive integer number of Gauss-Legendre quadrature points for
  `type = "dependent_ae"`. Defaults to `24L`.

## Value

An S3 object of class `"two_part_responder"`.

## Details

Two factorization strategies are supported:

- `"ltfu"` (loss-to-follow-up / baseline-covariate factorization):
  \$\$P(Y \le c \land D = 0 \mid R, X_0) = P(D = 0 \mid R, X_0)\\ F_Y(c
  \mid D = 0, R, X_0),\$\$ where `ice_fit` models \\P(D = 1 \mid R,
  X_0)\\ on all subjects and `cont_fit` models \\Y \mid D = 0, R, X_0\\.

- `"dependent_ae"` (outcome-dependent adverse-event / rescue
  factorization): \$\$P(Y \le c \land D = 0 \mid R, X_0) =
  \int\_{-\infty}^{c} P(D = 0 \mid Y = y, R, X_0)\\ dF_Y(y \mid R,
  X_0),\$\$ evaluated via `n_quad`-point Gauss-Legendre quadrature over
  `[L_knot, c]` plus exact boundary mass at `L_knot`.

The returned `"two_part_responder"` object implements the full S3
contract (`coef`, `vcov`, `predict`, `model.frame`, `terms`, `formula`,
`nobs`, `print`, `summary`) plus `insight` and `marginaleffects` delayed
S3 methods, so `marginaleffects::avg_comparisons(tp, variables = "trt")`
works directly with joint block-diagonal uncertainty propagation.
