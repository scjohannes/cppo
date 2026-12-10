# cppo Roadmap (v2 and Beyond)

Items deferred from v1 to v2 are tracked here alongside their design
motivation and statistical caveats.

*(Note: 2D tensor-product non-PO smooths `non_po = ~ s(x0, k = 6)` with
anisotropic Kronecker penalties and connected-block Laplace-REML
determinant were promoted into v1; see `ARCHITECTURE.md`.)*

------------------------------------------------------------------------

## 1. `window_method = "decouple"` (Decoupled Tail Parameterization)

### Motivation

In v1, specifying `window = c(L, U)` applies exact likelihood
tail-censoring: observations with $`Y_i < L`$ become left-censored at
$`L`$, and observations with $`Y_i > U`$ become right-censored at $`U`$.
This completely isolates inference inside $`[L, U]`$ from distributional
misspecification or extreme non-proportionality in the tails, at the
cost of making full-support quantities (`predict(..., type = "mean")`)
unidentified.

A future `window_method = "decouple"` option could retain the exact
likelihood on the full support while decoupling the non-PO spline basis
inside $`[L, U]`$ from separate tail basis blocks on $`(-\infty, L)`$
and $`(U, +\infty)`$.

### Tail-Leakage Caveats (Why Deferred from v1)

Naive decoupling does **not** guarantee isolation of the target estimand
at a cutoff $`c \in [L, U]`$: 1. **Shared Linear Predictor $`\beta`$**:
Even if $`d`$ is split into interior and tail blocks, observations in
the tails still inform the shared proportional odds shift
$`x_{\text{lp}}^\top \beta`$. If the tail relationship violates PO or
has different covariate slopes than the interior, bias leaks back into
$`\hat{\beta}`$ and therefore into $`F(c \mid x, z)`$. 2. **Smoothness
Penalty Coupling Across Knots**: Any roughness penalty $`D_1^\top D_1`$
spanning the boundary knots $`L`$ or $`U`$ directly pulls interior
log-slopes toward tail log-slopes; penalties must be strictly
block-diagonal across tail/interior partitions. 3. **Shared Smoothing
Parameter $`\lambda`$**: Pooling a single REML $`\lambda`$ between
wiggly tails and a smooth interior (or vice versa) alters interior
shrinkage and bias-variance calibration at $`c`$.

v2 should only expose `window_method = "decouple"` with separate
interior vs. tail smoothing parameters, strictly decoupled boundary
penalties, and clear diagnostics comparing decoupled estimates against
exact tail-censoring.

------------------------------------------------------------------------

## 2. Discrete Small-$`K`$ Exact Log-Spacings Mode

### Motivation

When an ordinal or coarsened continuous outcome takes a small number
$`K`$ of distinct ordered values
($`y_{(1)} < y_{(2)} < \dots < y_{(K)}`$, e.g. $`K \le 15`$),
representing the baseline with continuous cubic I-splines introduces
unnecessary approximation error between adjacent discrete levels.

### Planned v2 Design

- Parameterize baseline cutpoints directly via an anchor $`\alpha_1`$
  plus unconstrained log-spacings
  $`\eta_j = \log(\alpha_{j+1} - \alpha_j)`$ for
  $`j = 1, \dots, K - 2`$, preserving exact monotonicity without spline
  interpolation.
- Non-PO deviations $`d_{k,j}`$ enter multiplicatively on the spacings
  $`\Delta_j(z) = \exp(\eta_j + \sum_k Z_{ik} d_{k,j})`$, sharing the
  exact same unconstrained $`\theta`$ layout, ridge + 1st-difference
  penalty $`S_y`$, and Laplace-REML / Wood covariance machinery as
  continuous I-splines.
- Exact multinomial/discrete likelihood
  $`\log(F(y_{(m)}) - F(y_{(m-1)}))`$ maps directly onto the existing
  `obs_type = 3` (interval) likelihood path.

------------------------------------------------------------------------

## 3. Optional `stanli` Bayesian Backend

### Motivation

Some clinical trial and hierarchical applications require full posterior
uncertainty propagation (beyond Laplace-REML + Wood 2016) or informative
domain priors on non-proportional odds deviations and treatment effects.

### Planned v2 Design

- Optional backend (`backend = "stanli"`, keeping `stanli` strictly in
  `Suggests`) compiling the exact same unconstrained
  $`\theta = (\beta_{\text{lp}}, \eta, d)`$ parameterization and
  anisotropic/non-PO Gaussian priors into Hamiltonian Monte Carlo / NUTS
  sampling.
- Posterior draws returned in a lightweight structure compatible with
  `posterior` and
  [`marginaleffects::avg_comparisons()`](https://rdrr.io/pkg/marginaleffects/man/comparisons.html)
  (posterior predictive marginal RD, RR, and OR with credible
  intervals).
- Strict parity tests verifying posterior mode / Laplace approximation
  agreement with the v1 C++20 Laplace-REML solver.

------------------------------------------------------------------------

## 4. Sparse Random-Effect Linear Algebra & Adaptive Gauss-Hermite Quadrature (AGQ)

### Motivation

In v1, Gaussian random intercepts `(1 | g)` / `re(g)` reuse the dense
$`P \times P`$ Laplace-REML Newton/eigendecomposition solver, which is
fast and exact for moderate numbers of groups (e.g., multicenter
clinical trial sites, clinics, or panels with $`G \lesssim 150`$). For
longitudinal datasets with thousands of subjects ($`G \gg 200`$), dense
$`O(P^3)`$ operations become a bottleneck, and very small cluster sizes
($`n_g \in \{2, 3\}`$) can benefit from adaptive Gauss-Hermite
quadrature (AGQ) beyond the Laplace approximation (as in
`rms::orm(..., cluster(g))`).

### Planned v2 Design

- Block-sparse Schur-complement Newton steps exploiting diagonal
  random-intercept precision blocks $`H_{uu} + \lambda_{\text{re}} I_G`$
  to scale linearly in $`G`$.
- Optional multi-point AGQ marginal likelihood for single-grouping
  random intercepts when cluster sizes are very small.
