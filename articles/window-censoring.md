# Censoring & Local Borrowing Windows Around Clinical Cutoffs

## Native Left-, Right-, and Interval-Censoring

Biomarkers in clinical trials routinely encounter assay detection limits
(LLOQ / ULOQ), coarse visit or bin intervals, and clinical non-response
censoring. Because
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) directly
models the conditional CDF $`F(y \mid x, z)`$, every censoring type has
an exact, closed-form log-likelihood contribution:

| Observation Type | Notation | Exact Log-Likelihood $`\ell_i`$ |
|----|----|----|
| Exact | $`Y_i = a_i`$ | $`\log F(a_i) + \log\big(1 - F(a_i)\big) + \log h'(a_i)`$ |
| Left-censored | $`Y_i \le b_i`$ | $`\log F(b_i)`$ |
| Right-censored | $`Y_i \ge a_i`$ | $`\log\big(1 - F(a_i)\big)`$ |
| Interval-censored | $`Y_i \in [a_i, b_i]`$ | $`\log\big(F(b_i) - F(a_i)\big)`$ |

You can supply censored responses natively using
`cens_y(lower, upper)`—with `-Inf` for left-censored and `Inf` for
right-censored—or directly via
[`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)
(`"right"`, `"left"`, `"interval"`, `"interval2"`).

``` r

library(cppo)

set.seed(101)
n <- 260
dat <- data.frame(
  trt = rbinom(n, 1, 0.5),
  x0  = rnorm(n)
)
y_true <- 134 - 5.5 * dat$trt + 5.0 * dat$x0 + rnorm(n, 0, 11)

# Simulate mixed censoring: LLOQ at 112, ULOQ at 156, and 15% interval-binned readings
lo <- y_true
hi <- y_true
lo[y_true <= 112] <- -Inf; hi[y_true <= 112] <- 112
lo[y_true >= 156] <- 156;  hi[y_true >= 156] <- Inf

mid_idx <- which(y_true > 112 & y_true < 156)
bin_idx <- sample(mid_idx, size = round(0.15 * length(mid_idx)))
lo[bin_idx] <- floor(y_true[bin_idx] / 5) * 5
hi[bin_idx] <- lo[bin_idx] + 5

dat$y_cens <- cens_y(lo, hi)
head(dat$y_cens, 8)
#> [1] 133.4537 149.7262 124.8486 123.3807 151.2961 114.0523 130.0080 122.4835

fit_cens <- cppo(y_cens ~ trt + x0, data = dat, cutoff = 130)
summary(fit_cens)
#> Continuous Partial Proportional Odds (cppo) Model Summary
#> Formula: y_cens ~ trt + x0
#> Cutoff:  130
#> 
#> Linear predictor coefficients (vcov = 'model'):
#>             Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)  -0.4510     0.1659  -2.719  0.00654 ** 
#> trt           1.0297     0.2259   4.558 5.17e-06 ***
#> x0           -0.8261     0.1245  -6.635 3.24e-11 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Obs: 260 | Basis J: 8 | EDF: 11.0000 | LogLik: -864.3895 | Converged: TRUE
```

Passing the exact same bounds through
`survival::Surv(time, time2, type = "interval2")` produces the identical
likelihood and parameter estimates:

``` r

lo_surv <- ifelse(is.infinite(lo), NA_real_, lo)
hi_surv <- ifelse(is.infinite(hi), NA_real_, hi)
dat$y_surv <- survival::Surv(lo_surv, hi_surv, type = "interval2")

fit_surv <- cppo(y_surv ~ trt + x0, data = dat, cutoff = 130)
max(abs(coef(fit_cens) - coef(fit_surv)))
#> [1] 0
```

------------------------------------------------------------------------

## Why Local Borrowing Windows (`window = c(L, U)`) Around a Clinical Cutoff?

Suppose the clinical trial’s primary estimand is the responder risk
difference at `cutoff = 130`:
``` math
\mathrm{RD}(130) = \mathbb{E}_{X_0}\!\big[F(130 \mid \text{trt} = 1, X_0) - F(130 \mid \text{trt} = 0, X_0)\big].
```

- **Dichotomizing at 130 (`glm`)** only uses whether $`Y_i \le 130`$
  vs. $`Y_i > 130`$. A patient at $`129\text{ mmHg}`$ and a patient at
  $`100\text{ mmHg}`$ carry identical information, discarding huge
  statistical precision.
- **Full-range continuous PO (`cppo`)** borrows strength across the
  entire support of $`Y`$, which gives large efficiency gains when
  proportional odds holds—but if treatment behaves strangely in the
  extreme refractory tail (e.g. patients with $`Y > 155\text{ mmHg}`$
  fail to respond), those extreme tail observations can pull the
  treatment log-odds estimate at $`c = 130`$!
- **Local tail-censoring window (`window = c(120, 140)`)** borrows
  continuous ordering information **strictly inside** $`[120, 140]`$
  while clamping every observation below $`120`$ to left-censored
  $`(-\infty, 120]`$ and every observation above $`140`$ to
  right-censored $`[140, +\infty)`$. Spline boundary knots are placed at
  $`L = 120`$ and $`U = 140`$.

------------------------------------------------------------------------

## Visual Intuition 1: The Single-Patient Score Vote ($`1 - 2F(Y)`$ vs. Frozen $`-F(U)`$)

Under a logistic cumulative link, the score contribution (the “vote”
pulling the treatment log-odds $`\beta`$ up or down) of an exact
observation at $`Y_i`$ is:
``` math
\frac{\partial \ell_i^{\text{exact}}}{\partial \beta} = \underbrace{+\big(1 - F(Y_i)\big)}_{\text{right mass pull}} + \underbrace{\big(-F(Y_i)\big)}_{\text{left mass pull}} = 1 - 2 F(Y_i).
```

When `window = c(120, 140)` right-censors any patient with $`Y_i > 140`$
at $`U = 140`$, only the right-tail probability $`1 - F(140)`$ enters
the likelihood, so their score vote freezes at **$`-F(140)`$**—whether
their SBP is $`141\text{ mmHg}`$ or $`195\text{ mmHg}`$!

Drag the patient’s SBP $`Y_i`$ below and switch between **Exact Y** and
**Censored Window `[120, 140]`** to watch the score vote freeze outside
the window.

Interactive Likelihood Score · Single-Patient Influence

How tail-censoring freezes extreme-tail influence on β

An exact observation votes `1 − 2F(Y`_(`i`)`)`, approaching −1 in the
extreme upper tail. Under `window = c(120, 140)`, any patient past 140
is right-censored at 140 with frozen vote `−F(140)`.

Observed **Y_(i)**: 154 mmHg

Exact Y (full range)

Censored \[120, 140\]

![](data:image/svg+xml;base64,PHN2ZyBpZD0idnYtc3ZnIiB2aWV3Ym94PSIwIDAgNjQwIDIzNiIgY2xhc3M9ImNwcG8tc3ZnIj48L3N2Zz4=)

------------------------------------------------------------------------

## Visual Intuition 2: Tail-Censoring Immunity vs. Full-Range Borrowing

What happens when a severe non-PO kink, outlier cluster, or
floor/ceiling effect appears outside `[120, 140]`? Increase the **Tail
Kink Severity** slider below and toggle between **Full Range** and
**Window `[120, 140]`** to see how tail censoring isolates the responder
log-OR at `c = 130` from tail contamination.

Interactive Robustness · Full Range vs. Window Tail-Censoring

Tail kinks outside `[120, 140]` cannot leak across the censoring
boundary

Full Range (window = NULL)

Tail-Censored \[120, 140\]

Tail kink severity: 0.95

![](data:image/svg+xml;base64,PHN2ZyBpZD0idnctc3ZnIiB2aWV3Ym94PSIwIDAgNjQwIDI0MCIgY2xhc3M9ImNwcG8tc3ZnIj48L3N2Zz4=)

------------------------------------------------------------------------

## Quantifying Variance Reduction & Effective Sample Size (ESS) Gains

How much statistical efficiency does continuous borrowing actually buy
over a dichotomized binary logistic regression (`glm`)—and how does
`window = c(120, 140)` behave when a severe tail kink violates
proportional odds above $`145\text{ mmHg}`$?

Let’s run a fast Monte Carlo benchmark comparing four estimators of the
marginal responder Risk Difference $`\mathrm{RD}(130)`$ across two
clinical scenarios:

1.  **Scenario A — Strict Proportional Odds**: true logistic shift
    across all SBP values.
2.  **Scenario B — Refractory Tail Kink**: identical PO treatment
    benefit for $`Y \le 145`$, but a refractory tail reversal among
    patients with $`Y > 145`$.

``` r

# Helper: g-computation marginal responder RD at cutoff = 130 and treatment-effect SE
est_rd_se <- function(fit, dat, is_glm = FALSE) {
  d1 <- dat; d1$trt <- 1
  d0 <- dat; d0$trt <- 0
  if (is_glm) {
    rd <- mean(predict(fit, newdata = d1, type = "response")) -
      mean(predict(fit, newdata = d0, type = "response"))
    se <- summary(fit)$coefficients["trt", "Std. Error"]
  } else {
    rd <- mean(predict(fit, newdata = d1, type = "cdf", cutoff = 130)) -
      mean(predict(fit, newdata = d0, type = "cdf", cutoff = 130))
    se <- sqrt(vcov(fit)["trt", "trt"])
  }
  c(rd = rd, se_beta = se)
}

run_scenario <- function(scenario = c("po", "tail_kink"), B = 36L, n = 250L) {
  scenario <- match.arg(scenario)
  # Ground-truth RD from large sample (same DGP)
  set.seed(999)
  N_big <- 80000L
  x_big <- rnorm(N_big)
  gen_y <- function(trt, x0) {
    # Logistic errors => exact PO in Scenario A (responder rate ~25% control vs ~41% trt)
    e <- rlogis(length(trt), location = 0, scale = 6.5)
    y <- 138 - 5.2 * trt + 4.5 * x0 + e
    if (scenario == "tail_kink") {
      # Refractory upper tail in treatment arm above 142 mmHg (outside window [120, 140])
      hi <- (trt == 1) & (y > 142)
      y[hi] <- 142 + 2.4 * (y[hi] - 142) + 12
    }
    y
  }
  rd_true <- mean(gen_y(rep(1, N_big), x_big) <= 130) -
    mean(gen_y(rep(0, N_big), x_big) <= 130)

  set.seed(2026)
  rds <- matrix(NA_real_, nrow = B, ncol = 4L)
  ses <- matrix(NA_real_, nrow = B, ncol = 4L)
  colnames(rds) <- colnames(ses) <- c(
    "Binary GLM", "CPPO Window [120,140]", "CPPO Full PO", "CPPO Full Non-PO (SAP)"
  )

  for (b in seq_len(B)) {
    d <- data.frame(trt = rbinom(n, 1, 0.5), x0 = rnorm(n))
    d$y <- gen_y(d$trt, d$x0)
    d$resp <- as.integer(d$y <= 130)

    f_glm <- glm(resp ~ trt + x0, data = d, family = binomial())
    f_win <- cppo(y ~ trt + x0, data = d, cutoff = 130, window = c(120, 140), df = 6L)
    f_po  <- cppo(y ~ trt + x0, data = d, cutoff = 130, df = 6L)
    f_npo <- cppo(y ~ trt + x0, non_po = ~ trt, data = d, cutoff = 130, df = 6L, non_po_sp = 2.0)

    r1 <- est_rd_se(f_glm, d, TRUE);  rds[b, 1L] <- r1[1L]; ses[b, 1L] <- r1[2L]
    r2 <- est_rd_se(f_win, d, FALSE); rds[b, 2L] <- r2[1L]; ses[b, 2L] <- r2[2L]
    r3 <- est_rd_se(f_po,  d, FALSE); rds[b, 3L] <- r3[1L]; ses[b, 3L] <- r3[2L]
    r4 <- est_rd_se(f_npo, d, FALSE); rds[b, 4L] <- r4[1L]; ses[b, 4L] <- r4[2L]
  }

  bias <- colMeans(rds) - rd_true
  sd_e <- apply(rds, 2L, sd)
  mse  <- colMeans((rds - rd_true)^2)
  emp_ess  <- mse[1L] / mse
  info_ess <- mean(ses[, 1L]^2) / colMeans(ses^2)

  data.frame(
    Estimator = colnames(rds),
    Bias      = round(bias, 4),
    Emp_SD    = round(sd_e, 4),
    RMSE      = round(sqrt(mse), 4),
    Emp_ESS   = round(emp_ess, 2),
    Info_ESS  = round(info_ess, 2),
    row.names = NULL
  )
}

cat("Scenario A: Proportional Odds\n")
#> Scenario A: Proportional Odds
run_scenario("po")
#>                Estimator    Bias Emp_SD   RMSE Emp_ESS Info_ESS
#> 1             Binary GLM -0.0066 0.0447 0.0446    1.00     1.00
#> 2  CPPO Window [120,140] -0.0047 0.0399 0.0396    1.27     1.56
#> 3           CPPO Full PO -0.0025 0.0402 0.0397    1.26     1.67
#> 4 CPPO Full Non-PO (SAP) -0.0069 0.0395 0.0395    1.27     1.32

cat("\nScenario B: Refractory Tail Kink (Y > 142)\n")
#> 
#> Scenario B: Refractory Tail Kink (Y > 142)
run_scenario("tail_kink")
#>                Estimator    Bias Emp_SD   RMSE Emp_ESS Info_ESS
#> 1             Binary GLM -0.0066 0.0447 0.0446    1.00     1.00
#> 2  CPPO Window [120,140] -0.0047 0.0399 0.0396    1.27     1.56
#> 3           CPPO Full PO -0.0586 0.0432 0.0724    0.38     1.68
#> 4 CPPO Full Non-PO (SAP)  0.0042 0.0414 0.0411    1.18     1.34
```

Notice the key clinical takeaway:

- **Under Proportional Odds (Scenario A)**, continuous borrowing reduces
  variance substantially—`cppo(..., window = c(120, 140))` and
  full-range
  [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
  achieve roughly **1.3x–1.7x Effective Sample Size (ESS)** (both
  empirically via MSE ratio `Emp_ESS` and asymptotically via
  Fisher-information ratio `Info_ESS`) compared to dichotomizing at
  `130` with [`glm()`](https://rdrr.io/r/stats/glm.html).
- **Under a Refractory Tail Kink (Scenario B)**, full-range strict PO
  suffers severe bias (`-0.059`, collapsing `Emp_ESS` to `0.38`),
  whereas **windowed `cppo(..., window = c(120, 140))`** is **100%
  immune** to the upper-tail kink (producing bit-for-bit identical
  estimates to Scenario A!) and **penalized non-PO
  `cppo(..., non_po = ~ trt)`** also eliminates the bias while retaining
  a strong ESS gain over binary
  [`glm()`](https://rdrr.io/r/stats/glm.html).

### Identified vs. Unidentified Predictions Under `window = c(L, U)`

Because observations outside `[L, U]` are tail-censored,
[`predict.cppo()`](https://scjohannes.github.io/cppo/reference/predict.cppo.md)
enforces strict identifiability guards:

- `predict(fit_win, type = "cdf", cutoff = 130)` (inside `[L, U]`) works
  seamlessly.
- `predict(fit_win, type = "cdf", cutoff = 160)` (outside `[L, U]`)
  warns and returns `NA`.
- `predict(fit_win, type = "mean")` throws an informative error because
  the tail expectation is unidentified.

``` r

fit_win_demo <- cppo(y_cens ~ trt + x0, data = dat, cutoff = 130, window = c(120, 140))

# Identified inside [120, 140]:
head(predict(fit_win_demo, type = "cdf", cutoff = c(125, 130, 135)), 3)
#>          y=125     y=130     y=135
#> [1,] 0.3299518 0.5350672 0.7368656
#> [2,] 0.1839918 0.3451040 0.5618346
#> [3,] 0.4631057 0.6684220 0.8306580

# Unidentified mean throws a clear error:
tryCatch(
  predict(fit_win_demo, type = "mean"),
  error = function(e) message("Caught expected error: ", conditionMessage(e))
)
#> Caught expected error: `predict(..., type = 'mean')` is not identified under `window = c(L, U)` because tails outside `[L, U]` are censored.
```
