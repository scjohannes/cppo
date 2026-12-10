# Detection Limits & Focusing Around Your Cutoff

Two practical headaches come up constantly when analyzing continuous
study measurements:

1.  **Imperfect measurements (detection limits and ranges)**: A lab
    assay only reports `"< 112"` or `"> 156"`, or a clinic records a
    coarse range like `"130–135"`. Dropping those patients or plugging
    in made-up numbers biases your results.
2.  **Unusual extreme patients (“bad tails”)**: You care about a
    responder cutoff like `y <= 130 mmHg`. Using the full continuous
    outcome gives much sharper estimates than binary
    `glm(y <= 130 ~ ...)` — *but* what if a small group of very severe
    patients (`y > 150`) does not respond to treatment at all? Can you
    borrow continuous information **near `130`** without letting extreme
    values distort your cutoff estimate?

In `cppo`, both problems share the exact same clean solution: **exact
censoring**. This guide shows how to use
[`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md) and
`window = c(L, U)` in practice, measures how much statistical precision
you gain over binary logistic regression, and puts the exact likelihood
and score math in the [Under the
hood](#under-the-hood-exact-censoring-likelihood-and-patient-influence)
section at the end.

------------------------------------------------------------------------

## Part 1: Lab detection limits and binned ranges (`cens_y()`)

In a continuous study, each patient’s outcome can fall into one of four
everyday cases:

| What you know about patient $`i`$ | Everyday example | How to pass it to `cens_y(lo, hi)` |
|----|----|----|
| Exact number | Measured SBP is `127.4` | `lo = 127.4, hi = 127.4` |
| Below a lower limit (“left-censored”) | Assay reports `"<= 112"` | `lo = -Inf, hi = 112` |
| Above an upper limit (“right-censored”) | Assay reports `">= 156"` | `lo = 156, hi = Inf` |
| Known to lie in a range (“interval-censored”) | Recorded as `"130 to 135"` | `lo = 130, hi = 135` |

Instead of discarding censored patients or inventing plug-in numbers
(like `LLOQ / 2`), pass `cens_y(lo, hi)` straight into
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md). Because
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) models
cumulative probabilities $`P(Y \le y)`$ directly, it uses the *exact*
information available for each patient — no approximation needed.

``` r

library(cppo)

set.seed(101)
n <- 260
dat <- data.frame(
  trt = rbinom(n, 1, 0.5),
  x0  = rnorm(n)
)
y_true <- 134 - 5.5 * dat$trt + 5.0 * dat$x0 + rnorm(n, 0, 11)

# Simulate mixed censoring: lower limit 112, upper limit 156, and 15% binned in 5-mmHg ranges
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

Already using
[`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html) in your
workflow?
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) accepts
`Surv(..., type = "interval2")` (as well as `"right"`, `"left"`, and
`"interval"`, plus
[`rms::Ocens()`](https://rdrr.io/pkg/rms/man/Ocens.html)) directly and
gives the exact same fit:

``` r

lo_surv <- ifelse(is.infinite(lo), NA_real_, lo)
hi_surv <- ifelse(is.infinite(hi), NA_real_, hi)
dat$y_surv <- survival::Surv(lo_surv, hi_surv, type = "interval2")

fit_surv <- cppo(y_surv ~ trt + x0, data = dat, cutoff = 130)
max(abs(coef(fit_cens) - coef(fit_surv)))
#> [1] 0
```

------------------------------------------------------------------------

## Part 2: Shielding your cutoff from extreme tails (`window = c(L, U)`)

Suppose your primary study endpoint is the responder difference at
`cutoff = 130`: *“How many more patients achieve $`Y \le 130`$ on the
drug compared to control?”*

Think about the three ways you could analyze this:

1.  **Binary logistic regression (`glm(y <= 130 ~ ...)`)**: Only checks
    whether each patient is below or above `130`. Extreme outliers at
    `190 mmHg` cannot distort the answer, **but** you throw away all
    continuous detail near `130` and get much wider confidence
    intervals.
2.  **Full-range continuous
    [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)**:
    Uses every patient’s exact value across the whole range. This gives
    large precision gains when the treatment effect is fairly consistent
    across blood pressures — **but** if you fit a strict
    constant-odds-ratio model (`non_po = NULL`) and severe patients
    above `150` fail to respond, those extreme values can pull your
    treatment estimate at `130` off target.
3.  **Local borrowing window (`window = c(120, 140)`)**: The best of
    both worlds!
    [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) uses
    exact continuous measurements **only inside `[120, 140]`**, and
    automatically censors every patient below `120` as `"<= 120"` and
    every patient above `140` as `">= 140"`.

Because the model never looks at exact values above `140` or below
`120`, a weird pattern or outlier cluster in the extreme tails
**mathematically cannot contaminate** your treatment estimate at
`cutoff = 130`.

### Interactive view: watching a local window block tail contamination

Suppose the drug genuinely improves responder odds at `130 mmHg`,
**except** severe patients above `145 mmHg` do not respond. Slide **“How
badly severe patients fail to respond”** and toggle between **Full
Range** and **Local Window `[120, 140]`** to see what happens to your
estimate right at `130`.

Interactive Robustness · Full Range vs. Local Window

A local window around 130 blocks strange tail behavior from pulling your
cutoff estimate

The dashed line is the true treatment log-odds ratio at each blood
pressure; the solid line is what a strict proportional-odds model
estimates. Watch the dot at **130 mmHg** as the severe tail gets worse.

Full Range (all exact values)

Local Window \[120, 140\]

Severe-tail drop-off: 0.95

![](data:image/svg+xml;base64,PHN2ZyBpZD0idnctc3ZnIiB2aWV3Ym94PSIwIDAgNjQwIDI0MiIgY2xhc3M9ImNwcG8tc3ZnIj48L3N2Zz4=)

### Built-in safety guards when using `window = c(L, U)`

Because a windowed model intentionally does not inspect exact values
outside `[120, 140]`,
[`predict()`](https://rdrr.io/r/stats/predict.html) protects you from
accidentally extrapolating outside the window:

- Asking for responder probabilities **inside** `[120, 140]` (like
  `125`, `130`, or `135`) works cleanly.
- Asking for a cutoff **outside** `[120, 140]` (like `160`) warns and
  returns `NA`.
- Asking for the overall mean (`type = "mean"`) stops with a clear error
  because extreme tail values were deliberately censored.

``` r

fit_win_demo <- cppo(y_cens ~ trt + x0, data = dat, cutoff = 130, window = c(120, 140))

# Valid predictions inside [120, 140]:
head(predict(fit_win_demo, type = "cdf", cutoff = c(125, 130, 135)), 3)
#>          y=125     y=130     y=135
#> [1,] 0.3299518 0.5350672 0.7368656
#> [2,] 0.1839918 0.3451040 0.5618346
#> [3,] 0.4631057 0.6684220 0.8306580

# Overall mean is unidentified under windowing, so predict() errors clearly:
tryCatch(
  predict(fit_win_demo, type = "mean"),
  error = function(e) message("Caught expected error: ", conditionMessage(e))
)
#> Caught expected error: `predict(..., type = 'mean')` is not identified under `window = c(L, U)` because tails outside `[L, U]` are censored.
```

------------------------------------------------------------------------

## Part 3: How much sample size does `cppo` save over binary `glm()`?

A natural applied question is: **how much sharper are `cppo`’s estimates
in practice?**

A handy way to measure efficiency is the **Effective Sample Size (ESS)
multiplier** relative to binary logistic regression (`glm`): an ESS of
`1.5` means `cppo` gives you the same precision you would need **50%
more patients** to get from binary
[`glm()`](https://rdrr.io/r/stats/glm.html).

Let’s run a quick simulation comparing four methods for estimating the
responder Risk Difference at `cutoff = 130` under two clinical
scenarios:

1.  **Scenario A (Consistent treatment effect)**: The drug shifts blood
    pressure uniformly across the entire scale (strict proportional odds
    holds).
2.  **Scenario B (Refractory severe tail)**: Identical treatment benefit
    for patients with `y <= 142`, but severe patients above `142 mmHg`
    fail to respond.

``` r

# Helper: overall responder Risk Difference at cutoff = 130 and treatment SE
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
  set.seed(999)
  N_big <- 80000L
  x_big <- rnorm(N_big)
  gen_y <- function(trt, x0) {
    e <- rlogis(length(trt), location = 0, scale = 6.5)
    y <- 138 - 5.2 * trt + 4.5 * x0 + e
    if (scenario == "tail_kink") {
      # Refractory upper tail in treatment arm above 142 mmHg (outside [120, 140])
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

cat("Scenario A: Consistent treatment effect (Proportional Odds)\n")
#> Scenario A: Consistent treatment effect (Proportional Odds)
run_scenario("po")
#>                Estimator    Bias Emp_SD   RMSE Emp_ESS Info_ESS
#> 1             Binary GLM -0.0066 0.0447 0.0446    1.00     1.00
#> 2  CPPO Window [120,140] -0.0047 0.0399 0.0396    1.27     1.56
#> 3           CPPO Full PO -0.0025 0.0402 0.0397    1.26     1.67
#> 4 CPPO Full Non-PO (SAP) -0.0069 0.0395 0.0395    1.27     1.32

cat("\nScenario B: Refractory severe tail (Y > 142)\n")
#> 
#> Scenario B: Refractory severe tail (Y > 142)
run_scenario("tail_kink")
#>                Estimator    Bias Emp_SD   RMSE Emp_ESS Info_ESS
#> 1             Binary GLM -0.0066 0.0447 0.0446    1.00     1.00
#> 2  CPPO Window [120,140] -0.0047 0.0399 0.0396    1.27     1.56
#> 3           CPPO Full PO -0.0586 0.0432 0.0724    0.38     1.68
#> 4 CPPO Full Non-PO (SAP)  0.0042 0.0414 0.0411    1.18     1.34
```

**Practical rule of thumb:**

- When the treatment effect is consistent across the outcome (Scenario
  A), [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
  achieves roughly **1.3x–1.7x Effective Sample Size** compared to
  binary [`glm()`](https://rdrr.io/r/stats/glm.html) (using either
  `window = c(120, 140)` or the full range).
- When severe tail patients behave differently (Scenario B), full-range
  strict PO gets pulled off target, whereas **windowed
  `cppo(..., window = c(120, 140))`** is **100% immune** to the severe
  tail (producing identical estimates to Scenario A!) and **flexible
  non-PO `cppo(..., non_po = ~ trt)`** also removes the bias while
  keeping a strong precision advantage over binary
  [`glm()`](https://rdrr.io/r/stats/glm.html).
- You can even combine both (`non_po = ~ trt` + `window = c(120, 140)`)
  when you want protection both outside and inside the window.

------------------------------------------------------------------------

## Under the hood: exact censoring likelihood and patient influence

Everything above is all you need to apply
[`cens_y()`](https://scjohannes.github.io/cppo/reference/cens_y.md) and
`window = c(L, U)`. This section explains the exact probability math
behind censoring and why a local window freezes an extreme patient’s
influence.

### Exact censoring log-likelihood (and how it generalizes binary `glm()`)

In binary logistic regression at a single cutoff $`c`$, a patient with
$`Y_i \le c`$ contributes $`\log F(c)`$ to the log-likelihood, and a
patient with $`Y_i > c`$ contributes $`\log(1 - F(c))`$. Notice that
binary logistic regression is literally a dataset where **every**
observation is either left-censored at $`c`$ or right-censored at $`c`$!

Because [`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md)
models the full conditional CDF
$`F(y \mid x, z) = \operatorname{expit}(h(y \mid x, z))`$ with positive
derivative $`h'(y \mid x, z) = \partial h / \partial y > 0`$, all four
observation types have an exact closed-form log-likelihood contribution:

| Observation Type | Meaning | Exact Log-Likelihood $`\ell_i`$ |
|----|----|----|
| Exact | $`Y_i = a_i`$ | $`\log F(a_i) + \log\big(1 - F(a_i)\big) + \log h'(a_i)`$ |
| Left-censored | $`Y_i \le b_i`$ | $`\log F(b_i)`$ |
| Right-censored | $`Y_i \ge a_i`$ | $`\log\big(1 - F(a_i)\big)`$ |
| Interval-censored | $`Y_i \in [a_i, b_i]`$ | $`\log\big(F(b_i) - F(a_i)\big)`$ |

*(Notice the exact-observation density
$`f(a_i) = \frac{d}{dy} F(a_i) = F(a_i)(1 - F(a_i))\, h'(a_i)`$, whose
logarithm gives the first row directly.)*

When `window = c(L, U)` is supplied,
[`cppo()`](https://scjohannes.github.io/cppo/reference/cppo.md) places
the spline boundary knots at $`L`$ and $`U`$, replaces any exact
observation $`Y_i < L`$ with left-censored $`(-\infty, L]`$, and
replaces any $`Y_i > U`$ with right-censored $`[U, +\infty)`$.

### Why extreme outliers lose their leverage outside `[L, U]`

Under the logistic cumulative link, the derivative of patient $`i`$’s
log-likelihood with respect to the treatment log-odds $`\beta`$ — their
“score vote” pulling $`\hat{\beta}`$ up or down — is:

- For an **exact** observation at $`Y_i`$:
  ``` math
  \frac{\partial \ell_i^{\text{exact}}}{\partial \beta} = \underbrace{+\big(1 - F(Y_i)\big)}_{\text{right-tail pull}} + \underbrace{\big(-F(Y_i)\big)}_{\text{left-tail pull}} = 1 - 2 F(Y_i).
  ```
- For a **right-censored** observation at $`U`$ (any $`Y_i > U`$ under
  `window = c(L, U)`):
  ``` math
  \frac{\partial \ell_i^{\text{right}}}{\partial \beta} = -F(U).
  ```
- For a **left-censored** observation at $`L`$ (any $`Y_i < L`$):
  ``` math
  \frac{\partial \ell_i^{\text{left}}}{\partial \beta} = +(1 - F(L)).
  ```

Slide a single patient’s blood pressure $`Y_i`$ below and toggle between
**Full continuous model** and **Window `[120, 140]`** to watch their
pull on $`\hat{\beta}`$ freeze the instant they cross `140` or `120`.

Interactive Score Math · Single-Patient Pull on β

How much pull does a single extreme patient have on the treatment
estimate?

An exact patient pulls β by `1 − 2F(Y`_(`i`)`)`, approaching −1 in the
extreme upper tail. Under `window = c(120, 140)`, any patient above 140
is right-censored at 140, freezing their pull at `−F(140)`.

Move one patient's BP **Y_(i)**: 154 mmHg

Full continuous model

Window \[120, 140\]

![](data:image/svg+xml;base64,PHN2ZyBpZD0idnYtc3ZnIiB2aWV3Ym94PSIwIDAgNjQwIDIzNiIgY2xhc3M9ImNwcG8tc3ZnIj48L3N2Zz4=)
