# Main Bayesian CPPO Fitting Function, Diagnostics, and Pointwise Log-Likelihood

# Pure-R fallback split-Rhat and autocorrelation ESS for one [iter, chain] matrix
bcppo_split_rhat_ess_1d <- function(mat) {
  n_iter <- nrow(mat)
  n_chains <- ncol(mat)
  vals <- as.numeric(mat)
  if (length(vals) < 4L || any(!is.finite(vals))) {
    return(c(rhat = NA_real_, ess_bulk = NA_real_, ess_tail = NA_real_))
  }
  if (stats::sd(vals) <= .Machine$double.eps * max(1.0, abs(mean(vals)))) {
    return(c(rhat = NA_real_, ess_bulk = NA_real_, ess_tail = NA_real_))
  }

  # Split each chain in half for split-Rhat
  half <- floor(n_iter / 2L)
  if (half < 2L) {
    return(c(rhat = NA_real_, ess_bulk = NA_real_, ess_tail = NA_real_))
  }
  split_mat <- matrix(0.0, nrow = half, ncol = 2L * n_chains)
  for (c in seq_len(n_chains)) {
    split_mat[, 2L * c - 1L] <- mat[seq_len(half), c]
    split_mat[, 2L * c] <- mat[(n_iter - half + 1L):n_iter, c]
  }
  m <- ncol(split_mat)
  chain_means <- colMeans(split_mat)
  chain_vars <- apply(split_mat, 2L, stats::var)
  W <- mean(chain_vars)
  B <- half * stats::var(chain_means)
  if (!is.finite(W) || W <= 0.0) {
    return(c(rhat = NA_real_, ess_bulk = NA_real_, ess_tail = NA_real_))
  }
  var_hat <- ((half - 1.0) / half) * W + (1.0 / half) * B
  rhat <- sqrt(var_hat / W)

  # Geyer initial positive sequence ESS across split chains
  max_lag <- min(half - 1L, 200L)
  rho_sum <- 0.0
  if (max_lag >= 2L) {
    ac_mat <- matrix(0.0, nrow = max_lag, ncol = m)
    for (j in seq_len(m)) {
      xj <- split_mat[, j]
      vj <- chain_vars[j]
      if (is.finite(vj) && vj > 0.0) {
        ac <- stats::acf(xj, lag.max = max_lag, plot = FALSE, demean = TRUE)$acf[-1L, 1L, 1L]
        ac_mat[, j] <- ac * vj
      }
    }
    mean_cov <- rowMeans(ac_mat)
    rho <- 1.0 - (W - mean_cov) / var_hat
    k <- 1L
    while (k + 1L <= max_lag) {
      pair_sum <- rho[k] + rho[k + 1L]
      if (!is.finite(pair_sum) || pair_sum <= 0.0) break
      rho_sum <- rho_sum + pair_sum
      k <- k + 2L
    }
  }
  tau_int <- max(1.0, 1.0 + 2.0 * rho_sum)
  ess <- min(as.numeric(m * half), (m * half) / tau_int)
  c(rhat = as.numeric(rhat), ess_bulk = as.numeric(ess), ess_tail = as.numeric(ess))
}

# Summarize a 3D [iter, chain, var] draws array into standard data.frame
bcppo_summarise_draws_array <- function(arr, is_fixed = NULL) {
  dm <- dim(arr)
  n_var <- dm[3L]
  nms <- dimnames(arr)[[3L]]
  if (n_var == 0L) {
    return(data.frame(
      variable = character(0L),
      mean = numeric(0L),
      sd = numeric(0L),
      median = numeric(0L),
      q2.5 = numeric(0L),
      q97.5 = numeric(0L),
      rhat = numeric(0L),
      ess_bulk = numeric(0L),
      ess_tail = numeric(0L),
      stringsAsFactors = FALSE
    ))
  }

  S <- dm[1L] * dm[2L]
  mat2 <- matrix(arr, nrow = S, ncol = n_var)
  means <- colMeans(mat2)
  sds <- apply(mat2, 2L, stats::sd)
  qs <- apply(mat2, 2L, stats::quantile, probs = c(0.025, 0.5, 0.975), names = FALSE)

  rhat <- rep(NA_real_, n_var)
  ess_bulk <- rep(NA_real_, n_var)
  ess_tail <- rep(NA_real_, n_var)

  if (requireNamespace("posterior", quietly = TRUE)) {
    for (v in seq_len(n_var)) {
      if (!is.null(is_fixed) && isTRUE(is_fixed[v])) next
      if (!is.finite(sds[v]) || sds[v] <= 0.0) next
      sub_m <- matrix(arr[, , v], nrow = dm[1L], ncol = dm[2L])
      rhat[v] <- tryCatch(as.numeric(posterior::rhat(sub_m)), error = function(e) NA_real_)
      ess_bulk[v] <- tryCatch(as.numeric(posterior::ess_bulk(sub_m)), error = function(e) NA_real_)
      ess_tail[v] <- tryCatch(as.numeric(posterior::ess_tail(sub_m)), error = function(e) NA_real_)
    }
  } else {
    for (v in seq_len(n_var)) {
      if (!is.null(is_fixed) && isTRUE(is_fixed[v])) next
      if (!is.finite(sds[v]) || sds[v] <= 0.0) next
      sub_m <- matrix(arr[, , v], nrow = dm[1L], ncol = dm[2L])
      res_v <- bcppo_split_rhat_ess_1d(sub_m)
      rhat[v] <- res_v[["rhat"]]
      ess_bulk[v] <- res_v[["ess_bulk"]]
      ess_tail[v] <- res_v[["ess_tail"]]
    }
  }

  data.frame(
    variable = nms,
    mean = as.numeric(means),
    sd = as.numeric(sds),
    median = as.numeric(qs[2L, ]),
    q2.5 = as.numeric(qs[1L, ]),
    q97.5 = as.numeric(qs[3L, ]),
    rhat = rhat,
    ess_bulk = ess_bulk,
    ess_tail = ess_tail,
    stringsAsFactors = FALSE
  )
}

#' Fit a Bayesian continuous partial proportional odds model
#'
#' `bcppo()` is the Bayesian counterpart to [cppo()]. It fits the exact same
#' continuous cumulative-link partial proportional odds model (cubic monotone
#' I-spline baseline, parametric and 2D tensor-product `non_po` deviations,
#' 1D `s()` additive smooths, Gaussian random intercepts `(1 | g)` / `re(g)`,
#' exact/left/right/interval censoring, and `window` tail-censoring) via
#' Hamiltonian Monte Carlo (NUTS) using the `stanli` backend.
#'
#' To maximize NUTS sampling speed and minimize divergent transitions, `bcppo()`
#' uses a centered scaled thin QR decomposition for parametric slopes and smooth
#' nullspaces, non-centered spectral whitening for 1D smooths and parametric
#' `non_po` terms, exact simultaneous diagonalization for 2D tensor-product
#' `non_po` smooths, $O(N)$ indexed non-centered random intercepts, pre-partitioned
#' vectorized likelihoods, and fast warm-start initialization from [cppo()].
#'
#' @inheritParams cppo
#' @param non_po_sp Optional fixed smoothing parameters for `non_po` terms,
#'   using the same syntax as [cppo()]. `NULL` (default) places hierarchical
#'   half-Normal / half-Student-t priors on the non-PO deviation SDs
#'   `tau = 1 / sqrt(lambda)`. Positive numeric values fix `tau = 1 / sqrt(sp)`.
#' @param penalty_ratio Non-negative scalar controlling the ratio of
#'   first-difference roughness penalty to ridge shrinkage in the `non_po`
#'   prior precision matrix `S_y`. Default `1.0`.
#' @param priors Prior specification created by [bcppo_priors()].
#' @param chains Number of Markov chains. Default `4L`.
#' @param parallel_chains Number of chains to run in parallel. `NULL` (default)
#'   runs all `chains` in parallel via `stanli`'s in-process threads.
#' @param iter_warmup Number of warmup iterations per chain. Default `1000L`.
#' @param iter_sampling Number of post-warmup sampling iterations per chain.
#'   Default `1000L`.
#' @param adapt_delta Target Metropolis acceptance rate in `(0, 1)`. Default
#'   `0.9`. Increase to `0.95` or `0.99` if divergent transitions occur.
#' @param max_treedepth Maximum NUTS tree depth. Default `10L`.
#' @param init Initialization strategy: `"cppo"` (default) warm-starts chains
#'   with small reproducible jitter around a fast capped [cppo()] fit;
#'   `"neutral"` uses a safe analytic neutral start; or pass a numeric init
#'   radius, constrained list (or list of `chains` lists), or function.
#' @param seed Optional non-negative integer RNG seed for reproducible MCMC
#'   sampling and initialization.
#' @param refresh Progress reporting frequency in iterations (`0L`, the default,
#'   suppresses progress output).
#' @param ... Additional arguments passed to `bcppo_stan_sample()` /
#'   `stanli::sample_model()` (such as `metric = "dense_e"`, `thin`,
#'   `show_messages`, `fast_math`).
#'
#' @return An object of class `"bcppo"` containing posterior draws (`draws_theta`,
#'   `draws_theta_array`, `draws_tau`, `draws_lambda`), posterior summaries
#'   (`coefficients`, `vcov`, `summary_theta`, `summary_tau`, `ranef`, `re_sd`),
#'   and MCMC diagnostics (`diagnostics`, `timing`). Works natively with
#'   [predict()], [summary()], [coef()], [vcov()], [confint()], [cppo_ranef()],
#'   [bcppo_diagnostics()], [bcppo_log_lik()], `posterior`, `insight`, and
#'   `marginaleffects` (returning posterior credible intervals and draws for
#'   marginal RD, RR, and OR).
#'
#' @seealso [cppo()], [bcppo_priors()], [bcppo_diagnostics()], [bcppo_log_lik()]
#' @examples
#' \dontrun{
#' fit <- bcppo(
#'   hba1c ~ arm + baseline,
#'   data = diabetes_trial,
#'   cutoff = 7,
#'   chains = 2,
#'   iter_warmup = 500,
#'   iter_sampling = 500,
#'   seed = 1
#' )
#' summary(fit)
#' bcppo_diagnostics(fit)
#' if (requireNamespace("marginaleffects", quietly = TRUE)) {
#'   marginaleffects::avg_comparisons(fit, variables = "arm")
#' }
#' }
#' @export
bcppo <- function(
  formula,
  data = NULL,
  non_po = NULL,
  cutoff = NULL,
  window = NULL,
  df = 8L,
  knots = NULL,
  non_po_sp = NULL,
  weights = NULL,
  subset = NULL,
  na.action = stats::na.omit,
  penalty_ratio = 1.0,
  priors = bcppo_priors(),
  chains = 4L,
  parallel_chains = NULL,
  iter_warmup = 1000L,
  iter_sampling = 1000L,
  adapt_delta = 0.9,
  max_treedepth = 10L,
  init = c("cppo", "neutral"),
  seed = NULL,
  refresh = 0L,
  ...
) {
  cl <- match.call()

  # Validate priors
  if (is.list(priors) && !inherits(priors, "bcppo_priors")) {
    priors <- do.call(bcppo_priors, priors)
  }
  if (!inherits(priors, "bcppo_priors")) {
    rlang::abort("`priors` must be created by `bcppo_priors()`.")
  }

  # Validate core model arguments (matching cppo())
  if (!is.null(cutoff)) {
    if (!is.numeric(cutoff) || length(cutoff) != 1L || !is.finite(cutoff)) {
      rlang::abort("`cutoff` must be `NULL` or a single finite numeric value.")
    }
    cutoff <- as.numeric(cutoff)
  }
  if (!is.null(window)) {
    if (!is.numeric(window) || length(window) != 2L ||
        any(!is.finite(window)) || window[1L] >= window[2L]) {
      rlang::abort("`window` must be `NULL` or a length-2 finite numeric vector `c(L, U)` with `L < U`.")
    }
    window <- as.numeric(window)
  }
  if (!is.numeric(df) || length(df) != 1L || !is.finite(df) ||
      df < 3 || df != floor(df)) {
    rlang::abort("`df` must be a single integer >= 3.")
  }
  df <- as.integer(df)
  if (!is.null(knots)) {
    if (!is.numeric(knots) || any(!is.finite(knots))) {
      rlang::abort("`knots` must be `NULL` or a finite numeric vector.")
    }
    knots <- sort(unique(as.numeric(knots)))
  }
  if (!is.numeric(penalty_ratio) || length(penalty_ratio) != 1L ||
      !is.finite(penalty_ratio) || penalty_ratio < 0) {
    rlang::abort("`penalty_ratio` must be a single finite non-negative number.")
  }
  penalty_ratio <- as.numeric(penalty_ratio)

  # Normalize default `init`
  if (missing(init) || (is.character(init) && length(init) == 2L && identical(init, c("cppo", "neutral")))) {
    init <- "cppo"
  } else if (is.character(init)) {
    init <- match.arg(init, c("cppo", "neutral"))
  }

  # Ensure stanli + runtime are available before running design/sampling
  bcppo_check_stanli()

  # Resolve seed once so init jitter and NUTS share exact reproducibility
  if (is.null(seed)) {
    seed <- sample.int(.Machine$integer.max, 1L)
  } else {
    if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed < 0) {
      rlang::abort("`seed` must be `NULL` or a single non-negative integer.")
    }
    seed <- as.integer(seed)
  }

  # Build model.frame and design matrices identically to cppo()
  mf_call <- match.call(expand.dots = FALSE)
  m_idx <- match(c("data", "subset", "weights", "na.action"), names(mf_call), 0L)
  mf_call <- mf_call[c(1L, m_idx)]
  if (!("na.action" %in% names(mf_call))) {
    mf_call$na.action <- na.action
  }

  des <- cppo_build_design(
    formula = formula,
    data = data,
    non_po = non_po,
    mf_call = mf_call,
    parent_env = parent.frame(),
    na.action = na.action
  )

  rep_idx <- des$rep_idx
  n_rep <- as.integer(sum(rep_idx))

  resp <- cppo_parse_response(des$y_raw, window = window)
  if (all(resp$obs_type[rep_idx] == 4L)) {
    rlang::abort(
      "All positive-weight observations are uninformative after censoring/window clamping."
    )
  }

  knot_spec <- cppo_make_knots(
    y_lo = resp$a[rep_idx],
    y_hi = resp$b[rep_idx],
    obs_type = resp$obs_type[rep_idx],
    df = df,
    cutoff = cutoff,
    window = window,
    knots = knots
  )
  if (!is.null(cutoff) && is.null(window) &&
      cppo_cutoff_outside(cutoff, knot_spec$boundary)) {
    rlang::warn(paste0(
      "`cutoff = ", format(cutoff), "` is outside the observed range [",
      format(knot_spec$boundary[1L]), ", ", format(knot_spec$boundary[2L]),
      "] of the outcome. Predictions at this cutoff will be the probability at ",
      "the nearest end of the range, and coefficients do not refer to it."
    ))
  }

  a_safe <- ifelse(is.finite(resp$a), resp$a, knot_spec$anchor)
  b_safe <- ifelse(is.finite(resp$b), resp$b, knot_spec$anchor)
  eval_a <- cppo_eval_ispline(a_safe, knot_spec)
  eval_b <- cppo_eval_ispline(b_safe, knot_spec)

  It_a <- eval_a$It
  M_a <- eval_a$M
  It_b <- eval_b$It
  storage.mode(It_a) <- "double"
  storage.mode(M_a) <- "double"
  storage.mode(It_b) <- "double"

  # Prepare whitened QR/spectral Stan data + transform metadata
  prep <- bcppo_prepare_stan_data(
    des = des,
    resp = resp,
    knot_spec = knot_spec,
    It_a = It_a,
    M_a = M_a,
    It_b = It_b,
    non_po_sp = non_po_sp,
    penalty_ratio = penalty_ratio,
    priors = priors
  )

  # Build warm-start or neutral initial values
  init_list <- bcppo_make_inits(
    init = init,
    chains = as.integer(chains),
    seed = seed,
    prep = prep,
    des = des,
    resp = resp,
    knot_spec = knot_spec,
    It_a = It_a,
    M_a = M_a,
    It_b = It_b,
    non_po_sp = non_po_sp,
    penalty_ratio = penalty_ratio
  )

  # Sample with stanli NUTS
  res_stan <- bcppo_stan_sample(
    stan_data = prep$stan_data,
    init_list = init_list,
    chains = chains,
    parallel_chains = parallel_chains,
    iter_warmup = iter_warmup,
    iter_sampling = iter_sampling,
    adapt_delta = adapt_delta,
    max_treedepth = max_treedepth,
    seed = seed,
    refresh = refresh,
    ...
  )

  # Vectorized R back-transform into original cppo() theta & tau/lambda space
  rec <- bcppo_reconstruct_draws(res_stan$draws, prep)
  tr <- prep$transforms
  draws_theta <- rec$draws_theta
  draws_theta_array <- rec$draws_theta_array
  draws_tau <- rec$draws_tau
  draws_tau_array <- rec$draws_tau_array
  draws_lambda <- rec$draws_lambda

  # Posterior summaries on reconstructed theta and tau
  summary_theta <- bcppo_summarise_draws_array(draws_theta_array)
  summary_tau <- bcppo_summarise_draws_array(draws_tau_array, is_fixed = tr$sp_is_fixed)

  theta_mean <- stats::setNames(as.numeric(summary_theta$mean), tr$theta_names)
  theta_med <- stats::setNames(as.numeric(summary_theta$median), tr$theta_names)
  V_post <- stats::cov(draws_theta)
  V_post <- 0.5 * (V_post + t(V_post))
  dimnames(V_post) <- list(tr$theta_names, tr$theta_names)

  # Smoothing / RE scales
  M_sp <- length(tr$sp_names)
  taus <- if (M_sp > 0L) {
    stats::setNames(as.numeric(summary_tau$mean), tr$sp_names)
  } else {
    numeric(0L)
  }
  lambdas <- if (M_sp > 0L) {
    lam_med <- apply(draws_lambda, 2L, stats::median)
    stats::setNames(as.numeric(lam_med), tr$sp_names)
  } else {
    numeric(0L)
  }

  # Random-intercept draws & summaries
  ranef_list <- list()
  ranef_draws <- list()
  re_sd <- numeric(0L)
  M_re <- length(des$re_specs)
  S_tot <- nrow(draws_theta)
  re_sd_draws <- matrix(0.0, nrow = S_tot, ncol = M_re)
  if (M_re > 0L) {
    re_lbls <- vapply(des$re_specs, function(r) r$label, character(1L))
    colnames(re_sd_draws) <- re_lbls
    for (r in seq_len(M_re)) {
      rs <- des$re_specs[[r]]
      u_draws <- draws_theta[, rs$col_start:rs$col_end, drop = FALSE]
      colnames(u_draws) <- rs$levels
      ranef_draws[[rs$label]] <- u_draws
      ranef_list[[rs$label]] <- stats::setNames(as.numeric(colMeans(u_draws)), rs$levels)
      tau_col <- draws_tau[, paste0("re:", rs$label)]
      re_sd_draws[, r] <- tau_col
      re_sd[[rs$label]] <- mean(tau_col)
    }
  }

  # Merge raw Stan diagnostics with reconstructed-space Rhat/ESS worst-cases
  all_rhat <- c(res_stan$diagnostics$max_rhat, summary_theta$rhat, summary_tau$rhat)
  all_ess_b <- c(res_stan$diagnostics$min_ess_bulk, summary_theta$ess_bulk, summary_tau$ess_bulk)
  all_ess_t <- c(res_stan$diagnostics$min_ess_tail, summary_theta$ess_tail, summary_tau$ess_tail)
  max_rhat <- if (any(is.finite(all_rhat))) max(all_rhat, na.rm = TRUE) else NA_real_
  min_ess_bulk <- if (any(is.finite(all_ess_b))) min(all_ess_b, na.rm = TRUE) else NA_real_
  min_ess_tail <- if (any(is.finite(all_ess_t))) min(all_ess_t, na.rm = TRUE) else NA_real_

  cfg <- res_stan$mcmc_config
  diagnostics <- list(
    chains = cfg$chains,
    iter_warmup = cfg$iter_warmup,
    iter_sampling = cfg$iter_sampling,
    ndraws = as.integer(S_tot),
    adapt_delta = cfg$adapt_delta,
    max_treedepth = cfg$max_treedepth,
    metric = res_stan$diagnostics$metric,
    seed = cfg$seed,
    n_divergent = res_stan$diagnostics$n_divergent,
    n_divergent_per_chain = res_stan$diagnostics$n_divergent_per_chain,
    n_max_treedepth = res_stan$diagnostics$n_max_treedepth,
    n_max_treedepth_per_chain = res_stan$diagnostics$n_max_treedepth_per_chain,
    ebfmi = res_stan$diagnostics$ebfmi,
    min_ebfmi = res_stan$diagnostics$min_ebfmi,
    max_rhat = max_rhat,
    min_ess_bulk = min_ess_bulk,
    min_ess_tail = min_ess_tail,
    step_size = res_stan$diagnostics$step_size,
    accept_stat = res_stan$diagnostics$mean_accept_stat,
    mean_n_leapfrog = res_stan$diagnostics$mean_n_leapfrog,
    warmup_seconds = res_stan$timing$warmup_seconds,
    sampling_seconds = res_stan$timing$sampling_seconds,
    compile_seconds = res_stan$timing$compile_seconds,
    total_seconds = res_stan$timing$total_seconds,
    diagnose_text = res_stan$diagnostics$diagnose_text
  )

  # Actionable sampler health warnings
  if (is.finite(diagnostics$n_divergent) && diagnostics$n_divergent > 0L) {
    rlang::warn(paste0(
      "`bcppo()` encountered ", diagnostics$n_divergent,
      " divergent transition(s) after warmup. Consider increasing `adapt_delta` ",
      "(e.g., `adapt_delta = 0.95` or `0.99`) or reducing `df`."
    ))
  }
  if (is.finite(diagnostics$n_max_treedepth) && diagnostics$n_max_treedepth > 0L) {
    rlang::warn(paste0(
      "`bcppo()` hit `max_treedepth = ", diagnostics$max_treedepth, "` in ",
      diagnostics$n_max_treedepth, " transition(s). Consider increasing `max_treedepth`."
    ))
  }
  if (is.finite(diagnostics$max_rhat) && diagnostics$max_rhat > 1.01) {
    rlang::warn(paste0(
      "`bcppo()` chains may not have fully converged (max R-hat = ",
      formatC(diagnostics$max_rhat, digits = 3L, format = "f"),
      "). Consider increasing `iter_warmup` and `iter_sampling`."
    ))
  }
  if (is.finite(diagnostics$min_ebfmi) && diagnostics$min_ebfmi < 0.3) {
    rlang::warn(paste0(
      "`bcppo()` reported low E-BFMI (min = ",
      formatC(diagnostics$min_ebfmi, digits = 3L, format = "f"),
      "), which may indicate slow exploration of posterior tails."
    ))
  }

  lp_train <- as.numeric(des$X_lp %*% theta_mean[seq_len(tr$P_lp)])

  design_store <- list(
    X_lp = des$X_lp,
    Z = des$Z,
    terms_param = des$terms_param,
    xlev_param = des$xlev_param,
    contrasts_param = des$contrasts_param,
    main_smooths = des$main_smooths,
    re_specs = des$re_specs,
    terms_nonpo = des$terms_nonpo,
    xlev_nonpo = des$xlev_nonpo,
    contrasts_nonpo = des$contrasts_nonpo,
    nonpo_smooths = des$nonpo_smooths,
    Z_blocks = des$Z_blocks,
    Z_center = des$Z_center,
    Z_scale = des$Z_scale,
    all_pred_vars = des$all_pred_vars,
    main_env = des$main_env,
    nonpo_env = des$nonpo_env,
    lhs = des$parsed_main$lhs
  )

  structure(
    list(
      coefficients = theta_mean,
      coefficients_median = theta_med,
      vcov = V_post,
      draws_theta = draws_theta,
      draws_theta_array = draws_theta_array,
      draws_tau = draws_tau,
      draws_tau_array = draws_tau_array,
      draws_lambda = draws_lambda,
      taus = taus,
      lambdas = lambdas,
      sp_names = tr$sp_names,
      sp_is_fixed = tr$sp_is_fixed,
      lp = lp_train,
      ranef = ranef_list,
      ranef_draws = ranef_draws,
      re_sd = re_sd,
      re_sd_draws = re_sd_draws,
      summary_theta = summary_theta,
      summary_tau = summary_tau,
      diagnostics = diagnostics,
      stan_summary = res_stan$stan_summary,
      timing = list(
        compile_seconds = res_stan$timing$compile_seconds,
        warmup_seconds = res_stan$timing$warmup_seconds,
        sampling_seconds = res_stan$timing$sampling_seconds,
        total_seconds = res_stan$timing$total_seconds
      ),
      priors = priors,
      penalty_ratio = penalty_ratio,
      cutoff = cutoff,
      window = window,
      df = df,
      knot_spec = knot_spec,
      formula = formula,
      non_po = non_po,
      call = cl,
      terms = des$terms_mf,
      model = des$mf,
      data = des$data_used,
      weights = des$weights,
      obs_type = resp$obs_type,
      nobs = n_rep,
      n_active = tr$N,
      n_rows = as.integer(nrow(des$X_lp)),
      P_param = tr$P_param,
      P_lp = tr$P_lp,
      J = tr$J,
      K_npo = tr$K_npo,
      P = tr$P,
      design = design_store,
      response = list(a = resp$a, b = resp$b, obs_type = resp$obs_type)
    ),
    class = "bcppo"
  )
}

#' Extract MCMC diagnostics from a bcppo model
#'
#' Returns a structured summary of Hamiltonian Monte Carlo (NUTS) convergence
#' and sampling diagnostics from a fitted [bcppo()] model.
#'
#' @param object A fitted [bcppo()] object.
#'
#' @return An object of class `"bcppo_diagnostics"` containing divergence counts,
#'   treedepth exceedances, per-chain E-BFMI, worst-case split R-hat, minimum
#'   bulk and tail ESS, adapted step sizes, and warmup/sampling timing.
#' @seealso [bcppo()]
#' @export
bcppo_diagnostics <- function(object) {
  if (!inherits(object, "bcppo")) {
    rlang::abort("`object` must be a fitted `bcppo` object.")
  }
  structure(object$diagnostics, class = "bcppo_diagnostics")
}

#' @export
print.bcppo_diagnostics <- function(x, digits = 3L, ...) {
  cat("bcppo MCMC Diagnostics\n")
  cat(
    "  Chains: ", x$chains,
    " | Warmup: ", x$iter_warmup,
    " | Sampling: ", x$iter_sampling,
    " (", x$ndraws, " total draws)\n",
    sep = ""
  )
  cat(
    "  Divergences:   ", x$n_divergent,
    " (per chain: ", paste(x$n_divergent_per_chain, collapse = ", "), ")\n",
    sep = ""
  )
  cat(
    "  Max treedepth: ", x$n_max_treedepth,
    " hits at depth ", x$max_treedepth, "\n",
    sep = ""
  )
  cat(
    "  E-BFMI:        min = ", formatC(x$min_ebfmi, digits = digits, format = "f"),
    " (per chain: ", paste(formatC(x$ebfmi, digits = digits, format = "f"), collapse = ", "), ")\n",
    sep = ""
  )
  cat(
    "  Max R-hat:     ", formatC(x$max_rhat, digits = digits, format = "f"),
    " | Min ESS bulk: ", formatC(x$min_ess_bulk, digits = 1L, format = "f"),
    " | Min ESS tail: ", formatC(x$min_ess_tail, digits = 1L, format = "f"),
    "\n",
    sep = ""
  )
  cat(
    "  Step size:     ", paste(formatC(x$step_size, digits = digits, format = "f"), collapse = ", "),
    " | Metric: ", x$metric, "\n",
    sep = ""
  )
  cat(
    "  Wall time:     ", formatC(x$total_seconds, digits = 2L, format = "f"), "s",
    " (warmup max ", formatC(max(x$warmup_seconds), digits = 2L, format = "f"),
    "s, sampling max ", formatC(max(x$sampling_seconds), digits = 2L, format = "f"), "s)\n",
    sep = ""
  )
  invisible(x)
}

#' Compute pointwise log-likelihood matrix for a bcppo model
#'
#' Computes the `S x N` pointwise log-likelihood matrix across posterior draws
#' (for use with `loo::loo()`, `loo::waic()`, or held-out ELPD evaluation).
#' Handles exact, left-, right-, and interval-censored outcomes, `window`
#' tail-censoring, and observation weights identically to [bcppo()]'s Stan
#' likelihood.
#'
#' @param object A fitted [bcppo()] object.
#' @param newdata Optional data frame containing covariates and the outcome
#'   variable(s) referenced in `formula`. If `NULL` (default), evaluates on the
#'   informative positive-weight training observations.
#' @param re_form Optional random-effect control passed to design evaluation
#'   (`NULL` includes random intercepts; `NA` zeros them out).
#' @param ndraws Optional positive integer number of posterior draws to subsample.
#' @param draw_ids Optional integer vector of 1-based draw indices to evaluate.
#'
#' @return A numeric matrix of dimension `S x N` (draws by observations) with
#'   attribute `"active_idx"` recording the row indices evaluated.
#' @seealso [bcppo()]
#' @export
bcppo_log_lik <- function(
  object,
  newdata = NULL,
  re_form = NULL,
  ndraws = NULL,
  draw_ids = NULL
) {
  if (!inherits(object, "bcppo")) {
    rlang::abort("`object` must be a fitted `bcppo` object.")
  }

  S_all <- nrow(object$draws_theta)
  if (!is.null(draw_ids)) {
    if (!is.numeric(draw_ids) || length(draw_ids) < 1L || any(!is.finite(draw_ids)) ||
        any(draw_ids != floor(draw_ids)) || any(draw_ids < 1 | draw_ids > S_all)) {
      rlang::abort(paste0("`draw_ids` must be integers in 1..", S_all, "."))
    }
    draw_ids <- as.integer(draw_ids)
  } else if (!is.null(ndraws)) {
    if (!is.numeric(ndraws) || length(ndraws) != 1L || !is.finite(ndraws) ||
        ndraws < 1 || ndraws != floor(ndraws)) {
      rlang::abort("`ndraws` must be a single positive integer.")
    }
    ndraws <- min(as.integer(ndraws), S_all)
    draw_ids <- unique(as.integer(round(seq(1, S_all, length.out = ndraws))))
  } else {
    draw_ids <- seq_len(S_all)
  }

  if (is.null(newdata)) {
    w_all <- as.numeric(object$weights)
    obs_all <- as.integer(object$response$obs_type)
    active_idx <- which(w_all > 0.0 & obs_all != 4L)
    des_eval <- cppo_predict_design(object, newdata = NULL, re_form = re_form)
    X_lp <- des_eval$X_lp[active_idx, , drop = FALSE]
    Z <- des_eval$Z[active_idx, , drop = FALSE]
    a <- object$response$a[active_idx]
    b <- object$response$b[active_idx]
    obs_type <- obs_all[active_idx]
    wts <- w_all[active_idx]
  } else {
    if (!is.data.frame(newdata)) {
      newdata <- as.data.frame(newdata)
    }
    y_new <- eval(object$design$lhs, envir = newdata, enclos = object$design$main_env)
    resp_new <- cppo_parse_response(y_new, window = object$window)
    des_eval <- cppo_predict_design(object, newdata = newdata, re_form = re_form)
    active_idx <- seq_len(nrow(newdata))
    X_lp <- des_eval$X_lp
    Z <- des_eval$Z
    a <- resp_new$a
    b <- resp_new$b
    obs_type <- as.integer(resp_new$obs_type)
    wts <- rep(1.0, length(active_idx))
  }

  N <- length(active_idx)
  S <- length(draw_ids)
  P_lp <- object$P_lp
  J <- object$J
  K_npo <- object$K_npo
  ks <- object$knot_spec

  a_safe <- ifelse(is.finite(a), a, ks$anchor)
  b_safe <- ifelse(is.finite(b), b, ks$anchor)
  ev_a <- cppo_eval_ispline(a_safe, ks)
  ev_b <- cppo_eval_ispline(b_safe, ks)
  It_a <- ev_a$It
  M_a <- ev_a$M
  It_b <- ev_b$It
  It_diff <- pmax(It_b - It_a, 0.0)

  idx0 <- which(obs_type == 0L)
  idx1 <- which(obs_type == 1L)
  idx2 <- which(obs_type == 2L)
  idx3 <- which(obs_type == 3L)

  th_sub <- object$draws_theta[draw_ids, , drop = FALSE]
  beta_draws <- th_sub[, seq_len(P_lp), drop = FALSE]
  eta_draws <- th_sub[, (P_lp + 1L):(P_lp + J), drop = FALSE]

  # Single BLAS gemm for linear predictor across all draws and observations
  LP <- beta_draws %*% t(X_lp)  # S x N

  ll_mat <- matrix(0.0, nrow = S, ncol = N)

  if (K_npo == 0L) {
    W_draws <- exp(pmin(pmax(eta_draws, -500.0), 500.0))  # S x J
    if (length(idx0) > 0L) {
      h0 <- -LP[, idx0, drop = FALSE] + W_draws %*% t(It_a[idx0, , drop = FALSE])
      hp0 <- W_draws %*% t(M_a[idx0, , drop = FALSE])
      ll_mat[, idx0] <- cppo_log_expit(h0) + cppo_log_1m_expit(h0) + log(hp0)
    }
    if (length(idx1) > 0L) {
      h1 <- -LP[, idx1, drop = FALSE] + W_draws %*% t(It_b[idx1, , drop = FALSE])
      ll_mat[, idx1] <- cppo_log_expit(h1)
    }
    if (length(idx2) > 0L) {
      h2 <- -LP[, idx2, drop = FALSE] + W_draws %*% t(It_a[idx2, , drop = FALSE])
      ll_mat[, idx2] <- cppo_log_1m_expit(h2)
    }
    if (length(idx3) > 0L) {
      ha3 <- -LP[, idx3, drop = FALSE] + W_draws %*% t(It_a[idx3, , drop = FALSE])
      hb3 <- -LP[, idx3, drop = FALSE] + W_draws %*% t(It_b[idx3, , drop = FALSE])
      d3 <- W_draws %*% t(It_diff[idx3, , drop = FALSE])
      ll_mat[, idx3] <- cppo_log_expit(hb3) + cppo_log_1m_expit(ha3) +
        ifelse(d3 < log(2.0), log(-expm1(-d3)), log1p(-exp(-d3)))
    }
  } else {
    d_draws <- th_sub[, (P_lp + J + 1L):object$P, drop = FALSE]
    for (s in seq_len(S)) {
      D_s <- matrix(d_draws[s, ], nrow = K_npo, ncol = J, byrow = TRUE)
      log_W <- sweep(Z %*% D_s, 2L, eta_draws[s, ], "+")
      W_s <- exp(pmin(pmax(log_W, -500.0), 500.0))
      lp_s <- LP[s, ]
      if (length(idx0) > 0L) {
        W0 <- W_s[idx0, , drop = FALSE]
        h0 <- -lp_s[idx0] + rowSums(W0 * It_a[idx0, , drop = FALSE])
        hp0 <- rowSums(W0 * M_a[idx0, , drop = FALSE])
        ll_mat[s, idx0] <- cppo_log_expit(h0) + cppo_log_1m_expit(h0) + log(hp0)
      }
      if (length(idx1) > 0L) {
        h1 <- -lp_s[idx1] + rowSums(W_s[idx1, , drop = FALSE] * It_b[idx1, , drop = FALSE])
        ll_mat[s, idx1] <- cppo_log_expit(h1)
      }
      if (length(idx2) > 0L) {
        h2 <- -lp_s[idx2] + rowSums(W_s[idx2, , drop = FALSE] * It_a[idx2, , drop = FALSE])
        ll_mat[s, idx2] <- cppo_log_1m_expit(h2)
      }
      if (length(idx3) > 0L) {
        W3 <- W_s[idx3, , drop = FALSE]
        ha3 <- -lp_s[idx3] + rowSums(W3 * It_a[idx3, , drop = FALSE])
        hb3 <- -lp_s[idx3] + rowSums(W3 * It_b[idx3, , drop = FALSE])
        d3 <- rowSums(W3 * It_diff[idx3, , drop = FALSE])
        ll_mat[s, idx3] <- cppo_log_expit(hb3) + cppo_log_1m_expit(ha3) +
          ifelse(d3 < log(2.0), log(-expm1(-d3)), log1p(-exp(-d3)))
      }
    }
  }

  if (any(abs(wts - 1.0) > 1e-15)) {
    ll_mat <- sweep(ll_mat, 2L, wts, "*")
  }
  na_obs <- is.na(obs_type)
  if (any(na_obs)) {
    ll_mat[, na_obs] <- NA_real_
  }
  colnames(ll_mat) <- if (N > 0L) paste0("obs", active_idx) else character(0L)
  attr(ll_mat, "active_idx") <- active_idx
  ll_mat
}
