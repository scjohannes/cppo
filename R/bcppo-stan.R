# Stanli backend interface, MIR compilation cache, and MCMC sampling helpers
# for bcppo(). All stanli calls are guarded via bcppo_check_stanli() so stanli
# remains strictly in Suggests.

# Package-level environment caching compiled StanLIR MIR strings keyed by
# (stan_code_hash, stanli_build_id, fast_math).
.bcppo_stan_cache <- new.env(parent = emptyenv())

#' Clear cached compiled Stan MIR objects
#' @noRd
bcppo_stan_cache_clear <- function() {
  rm(list = ls(envir = .bcppo_stan_cache, all.names = TRUE),
     envir = .bcppo_stan_cache)
  invisible(TRUE)
}

#' Check that stanli and its precompiled runtime are installed and ready
#' @noRd
bcppo_check_stanli <- function() {
  if (!requireNamespace("stanli", quietly = TRUE)) {
    rlang::abort(c(
      "The `stanli` package is required for `bcppo()`.",
      i = "Install it from R-universe with:",
      i = '  install.packages("stanli", repos = "https://seantalts.r-universe.dev")',
      i = "Then download the precompiled runtime once with:",
      i = "  stanli::stanli_install()"
    ))
  }
  if (!isTRUE(stanli::stanli_available())) {
    rlang::abort(c(
      "The `stanli` runtime library is not installed or does not match the installed `stanli` package version.",
      i = "Run `stanli::stanli_install()` once to download the matching runtime,",
      i = "or set the `STANLI_RUNTIME` environment variable to a local runtime library."
    ))
  }
  invisible(TRUE)
}

#' Locate the bundled bcppo.stan program
#' @noRd
bcppo_stan_file <- function() {
  path <- system.file("stan", "bcppo.stan", package = "cppo")
  if (!nzchar(path) || !file.exists(path)) {
    dev_path <- file.path("inst", "stan", "bcppo.stan")
    if (file.exists(dev_path)) {
      path <- dev_path
    } else {
      rlang::abort("Could not locate 'inst/stan/bcppo.stan' in the `cppo` package.")
    }
  }
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

#' Build a stanli_model using the package-level MIR cache
#' @noRd
bcppo_stan_build_model <- function(stan_data,
                                   seed = 1L,
                                   fast_math = FALSE,
                                   threads_per_chain = 1L,
                                   stan_file = bcppo_stan_file()) {
  stan_code <- paste(readLines(stan_file, warn = FALSE), collapse = "\n")
  build_id <- tryCatch(stanli::stanli_build_id(), error = function(e) "unknown")
  cache_key <- paste(
    rlang::hash(stan_code),
    build_id,
    if (isTRUE(fast_math)) "fast" else "default",
    sep = "|"
  )

  cached_mir <- .bcppo_stan_cache[[cache_key]]
  model <- NULL

  if (!is.null(cached_mir)) {
    model <- tryCatch(
      stanli::stanli_model(
        mir = cached_mir,
        data = stan_data,
        seed = as.integer(seed),
        threads_per_chain = as.integer(threads_per_chain),
        fast_math = isTRUE(fast_math)
      ),
      error = function(e) NULL
    )
  }

  if (is.null(model)) {
    model <- stanli::stanli_model(
      code = stan_code,
      data = stan_data,
      seed = as.integer(seed),
      threads_per_chain = as.integer(threads_per_chain),
      fast_math = isTRUE(fast_math)
    )
    if (is.list(model$source) && isTRUE(model$source$is_mir) &&
        is.character(model$source$code) && length(model$source$code) == 1L &&
        nzchar(model$source$code)) {
      .bcppo_stan_cache[[cache_key]] <- model$source$code
    }
  }

  model
}

#' Check whether an unconstrained parameter vector yields finite log-prob and gradient
#' @noRd
bcppo_check_finite_init <- function(model, q) {
  if (!is.numeric(q) || length(q) != model$n_unconstrained || !all(is.finite(q))) {
    return(FALSE)
  }
  lpg <- tryCatch(stanli::log_prob_grad(model, as.double(q)), error = function(e) NULL)
  if (is.null(lpg)) return(FALSE)
  is.finite(lpg$lp) && all(is.finite(lpg$grad))
}

#' Deterministic Gaussian draw without altering the caller's .Random.seed
#' @noRd
bcppo_seeded_rnorm <- function(n, sd, seed) {
  has_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_seed <- if (has_seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  on.exit({
    if (has_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(as.integer(seed))
  stats::rnorm(n, mean = 0.0, sd = sd)
}

#' Resolve user or warm-start initial values into stanli's unconstrained format
#' @noRd
bcppo_resolve_inits <- function(model, init_list, chains, seed, init_radius = 2.0) {
  n_upars <- as.integer(model$n_unconstrained)
  chains <- as.integer(chains)

  if (is.null(init_list)) {
    return(list(init = NULL, init_radius = as.double(init_radius)))
  }

  # Scalar numeric -> init_radius
  if (is.numeric(init_list) && !is.matrix(init_list) && length(init_list) == 1L) {
    if (!is.finite(init_list) || init_list < 0) {
      rlang::abort("Numeric scalar `init` (radius) must be finite and non-negative.")
    }
    return(list(init = NULL, init_radius = as.double(init_list)))
  }

  # Pre-unconstrained vector or matrix
  if (is.numeric(init_list)) {
    q_mat <- if (is.matrix(init_list)) {
      init_list
    } else {
      matrix(rep(as.double(init_list), chains), nrow = chains, byrow = TRUE)
    }
    if (!identical(dim(q_mat), c(chains, n_upars))) {
      rlang::abort(paste0(
        "Numeric unconstrained `init` must have length ", n_upars,
        " or dimensions ", chains, " x ", n_upars, "."
      ))
    }
    ok_rows <- vapply(seq_len(chains), function(c) {
      bcppo_check_finite_init(model, q_mat[c, ])
    }, logical(1))
    if (all(ok_rows)) {
      return(list(init = q_mat, init_radius = as.double(init_radius)))
    }
    rlang::warn("Some numeric initial values yielded non-finite log-density/gradient; falling back to random initialization.")
    return(list(init = NULL, init_radius = 0.5))
  }

  # Function returning constrained parameter list per chain
  if (is.function(init_list)) {
    has_arg <- length(formals(init_list)) > 0L
    init_list <- lapply(seq_len(chains), function(c) {
      if (has_arg) init_list(c) else init_list()
    })
  }

  if (!is.list(init_list)) {
    rlang::abort("`init_list` must be NULL, a numeric radius/vector/matrix, a list, or a function.")
  }

  # Distinguish per-chain list-of-lists from a single constrained parameter list
  per_chain <- if (length(init_list) == chains &&
                   all(vapply(init_list, is.list, logical(1)))) {
    init_list
  } else {
    rep(list(init_list), chains)
  }

  q_mat <- matrix(NA_real_, nrow = chains, ncol = n_upars)
  n_fallback <- 0L

  for (c in seq_len(chains)) {
    vals <- per_chain[[c]]
    # Drop NULL and zero-length entries so unconstrain() cleanly fills missing params
    if (is.list(vals) && length(vals) > 0L) {
      keep <- !vapply(vals, function(v) is.null(v) || length(v) == 0L, logical(1))
      vals <- vals[keep]
    }
    chain_seed <- as.integer(((as.numeric(seed) + c - 1) %% (.Machine$integer.max - 1)) + 1L)
    q_c <- tryCatch(
      stanli::unconstrain(
        model,
        values = vals,
        partial = TRUE,
        init_radius = 0.5,
        seed = chain_seed,
        ignore_unknown = TRUE
      ),
      error = function(e) NULL
    )

    if (!bcppo_check_finite_init(model, q_c)) {
      # Safe fallback: small jittered unconstrained origin (verified finite)
      n_fallback <- n_fallback + 1L
      q_c <- NULL
      for (attempt in seq_len(10L)) {
        cand <- if (attempt == 1L) {
          rep(0.0, n_upars)
        } else {
          cand_seed <- as.integer(((as.numeric(seed) + 1009 * c + 37 * attempt) %% (.Machine$integer.max - 1)) + 1L)
          bcppo_seeded_rnorm(n_upars, sd = 0.1, seed = cand_seed)
        }
        if (bcppo_check_finite_init(model, cand)) {
          q_c <- cand
          break
        }
      }
      if (is.null(q_c)) {
        return(list(init = NULL, init_radius = 0.5))
      }
    }
    q_mat[c, ] <- q_c
  }

  if (n_fallback == chains) {
    rlang::warn("Supplied initial values failed unconstrain or finite-gradient checks for all chains; used neutral fallback starts.")
  }

  list(init = q_mat, init_radius = as.double(init_radius))
}

#' Compute per-chain E-BFMI from energy__ draws (iter x chains matrix)
#' @noRd
bcppo_compute_ebfmi <- function(energy_mat) {
  n_chains <- ncol(energy_mat)
  out <- numeric(n_chains)
  for (c in seq_len(n_chains)) {
    e <- as.double(energy_mat[, c])
    if (length(e) < 2L || !all(is.finite(e))) {
      out[c] <- NA_real_
      next
    }
    denom <- sum((e - mean(e))^2)
    out[c] <- if (!is.finite(denom) || denom <= 0) NA_real_ else sum(diff(e)^2) / denom
  }
  out
}

#' Sample inst/stan/bcppo.stan with stanli and return saveRDS-safe draws and diagnostics
#' @noRd
bcppo_stan_sample <- function(stan_data,
                              init_list = NULL,
                              chains = 4L,
                              parallel_chains = NULL,
                              iter_warmup = 1000L,
                              iter_sampling = 1000L,
                              adapt_delta = 0.9,
                              max_treedepth = 10L,
                              seed = NULL,
                              refresh = 0L,
                              show_messages = FALSE,
                              metric = c("diag_e", "dense_e", "unit_e"),
                              ...) {
  bcppo_check_stanli()

  metric <- match.arg(metric)
  chains <- as.integer(chains)
  iter_warmup <- as.integer(iter_warmup)
  iter_sampling <- as.integer(iter_sampling)
  max_treedepth <- as.integer(max_treedepth)
  refresh <- as.integer(refresh)

  if (is.na(chains) || chains < 1L) {
    rlang::abort("`chains` must be a positive integer.")
  }
  if (is.na(iter_warmup) || iter_warmup < 1L) {
    rlang::abort("`iter_warmup` must be a positive integer.")
  }
  if (is.na(iter_sampling) || iter_sampling < 1L) {
    rlang::abort("`iter_sampling` must be a positive integer.")
  }
  if (!is.numeric(adapt_delta) || length(adapt_delta) != 1L ||
      !is.finite(adapt_delta) || adapt_delta <= 0 || adapt_delta >= 1) {
    rlang::abort("`adapt_delta` must be a single number strictly between 0 and 1.")
  }
  if (is.na(max_treedepth) || max_treedepth < 1L) {
    rlang::abort("`max_treedepth` must be a positive integer.")
  }
  if (is.na(refresh) || refresh < 0L) {
    rlang::abort("`refresh` must be a non-negative integer.")
  }

  if (is.null(seed)) {
    seed <- sample.int(.Machine$integer.max, 1L)
  } else {
    if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed < 0) {
      rlang::abort("`seed` must be NULL or a single non-negative integer.")
    }
    seed <- as.integer(seed)
  }

  if (is.null(parallel_chains)) {
    parallel_chains <- chains
  } else {
    parallel_chains <- as.integer(parallel_chains)
    if (is.na(parallel_chains) || parallel_chains < 1L) {
      rlang::abort("`parallel_chains` must be NULL or a positive integer.")
    }
  }

  dots <- list(...)
  fast_math <- isTRUE(dots$fast_math)
  threads_per_chain <- if (is.null(dots$threads_per_chain)) 1L else as.integer(dots$threads_per_chain)
  init_radius <- if (is.null(dots$init_radius)) 2.0 else as.double(dots$init_radius)
  thin <- if (is.null(dots$thin)) 1L else as.integer(dots$thin)
  inv_metric <- dots$inv_metric
  step_size <- dots$step_size
  adapt_engaged <- dots$adapt_engaged
  adapt_metric <- if (is.null(dots$adapt_metric)) TRUE else isTRUE(dots$adapt_metric)
  pathfinder_init <- dots$pathfinder_init
  chain_id <- if (is.null(dots$chain_id)) 1L else as.integer(dots$chain_id)

  # Compile / load cached MIR + bind data
  t_compile0 <- proc.time()[["elapsed"]]
  model <- bcppo_stan_build_model(
    stan_data = stan_data,
    seed = seed,
    fast_math = fast_math,
    threads_per_chain = threads_per_chain
  )
  compile_seconds <- proc.time()[["elapsed"]] - t_compile0

  # Resolve initial values (mutually exclusive with pathfinder_init)
  resolved_init <- if (!is.null(pathfinder_init)) {
    list(init = NULL, init_radius = init_radius)
  } else {
    bcppo_resolve_inits(
      model = model,
      init_list = init_list,
      chains = chains,
      seed = seed,
      init_radius = init_radius
    )
  }

  # Run NUTS via stanli
  t_sample0 <- proc.time()[["elapsed"]]
  fit <- stanli::sample_model(
    model = model,
    chains = chains,
    seed = seed,
    warmup = iter_warmup,
    samples = iter_sampling,
    thin = thin,
    delta = as.double(adapt_delta),
    max_depth = max_treedepth,
    save_warmup = FALSE,
    init = resolved_init$init,
    init_radius = resolved_init$init_radius,
    pathfinder_init = pathfinder_init,
    parallel_chains = parallel_chains,
    refresh = refresh,
    metric = metric,
    inv_metric = inv_metric,
    step_size = step_size,
    adapt_engaged = adapt_engaged,
    adapt_metric = adapt_metric,
    chain_id = chain_id,
    show_messages = isTRUE(show_messages)
  )
  total_seconds <- proc.time()[["elapsed"]] - t_sample0

  # Extract post-warmup draws & sampler diagnostics (pure R arrays, no external pointers)
  draws <- fit$draws
  sampler <- fit$sampler
  if (!is.null(fit$warmup_draws) && fit$warmup_draws > 0L) {
    keep_rows <- seq.int(fit$warmup_draws + 1L, dim(draws)[1L])
    draws <- draws[keep_rows, , , drop = FALSE]
    sampler <- sampler[keep_rows, , , drop = FALSE]
  }
  dimnames(draws) <- list(iteration = NULL, chain = NULL, variable = fit$columns)

  stan_summary <- summary(fit)
  diagnose_text <- ""
  utils::capture.output(
    diagnose_text <- tryCatch(stanli::stanli_diagnose(fit), error = function(e) "")
  )

  # Per-chain diagnostics
  n_div_chain <- as.integer(fit$report$n_divergent)
  n_td_chain <- as.integer(fit$report$n_max_treedepth)
  energy_mat <- matrix(sampler[, , "energy__"], nrow = dim(sampler)[1L], ncol = dim(sampler)[2L])
  ebfmi <- bcppo_compute_ebfmi(energy_mat)

  accept_mat <- matrix(sampler[, , "accept_stat__"], nrow = dim(sampler)[1L], ncol = dim(sampler)[2L])
  leapfrog_mat <- matrix(sampler[, , "n_leapfrog__"], nrow = dim(sampler)[1L], ncol = dim(sampler)[2L])
  mean_accept <- colMeans(accept_mat)
  mean_leapfrog <- colMeans(leapfrog_mat)

  max_rhat <- if (nrow(stan_summary) > 0L && any(is.finite(stan_summary$rhat))) {
    max(stan_summary$rhat, na.rm = TRUE)
  } else {
    NA_real_
  }
  min_ess_bulk <- if (nrow(stan_summary) > 0L && any(is.finite(stan_summary$ess_bulk))) {
    min(stan_summary$ess_bulk, na.rm = TRUE)
  } else {
    NA_real_
  }
  min_ess_tail <- if (nrow(stan_summary) > 0L && any(is.finite(stan_summary$ess_tail))) {
    min(stan_summary$ess_tail, na.rm = TRUE)
  } else {
    NA_real_
  }
  min_ebfmi <- if (any(is.finite(ebfmi))) min(ebfmi, na.rm = TRUE) else NA_real_

  # Strip live model pointer before returning (guaranteed saveRDS-safe)
  fit$model <- NULL

  list(
    draws = draws,
    sampler = sampler,
    columns = fit$columns,
    stan_summary = stan_summary,
    diagnostics = list(
      n_divergent = sum(n_div_chain),
      n_divergent_per_chain = n_div_chain,
      n_max_treedepth = sum(n_td_chain),
      n_max_treedepth_per_chain = n_td_chain,
      max_treedepth = max_treedepth,
      ebfmi = ebfmi,
      min_ebfmi = min_ebfmi,
      max_rhat = max_rhat,
      min_ess_bulk = min_ess_bulk,
      min_ess_tail = min_ess_tail,
      mean_accept_stat = mean_accept,
      mean_n_leapfrog = mean_leapfrog,
      step_size = as.double(fit$step_size),
      metric = fit$metric,
      diagnose_text = diagnose_text
    ),
    timing = list(
      compile_seconds = as.double(compile_seconds),
      warmup_seconds = as.double(fit$report$warmup_seconds),
      sampling_seconds = as.double(fit$report$sampling_seconds),
      total_seconds = as.double(total_seconds)
    ),
    mcmc_config = list(
      chains = chains,
      parallel_chains = parallel_chains,
      iter_warmup = iter_warmup,
      iter_sampling = iter_sampling,
      thin = thin,
      adapt_delta = as.double(adapt_delta),
      max_treedepth = max_treedepth,
      seed = seed,
      metric = metric,
      stanli_version = as.character(utils::packageVersion("stanli")),
      stanli_build_id = tryCatch(stanli::stanli_build_id(), error = function(e) NA_character_)
    )
  )
}
