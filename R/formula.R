#' Control parameters for cppo model fitting
#'
#' Creates a control list governing the non-proportional-odds penalty shape,
#' Newton-Raphson optimization, Laplace-REML smoothing parameter estimation,
#' and threading for [cppo()].
#'
#' @param penalty_ratio Non-negative numeric scalar controlling the weight of
#'   the first-difference smoothness penalty relative to the ridge shrinkage
#'   penalty in non-proportional-odds terms (`S = I + penalty_ratio * D1^T D1`).
#'   Defaults to `1.0`.
#' @param max_iter Positive integer maximum number of inner Newton-Raphson
#'   iterations per REML evaluation. Defaults to `200L`.
#' @param tol Positive numeric convergence tolerance for inner Newton-Raphson
#'   (maximum absolute gradient / step criterion). Defaults to `1e-8`.
#' @param max_reml_iter Positive integer maximum number of outer Laplace-REML
#'   iterations. Defaults to `60L`.
#' @param reml_tol Positive numeric convergence tolerance for outer
#'   Laplace-REML optimization. Defaults to `1e-6`.
#' @param sp_min Positive numeric lower bound on smoothing parameters. Defaults
#'   to `1e-4`.
#' @param n_threads Positive integer number of OpenMP threads. Defaults to
#'   `1L`.
#'
#' @return An object of class `"cppo_control"` (a named list).
#' @export
cppo_control <- function(
  penalty_ratio = 1.0,
  max_iter = 200L,
  tol = 1e-8,
  max_reml_iter = 60L,
  reml_tol = 1e-6,
  sp_min = 1e-4,
  n_threads = 1L
) {
  if (!is.numeric(penalty_ratio) || length(penalty_ratio) != 1L ||
      !is.finite(penalty_ratio) || penalty_ratio < 0) {
    rlang::abort("`penalty_ratio` must be a single finite non-negative number.")
  }
  if (!is.numeric(max_iter) || length(max_iter) != 1L ||
      !is.finite(max_iter) || max_iter < 1) {
    rlang::abort("`max_iter` must be a single positive integer.")
  }
  if (!is.numeric(tol) || length(tol) != 1L ||
      !is.finite(tol) || tol <= 0) {
    rlang::abort("`tol` must be a single finite positive number.")
  }
  if (!is.numeric(max_reml_iter) || length(max_reml_iter) != 1L ||
      !is.finite(max_reml_iter) || max_reml_iter < 1) {
    rlang::abort("`max_reml_iter` must be a single positive integer.")
  }
  if (!is.numeric(reml_tol) || length(reml_tol) != 1L ||
      !is.finite(reml_tol) || reml_tol <= 0) {
    rlang::abort("`reml_tol` must be a single finite positive number.")
  }
  if (!is.numeric(sp_min) || length(sp_min) != 1L ||
      !is.finite(sp_min) || sp_min <= 0) {
    rlang::abort("`sp_min` must be a single finite positive number.")
  }
  if (!is.numeric(n_threads) || length(n_threads) != 1L ||
      !is.finite(n_threads) || n_threads < 1) {
    rlang::abort("`n_threads` must be a single positive integer.")
  }

  structure(
    list(
      penalty_ratio = as.numeric(penalty_ratio),
      max_iter = as.integer(max_iter),
      tol = as.numeric(tol),
      max_reml_iter = as.integer(max_reml_iter),
      reml_tol = as.numeric(reml_tol),
      sp_min = as.numeric(sp_min),
      n_threads = as.integer(n_threads)
    ),
    class = "cppo_control"
  )
}

# Check whether an AST expression contains a call to `fn_name` anywhere.
cppo_contains_call <- function(expr, fn_name) {
  if (!is.call(expr)) {
    return(FALSE)
  }
  if (identical(expr[[1L]], as.name(fn_name))) {
    return(TRUE)
  }
  for (i in seq_along(expr)) {
    if (i > 1L && cppo_contains_call(expr[[i]], fn_name)) {
      return(TRUE)
    }
  }
  FALSE
}

cppo_contains_special <- function(expr) {
  cppo_contains_call(expr, "s") ||
    cppo_contains_call(expr, "re") ||
    cppo_contains_call(expr, "|")
}

# Parse a single bare `s(var, k = default_k, sp = NULL)` AST call without
# requiring `s()` to be exported or attached.
cppo_parse_s_call <- function(expr, default_k, env, allow_two_sp = FALSE) {
  s_proto <- function(x, k = default_k, sp = NULL) NULL
  mc <- tryCatch(
    match.call(definition = s_proto, call = expr),
    error = function(e) {
      rlang::abort(paste0(
        "Invalid `s()` smooth specification `", deparse1(expr), "`: ",
        conditionMessage(e)
      ))
    }
  )

  if (is.null(mc$x)) {
    rlang::abort(paste0(
      "`s()` requires a covariate argument: `", deparse1(expr), "`."
    ))
  }
  if (cppo_contains_special(mc$x)) {
    rlang::abort("Nested `s()` or random-effect calls are not supported.")
  }

  k_val <- if (is.null(mc$k)) default_k else eval(mc$k, envir = env)
  if (!is.numeric(k_val) || length(k_val) != 1L ||
      !is.finite(k_val) || k_val < 4 || k_val != floor(k_val)) {
    rlang::abort(paste0(
      "`k` in `", deparse1(expr), "` must be a single integer >= 4."
    ))
  }
  k_val <- as.integer(k_val)

  sp_raw <- if (is.null(mc$sp)) NULL else eval(mc$sp, envir = env)
  if (!is.null(sp_raw)) {
    max_len <- if (allow_two_sp) 2L else 1L
    if (!is.numeric(sp_raw) || length(sp_raw) < 1L || length(sp_raw) > max_len) {
      msg <- if (allow_two_sp) {
        "`sp` in `non_po` `s()` must be NULL, a scalar, or length-2 numeric `c(sp_y, sp_x)`."
      } else {
        "`sp` in `s()` must be NULL or a single numeric value."
      }
      rlang::abort(msg)
    }
    bad_sp <- !is.na(sp_raw) & (!is.finite(sp_raw) | sp_raw <= 0)
    if (any(bad_sp)) {
      rlang::abort(paste0(
        "Non-missing `sp` values in `", deparse1(expr), "` must be finite and > 0."
      ))
    }
    sp_raw <- as.numeric(sp_raw)
  }

  var_name <- deparse1(mc$x)
  list(
    expr = mc$x,
    var_name = var_name,
    vars = all.vars(mc$x),
    label = paste0("s(", var_name, ")"),
    k = k_val,
    sp = sp_raw
  )
}

# Expand nested grouping expressions `a / b` -> list of expressions `a`, `a:b`
cppo_expand_re_group <- function(g_expr) {
  if (is.call(g_expr) && identical(g_expr[[1L]], as.name("/")) && length(g_expr) == 3L) {
    left_list <- cppo_expand_re_group(g_expr[[2L]])
    right <- g_expr[[3L]]
    last_left <- left_list[[length(left_list)]]
    return(c(left_list, list(call(":", last_left, right))))
  }
  list(g_expr)
}

# Parse a single Gaussian random-intercept term: either `(1 | g)` or `re(g, sp = NULL)`.
# Returns a list of 1 or more RE specs (multiple when `a / b` nesting is expanded).
cppo_parse_re_term <- function(expr, env, allow_re = TRUE) {
  if (!allow_re) {
    rlang::abort(paste0(
      "Random-effect term `", deparse1(expr),
      "` is only supported in the main `formula`, not in `non_po`."
    ))
  }

  sp_raw <- NULL
  g_expr <- NULL

  if (is.call(expr) && identical(expr[[1L]], as.name("|")) && length(expr) == 3L) {
    lhs_bar <- expr[[2L]]
    g_expr <- expr[[3L]]
    is_intercept_only <- identical(lhs_bar, 1) || identical(lhs_bar, 1L)
    if (!is_intercept_only) {
      rlang::abort(paste0(
        "Only Gaussian random intercepts `(1 | g)` or `re(g)` are supported in v1; ",
        "random slopes (`", deparse1(expr), "`) are not supported."
      ))
    }
  } else if (is.call(expr) && identical(expr[[1L]], as.name("re"))) {
    re_proto <- function(g, sp = NULL) NULL
    mc <- tryCatch(
      match.call(definition = re_proto, call = expr),
      error = function(e) {
        rlang::abort(paste0(
          "Invalid `re()` specification `", deparse1(expr), "`: ",
          conditionMessage(e)
        ))
      }
    )
    if (is.null(mc$g)) {
      rlang::abort(paste0("`re()` requires a grouping variable: `", deparse1(expr), "`."))
    }
    g_expr <- mc$g
    sp_raw <- if (is.null(mc$sp)) NULL else eval(mc$sp, envir = env)
    if (!is.null(sp_raw)) {
      if (!is.numeric(sp_raw) || length(sp_raw) != 1L ||
          (!is.na(sp_raw) && (!is.finite(sp_raw) || sp_raw <= 0))) {
        rlang::abort(paste0(
          "`sp` in `", deparse1(expr), "` must be NULL, NA, or a single finite number > 0."
        ))
      }
      sp_raw <- as.numeric(sp_raw)
    }
  } else {
    rlang::abort(paste0("Unrecognized random-effect term: `", deparse1(expr), "`."))
  }

  if (cppo_contains_special(g_expr)) {
    rlang::abort(paste0("Invalid grouping expression in `", deparse1(expr), "`."))
  }

  groups <- cppo_expand_re_group(g_expr)
  lapply(groups, function(ge) {
    lbl <- deparse1(ge)
    list(
      expr = ge,
      label = lbl,
      vars = all.vars(ge),
      sp = sp_raw
    )
  })
}

# Evaluate a grouping expression (including `a:b` interactions) into a character/factor vector
cppo_eval_re_group <- function(g_expr, data, env) {
  if (is.call(g_expr) && identical(g_expr[[1L]], as.name(":")) && length(g_expr) == 3L) {
    v1 <- cppo_eval_re_group(g_expr[[2L]], data, env)
    v2 <- cppo_eval_re_group(g_expr[[3L]], data, env)
    return(interaction(v1, v2, sep = ":", drop = FALSE))
  }
  eval(g_expr, envir = data, enclos = env)
}

# Walk additive RHS AST (`+` / `-`) separating bare `s(...)` and random
# intercepts `(1 | g)` / `re(g)` from parametric terms.
cppo_split_rhs_ast <- function(
  expr,
  default_k,
  env,
  allow_two_sp = FALSE,
  allow_re = TRUE
) {
  smooths <- list()
  re_terms <- list()
  param_parts <- list()

  walk <- function(node, sign = 1L) {
    if (is.call(node) && identical(node[[1L]], as.name("+"))) {
      if (length(node) == 2L) {
        walk(node[[2L]], sign)
      } else {
        walk(node[[2L]], sign)
        walk(node[[3L]], sign)
      }
      return(invisible(NULL))
    }
    if (is.call(node) && identical(node[[1L]], as.name("-"))) {
      if (length(node) == 2L) {
        if (cppo_contains_special(node[[2L]])) {
          rlang::abort("Cannot subtract an `s()` smooth or random-effect term in formula.")
        }
        param_parts[[length(param_parts) + 1L]] <<- list(sign = -sign, expr = node[[2L]])
      } else {
        walk(node[[2L]], sign)
        if (cppo_contains_special(node[[3L]])) {
          rlang::abort("Cannot subtract an `s()` smooth or random-effect term in formula.")
        }
        param_parts[[length(param_parts) + 1L]] <<- list(sign = -sign, expr = node[[3L]])
      }
      return(invisible(NULL))
    }
    if (is.call(node) && identical(node[[1L]], as.name("(")) && length(node) == 2L) {
      inner <- node[[2L]]
      if (is.call(inner) && identical(inner[[1L]], as.name("|"))) {
        if (sign < 0L) {
          rlang::abort("Cannot subtract a random-effect term in formula.")
        }
        parsed_re <- cppo_parse_re_term(inner, env = env, allow_re = allow_re)
        re_terms <<- c(re_terms, parsed_re)
        return(invisible(NULL))
      }
      if (cppo_contains_special(inner)) {
        walk(inner, sign)
        return(invisible(NULL))
      }
    }
    if (is.call(node) && identical(node[[1L]], as.name("|"))) {
      if (sign < 0L) {
        rlang::abort("Cannot subtract a random-effect term in formula.")
      }
      parsed_re <- cppo_parse_re_term(node, env = env, allow_re = allow_re)
      re_terms <<- c(re_terms, parsed_re)
      return(invisible(NULL))
    }
    if (is.call(node) && identical(node[[1L]], as.name("re"))) {
      if (sign < 0L) {
        rlang::abort("Cannot subtract an `re()` random-effect term in formula.")
      }
      parsed_re <- cppo_parse_re_term(node, env = env, allow_re = allow_re)
      re_terms <<- c(re_terms, parsed_re)
      return(invisible(NULL))
    }
    if (is.call(node) && identical(node[[1L]], as.name("s"))) {
      if (sign < 0L) {
        rlang::abort("Cannot subtract an `s()` smooth term in formula.")
      }
      smooths[[length(smooths) + 1L]] <<- cppo_parse_s_call(
        node,
        default_k = default_k,
        env = env,
        allow_two_sp = allow_two_sp
      )
      return(invisible(NULL))
    }
    if (cppo_contains_special(node)) {
      rlang::abort(paste0(
        "`s()` smooth and random-effect terms are only supported as additive terms, not inside `",
        deparse1(node), "`."
      ))
    }
    param_parts[[length(param_parts) + 1L]] <<- list(sign = sign, expr = node)
    invisible(NULL)
  }

  walk(expr, 1L)

  param_rhs <- NULL
  if (length(param_parts) > 0L) {
    acc <- NULL
    for (p in param_parts) {
      if (is.null(acc)) {
        acc <- if (p$sign > 0L) p$expr else call("-", p$expr)
      } else {
        op <- if (p$sign > 0L) "+" else "-"
        acc <- call(op, acc, p$expr)
      }
    }
    param_rhs <- acc
  }

  sm_labels <- vapply(smooths, function(s) s$label, character(1L))
  if (anyDuplicated(sm_labels)) {
    dup <- sm_labels[duplicated(sm_labels)][1L]
    rlang::abort(paste0("Duplicate smooth term `", dup, "` in formula."))
  }

  re_labels <- vapply(re_terms, function(r) r$label, character(1L))
  if (anyDuplicated(re_labels)) {
    dup <- re_labels[duplicated(re_labels)][1L]
    rlang::abort(paste0("Duplicate random-effect grouping term `", dup, "` in formula."))
  }

  list(param_rhs = param_rhs, smooths = smooths, re_terms = re_terms)
}

# Parse a formula (two-sided main formula or one-sided `non_po` formula).
cppo_parse_formula <- function(
  formula,
  require_lhs = TRUE,
  default_k = 8L,
  allow_two_sp = FALSE,
  allow_re = TRUE,
  data = NULL
) {
  if (!inherits(formula, "formula")) {
    rlang::abort("`formula` must be a valid R formula.")
  }
  env <- environment(formula)
  if (is.null(env)) {
    env <- parent.frame()
  }

  if (require_lhs) {
    if (length(formula) != 3L) {
      rlang::abort("`formula` must be two-sided (e.g., `y ~ trt + x`).")
    }
    lhs <- formula[[2L]]
    rhs <- formula[[3L]]
  } else {
    if (length(formula) == 3L) {
      rlang::abort("`non_po` must be a one-sided formula (e.g., `~ trt`).")
    }
    lhs <- NULL
    rhs <- formula[[2L]]
  }

  split <- cppo_split_rhs_ast(
    rhs,
    default_k = default_k,
    env = env,
    allow_two_sp = allow_two_sp,
    allow_re = allow_re
  )

  # Handle dot (`.`) expansion in parametric RHS when data is a data.frame
  param_rhs <- split$param_rhs
  if (!is.null(param_rhs) && "." %in% all.vars(param_rhs)) {
    if (!is.data.frame(data)) {
      rlang::abort("`.` in formula requires `data` to be a data.frame.")
    }
    exclude_vars <- unique(c(
      if (!is.null(lhs)) all.vars(lhs) else character(0L),
      unlist(lapply(split$smooths, function(s) s$vars)),
      unlist(lapply(split$re_terms, function(r) r$vars))
    ))
    dot_vars <- setdiff(names(data), exclude_vars)
    dot_expr <- if (length(dot_vars) == 0L) {
      1
    } else {
      Reduce(
        function(a, b) call("+", a, b),
        lapply(dot_vars, as.name)
      )
    }
    replace_dot <- function(node) {
      if (identical(node, as.name("."))) {
        return(dot_expr)
      }
      if (is.call(node)) {
        for (i in seq_along(node)) {
          node[[i]] <- replace_dot(node[[i]])
        }
      }
      node
    }
    param_rhs <- replace_dot(param_rhs)
  }

  param_formula <- if (!is.null(param_rhs)) {
    stats::as.formula(call("~", param_rhs), env = env)
  } else if (require_lhs) {
    stats::as.formula(~1, env = env)
  } else {
    NULL
  }

  list(
    formula = formula,
    lhs = lhs,
    param_formula = param_formula,
    smooths = split$smooths,
    re_terms = split$re_terms,
    env = env
  )
}

# Build one-hot indicator matrix for a random-intercept spec on newdata
cppo_eval_re_matrix <- function(re_spec, newdata, env, re_form = NULL) {
  n_new <- nrow(newdata)
  G <- re_spec$n_levels
  Z_re <- matrix(0.0, nrow = n_new, ncol = G)
  colnames(Z_re) <- re_spec$colnames
  if (length(re_form) == 1L && is.na(re_form)) {
    return(Z_re)
  }
  g_val <- cppo_eval_re_group(re_spec$expr, newdata, env)
  idx <- match(as.character(g_val), re_spec$levels)
  ok <- !is.na(idx)
  if (any(ok)) {
    Z_re[cbind(which(ok), idx[ok])] <- 1.0
  }
  Z_re
}

# Build unified model.frame keeping raw original predictor columns, plus
# design matrices X_lp (parametric + 1D smooths + RE) and Z and metadata
# for zero-refit predict(newdata).
cppo_build_design <- function(
  formula,
  data,
  non_po = NULL,
  mf_call,
  parent_env,
  na.action = stats::na.omit
) {
  parsed_main <- cppo_parse_formula(
    formula,
    require_lhs = TRUE,
    default_k = 8L,
    allow_two_sp = FALSE,
    allow_re = TRUE,
    data = data
  )

  parsed_nonpo <- if (!is.null(non_po)) {
    cppo_parse_formula(
      non_po,
      require_lhs = FALSE,
      default_k = 6L,
      allow_two_sp = TRUE,
      allow_re = FALSE,
      data = data
    )
  } else {
    NULL
  }

  # Collect all raw predictor variable names from main + RE + non_po
  param_vars <- all.vars(parsed_main$param_formula)
  smooth_main_vars <- unique(unlist(lapply(parsed_main$smooths, function(s) s$vars)))
  re_vars <- unique(unlist(lapply(parsed_main$re_terms, function(r) r$vars)))
  nonpo_param_vars <- if (!is.null(parsed_nonpo) && !is.null(parsed_nonpo$param_formula)) {
    all.vars(parsed_nonpo$param_formula)
  } else {
    character(0L)
  }
  nonpo_smooth_vars <- if (!is.null(parsed_nonpo)) {
    unique(unlist(lapply(parsed_nonpo$smooths, function(s) s$vars)))
  } else {
    character(0L)
  }

  all_pred_vars <- unique(c(
    param_vars,
    smooth_main_vars,
    re_vars,
    nonpo_param_vars,
    nonpo_smooth_vars
  ))

  rhs_mf <- if (length(all_pred_vars) == 0L) {
    1
  } else {
    Reduce(function(a, b) call("+", a, b), lapply(all_pred_vars, as.name))
  }
  mf_formula <- stats::as.formula(call("~", parsed_main$lhs, rhs_mf), env = parsed_main$env)

  mf_call$formula <- mf_formula
  mf_call$drop.unused.levels <- TRUE
  mf_call[[1L]] <- quote(stats::model.frame)
  mf <- eval(mf_call, envir = parent_env)

  n <- nrow(mf)
  if (n < 2L) {
    rlang::abort("At least 2 non-missing observations are required to fit `cppo()`.")
  }

  y_raw <- stats::model.response(mf)
  if (is.null(y_raw)) {
    rlang::abort("Could not extract response from `formula`.")
  }

  weights <- stats::model.weights(mf)
  if (is.null(weights)) {
    weights <- rep(1.0, n)
  } else {
    weights <- as.numeric(weights)
    if (length(weights) != n || any(!is.finite(weights)) || any(weights < 0)) {
      rlang::abort("`weights` must be finite and non-negative.")
    }
    if (sum(weights) <= 0) {
      rlang::abort("`weights` must have strictly positive total weight.")
    }
  }

  # Positive-weight index for exact zero-weight exclusion invariance
  rep_idx <- weights > 0
  if (sum(rep_idx) < 2L) {
    rlang::abort("At least 2 observations with strictly positive weight are required.")
  }

  # Preserve raw data frame rows corresponding to mf (for insight/marginaleffects)
  data_used <- NULL
  if (is.data.frame(data)) {
    kept <- seq_len(nrow(data))
    if (!is.null(mf_call$subset)) {
      sub_val <- eval(mf_call$subset, envir = data, enclos = parent_env)
      if (is.logical(sub_val)) {
        kept <- kept[!is.na(sub_val) & sub_val]
      } else if (is.numeric(sub_val)) {
        kept <- kept[sub_val]
      }
    }
    na_act <- attr(mf, "na.action")
    if (!is.null(na_act) && length(na_act) > 0L) {
      kept <- kept[-as.integer(na_act)]
    }
    if (length(kept) == n) {
      data_used <- data[kept, , drop = FALSE]
    }
  }
  if (is.null(data_used)) {
    drop_cols <- colnames(mf) == "(weights)"
    data_used <- as.data.frame(mf[, !drop_cols, drop = FALSE])
  }

  # 1. Parametric X_lp (fit predvars on represented rows if zero weights exist)
  if (all(rep_idx)) {
    mf_param <- stats::model.frame(
      parsed_main$param_formula,
      data = mf,
      na.action = stats::na.pass
    )
    terms_param <- attr(mf_param, "terms")
  } else {
    mf_param_rep <- stats::model.frame(
      parsed_main$param_formula,
      data = mf[rep_idx, , drop = FALSE],
      na.action = stats::na.pass,
      drop.unused.levels = TRUE
    )
    terms_param <- attr(mf_param_rep, "terms")
    mf_param <- stats::model.frame(
      terms_param,
      data = mf,
      na.action = stats::na.pass,
      xlev = stats::.getXlevels(terms_param, mf_param_rep)
    )
  }

  if (attr(terms_param, "intercept") != 1L) {
    rlang::abort(
      "`cppo()` requires an intercept in `formula` (remove `- 1` or `0 +`)."
    )
  }
  X_param <- stats::model.matrix(terms_param, data = mf_param)
  xlev_param <- stats::.getXlevels(terms_param, mf_param)
  contrasts_param <- attr(X_param, "contrasts")

  # 2. 1D smooth terms in X_lp (knot placement on represented rows for 0-weight invariance)
  main_smooths <- list()
  X_extra_list <- list()
  cur_col <- ncol(X_param)
  for (i in seq_along(parsed_main$smooths)) {
    sm <- parsed_main$smooths[[i]]
    x_val <- eval(sm$expr, envir = mf, enclos = parsed_main$env)
    if (!is.numeric(x_val) || length(x_val) != n || any(!is.finite(x_val))) {
      rlang::abort(paste0(
        "Smooth variable `", sm$var_name, "` must be finite numeric."
      ))
    }
    if (all(rep_idx)) {
      spec <- cppo_make_smooth_1d(x_val, k = sm$k)
      B <- spec$X
    } else {
      spec <- cppo_make_smooth_1d(x_val[rep_idx], k = sm$k)
      B <- cppo_eval_smooth_1d(x_val, spec)
    }
    d_s <- ncol(B)
    colnames(B) <- paste0(sm$label, ".", seq_len(d_s))
    X_extra_list[[length(X_extra_list) + 1L]] <- B
    main_smooths[[i]] <- list(
      label = sm$label,
      expr = sm$expr,
      var_name = sm$var_name,
      vars = sm$vars,
      k = sm$k,
      sp = sm$sp,
      spec = spec,
      col_start = cur_col + 1L,
      col_end = cur_col + d_s,
      n_cols = d_s
    )
    cur_col <- cur_col + d_s
  }

  # 3. Gaussian random-intercept terms `(1 | g)` / `re(g)` appended to X_lp
  re_specs <- list()
  for (i in seq_along(parsed_main$re_terms)) {
    rt <- parsed_main$re_terms[[i]]
    g_val <- cppo_eval_re_group(rt$expr, mf, parsed_main$env)
    if (length(g_val) != n || anyNA(g_val[rep_idx])) {
      rlang::abort(paste0(
        "Random-effect grouping variable `", rt$label, "` contains invalid or missing values."
      ))
    }
    g_rep <- droplevels(factor(g_val[rep_idx]))
    levs <- levels(g_rep)
    G <- length(levs)
    if (G < 2L) {
      rlang::abort(paste0(
        "Random-effect grouping variable `", rt$label,
        "` must have at least 2 distinct levels (found ", G, ")."
      ))
    }
    c_nms <- paste0("re(", rt$label, ").", levs)
    Z_re <- matrix(0.0, nrow = n, ncol = G)
    idx_g <- match(as.character(g_val), levs)
    ok_g <- !is.na(idx_g)
    Z_re[cbind(which(ok_g), idx_g[ok_g])] <- 1.0
    colnames(Z_re) <- c_nms

    X_extra_list[[length(X_extra_list) + 1L]] <- Z_re
    re_specs[[i]] <- list(
      label = rt$label,
      expr = rt$expr,
      vars = rt$vars,
      levels = levs,
      n_levels = G,
      colnames = c_nms,
      sp = rt$sp,
      col_start = cur_col + 1L,
      col_end = cur_col + G
    )
    cur_col <- cur_col + G
  }

  if (length(X_extra_list) > 0L) {
    X_lp <- do.call(cbind, c(list(X_param), X_extra_list))
  } else {
    X_lp <- X_param
  }
  storage.mode(X_lp) <- "double"

  # 4. Non-PO design matrix Z (parametric + 2D smooth terms)
  Z_blocks <- list()
  Z_mats <- list()
  Z_center <- numeric(0L)
  Z_scale <- numeric(0L)
  terms_nonpo <- NULL
  xlev_nonpo <- NULL
  contrasts_nonpo <- NULL
  nonpo_smooths <- list()
  cur_z_col <- 0L

  if (!is.null(parsed_nonpo)) {
    # 4a. Parametric non_po terms
    if (!is.null(parsed_nonpo$param_formula)) {
      nonpo_param_f <- stats::update(parsed_nonpo$param_formula, ~ . + 1)
      environment(nonpo_param_f) <- parsed_nonpo$env
      if (all(rep_idx)) {
        mf_nonpo <- stats::model.frame(
          nonpo_param_f,
          data = mf,
          na.action = stats::na.pass
        )
        terms_nonpo <- attr(mf_nonpo, "terms")
      } else {
        mf_nonpo_rep <- stats::model.frame(
          nonpo_param_f,
          data = mf[rep_idx, , drop = FALSE],
          na.action = stats::na.pass,
          drop.unused.levels = TRUE
        )
        terms_nonpo <- attr(mf_nonpo_rep, "terms")
        mf_nonpo <- stats::model.frame(
          terms_nonpo,
          data = mf,
          na.action = stats::na.pass,
          xlev = stats::.getXlevels(terms_nonpo, mf_nonpo_rep)
        )
      }
      Z_full <- stats::model.matrix(terms_nonpo, data = mf_nonpo)
      xlev_nonpo <- stats::.getXlevels(terms_nonpo, mf_nonpo)
      contrasts_nonpo <- attr(Z_full, "contrasts")

      assign_full <- attr(Z_full, "assign")
      keep <- assign_full != 0L
      if (any(keep)) {
        Z_param <- Z_full[, keep, drop = FALSE]
        assign_param <- assign_full[keep]
        term_labels <- attr(terms_nonpo, "term.labels")

        kp <- ncol(Z_param)
        c_vec <- numeric(kp)
        s_vec <- numeric(kp)
        for (j in seq_len(kp)) {
          col_rep <- Z_param[rep_idx, j]
          if (all(col_rep %in% c(0, 1))) {
            if (length(unique(col_rep)) < 2L) {
              rlang::abort(paste0(
                "Zero-variance column `", colnames(Z_param)[j], "` in `non_po`."
              ))
            }
            c_vec[j] <- 0.0
            s_vec[j] <- 1.0
          } else {
            m_j <- mean(col_rep)
            sd_j <- stats::sd(col_rep)
            if (!is.finite(sd_j) || sd_j <= 0) {
              rlang::abort(paste0(
                "Zero-variance column `", colnames(Z_param)[j], "` in `non_po`."
              ))
            }
            c_vec[j] <- m_j
            s_vec[j] <- sd_j
            Z_param[, j] <- (Z_param[, j] - m_j) / sd_j
          }
        }

        Z_mats[[length(Z_mats) + 1L]] <- Z_param
        Z_center <- c(Z_center, c_vec)
        Z_scale <- c(Z_scale, s_vec)

        uniq_t <- unique(assign_param)
        for (t_idx in uniq_t) {
          cols_t <- which(assign_param == t_idx)
          if (length(cols_t) > 1L && any(diff(cols_t) != 1L)) {
            rlang::abort(paste0(
              "Non-contiguous design columns for `non_po` term `",
              term_labels[t_idx], "`."
            ))
          }
          Z_blocks[[length(Z_blocks) + 1L]] <- list(
            type = "parametric",
            label = term_labels[t_idx],
            z_start = cur_z_col + cols_t[1L],
            z_end = cur_z_col + cols_t[length(cols_t)],
            n_cols = length(cols_t),
            colnames = colnames(Z_param)[cols_t],
            sp = NULL
          )
        }
        cur_z_col <- cur_z_col + kp
      }
    }

    # 4b. 2D tensor-product `s(var, k = 6, sp = NULL)` terms in non_po
    for (i in seq_along(parsed_nonpo$smooths)) {
      sm <- parsed_nonpo$smooths[[i]]
      x_val <- eval(sm$expr, envir = mf, enclos = parsed_nonpo$env)
      if (!is.numeric(x_val) || length(x_val) != n || any(!is.finite(x_val))) {
        rlang::abort(paste0(
          "`non_po` smooth variable `", sm$var_name, "` must be finite numeric."
        ))
      }
      if (all(rep_idx)) {
        spec <- cppo_make_smooth_1d(x_val, k = sm$k)
        B_x <- spec$X
      } else {
        spec <- cppo_make_smooth_1d(x_val[rep_idx], k = sm$k)
        B_x <- cppo_eval_smooth_1d(x_val, spec)
      }
      K_x <- ncol(B_x)
      colnames(B_x) <- paste0(sm$label, ".", seq_len(K_x))

      Z_mats[[length(Z_mats) + 1L]] <- B_x
      Z_center <- c(Z_center, rep(0.0, K_x))
      Z_scale <- c(Z_scale, rep(1.0, K_x))

      sm_entry <- list(
        label = sm$label,
        expr = sm$expr,
        var_name = sm$var_name,
        vars = sm$vars,
        k = sm$k,
        sp = sm$sp,
        spec = spec,
        z_start = cur_z_col + 1L,
        z_end = cur_z_col + K_x,
        n_cols = K_x
      )
      nonpo_smooths[[length(nonpo_smooths) + 1L]] <- sm_entry

      Z_blocks[[length(Z_blocks) + 1L]] <- list(
        type = "smooth",
        label = sm$label,
        z_start = cur_z_col + 1L,
        z_end = cur_z_col + K_x,
        n_cols = K_x,
        colnames = colnames(B_x),
        spec = spec,
        sp = sm$sp
      )
      cur_z_col <- cur_z_col + K_x
    }
  }

  if (length(Z_mats) > 0L) {
    Z <- do.call(cbind, Z_mats)
  } else {
    Z <- matrix(0.0, nrow = n, ncol = 0L)
  }
  storage.mode(Z) <- "double"

  list(
    mf = mf,
    data_used = data_used,
    y_raw = y_raw,
    weights = weights,
    rep_idx = rep_idx,
    X_lp = X_lp,
    Z = Z,
    parsed_main = parsed_main,
    parsed_nonpo = parsed_nonpo,
    terms_mf = attr(mf, "terms"),
    terms_param = terms_param,
    xlev_param = xlev_param,
    contrasts_param = contrasts_param,
    main_smooths = main_smooths,
    re_specs = re_specs,
    terms_nonpo = terms_nonpo,
    xlev_nonpo = xlev_nonpo,
    contrasts_nonpo = contrasts_nonpo,
    nonpo_smooths = nonpo_smooths,
    Z_blocks = Z_blocks,
    Z_center = Z_center,
    Z_scale = Z_scale,
    all_pred_vars = all_pred_vars,
    main_env = parsed_main$env,
    nonpo_env = if (!is.null(parsed_nonpo)) parsed_nonpo$env else parsed_main$env
  )
}

# Zero-refit design matrix evaluation for predict(object, newdata, re_form = NULL)
cppo_predict_design <- function(object, newdata = NULL, re_form = NULL) {
  des <- object$design
  zero_re <- length(re_form) == 1L && is.na(re_form)

  if (is.null(newdata)) {
    X_lp <- des$X_lp
    if (zero_re && length(des$re_specs) > 0L) {
      for (rs in des$re_specs) {
        X_lp[, rs$col_start:rs$col_end] <- 0.0
      }
    }
    return(list(X_lp = X_lp, Z = des$Z))
  }
  if (!is.data.frame(newdata)) {
    newdata <- as.data.frame(newdata)
  }
  n_new <- nrow(newdata)

  # Parametric X_lp
  tt_param <- stats::delete.response(des$terms_param)
  mf_param <- stats::model.frame(
    tt_param,
    data = newdata,
    na.action = stats::na.pass,
    xlev = des$xlev_param
  )
  X_param <- stats::model.matrix(
    tt_param,
    data = mf_param,
    contrasts.arg = des$contrasts_param
  )

  X_extra <- list()

  # Main 1D smooths
  if (length(des$main_smooths) > 0L) {
    for (sm in des$main_smooths) {
      x_val <- eval(sm$expr, envir = newdata, enclos = des$main_env)
      na_x <- is.na(x_val)
      if (any(na_x)) {
        x_safe <- x_val
        x_safe[na_x] <- mean(sm$spec$boundary)
        B <- cppo_eval_smooth_1d(x_safe, sm$spec)
        B[na_x, ] <- NA_real_
      } else {
        B <- cppo_eval_smooth_1d(x_val, sm$spec)
      }
      colnames(B) <- paste0(sm$label, ".", seq_len(ncol(B)))
      X_extra[[length(X_extra) + 1L]] <- B
    }
  }

  # Random-intercept indicator columns
  if (length(des$re_specs) > 0L) {
    for (rs in des$re_specs) {
      Z_re <- cppo_eval_re_matrix(rs, newdata = newdata, env = des$main_env, re_form = re_form)
      X_extra[[length(X_extra) + 1L]] <- Z_re
    }
  }

  if (length(X_extra) > 0L) {
    X_lp <- do.call(cbind, c(list(X_param), X_extra))
  } else {
    X_lp <- X_param
  }
  storage.mode(X_lp) <- "double"

  # Non-PO Z
  Z_mats <- list()
  if (!is.null(des$terms_nonpo)) {
    tt_nonpo <- stats::delete.response(des$terms_nonpo)
    mf_nonpo <- stats::model.frame(
      tt_nonpo,
      data = newdata,
      na.action = stats::na.pass,
      xlev = des$xlev_nonpo
    )
    Z_full <- stats::model.matrix(
      tt_nonpo,
      data = mf_nonpo,
      contrasts.arg = des$contrasts_nonpo
    )
    keep <- attr(Z_full, "assign") != 0L
    if (any(keep)) {
      Z_param <- Z_full[, keep, drop = FALSE]
      kp <- ncol(Z_param)
      for (j in seq_len(kp)) {
        if (des$Z_scale[j] != 1.0 || des$Z_center[j] != 0.0) {
          Z_param[, j] <- (Z_param[, j] - des$Z_center[j]) / des$Z_scale[j]
        }
      }
      Z_mats[[length(Z_mats) + 1L]] <- Z_param
    }
  }

  if (length(des$nonpo_smooths) > 0L) {
    for (sm in des$nonpo_smooths) {
      x_val <- eval(sm$expr, envir = newdata, enclos = des$nonpo_env)
      na_x <- is.na(x_val)
      if (any(na_x)) {
        x_safe <- x_val
        x_safe[na_x] <- mean(sm$spec$boundary)
        B_x <- cppo_eval_smooth_1d(x_safe, sm$spec)
        B_x[na_x, ] <- NA_real_
      } else {
        B_x <- cppo_eval_smooth_1d(x_val, sm$spec)
      }
      colnames(B_x) <- paste0(sm$label, ".", seq_len(ncol(B_x)))
      Z_mats[[length(Z_mats) + 1L]] <- B_x
    }
  }

  if (length(Z_mats) > 0L) {
    Z <- do.call(cbind, Z_mats)
  } else {
    Z <- matrix(0.0, nrow = n_new, ncol = 0L)
  }
  storage.mode(Z) <- "double"

  list(X_lp = X_lp, Z = Z)
}
