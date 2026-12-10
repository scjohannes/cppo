# Censoring Constructor (cens_y) and Unified Response Parser

#' Describe outcomes with detection limits or ranges
#'
#' Some results are not single numbers: "<5" from an analyzer that cannot measure
#' lower, ">300", or "between 10 and 20". `cens_y()` describes each result by the
#' lowest and highest value it could stand for. Use it as the outcome in [cppo()].
#'
#' | Result | `lower` | `upper` |
#' |:--|:--|:--|
#' | 23.4 | 23.4 | 23.4 |
#' | <5 | `-Inf` | 5 |
#' | >300 | 300 | `Inf` |
#' | between 10 and 20 | 10 | 20 |
#' | missing | `NA` | `NA` |
#'
#' @param lower,upper Numeric vectors with the lowest and highest possible value
#'   for each observation. If `upper` is omitted, all values are exact.
#'
#' @return An object of class `cppo_cens`, a two-column matrix that can be used on
#'   the left-hand side of a [cppo()] formula or stored in a data frame.
#' @seealso `vignette("detection-limits")`
#' @examples
#' cens_y(lower = c(23.4, -Inf, 300, 10), upper = c(23.4, 5, Inf, 20))
#'
#' # The urine test in the example trial is reported between 5 and 300
#' trial <- diabetes_trial
#' value <- suppressWarnings(as.numeric(trial$uacr))
#' trial$lower <- ifelse(trial$uacr == "<5", -Inf, ifelse(trial$uacr == ">300", 300, value))
#' trial$upper <- ifelse(trial$uacr == "<5", 5, ifelse(trial$uacr == ">300", Inf, value))
#'
#' cppo(cens_y(lower, upper) ~ arm + baseline, data = trial, cutoff = 30)
#' @export
cens_y <- function(lower, upper = lower) {
  if (is.logical(lower) && all(is.na(lower))) lower <- as.numeric(lower)
  if (is.logical(upper) && all(is.na(upper))) upper <- as.numeric(upper)

  if (!is.numeric(lower) || !is.numeric(upper)) {
    stop("`lower` and `upper` must be numeric vectors.", call. = FALSE)
  }

  n_lo <- length(lower)
  n_hi <- length(upper)
  if (n_lo == 0L && n_hi == 0L) {
    m <- matrix(numeric(0), nrow = 0L, ncol = 2L,
                dimnames = list(NULL, c("lower", "upper")))
    class(m) <- c("cppo_cens", "matrix")
    return(m)
  }

  if (n_lo != n_hi) {
    if (n_lo == 1L) {
      lower <- rep(lower, n_hi)
    } else if (n_hi == 1L) {
      upper <- rep(upper, n_lo)
    } else {
      stop("`lower` and `upper` must have the same length (or length 1).", call. = FALSE)
    }
  }

  lower <- as.numeric(lower)
  upper <- as.numeric(upper)

  na_lo <- is.na(lower)
  na_hi <- is.na(upper)
  if (any(xor(na_lo, na_hi))) {
    stop(
      "`lower` and `upper` must both be NA for missing observations; ",
      "use -Inf / Inf for left- or right-censored bounds.",
      call. = FALSE
    )
  }

  ok <- !na_lo & !na_hi
  if (any(lower[ok] > upper[ok])) {
    stop("All non-missing entries must satisfy `lower <= upper`.", call. = FALSE)
  }
  if (any((lower[ok] == -Inf & upper[ok] == -Inf) |
          (lower[ok] == Inf & upper[ok] == Inf))) {
    stop("Degenerate infinite bounds `(-Inf, -Inf)` or `(Inf, Inf)` are not allowed.",
         call. = FALSE)
  }

  m <- cbind(lower = lower, upper = upper)
  class(m) <- c("cppo_cens", "matrix")
  m
}

#' @export
length.cppo_cens <- function(x) {
  nrow(unclass(x))
}

#' @export
is.na.cppo_cens <- function(x) {
  m <- unclass(x)
  is.na(m[, 1L]) | is.na(m[, 2L])
}

#' @export
as.matrix.cppo_cens <- function(x, ...) {
  unclass(x)
}

#' @export
as.data.frame.cppo_cens <- function(x, row.names = NULL, optional = FALSE, ...,
                                    nm = paste(deparse(substitute(x), width.cutoff = 500L),
                                               collapse = " ")) {
  force(nm)
  nrows <- nrow(unclass(x))
  if (is.null(row.names)) {
    row.names <- .set_row_names(nrows)
  }
  value <- list(x)
  if (!optional) {
    names(value) <- nm
  }
  structure(value, row.names = row.names, class = "data.frame")
}

#' @export
`[.cppo_cens` <- function(x, i, j, drop = TRUE) {
  m <- unclass(x)
  if (missing(j)) {
    out <- m[i, , drop = FALSE]
    class(out) <- c("cppo_cens", "matrix")
    out
  } else {
    m[i, j, drop = drop]
  }
}

#' @export
c.cppo_cens <- function(...) {
  args <- list(...)
  mats <- lapply(args, function(el) {
    if (inherits(el, "cppo_cens")) {
      unclass(el)
    } else if (is.numeric(el) || (is.logical(el) && all(is.na(el)))) {
      unclass(cens_y(el))
    } else {
      stop("Cannot combine `cppo_cens` with object of class '",
           paste(class(el), collapse = "/"), "'.", call. = FALSE)
    }
  })
  out <- do.call(rbind, mats)
  if (is.null(out)) {
    out <- matrix(numeric(0), nrow = 0L, ncol = 2L)
  }
  colnames(out) <- c("lower", "upper")
  class(out) <- c("cppo_cens", "matrix")
  out
}

#' @export
format.cppo_cens <- function(x, ...) {
  m <- unclass(x)
  n <- nrow(m)
  if (n == 0L) return(character(0))

  a <- m[, 1L]
  b <- m[, 2L]
  out <- character(n)

  is_miss <- is.na(a) | is.na(b)
  out[is_miss] <- "NA"

  ok <- !is_miss
  if (any(ok)) {
    ao <- a[ok]
    bo <- b[ok]
    s <- character(length(ao))

    uninf <- (ao == -Inf) & (bo == Inf)
    left <- (ao == -Inf) & is.finite(bo)
    right <- is.finite(ao) & (bo == Inf)
    exact <- is.finite(ao) & is.finite(bo) & (ao == bo)
    interv <- is.finite(ao) & is.finite(bo) & (ao < bo)

    if (any(uninf)) s[uninf] <- "(-Inf, Inf)"
    if (any(left)) s[left] <- paste0("<=", trimws(format(bo[left], ...)))
    if (any(right)) s[right] <- paste0(">=", trimws(format(ao[right], ...)))
    if (any(exact)) s[exact] <- trimws(format(ao[exact], ...))
    if (any(interv)) {
      s[interv] <- paste0(
        "[", trimws(format(ao[interv], ...)), ", ",
        trimws(format(bo[interv], ...)), "]"
      )
    }
    out[ok] <- s
  }
  out
}

#' @export
print.cppo_cens <- function(x, ...) {
  print(format(x, ...), quote = FALSE, ...)
  invisible(x)
}

#' Parse a response object into unified censoring bounds and observation types
#'
#' Accepts a numeric vector, a \code{"cppo_cens"} object from \code{cens_y()},
#' a \code{survival::Surv} object (types \code{"right"}, \code{"left"},
#' \code{"interval"}, \code{"interval2"}), or an \code{rms::Ocens} object, and
#' optionally applies tail-censoring window clamping on \code{window = c(L, U)}.
#'
#' @param y Response vector/object.
#' @param window Optional numeric vector \code{c(L, U)} with \code{L < U}.
#'
#' @return A list with numeric vectors \code{a} and \code{b} and integer vector
#'   \code{obs_type} (\code{0} = exact, \code{1} = left-censored,
#'   \code{2} = right-censored, \code{3} = interval-censored,
#'   \code{4} = uninformative, \code{NA_integer_} = missing).
#' @keywords internal
#' @noRd
cppo_parse_response <- function(y, window = NULL) {
  if (!is.null(window)) {
    if (!is.numeric(window) || length(window) != 2L ||
        any(!is.finite(window)) || window[1L] >= window[2L]) {
      stop("`window` must be a finite numeric vector c(L, U) with L < U.", call. = FALSE)
    }
  }

  if (inherits(y, "cppo_cens")) {
    m <- unclass(y)
    a <- as.numeric(m[, 1L])
    b <- as.numeric(m[, 2L])
  } else if (inherits(y, "Surv")) {
    stype <- attr(y, "type")
    m <- unclass(y)
    if (is.null(stype) || !stype %in% c("right", "left", "interval", "interval2")) {
      stop(
        "Unsupported `Surv` type '", stype,
        "'. Supported types are 'right', 'left', 'interval', and 'interval2'.",
        call. = FALSE
      )
    }
    n <- nrow(m)
    a <- rep(NA_real_, n)
    b <- rep(NA_real_, n)
    if (stype == "right") {
      t1 <- as.numeric(m[, 1L])
      st <- as.numeric(m[, 2L])
      ok <- !is.na(t1) & !is.na(st)
      is_ev <- ok & (st == 1)
      is_rc <- ok & (st == 0)
      a[is_ev] <- t1[is_ev]
      b[is_ev] <- t1[is_ev]
      a[is_rc] <- t1[is_rc]
      b[is_rc] <- Inf
    } else if (stype == "left") {
      t1 <- as.numeric(m[, 1L])
      st <- as.numeric(m[, 2L])
      ok <- !is.na(t1) & !is.na(st)
      is_ev <- ok & (st == 1)
      is_lc <- ok & (st == 0)
      a[is_ev] <- t1[is_ev]
      b[is_ev] <- t1[is_ev]
      a[is_lc] <- -Inf
      b[is_lc] <- t1[is_lc]
    } else {
      # interval / interval2: col1 = time1, col2 = time2, col3 = status
      # status: 0 = right [t1, Inf), 1 = exact [t1, t1], 2 = left (-Inf, t1], 3 = interval [t1, t2]
      t1 <- as.numeric(m[, 1L])
      t2 <- as.numeric(m[, 2L])
      st <- as.numeric(m[, 3L])
      ok_st <- !is.na(st)
      s0 <- ok_st & (st == 0) & !is.na(t1)
      s1 <- ok_st & (st == 1) & !is.na(t1)
      s2 <- ok_st & (st == 2) & !is.na(t1)
      s3 <- ok_st & (st == 3) & !is.na(t1) & !is.na(t2)
      a[s0] <- t1[s0]; b[s0] <- Inf
      a[s1] <- t1[s1]; b[s1] <- t1[s1]
      a[s2] <- -Inf;   b[s2] <- t1[s2]
      a[s3] <- t1[s3]; b[s3] <- t2[s3]
    }
  } else if (inherits(y, "Ocens")) {
    m <- unclass(y)
    if (!is.matrix(m) || ncol(m) != 2L || !is.numeric(m)) {
      stop("Unsupported `Ocens` object: expected a 2-column numeric matrix.", call. = FALSE)
    }
    if (!is.null(attr(y, "levels"))) {
      stop("Factor/ordered `Ocens` responses are not supported; supply numeric bounds.", call. = FALSE)
    }
    a <- as.numeric(m[, 1L])
    b <- as.numeric(m[, 2L])
  } else if (is.numeric(y)) {
    a <- as.numeric(y)
    b <- as.numeric(y)
  } else {
    stop(
      "Unsupported response class '", paste(class(y), collapse = "/"),
      "'. Expected numeric, `cens_y()`, `survival::Surv`, or `rms::Ocens`.",
      call. = FALSE
    )
  }

  n <- length(a)
  a_out <- rep(NA_real_, n)
  b_out <- rep(NA_real_, n)
  obs_type <- rep(NA_integer_, n)

  if (n == 0L) {
    return(list(a = a_out, b = b_out, obs_type = obs_type))
  }

  ok <- !is.na(a) & !is.na(b)
  if (any(a[ok] > b[ok])) {
    stop("Invalid response: found observations with lower bound > upper bound.", call. = FALSE)
  }
  if (any((a[ok] == -Inf & b[ok] == -Inf) | (a[ok] == Inf & b[ok] == Inf))) {
    stop("Invalid response: degenerate infinite bounds (-Inf, -Inf) or (Inf, Inf).", call. = FALSE)
  }

  if (is.null(window)) {
    a_out[ok] <- a[ok]
    b_out[ok] <- b[ok]

    is_uninf <- ok & (a == -Inf) & (b == Inf)
    is_left <- ok & (a == -Inf) & is.finite(b)
    is_right <- ok & is.finite(a) & (b == Inf)
    is_exact <- ok & is.finite(a) & is.finite(b) & (a == b)
    is_int <- ok & is.finite(a) & is.finite(b) & (a < b)

    obs_type[is_exact] <- 0L
    obs_type[is_left] <- 1L
    obs_type[is_right] <- 2L
    obs_type[is_int] <- 3L
    obs_type[is_uninf] <- 4L
  } else {
    L <- as.numeric(window[1L])
    U <- as.numeric(window[2L])

    idx_ok <- which(ok)
    for (i in idx_ok) {
      ai <- a[i]
      bi <- b[i]
      if (is.finite(ai) && is.finite(bi) && ai == bi) {
        # Exact observation [y, y]
        if (ai < L) {
          a_out[i] <- -Inf
          b_out[i] <- L
          obs_type[i] <- 1L
        } else if (ai > U) {
          a_out[i] <- U
          b_out[i] <- Inf
          obs_type[i] <- 2L
        } else {
          a_out[i] <- ai
          b_out[i] <- bi
          obs_type[i] <- 0L
        }
      } else {
        # General interval [a, b] (left, right, interval, or uninformative)
        if (bi <= L) {
          a_out[i] <- -Inf
          b_out[i] <- L
          obs_type[i] <- 1L
        } else if (ai >= U) {
          a_out[i] <- U
          b_out[i] <- Inf
          obs_type[i] <- 2L
        } else {
          ap <- if (ai < L) -Inf else ai
          bp <- if (bi > U) Inf else bi
          a_out[i] <- ap
          b_out[i] <- bp
          if (ap == -Inf && bp == Inf) {
            obs_type[i] <- 4L
          } else if (ap == -Inf) {
            obs_type[i] <- 1L
          } else if (bp == Inf) {
            obs_type[i] <- 2L
          } else if (ap == bp) {
            obs_type[i] <- 0L
          } else {
            obs_type[i] <- 3L
          }
        }
      }
    }
  }

  list(a = a_out, b = b_out, obs_type = obs_type)
}
