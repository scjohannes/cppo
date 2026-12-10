# Non-PO Penalty Matrices (1D Parametric/Factor and 2D Tensor-Product Smooth)

#' Build scale-invariant full-rank non-PO penalty matrix
#'
#' Constructs \code{S_raw = I_J + penalty_ratio * (D1^T D1)}, normalizes it so
#' \code{mean(diag(S_1)) == 1} (equivalently \code{trace(S_1) == J}), and
#' Kronecker-expands to \code{diag(n_cols) \%x\% S_1} for multi-column terms
#' (factors, spline terms, etc.).
#'
#' @param J Positive integer number of I-spline basis functions.
#' @param penalty_ratio Non-negative numeric scalar controlling the ratio of
#'   first-difference roughness penalty to ridge shrinkage toward proportional
#'   odds (default \code{1.0}).
#' @param n_cols Positive integer number of covariate columns in the term
#'   (default \code{1L}).
#'
#' @return A list with \code{S} (symmetric positive-definite matrix of size
#'   \code{(n_cols * J) x (n_cols * J)}), \code{rank} (integer \code{n_cols * J}),
#'   and \code{log_det_S} (numeric log-determinant of \code{S}).
#' @keywords internal
#' @noRd
cppo_nonpo_penalty <- function(J, penalty_ratio = 1.0, n_cols = 1L) {
  if (!is.numeric(J) || length(J) != 1L || !is.finite(J) || J < 1) {
    stop("`J` must be a positive integer.", call. = FALSE)
  }
  J <- as.integer(round(J))

  if (!is.numeric(penalty_ratio) || length(penalty_ratio) != 1L ||
      !is.finite(penalty_ratio) || penalty_ratio < 0) {
    stop("`penalty_ratio` must be a single finite non-negative number.", call. = FALSE)
  }
  penalty_ratio <- as.numeric(penalty_ratio)

  if (!is.numeric(n_cols) || length(n_cols) != 1L || !is.finite(n_cols) || n_cols < 1) {
    stop("`n_cols` must be a positive integer.", call. = FALSE)
  }
  n_cols <- as.integer(round(n_cols))

  if (J == 1L) {
    S_raw <- matrix(1.0, nrow = 1L, ncol = 1L)
  } else {
    D1 <- diff(diag(J), differences = 1L)
    S_raw <- diag(J) + penalty_ratio * crossprod(D1)
  }

  # Scale-free normalization: mean(diag(S_1)) == 1  <=>  trace(S_1) == J
  S_1 <- S_raw / mean(diag(S_raw))
  S_1 <- 0.5 * (S_1 + t(S_1))

  if (n_cols == 1L) {
    S <- S_1
  } else {
    S <- diag(n_cols) %x% S_1
    S <- 0.5 * (S + t(S))
  }

  log_det_S <- as.numeric(determinant(S, logarithm = TRUE)$modulus)

  list(
    S = S,
    rank = as.integer(ncol(S)),
    log_det_S = log_det_S
  )
}

#' Build overlapping 2D tensor-product non-PO penalties for \code{non_po = ~ s(x0)}
#'
#' Constructs the two commuting penalty matrices acting on the same contiguous
#' \code{K * J} parameter slice \code{d[k * J + j]} (with \code{j = 0..J-1} fast
#' and \code{k = 0..K-1} slow):
#' \itemize{
#'   \item \code{S_y = diag(K) \%x\% S_y_1d} (full rank \code{K * J}, shrinks and
#'     smooths non-PO deviations along the outcome \code{y})
#'   \item \code{S_x = S_x_norm \%x\% diag(J)} (rank \code{rank(S_x) * J}, smooths
#'     non-PO deviations along the covariate \code{x0})
#' }
#'
#' @param J Positive integer number of I-spline basis functions.
#' @param S_x Symmetric PSD \code{K x K} smooth penalty matrix along \code{x0}
#'   (e.g., \code{spec$S} from \code{cppo_make_smooth_1d()}).
#' @param penalty_ratio Non-negative numeric scalar passed to
#'   \code{cppo_nonpo_penalty()} for \code{S_y_1d} (default \code{1.0}).
#'
#' @return A list with:
#'   \describe{
#'     \item{\code{S_list}}{Named list \code{list(S_y = ..., S_x = ...)} of two
#'       \code{(K * J) x (K * J)} symmetric PSD matrices.}
#'     \item{\code{ranks}}{Named integer vector \code{c(S_y = K * J, S_x = rank_x * J)}.}
#'     \item{\code{dim}}{Integer \code{K * J}.}
#'   }
#' @keywords internal
#' @noRd
cppo_nonpo_smooth_penalties <- function(J, S_x, penalty_ratio = 1.0) {
  if (!is.matrix(S_x) || !is.numeric(S_x) || nrow(S_x) != ncol(S_x) || nrow(S_x) < 1L) {
    stop("`S_x` must be a non-empty square numeric matrix.", call. = FALSE)
  }

  K <- nrow(S_x)
  S_y_1d <- cppo_nonpo_penalty(J = J, penalty_ratio = penalty_ratio, n_cols = 1L)$S
  J <- nrow(S_y_1d)

  S_x_sym <- 0.5 * (S_x + t(S_x))
  md_x <- mean(diag(S_x_sym))
  if (md_x > 0) {
    S_x_norm <- S_x_sym / md_x
  } else {
    S_x_norm <- S_x_sym
  }
  S_x_norm <- 0.5 * (S_x_norm + t(S_x_norm))

  ev_x <- eigen(S_x_norm, symmetric = TRUE, only.values = TRUE)$values
  max_ev_x <- max(ev_x)
  rank_x <- if (max_ev_x > 0) sum(ev_x > max_ev_x * 1e-12) else 0L

  S_y_block <- diag(K) %x% S_y_1d
  S_y_block <- 0.5 * (S_y_block + t(S_y_block))

  S_x_block <- S_x_norm %x% diag(J)
  S_x_block <- 0.5 * (S_x_block + t(S_x_block))

  list(
    S_list = list(S_y = S_y_block, S_x = S_x_block),
    ranks = c(S_y = as.integer(K * J), S_x = as.integer(rank_x * J)),
    dim = as.integer(K * J)
  )
}

#' Build ridge penalty for a Gaussian random intercept term
#'
#' Returns the identity penalty \code{S_re = I_G} with \code{rank = G} and
#' \code{log_det_S = 0}, corresponding to i.i.d. \code{u_g ~ N(0, sigma^2)}
#' with smoothing parameter \code{lambda_re = 1 / sigma^2}.
#'
#' @param G Positive integer number of grouping levels (>= 2L).
#'
#' @return A list with \code{S}, \code{rank}, and \code{log_det_S}.
#' @keywords internal
#' @noRd
cppo_re_penalty <- function(G) {
  if (!is.numeric(G) || length(G) != 1L || !is.finite(G) || G < 2) {
    stop("`G` must be an integer >= 2 for a random intercept term.", call. = FALSE)
  }
  G <- as.integer(round(G))
  list(
    S = diag(G),
    rank = G,
    log_det_S = 0.0
  )
}
