# Cached factorial grid helper (adapted from mostr/bartisan testing patterns)

grid_cache <- new.env(parent = emptyenv())

grid_on_cran <- function() {
  !identical(Sys.getenv("NOT_CRAN"), "true")
}

grid_cached <- function(key, expr) {
  if (!exists(key, envir = grid_cache, inherits = FALSE)) {
    assign(key, force(expr), envir = grid_cache)
  }
  get(key, envir = grid_cache, inherits = FALSE)
}

grid_make_data <- function(n = 240L, seed = 701L) {
  set.seed(seed)
  trt <- rep(c(0, 1), length.out = n)
  x0 <- stats::rnorm(n, mean = 0, sd = 1)
  age <- stats::runif(n, 25, 75)
  site <- factor(paste0("S", rep(seq_len(12L), length.out = n)))
  physician <- factor(paste0("P", rep(seq_len(16L), each = ceiling(n / 16L))[seq_len(n)]))
  ward <- factor(paste0("W", rep(1:2, length.out = n)))
  u_site <- stats::rnorm(12L, sd = 0.6)
  lp_true <- 0.8 * trt - 0.5 * x0 + u_site[as.integer(site)]
  # Logistic latent variable on continuous scale centered around 130
  eps <- stats::rlogis(n)
  y_cont <- 130 + 6.0 * (eps - lp_true)
  # Discrete / tied version (12 levels)
  y_disc <- round(pmin(pmax(y_cont, 105), 155) / 4.5) * 4.5
  # Non-PO heteroscedastic outcome
  y_nonpo <- 130 - 3.5 * trt + 2.5 * x0 +
    ifelse(trt == 1, 9.0, 5.5) * stats::rnorm(n)
  w_case <- stats::runif(n, 0.5, 2.0)

  data.frame(
    y = y_cont,
    y_disc = y_disc,
    y_nonpo = y_nonpo,
    trt = trt,
    x0 = x0,
    age = age,
    site = site,
    physician = physician,
    ward = ward,
    w_case = w_case
  )
}
