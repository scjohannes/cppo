# Regression tests: a cutoff outside the observed outcome range used to return the
# value at the boundary without a warning, and summary() mislabeled clustered SEs.

test_that("predict() warns about cutoffs outside the observed range", {
  fit <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)
  nd <- diabetes_trial[1:3, ]
  r <- range(diabetes_trial$hba1c)

  expect_warning(p <- predict(fit, nd, cutoff = 4), "outside the observed range")
  expect_equal(p, predict(fit, nd, cutoff = r[1])) # the value itself is unchanged
  expect_warning(predict(fit, nd, cutoff = c(7, 20)), "outside the observed range")
  expect_warning(predict(fit, nd, type = "survival", cutoff = 20), "outside the observed range")

  expect_no_warning(predict(fit, nd, cutoff = c(r[1], 7, r[2])))
  expect_no_warning(predict(fit, nd, type = "mean"))
  expect_no_warning(predict(fit, nd, type = "quantile"))
  expect_no_warning(predict(fit, nd, type = "lp", cutoff = 20))
})

test_that("detection limits count as the observed range, and windows keep their own warning", {
  d <- diabetes_trial
  d$lo <- ifelse(d$hba1c < 6.5, -Inf, d$hba1c)
  d$hi <- pmax(d$hba1c, 6.5)
  fit <- cppo(cens_y(lo, hi) ~ arm + baseline, data = d, cutoff = 7)
  expect_no_warning(predict(fit, d[1:3, ], cutoff = 6.5))
  expect_warning(predict(fit, d[1:3, ], cutoff = 6), "outside the observed range")

  win <- cppo(hba1c ~ arm + baseline, data = d, cutoff = 7, window = c(6, 8))
  w <- testthat::capture_warnings(p <- predict(win, d[1:3, ], cutoff = 9))
  expect_length(w, 1L)
  expect_match(w, "window")
  expect_true(all(is.na(p)))
})

test_that("cppo() warns if its cutoff is outside the observed range", {
  expect_warning(
    cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 20),
    "outside the observed range"
  )
  expect_no_warning(cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7))
})

test_that("two_part_responder predictions warn about cutoffs outside the observed range", {
  d <- diabetes_trial
  outcome <- cppo(hba1c ~ arm + baseline, data = d, cutoff = 7)
  event_y <- stats::glm(hypo ~ arm + baseline + hba1c, family = stats::binomial(), data = d)
  ae <- two_part_responder(event_y, outcome, type = "dependent_ae")
  for (k in c(4, 20)) {
    w <- testthat::capture_warnings(predict(ae, d[1:3, ], cutoff = k))
    expect_length(w, 1L)
    expect_match(w, "outside the observed range")
  }
  expect_no_warning(predict(ae, d[1:3, ]))

  ltfu <- two_part_responder(
    stats::glm(rescue ~ arm + baseline, family = stats::binomial(), data = d),
    cppo(hba1c ~ arm + baseline, data = subset(d, rescue == 0), cutoff = 7),
    type = "ltfu"
  )
  expect_warning(predict(ltfu, d[1:3, ], cutoff = 20), "outside the observed range")
})

test_that("summary() names the covariance matrix it used", {
  fit <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)
  expect_output(print(summary(fit)), "vcov = 'model'", fixed = TRUE)
  expect_output(print(summary(fit, vcov_type = "HC1")), "vcov = 'HC1'", fixed = TRUE)

  s <- summary(fit, cluster = ~site)
  expect_equal(s$coefficients[, "Std. Error"], sqrt(diag(vcov(fit, cluster = ~site))))
  expect_output(print(s), "vcov = 'HC0, clustered by site'", fixed = TRUE)
  expect_output(print(summary(fit, vcov_type = "HC1", cluster = ~site)),
    "vcov = 'HC1, clustered by site'", fixed = TRUE)
  expect_output(print(summary(fit, cluster = diabetes_trial$site)), "vcov = 'HC0, clustered'", fixed = TRUE)
})
