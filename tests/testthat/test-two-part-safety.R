# Regression tests: two_part_responder() used to ignore `vcov = ~site` and to accept
# a `type` that does not fit the two models, in both cases without a warning.

tp_rescue <- function() {
  two_part_responder(
    stats::glm(rescue ~ arm + baseline, family = stats::binomial(), data = diabetes_trial),
    cppo(hba1c ~ arm + baseline, data = subset(diabetes_trial, rescue == 0), cutoff = 7),
    type = "ltfu"
  )
}

tp_hypo <- function(non_po = NULL, non_po_sp = NULL) {
  two_part_responder(
    stats::glm(hypo ~ arm + baseline + hba1c, family = stats::binomial(), data = diabetes_trial),
    cppo(hba1c ~ arm + baseline, non_po = non_po, non_po_sp = non_po_sp,
      data = diabetes_trial, cutoff = 7),
    type = "dependent_ae"
  )
}

# Sandwich of the stacked estimating equations, written out independently of the package
joint_cluster_vcov <- function(tp, cl_ice, cl_cont) {
  g <- tp$ice_fit
  f <- tp$cont_fit
  psi_ice <- stats::model.matrix(g) * (g$y - stats::fitted(g))
  lev <- sort(unique(c(as.character(cl_ice), as.character(cl_cont))))
  G <- length(lev)
  sum_by <- function(S, cl) {
    out <- matrix(0, G, ncol(S))
    for (k in seq_len(G)) out[k, ] <- colSums(S[as.character(cl) == lev[k], , drop = FALSE])
    out
  }
  U_ice <- sum_by(psi_ice, cl_ice) %*% stats::vcov(g)
  present <- lev %in% as.character(cl_cont)
  S_cont <- sum_by(f$score_mat, cl_cont)
  S_cont[present, ] <- sweep(S_cont[present, , drop = FALSE], 2, f$penalty_grad / sum(present))
  U_cont <- S_cont %*% f$vcov_model
  crossprod(cbind(U_ice, U_cont)) * G / (G - 1)
}

test_that("clustered vcov of two_part_responder covers both models and their covariance", {
  d <- diabetes_trial
  tp1 <- tp_rescue()
  V1 <- stats::vcov(tp1, cluster = ~site)
  expect_equal(unname(V1), unname(joint_cluster_vcov(tp1, d$site, d$site[d$rescue == 0])),
    tolerance = 1e-6)
  expect_identical(dimnames(V1), list(names(stats::coef(tp1)), names(stats::coef(tp1))))

  # everyone in both models, with a penalized outcome model
  tp2 <- tp_hypo(non_po = ~arm, non_po_sp = 2)
  V2 <- stats::vcov(tp2, cluster = ~site)
  expect_equal(unname(V2), unname(joint_cluster_vcov(tp2, d$site, d$site)), tolerance = 1e-6)
  i <- seq_len(tp2$p_ice)
  expect_gt(max(abs(V2[i, -i])), 0)
  expect_equal(unname(V2[-i, -i]), unname(stats::vcov(tp2$cont_fit, cluster = ~site)), tolerance = 1e-8)

  # without clustering, nothing changes
  expect_equal(unname(stats::vcov(tp2)[i, i]), unname(stats::vcov(tp2$ice_fit)))
  expect_true(all(stats::vcov(tp2)[i, -i] == 0))
})

test_that("clustered vcov handles clusters that occur in only one of the models, and several variables", {
  d <- diabetes_trial
  d$cl <- as.character(d$site)
  d$cl[which(d$rescue == 1)[1:3]] <- "only_events"
  d$block <- rep(1:10, length.out = nrow(d))
  tp <- two_part_responder(
    stats::glm(rescue ~ arm + baseline, family = stats::binomial(), data = d),
    cppo(hba1c ~ arm + baseline, data = subset(d, rescue == 0), cutoff = 7),
    type = "ltfu"
  )
  expect_equal(unname(stats::vcov(tp, cluster = ~cl)),
    unname(joint_cluster_vcov(tp, d$cl, d$cl[d$rescue == 0])), tolerance = 1e-6)

  i0 <- d$rescue == 0
  both <- paste(d$cl, d$block)
  V_ref <- joint_cluster_vcov(tp, d$cl, d$cl[i0]) +
    joint_cluster_vcov(tp, d$block, d$block[i0]) -
    joint_cluster_vcov(tp, both, both[i0])
  expect_equal(unname(stats::vcov(tp, cluster = ~ cl + block, fix = FALSE)), unname(V_ref),
    tolerance = 1e-6)
})

test_that("cluster arguments that cannot be honored are errors", {
  tp <- tp_rescue()
  expect_error(stats::vcov(tp, cluster = ~nowhere), "nowhere")
  expect_error(stats::vcov(tp, type = "model", cluster = ~site), "cluster")
  # a bare vector cannot be matched to two models with different patients
  expect_error(stats::vcov(tp, cluster = diabetes_trial$site), "formula")
  # the event model must provide scores
  other <- tp
  class(other$ice_fit) <- "unknown_model"
  expect_error(stats::vcov(other, cluster = ~site), "glm")
})

test_that("avg_comparisons(vcov = ~site) uses the clustered matrix for two-part models", {
  skip_if_not_installed("marginaleffects")
  for (tp in list(tp_rescue(), tp_hypo())) {
    se <- function(...) marginaleffects::avg_comparisons(tp, variables = "arm", ...)$std.error
    expect_equal(se(vcov = ~site), se(vcov = stats::vcov(tp, cluster = ~site)), tolerance = 1e-8)
    expect_gt(abs(se(vcov = ~site) / se() - 1), 1e-4)
  }
})

test_that("unsupported vcov strings are errors and not silently replaced by the default", {
  skip_if_not_installed("insight")
  expect_error(insight::get_varcov(tp_rescue(), vcov = "HC3"), "HC3")
})

test_that("type = 'ltfu' refuses an event model that contains the outcome", {
  event <- stats::glm(hypo ~ arm + baseline + hba1c, family = stats::binomial(), data = diabetes_trial)
  outcome <- cppo(hba1c ~ arm + baseline, data = diabetes_trial, cutoff = 7)
  expect_error(two_part_responder(event, outcome), "dependent_ae")
  expect_error(two_part_responder(event, outcome, type = "ltfu"), "dependent_ae")
  expect_no_warning(two_part_responder(event, outcome, type = "dependent_ae"))
})

test_that("a warning is given if the outcome model was fitted to the wrong patients", {
  d <- diabetes_trial
  event <- stats::glm(rescue ~ arm + baseline, family = stats::binomial(), data = d)
  everyone <- cppo(hba1c ~ arm + baseline, data = d, cutoff = 7)
  expect_warning(two_part_responder(event, everyone, type = "ltfu"), "without the event")
  expect_no_warning(tp_rescue())

  # outcomes set to missing after the event are dropped by cppo(): that is correct use
  d$y <- ifelse(d$rescue == 1, NA, d$hba1c)
  expect_no_warning(two_part_responder(event, cppo(y ~ arm + baseline, data = d, cutoff = 7), type = "ltfu"))

  event_y <- stats::glm(hypo ~ arm + baseline + hba1c, family = stats::binomial(), data = d)
  event_free <- cppo(hba1c ~ arm + baseline, data = subset(d, hypo == 0), cutoff = 7)
  expect_warning(two_part_responder(event_y, event_free, type = "dependent_ae"), "all patients")

  # event given as a logical, a factor, or an expression
  for (f in list(rescue == 1 ~ arm, factor(rescue) ~ arm, I(rescue > 0) ~ arm)) {
    ev <- stats::glm(f, family = stats::binomial(), data = d)
    expect_warning(two_part_responder(ev, everyone, type = "ltfu"), "without the event")
  }
})
