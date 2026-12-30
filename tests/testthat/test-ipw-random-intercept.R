skip_on_cran()
skip_if_not_installed("mgcv")

# Tests for `ipw()` with a propensity score model that has a random effect: an
# `mgcv::gam()` with a random-effect smooth such as `s(g, bs = "re")`, a random
# slope, nested random intercepts, or a factor-smooth `bs = "fs"` term.
#
# A smooth whose every coefficient belongs to the units of one group, with a
# penalty that links no two groups, is a term of that group. The coarsest of
# the grouping factors those terms are on is the cluster the stacked system
# sums over, and every other grouping factor has to be nested in it. The fits
# that shape does not describe, and the criteria, families, links, and classes
# the stacked system has no equations for, are refused before anything is
# stacked. Each refusal inherits the classes the earlier refusals of these
# models carried, so existing handlers keep working.

# Every refusal of a model with a random effect carries the classes of the
# refusals that came before it, beside its own.
expect_re_refusal <- function(expr, class) {
  err <- expect_error(expr, class = class)
  if (is.null(err)) {
    return(invisible(err))
  }
  expect_true(
    all(
      inherits(
        err,
        c(
          "propensity_ipw_se_method_unavailable_error",
          "propensity_method_error"
        ),
        which = TRUE
      ) >
        0
    )
  )
  invisible(err)
}

# ---- supported shapes --------------------------------------------------------

test_that("the supported random-effect models are accepted", {
  dat <- sim_re_clusters()

  binary_fits <- list(
    reml = mgcv::gam(
      z ~ x + s(g, bs = "re"),
      family = binomial(),
      data = dat,
      method = "REML"
    ),
    ml = mgcv::gam(
      z ~ x + s(g, bs = "re"),
      family = binomial(),
      data = dat,
      method = "ML"
    ),
    default = mgcv::gam(
      z ~ x + s(g, bs = "re"),
      family = binomial(),
      data = dat
    ),
    slope = mgcv::gam(
      z ~ x + s(g, bs = "re") + s(g, x, bs = "re"),
      family = binomial(),
      data = dat,
      method = "REML"
    ),
    nested = mgcv::gam(
      z ~ x + s(g, bs = "re") + s(ward, bs = "re"),
      family = binomial(),
      data = dat,
      method = "REML"
    ),
    factor_smooth = mgcv::gam(
      z ~ s(x, g, bs = "fs", k = 4),
      family = binomial(),
      data = dat,
      method = "REML"
    ),
    other_smooth = mgcv::gam(
      z ~ s(x) + s(g, bs = "re"),
      family = binomial(),
      data = dat,
      method = "REML"
    ),
    # With the smoothing parameters supplied, the criterion chooses nothing,
    # so the default criterion is no reason to refuse a random slope.
    supplied_sp = mgcv::gam(
      z ~ x + s(g, bs = "re") + s(g, x, bs = "re"),
      family = binomial(),
      data = dat,
      sp = c(1, 1)
    )
  )
  for (name in names(binary_fits)) {
    ps_mod <- binary_fits[[name]]
    outcome_mod <- re_outcome_model(ps_mod, dat)
    expect_true(inherits(ipw(ps_mod, outcome_mod), "ipw"), label = name)
  }

  dose_fits <- list(
    reml = mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML"),
    ml = mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "ML"),
    default = mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat),
    bam = mgcv::bam(dose ~ x + s(g, bs = "re"), data = dat),
    scale = mgcv::gam(
      dose ~ x + s(g, bs = "re"),
      data = dat,
      method = "REML",
      scale = 1
    )
  )
  for (name in names(dose_fits)) {
    ps_mod <- dose_fits[[name]]
    outcome_mod <- re_outcome_model(ps_mod, dat)
    expect_true(inherits(ipw(ps_mod, outcome_mod), "ipw"), label = name)
  }
})

# ---- the criterion -----------------------------------------------------------

test_that("a criterion the stacked system has no rows for is refused", {
  dat <- sim_re_clusters()

  for (method in c("P-REML", "P-ML")) {
    ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = method)
    outcome_mod <- re_outcome_model(ps_mod, dat)
    err <- expect_re_refusal(
      ipw(ps_mod, outcome_mod),
      "propensity_ipw_re_method_error"
    )
    expect_match(conditionMessage(err), method, fixed = TRUE)
  }

  ps_mod <- mgcv::gam(
    dose ~ x + s(g, bs = "re"),
    data = dat,
    method = "P-REML"
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(ps_mod, outcome_mod))
})

test_that("a criterion scaled by gamma is refused", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(
    z ~ x + s(g, bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML",
    gamma = 1.4
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)

  expect_re_refusal(
    ipw(ps_mod, outcome_mod),
    "propensity_ipw_re_method_error"
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(ps_mod, outcome_mod))

  # A fit made inside a function records `gamma` as the name of an argument
  # that no longer exists, so the default cannot be confirmed.
  fit_with_gamma <- function(data, gval) {
    mgcv::gam(
      z ~ x + s(g, bs = "re"),
      family = binomial(),
      data = data,
      method = "REML",
      gamma = gval
    )
  }
  unresolved <- fit_with_gamma(dat, 1.4)
  unresolved_outcome <- re_outcome_model(unresolved, dat)
  err <- expect_re_refusal(
    ipw(unresolved, unresolved_outcome),
    "propensity_ipw_re_method_error"
  )
  expect_match(conditionMessage(err), "gamma = gval", fixed = TRUE)
  expect_snapshot(
    error = TRUE,
    cnd_class = TRUE,
    ipw(unresolved, unresolved_outcome)
  )
})

test_that("a GACV criterion is named as it was requested", {
  dat <- sim_re_clusters()
  # A binomial fit has a known scale, and mgcv records `"GACV.Cp"` for it as
  # `"UBRE"`, so the criterion is shown for a dose model.
  ps_mod <- mgcv::gam(
    dose ~ x + s(g, bs = "re"),
    data = dat,
    method = "GACV.Cp"
  )
  err <- expect_re_refusal(
    ipw(ps_mod, re_outcome_model(ps_mod, dat)),
    "propensity_ipw_re_method_error"
  )
  expect_match(conditionMessage(err), "method = \"GACV.Cp\"", fixed = TRUE)
})

test_that("a default fit with more than a random intercept is refused", {
  dat <- sim_re_clusters()

  slope <- mgcv::gam(
    z ~ x + s(g, bs = "re") + s(g, x, bs = "re"),
    family = binomial(),
    data = dat
  )
  slope_outcome <- re_outcome_model(slope, dat)
  err <- expect_re_refusal(
    ipw(slope, slope_outcome),
    "propensity_ipw_re_method_error"
  )
  expect_match(conditionMessage(err), "a random slope", fixed = TRUE)
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(slope, slope_outcome))

  smooth <- mgcv::gam(dose ~ s(x) + s(g, bs = "re"), data = dat)
  smooth_outcome <- re_outcome_model(smooth, dat)
  err <- expect_re_refusal(
    ipw(smooth, smooth_outcome),
    "propensity_ipw_re_method_error"
  )
  expect_match(conditionMessage(err), "other smooth terms", fixed = TRUE)
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(smooth, smooth_outcome))

  nested <- mgcv::gam(
    z ~ x + s(g, bs = "re") + s(ward, bs = "re"),
    family = binomial(),
    data = dat
  )
  err <- expect_re_refusal(
    ipw(nested, re_outcome_model(nested, dat)),
    "propensity_ipw_re_method_error"
  )
  expect_match(conditionMessage(err), "nested random intercepts", fixed = TRUE)

  # A factor-smooth carries a random intercept for each group of its own, so
  # it is fit without a separate one, which mgcv warns about.
  factor_smooth <- mgcv::gam(
    z ~ x + s(x, g, bs = "fs", k = 4),
    family = binomial(),
    data = dat
  )
  factor_smooth_outcome <- re_outcome_model(factor_smooth, dat)
  err <- expect_re_refusal(
    ipw(factor_smooth, factor_smooth_outcome),
    "propensity_ipw_re_method_error"
  )
  expect_match(conditionMessage(err), "a factor-smooth term", fixed = TRUE)
  expect_snapshot(
    error = TRUE,
    cnd_class = TRUE,
    ipw(factor_smooth, factor_smooth_outcome)
  )
})

# ---- the family and the link -------------------------------------------------

test_that("a link other than the canonical one is refused", {
  dat <- sim_re_clusters()

  log_link <- mgcv::gam(
    dpos ~ x + s(g, bs = "re"),
    family = gaussian(link = "log"),
    data = dat,
    method = "REML"
  )
  log_outcome <- re_outcome_model(log_link, dat, exposure = "dpos")
  err <- expect_re_refusal(
    ipw(log_link, log_outcome),
    "propensity_ipw_re_link_error"
  )
  expect_s3_class(err, "propensity_ipw_link_error")
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(log_link, log_outcome))

  probit <- mgcv::gam(
    z ~ x + s(g, bs = "re"),
    family = binomial(link = "probit"),
    data = dat,
    method = "REML"
  )
  probit_outcome <- re_outcome_model(probit, dat)
  err <- expect_re_refusal(
    ipw(probit, probit_outcome),
    "propensity_ipw_re_link_error"
  )
  expect_s3_class(err, "propensity_ipw_link_error")
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(probit, probit_outcome))
})

test_that("a family without a likelihood or a 0/1 response is refused", {
  dat <- sim_re_clusters()
  supported <- mgcv::gam(
    z ~ x + s(g, bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML"
  )

  quasi <- mgcv::gam(
    z ~ x + s(g, bs = "re"),
    family = quasibinomial(),
    data = dat,
    method = "REML"
  )
  quasi_outcome <- re_outcome_model(supported, dat)
  expect_re_refusal(
    ipw(quasi, quasi_outcome),
    "propensity_ipw_re_family_error"
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(quasi, quasi_outcome))

  # A proportion of four trials per unit: a binomial model, but not of a 0/1
  # exposure.
  dat$share <- 0.25 + 0.5 * dat$z
  dat$trials <- 4
  proportion <- mgcv::gam(
    share ~ x + s(g, bs = "re"),
    family = binomial(),
    weights = trials,
    data = dat,
    method = "REML"
  )
  expect_re_refusal(
    ipw(proportion, quasi_outcome),
    "propensity_ipw_re_family_error"
  )
  expect_snapshot(
    error = TRUE,
    cnd_class = TRUE,
    ipw(proportion, quasi_outcome)
  )
})

# ---- the class ---------------------------------------------------------------

test_that("a binomial bam() with a random effect is refused", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::bam(z ~ x + s(g, bs = "re"), family = binomial(), data = dat)
  outcome_mod <- re_outcome_model(ps_mod, dat)

  expect_re_refusal(
    ipw(ps_mod, outcome_mod),
    "propensity_ipw_re_class_error"
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(ps_mod, outcome_mod))
})

# ---- the shape of the random effects -----------------------------------------

test_that("crossed random effects are refused", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(
    z ~ x + s(g, bs = "re") + s(h, bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML"
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)

  # The units of a level of either factor are dependent whatever the standard
  # errors are computed from, so the refusal is made for every method.
  for (method in c("mestimation", "robust")) {
    err <- expect_re_refusal(
      ipw(ps_mod, outcome_mod, se_method = method),
      "propensity_ipw_re_crossed_error"
    )
    expect_match(conditionMessage(err), "neither is nested", fixed = TRUE)
  }
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(ps_mod, outcome_mod))

  dose_mod <- mgcv::gam(
    dose ~ x + s(g, bs = "re") + s(h, bs = "re"),
    data = dat,
    method = "REML"
  )
  expect_re_refusal(
    ipw(dose_mod, re_outcome_model(dose_mod, dat)),
    "propensity_ipw_re_crossed_error"
  )
})

test_that("a penalty that links clusters is refused", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(
    z ~ x + s(g, bs = "mrf", xt = list(nb = re_ring_neighbors(dat))),
    family = binomial(),
    data = dat,
    method = "REML"
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)

  expect_re_refusal(
    ipw(ps_mod, outcome_mod),
    "propensity_ipw_re_linked_error"
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(ps_mod, outcome_mod))

  # With a numeric `by` the field is not centered, so each column belongs to
  # one group and the penalty alone links them.
  by_mod <- mgcv::gam(
    dose ~ x + s(g, bs = "mrf", by = x, xt = list(nb = re_ring_neighbors(dat))),
    data = dat,
    method = "REML"
  )
  expect_re_refusal(
    ipw(by_mod, re_outcome_model(by_mod, dat)),
    "propensity_ipw_re_linked_error"
  )
})

test_that("a random effect on a factor built in the formula is refused", {
  dat <- sim_re_clusters()
  dat$id <- as.integer(dat$g)
  ps_mod <- mgcv::gam(
    z ~ x + s(factor(id), bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML"
  )
  dat$w <- wt_ate(stats::fitted(ps_mod), dat$z, exposure_type = "binary")
  outcome_mod <- lm(y ~ z, data = dat, weights = w)

  for (method in c("mestimation", "linearization", "robust")) {
    err <- expect_re_refusal(
      ipw(ps_mod, outcome_mod, se_method = method),
      "propensity_ipw_re_term_error"
    )
    expect_match(conditionMessage(err), "s(factor(id))", fixed = TRUE)
  }
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(ps_mod, outcome_mod))
})

test_that("an unpenalized random-effect smooth in a logistic model is refused", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(
    z ~ x + s(g, bs = "re", fx = TRUE),
    family = binomial(),
    data = dat,
    method = "REML"
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)

  expect_re_refusal(
    ipw(ps_mod, outcome_mod),
    "propensity_ipw_re_fixed_error"
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(ps_mod, outcome_mod))
})

# ---- refusals the other routes already make -----------------------------------

test_that("case weights, paraPen, and min.sp keep the refusals they had", {
  dat <- sim_re_clusters()
  dat$cw <- rep(c(1, 2), length.out = nrow(dat))

  weighted <- mgcv::gam(
    z ~ x + s(g, bs = "re"),
    family = binomial(),
    data = dat,
    weights = cw,
    method = "REML"
  )
  expect_error(
    ipw(weighted, re_outcome_model(weighted, dat)),
    class = "propensity_ipw_ps_weights_error"
  )

  weighted_dose <- mgcv::gam(
    dose ~ x + s(g, bs = "re"),
    data = dat,
    weights = cw,
    method = "REML"
  )
  expect_error(
    ipw(weighted_dose, re_outcome_model(weighted_dose, dat)),
    class = "propensity_ipw_ps_weights_error"
  )

  para_pen <- mgcv::gam(
    z ~ x + s(g, bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML",
    paraPen = list(x = list(diag(1)))
  )
  err <- expect_re_refusal(
    ipw(para_pen, re_outcome_model(para_pen, dat)),
    "propensity_ipw_se_method_unavailable_error"
  )
  expect_match(conditionMessage(err), "penalty on a parametric term")

  floor_sp <- mgcv::gam(
    z ~ x + s(g, bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML",
    min.sp = 5
  )
  err <- expect_re_refusal(
    ipw(floor_sp, re_outcome_model(floor_sp, dat)),
    "propensity_ipw_se_method_unavailable_error"
  )
  expect_match(conditionMessage(err), "not zero at the fitted coefficients")
})

test_that("the linearization is refused for a model with a random effect", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(
    z ~ x + s(g, bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML"
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)

  expect_re_refusal(
    ipw(ps_mod, outcome_mod, se_method = "linearization"),
    "propensity_ipw_se_method_unavailable_error"
  )
  expect_snapshot(
    error = TRUE,
    cnd_class = TRUE,
    ipw(ps_mod, outcome_mod, se_method = "linearization")
  )
})

# ---- the clusters ------------------------------------------------------------

test_that("a .cluster that splits a group is an error", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(
    z ~ x + s(g, bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML"
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)

  # Finer than the groups: every group is split between two wards.
  err <- expect_error(
    ipw(ps_mod, outcome_mod, .data = dat, .cluster = ward),
    class = "propensity_ipw_re_cluster_error"
  )
  expect_s3_class(err, "propensity_ipw_cluster_arg_error")
  expect_match(conditionMessage(err), "20 groups of", fixed = TRUE)
  expect_snapshot(
    error = TRUE,
    cnd_class = TRUE,
    ipw(ps_mod, outcome_mod, .data = dat, .cluster = ward)
  )

  # The robust diagnostic reads the weights as known, and the units of a group
  # are still dependent under it.
  expect_error(
    ipw(
      ps_mod,
      outcome_mod,
      se_method = "robust",
      .data = dat,
      .cluster = ward
    ),
    class = "propensity_ipw_re_cluster_error"
  )

  # Crossing the groups, and supplied as a vector rather than a column.
  expect_error(
    ipw(ps_mod, outcome_mod, .cluster = dat$h),
    class = "propensity_ipw_re_cluster_error"
  )

  # One group split in two, on the dose route.
  dose_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  dose_outcome <- re_outcome_model(dose_mod, dat)
  split_one <- as.character(dat$g)
  split_one[dat$g == "1" & dat$ward == "1_1"] <- "1b"
  err <- expect_error(
    ipw(dose_mod, dose_outcome, .cluster = split_one),
    class = "propensity_ipw_re_cluster_error"
  )
  expect_match(conditionMessage(err), "1 group of", fixed = TRUE)

  # The same partition as the groups, and one coarser than them, are accepted.
  expect_no_error(ipw(ps_mod, outcome_mod, .data = dat, .cluster = g))
  ward_mod <- mgcv::gam(
    z ~ x + s(ward, bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML"
  )
  expect_no_error(
    ipw(ward_mod, re_outcome_model(ward_mod, dat), .data = dat, .cluster = g)
  )
  expect_no_error(ipw(dose_mod, dose_outcome, .data = dat, .cluster = g))
})

# ---- the rows ----------------------------------------------------------------

test_that("analyzing fewer rows than the model was fit to is refused", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(
    z ~ x + s(g, bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML"
  )
  dat$w <- wt_ate(ps_mod)
  keep <- seq_len(nrow(dat)) > 40
  subset_outcome <- lm(y ~ z, data = dat[keep, ], weights = w)

  expect_re_refusal(
    ipw(ps_mod, subset_outcome, .data = dat[keep, ]),
    "propensity_ipw_re_rows_error"
  )
  expect_snapshot(
    error = TRUE,
    cnd_class = TRUE,
    ipw(ps_mod, subset_outcome, .data = dat[keep, ])
  )

  # Both models analyze every row, and a `.data` of the wrong size is an error
  # in `.data` rather than a restriction of the rows.
  full_outcome <- lm(y ~ z, data = dat, weights = w)
  expect_error(
    ipw(ps_mod, full_outcome, .data = dat[keep, ]),
    class = "propensity_ipw_data_error"
  )
  dose_full <- mgcv::gam(
    dose ~ x + s(g, bs = "re"),
    data = dat,
    method = "REML"
  )
  expect_error(
    ipw(dose_full, re_outcome_model(dose_full, dat), .data = dat[keep, ]),
    class = "propensity_ipw_data_error"
  )

  # The outcome model drops a row with a missing outcome, and the propensity
  # score model keeps it.
  dat$y[1:10] <- NA
  missing_outcome <- lm(y ~ z, data = dat, weights = w)
  err <- expect_re_refusal(
    ipw(ps_mod, missing_outcome, .data = dat),
    "propensity_ipw_re_rows_error"
  )
  expect_match(conditionMessage(err), "230 of them", fixed = TRUE)

  dose_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  dat$wd <- wt_ate(dose_mod, stabilize = TRUE)
  dose_outcome <- lm(y ~ dose, data = dat, weights = wd)
  expect_re_refusal(
    ipw(dose_mod, dose_outcome),
    "propensity_ipw_re_rows_error"
  )
})

# ---- numerator and joint models ----------------------------------------------

test_that("a numerator model with a random effect is refused", {
  dat <- sim_re_clusters()

  ps_mod <- glm(z ~ x, data = dat, family = binomial())
  num_mod <- mgcv::gam(
    z ~ s(g, bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML"
  )
  dat$w <- wt_ate(ps_mod, stabilize = num_mod)
  outcome_mod <- lm(y ~ z + g, data = dat, weights = w)
  expect_re_refusal(
    ipw(ps_mod, outcome_mod),
    "propensity_ipw_re_numerator_error"
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(ps_mod, outcome_mod))

  dose_mod <- lm(dose ~ x, data = dat)
  num_dose <- mgcv::gam(dose ~ s(g, bs = "re"), data = dat, method = "REML")
  dat$wd <- wt_ate(dose_mod, stabilize = num_dose)
  dose_outcome <- lm(y ~ dose + g, data = dat, weights = wd)
  expect_re_refusal(
    ipw(dose_mod, dose_outcome),
    "propensity_ipw_re_numerator_error"
  )

  # A ridge penalty on a numeric covariate, written with `bs = "re"`, gives no
  # group an effect, so it is no random effect in a numerator either.
  ridge_num <- mgcv::gam(dose ~ s(x, bs = "re"), data = dat, method = "REML")
  dat$wr <- wt_ate(dose_mod, stabilize = ridge_num)
  ridge_outcome <- lm(y ~ dose + x, data = dat, weights = wr)
  expect_no_error(ipw(dose_mod, ridge_outcome))

  # A numerator is refused for having a random effect at all, whatever the
  # shape of its random effects.
  crossed_num <- mgcv::gam(
    dose ~ s(g, bs = "re") + s(h, bs = "re"),
    data = dat,
    method = "REML"
  )
  dat$wc <- wt_ate(dose_mod, stabilize = crossed_num)
  crossed_outcome <- lm(y ~ dose + g + h, data = dat, weights = wc)
  expect_re_refusal(
    ipw(dose_mod, crossed_outcome),
    "propensity_ipw_re_numerator_error"
  )
})

test_that("a joint model component with a random effect is refused", {
  dat <- sim_re_clusters()
  ps_z <- glm(z ~ x, data = dat, family = binomial())
  ps_dose <- mgcv::gam(
    dose ~ z + x + s(g, bs = "re"),
    data = dat,
    method = "REML"
  )
  wts <- wt_joint(
    wt_ate(ps_z),
    wt_ate(ps_dose, stabilize = TRUE),
    exposure_type = c("binary", "continuous")
  )
  outcome_mod <- lm(y ~ z * dose, data = dat, weights = wts)
  models <- joint_wt_models(z = ps_z, dose = ps_dose)

  expect_re_refusal(
    ipw(models, outcome_mod),
    "propensity_ipw_re_joint_error"
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(models, outcome_mod))

  # A component is refused for having a random effect at all, whatever the
  # shape of its random effects.
  crossed_dose <- mgcv::gam(
    dose ~ z + x + s(g, bs = "re") + s(h, bs = "re"),
    data = dat,
    method = "REML"
  )
  crossed_wts <- wt_joint(
    wt_ate(ps_z),
    wt_ate(crossed_dose, stabilize = TRUE),
    exposure_type = c("binary", "continuous")
  )
  crossed_outcome <- lm(y ~ z * dose, data = dat, weights = crossed_wts)
  expect_re_refusal(
    ipw(joint_wt_models(z = ps_z, dose = crossed_dose), crossed_outcome),
    "propensity_ipw_re_joint_error"
  )
})

# ---- lme4 --------------------------------------------------------------------

test_that("an lme4 propensity score model is refused with its gam equivalent", {
  skip_if_not_installed("lme4")
  dat <- sim_re_clusters()
  glmer_mod <- lme4::glmer(
    z ~ x + (1 | g),
    data = dat,
    family = binomial()
  )
  dat$w <- wt_ate(stats::fitted(glmer_mod), dat$z, exposure_type = "binary")
  outcome_mod <- lm(y ~ z, data = dat, weights = w)

  expect_re_refusal(
    ipw(glmer_mod, outcome_mod),
    "propensity_ipw_se_method_unavailable_error"
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(glmer_mod, outcome_mod))

  lmer_mod <- lme4::lmer(dose ~ x + (1 | g), data = dat)
  expect_re_refusal(
    ipw(lmer_mod, outcome_mod),
    "propensity_ipw_se_method_unavailable_error"
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(lmer_mod, outcome_mod))

  # A maximum likelihood fit is named with the criterion it was fit by.
  ml_mod <- lme4::lmer(dose ~ x + (1 | g), data = dat, REML = FALSE)
  err <- expect_re_refusal(
    ipw(ml_mod, outcome_mod),
    "propensity_ipw_se_method_unavailable_error"
  )
  expect_match(conditionMessage(err), "method = \"ML\"", fixed = TRUE)

  # Models with no supported `gam()` equivalent get the general remedy.
  # The simulated dose has no effect of `h` and the count none of `g`, so lme4
  # reports both fits as singular, which is beside the point here.
  crossed_mod <- suppressMessages(
    lme4::lmer(dose ~ x + (1 | g) + (1 | h), data = dat)
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(crossed_mod, outcome_mod))

  dat$count <- withr::with_seed(3302, stats::rpois(nrow(dat), exp(0.2 * dat$x)))
  poisson_mod <- suppressMessages(lme4::glmer(
    count ~ x + (1 | g),
    data = dat,
    family = stats::poisson()
  ))
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(poisson_mod, outcome_mod))
})
