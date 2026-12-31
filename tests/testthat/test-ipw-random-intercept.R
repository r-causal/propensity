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
  # These data have no random slope, ward effect, or curve of their own in
  # each group, so the blocks have a variance at the boundary.
  at_boundary <- c("slope", "nested", "factor_smooth")
  for (name in names(binary_fits)) {
    ps_mod <- binary_fits[[name]]
    outcome_mod <- re_outcome_model(ps_mod, dat)
    if (name %in% at_boundary) {
      expect_warning(
        result <- re_ipw(ps_mod, outcome_mod),
        class = "propensity_ipw_re_boundary_warning"
      )
    } else {
      result <- re_ipw(ps_mod, outcome_mod)
    }
    expect_true(inherits(result, "ipw"), label = name)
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
    ),
    other_smooth = mgcv::gam(
      dose ~ s(x) + s(g, bs = "re"),
      data = dat,
      method = "REML"
    )
  )
  for (name in names(dose_fits)) {
    ps_mod <- dose_fits[[name]]
    outcome_mod <- re_outcome_model(ps_mod, dat)
    expect_true(inherits(re_ipw(ps_mod, outcome_mod), "ipw"), label = name)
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

  # A smooth beside the random intercept does not change that.
  for (method in c("P-REML", "P-ML")) {
    smooth <- mgcv::gam(
      dose ~ s(x) + s(g, bs = "re"),
      data = dat,
      method = method
    )
    err <- expect_re_refusal(
      ipw(smooth, re_outcome_model(smooth, dat)),
      "propensity_ipw_re_method_error"
    )
    expect_match(conditionMessage(err), method, fixed = TRUE)
  }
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

  # A smooth beside the random intercept does not change that.
  smooth <- mgcv::gam(
    z ~ s(x) + s(g, bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML",
    gamma = 1.4
  )
  expect_re_refusal(
    ipw(smooth, re_outcome_model(smooth, dat)),
    "propensity_ipw_re_method_error"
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

  binary_smooth <- mgcv::gam(
    z ~ s(x) + s(g, bs = "re"),
    family = binomial(),
    data = dat
  )
  err <- expect_re_refusal(
    ipw(binary_smooth, re_outcome_model(binary_smooth, dat)),
    "propensity_ipw_re_method_error"
  )
  expect_match(conditionMessage(err), "other smooth terms", fixed = TRUE)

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
  expect_no_error(re_ipw(ps_mod, outcome_mod, .data = dat, .cluster = g))
  ward_mod <- mgcv::gam(
    z ~ x + s(ward, bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML"
  )
  expect_no_error(
    re_ipw(ward_mod, re_outcome_model(ward_mod, dat), .data = dat, .cluster = g)
  )
  expect_no_error(re_ipw(dose_mod, dose_outcome, .data = dat, .cluster = g))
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

# ---- the gaussian random intercept --------------------------------------------

# A dose model with one random intercept is stacked with the cluster as the
# unit: the score of each group's marginal likelihood in the shared
# coefficients and the two variances, the group's share of the REML term under
# REML, and the predicted intercepts profiled out as functions of those
# parameters. Each test compares the package with `re_hand_dose_stack()`,
# which builds the same system from the general forms with no code in common.

# The reported slope and its standard error beside the hand-built stack's.
expect_re_matches_hand <- function(result, hand, tolerance = 1e-6) {
  expect_equal(
    result$estimates$estimate[[1]],
    hand$slope,
    tolerance = tolerance
  )
  expect_equal(
    result$estimates$std.err[[1]],
    hand$slope_se,
    tolerance = tolerance
  )
}

test_that("a REML dose model with a random intercept is stacked by cluster", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  result <- re_ipw(ps_mod, outcome_mod)
  hand <- re_hand_dose_fit(ps_mod, outcome_mod, dat, "REML")

  # The fit is at its criterion's optimum, so the stack's root is the outcome
  # model the caller fit.
  expect_equal(
    result$estimates$estimate[[1]],
    unname(stats::coef(outcome_mod)[["dose"]]),
    tolerance = 1e-6
  )
  expect_re_matches_hand(result, hand)
  expect_s3_class(result, "ipw_clustered")
  expect_identical(result$n_clusters, 20L)
})

test_that("an ML dose model and a bam() dose model are stacked by cluster", {
  dat <- sim_re_clusters()

  ml_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "ML")
  ml_outcome <- re_outcome_model(ml_mod, dat)
  expect_re_matches_hand(
    re_ipw(ml_mod, ml_outcome),
    re_hand_dose_fit(ml_mod, ml_outcome, dat, "ML")
  )

  # `bam()` chooses the variance by fREML, which for a gaussian model is REML.
  bam_mod <- mgcv::bam(dose ~ x + s(g, bs = "re"), data = dat)
  bam_outcome <- re_outcome_model(bam_mod, dat)
  bam_result <- re_ipw(bam_mod, bam_outcome)
  expect_re_matches_hand(
    bam_result,
    re_hand_dose_fit(bam_mod, bam_outcome, dat, "REML")
  )
  expect_identical(bam_result$random_intercept$criterion, "REML")

  # `bam(method = "ML")` is read as ML.
  bam_ml <- mgcv::bam(dose ~ x + s(g, bs = "re"), data = dat, method = "ML")
  bam_ml_outcome <- re_outcome_model(bam_ml, dat)
  expect_re_matches_hand(
    re_ipw(bam_ml, bam_ml_outcome),
    re_hand_dose_fit(bam_ml, bam_ml_outcome, dat, "ML")
  )
})

test_that("the cluster rows are seeded at the fit and settle at its optimum", {
  dat <- sim_re_clusters()
  n <- nrow(dat)

  for (method in c("REML", "ML")) {
    ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = method)
    block <- ipw_continuous_model(ps_mod)$re
    expect_identical(block$criterion, method)
    expect_true(is.na(block$held))
    expect_lt(block$move, 1e-4)

    # The residual variance is read from the fit's smoothing parameter and
    # its penalized residual sum of squares. Under REML that is mgcv's `sig2`;
    # under ML mgcv reports a `sig2` that is not the ML root.
    lambda <- ps_mod$sp[[1]]
    b <- stats::coef(ps_mod)[-(1:2)]
    rss <- sum(stats::residuals(ps_mod)^2) + lambda * sum(b^2)
    denom <- if (identical(method, "REML")) n - 2 else n
    expect_equal(block$init[["resid_var"]], rss / denom, tolerance = 1e-10)
    expect_equal(
      block$init[["re_var"]],
      block$init[["resid_var"]] / lambda,
      tolerance = 1e-10
    )
    if (identical(method, "ML")) {
      expect_gt(abs(block$init[["resid_var"]] / ps_mod$sig2 - 1), 1e-4)
    } else {
      expect_equal(block$init[["resid_var"]], ps_mod$sig2, tolerance = 1e-8)
    }
  }
})

test_that("the stack's weights at the seed are the weights the caller has", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  dat$w <- wt_ate(ps_mod, stabilize = TRUE)
  outcome_mod <- lm(y ~ dose, data = dat, weights = w)

  spec <- ipw_spec_continuous(ps_mod, outcome_mod)
  layout <- ipw_theta_layout(spec)
  expect_equal(
    as.double(ipw_weights_at_init(spec, layout)),
    as.double(dat$w),
    tolerance = 1e-10
  )

  # The fitted values the weights read are the gam's, predicted intercepts
  # included.
  inputs <- ipw_continuous_inputs(
    spec,
    layout$init[layout$idx$ps],
    layout$init[layout$idx$stab]
  )
  expect_equal(inputs$mu, as.double(stats::fitted(ps_mod)), tolerance = 1e-12)
})

test_that("the result reports the variance of the random intercept", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)
  result <- re_ipw(ps_mod, outcome_mod)

  # The propensity score block names the shared coefficients and the two
  # variances, and has no row for a predicted intercept.
  expect_identical(
    rownames(stats::vcov(result$wt_mod)),
    c("(Intercept)", "x", "re_var", "resid_var", "sigma2_d")
  )

  record <- result$random_intercept
  expect_identical(record$group, "g")
  expect_identical(record$n_groups, 20L)
  expect_identical(record$criterion, "REML")
  expect_true(is.na(record$held))
  expect_equal(
    record$variance_fit,
    ps_mod$sig2 / ps_mod$sp[[1]],
    tolerance = 1e-8
  )
  expect_equal(record$variance, record$variance_fit, tolerance = 1e-6)
  expect_equal(record$residual_variance, ps_mod$sig2, tolerance = 1e-6)
  expect_gt(record$std.error, 0)
  expect_equal(
    record$std.error,
    sqrt(stats::vcov(result$wt_mod)[["re_var", "re_var"]])
  )

  # The shrinkage share is averaged over units: the fraction of a group's mean
  # residual its predicted intercept keeps, n_j / (n_j + lambda).
  n_j <- as.vector(table(dat$g)[dat$g])
  lambda <- record$residual_variance / record$variance
  expect_equal(record$share, mean(n_j / (n_j + lambda)), tolerance = 1e-10)
})

test_that("without .cluster the stack clusters on the grouping factor", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  inferred <- re_ipw(ps_mod, outcome_mod)
  named <- re_ipw(ps_mod, outcome_mod, .data = dat, .cluster = g)
  expect_s3_class(inferred, "ipw_clustered")
  expect_identical(inferred$n_clusters, nlevels(dat$g))
  expect_equal(inferred$estimates, named$estimates)

  withr::local_options(propensity.quiet = FALSE)
  expect_message(
    re_ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_cluster_message"
  )
  expect_snapshot(invisible(re_ipw(ps_mod, outcome_mod)))

  # `ipw()` gives no message when `.cluster` names the grouping factor.
  expect_no_message(
    re_ipw(ps_mod, outcome_mod, .data = dat, .cluster = g),
    class = "propensity_ipw_re_cluster_message"
  )
})

test_that("omitting .cluster after a split refusal clusters on the groups", {
  # The refusal of a `.cluster` that splits a group says to omit `.cluster`
  # to cluster on the grouping factor. That holds on both routes.
  dat <- sim_re_clusters()

  binary_mod <- mgcv::gam(
    z ~ x + s(g, bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML"
  )
  binary_outcome <- re_outcome_model(binary_mod, dat)
  expect_error(
    ipw(binary_mod, binary_outcome, .data = dat, .cluster = ward),
    class = "propensity_ipw_re_cluster_error"
  )
  binary <- re_ipw(binary_mod, binary_outcome)
  expect_s3_class(binary, "ipw_clustered")
  expect_identical(binary$n_clusters, 20L)
  expect_equal(
    binary$estimates,
    re_ipw(binary_mod, binary_outcome, .data = dat, .cluster = g)$estimates
  )

  dose_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  dose_outcome <- re_outcome_model(dose_mod, dat)
  expect_error(
    ipw(dose_mod, dose_outcome, .data = dat, .cluster = ward),
    class = "propensity_ipw_re_cluster_error"
  )
  dose <- re_ipw(dose_mod, dose_outcome)
  expect_s3_class(dose, "ipw_clustered")
  expect_identical(dose$n_clusters, 20L)

  # The robust diagnostic clusters on the groups as well.
  robust <- re_ipw(binary_mod, binary_outcome, se_method = "robust")
  expect_s3_class(robust, "ipw_clustered")
  expect_identical(robust$n_clusters, 20L)
})

test_that("a .cluster coarser than the groups sums the groups' scores", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(
    dose ~ x + s(ward, bs = "re"),
    data = dat,
    method = "REML"
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)

  result <- re_ipw(ps_mod, outcome_mod, .data = dat, .cluster = g)
  expect_identical(result$n_clusters, 20L)
  expect_identical(result$random_intercept$n_groups, 40L)
  expect_re_matches_hand(
    result,
    re_hand_dose_fit(
      ps_mod,
      outcome_mod,
      dat,
      "REML",
      group = dat$ward,
      cluster = dat$g
    )
  )
})

test_that("the dose density's options are stacked with the random intercept", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")

  dat$w_plain <- wt_ate(ps_mod, stabilize = FALSE)
  plain_outcome <- lm(y ~ dose, data = dat, weights = w_plain)
  expect_re_matches_hand(
    re_ipw(ps_mod, plain_outcome),
    re_hand_dose_fit(ps_mod, plain_outcome, dat, "REML", stabilize = FALSE)
  )

  dat$w_sigma <- wt_ate(ps_mod, stabilize = TRUE, .sigma = 1.1)
  sigma_outcome <- lm(y ~ dose, data = dat, weights = w_sigma)
  sigma_result <- re_ipw(ps_mod, sigma_outcome)
  expect_re_matches_hand(
    sigma_result,
    re_hand_dose_fit(ps_mod, sigma_outcome, dat, "REML", sigma = 1.1)
  )
  expect_false("sigma2_d" %in% rownames(stats::vcov(sigma_result$wt_mod)))

  dat$w_t <- wt_ate(ps_mod, stabilize = TRUE, .density = dens_t(5))
  t_outcome <- lm(y ~ dose, data = dat, weights = w_t)
  expect_s3_class(re_ipw(ps_mod, t_outcome), "ipw")

  dat$w_num <- wt_ate(ps_mod, stabilize = lm(dose ~ 1, data = dat))
  num_outcome <- lm(y ~ dose, data = dat, weights = w_num)
  expect_s3_class(re_ipw(ps_mod, num_outcome), "ipw")
})

test_that("unbalanced groups and a group of one unit are stacked", {
  dat <- sim_re_dose(3311, n_clusters = 18, sizes = c(1, 3, 9, 20, 6, 14), 0.6)
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  result <- re_ipw(ps_mod, outcome_mod)
  expect_identical(result$n_clusters, 18L)
  expect_re_matches_hand(
    result,
    re_hand_dose_fit(ps_mod, outcome_mod, dat, "REML")
  )
})

test_that("the order of the rows does not change the result", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  result <- re_ipw(ps_mod, re_outcome_model(ps_mod, dat))

  shuffled <- dat[withr::with_seed(3312, sample(nrow(dat))), ]
  ps_shuffled <- mgcv::gam(
    dose ~ x + s(g, bs = "re"),
    data = shuffled,
    method = "REML"
  )
  result_shuffled <- re_ipw(
    ps_shuffled,
    re_outcome_model(ps_shuffled, shuffled)
  )

  expect_equal(result_shuffled$estimates, result$estimates, tolerance = 1e-6)
  expect_equal(
    result_shuffled$random_intercept$variance,
    result$random_intercept$variance,
    tolerance = 1e-6
  )
})

test_that("an offset in the dose model is subtracted from the dose", {
  dat <- sim_re_clusters()
  # Outside the span of the design, so that the fit differs from the one
  # without the offset.
  dat$off <- 0.2 * dat$x^2
  ps_mod <- mgcv::gam(
    dose ~ x + s(g, bs = "re") + offset(off),
    data = dat,
    method = "REML"
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)

  expect_re_matches_hand(
    re_ipw(ps_mod, outcome_mod),
    re_hand_dose_fit(ps_mod, outcome_mod, dat, "REML", offset = dat$off)
  )
  expect_re_matches_hand(
    re_ipw(ps_mod, outcome_mod, .data = dat),
    re_hand_dose_fit(ps_mod, outcome_mod, dat, "REML", offset = dat$off)
  )
})

# Two factors with an empty cell alias a column of their interaction, and
# `x2 = 2 x` aliases a second column. The fit keeps each aliased column in its
# design with a coefficient of zero.
re_aliased_data <- function() {
  dat <- sim_re_dose(5, n_clusters = 20, sizes = c(5, 8, 11), tau = 0.5)
  withr::with_seed(3, {
    dat$f1 <- factor(sample(c("a", "b", "c"), nrow(dat), replace = TRUE))
    dat$f2 <- factor(sample(c("u", "v"), nrow(dat), replace = TRUE))
  })
  dat$f2[dat$f1 == "c"] <- "u"
  dat$x2 <- 2 * dat$x
  dat
}

# The stack of a fit with `n_aliased` aliased shared columns, which must be at
# the optimum of its criterion and report the outcome model the caller fit.
# `hand_aliased` is the number of aliased columns the criterion counts.
expect_re_aliased_stack <- function(ps_mod, dat, n_aliased, hand_aliased) {
  coefs <- stats::coef(ps_mod)
  intercepts <- grepl("^s\\(g\\)", names(coefs))
  aliased <- names(coefs)[!intercepts & coefs == 0]
  expect_length(aliased, n_aliased)
  shared <- setdiff(names(coefs)[!intercepts], aliased)
  outcome_mod <- re_outcome_model(ps_mod, dat)

  block <- ipw_continuous_model(ps_mod)$re
  expect_true(is.na(block$refusal))
  expect_lt(block$move, 1e-4)

  result <- re_ipw(ps_mod, outcome_mod)
  expect_identical(
    rownames(stats::vcov(result$wt_mod)),
    c(shared, "re_var", "resid_var", "sigma2_d")
  )
  expect_equal(
    result$estimates$estimate[[1]],
    unname(stats::coef(outcome_mod)[["dose"]]),
    tolerance = 1e-6
  )
  hand <- re_hand_dose_stack(
    dose = dat$dose,
    X = stats::model.matrix(ps_mod)[, shared],
    group = dat$g,
    y = dat$y,
    X_out = stats::model.matrix(~dose, dat),
    init = re_hand_gam_init(
      ps_mod,
      outcome_mod,
      shared = shared,
      aliased = hand_aliased
    ),
    aliased = hand_aliased
  )
  expect_re_matches_hand(result, hand)
}

test_that("an aliased column of the shared design is left out of the stack", {
  # The REML of `gam()` integrates an aliased column out with the others, so
  # its criterion counts the column. `bam()`'s fREML does not.
  dat <- re_aliased_data()
  one <- mgcv::gam(
    dose ~ x + f1 * f2 + s(g, bs = "re"),
    data = dat,
    method = "REML"
  )
  expect_re_aliased_stack(one, dat, n_aliased = 1, hand_aliased = 1)

  two <- mgcv::gam(
    dose ~ x + x2 + f1 * f2 + s(g, bs = "re"),
    data = dat,
    method = "REML"
  )
  expect_re_aliased_stack(two, dat, n_aliased = 2, hand_aliased = 2)

  fast <- mgcv::bam(dose ~ x + f1 * f2 + s(g, bs = "re"), data = dat)
  expect_re_aliased_stack(fast, dat, n_aliased = 1, hand_aliased = 0)

  # The REML of `bam()` counts the column as the REML of `gam()` does.
  fast_reml <- mgcv::bam(
    dose ~ x + f1 * f2 + s(g, bs = "re"),
    data = dat,
    method = "REML"
  )
  expect_re_aliased_stack(fast_reml, dat, n_aliased = 1, hand_aliased = 1)
})

test_that("a column the fit kept and the stack would drop is refused", {
  # `x3` is `x` to within the tolerance of `qr()` but not of the fit, which
  # gives both columns a coefficient.
  dat <- sim_re_dose(5, n_clusters = 20, sizes = c(5, 8, 11), tau = 0.5)
  dat$x3 <- dat$x + 1e-7 * withr::with_seed(4, stats::rnorm(nrow(dat)))
  ps_mod <- mgcv::gam(
    dose ~ x + x3 + s(g, bs = "re"),
    data = dat,
    method = "REML"
  )
  expect_true(all(stats::coef(ps_mod)[c("x", "x3")] != 0))
  outcome_mod <- re_outcome_model(ps_mod, dat)

  expect_error(ipw(ps_mod, outcome_mod), class = "propensity_ipw_rank_error")
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(ps_mod, outcome_mod))

  dat$x4 <- dat$x + 1e-7 * withr::with_seed(6, stats::rnorm(nrow(dat)))
  two <- mgcv::gam(
    dose ~ x + x3 + x4 + s(g, bs = "re"),
    data = dat,
    method = "REML"
  )
  expect_true(all(stats::coef(two)[c("x", "x3", "x4")] != 0))
  two_outcome <- re_outcome_model(two, dat)
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(two, two_outcome))
})

# A dose model with covariates on the scale of a calendar year and an income
# in dollars, and with a column that nearly duplicates `x`.
re_scaled_data <- function() {
  dat <- sim_re_dose(5, n_clusters = 20, sizes = c(5, 8, 11), tau = 0.5)
  withr::with_seed(11, {
    dat$year <- sample(2000:2020, nrow(dat), replace = TRUE)
    dat$income <- exp(stats::rnorm(nrow(dat), 11, 0.6))
    dat$near <- dat$x + 1e-5 * stats::rnorm(nrow(dat))
  })
  dat$dose <- dat$dose + 0.03 * (dat$year - 2010)
  dat
}

test_that("a shared design far from zero is stacked", {
  # An income in cents and a calendar year are far from zero, but far from a
  # combination of the other columns once the columns are scaled.
  dat <- re_scaled_data()
  dat$cents <- 100 * dat$income
  ps_mod <- mgcv::gam(
    dose ~ x + cents + year + s(g, bs = "re"),
    data = dat,
    method = "REML"
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)

  result <- re_ipw(ps_mod, outcome_mod)
  expect_equal(
    result$estimates$estimate[[1]],
    unname(stats::coef(outcome_mod)[["dose"]]),
    tolerance = 1e-6
  )

  # The same model in other units has the same fitted values, and the
  # standard error is the same once the columns are scaled.
  dat$income_k <- dat$income / 1000
  dat$years <- dat$year - 2010
  rescaled_mod <- mgcv::gam(
    dose ~ x + income_k + years + s(g, bs = "re"),
    data = dat,
    method = "REML"
  )
  rescaled <- re_ipw(rescaled_mod, re_outcome_model(rescaled_mod, dat))
  expect_equal(
    result$estimates$std.err[[1]],
    rescaled$estimates$std.err[[1]],
    tolerance = 1e-3
  )
})

test_that("a shared design close to a dependent one is refused", {
  # A calendar year and its square are close to a combination of the
  # intercept and each other, however the columns are scaled.
  dat <- re_scaled_data()
  ps_mod <- mgcv::gam(
    dose ~ x + year + I(year^2) + s(g, bs = "re"),
    data = dat,
    method = "REML"
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_error(ipw(ps_mod, outcome_mod), class = "propensity_ipw_rank_error")
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(ps_mod, outcome_mod))

  # `near` is `x` to within a tolerance looser than that of `qr()`, so it is
  # kept by both, and is refused for the same reason.
  near <- mgcv::gam(
    dose ~ x + near + s(g, bs = "re"),
    data = dat,
    method = "REML"
  )
  near_outcome <- re_outcome_model(near, dat)
  expect_error(ipw(near, near_outcome), class = "propensity_ipw_rank_error")

  # A year with two waves is a column far from zero whose values are close
  # together, so it is close to a multiple of the intercept on its own.
  dat$wave <- 2019 + withr::with_seed(12, stats::rbinom(nrow(dat), 1, 0.15))
  wave <- mgcv::gam(
    dose ~ x + wave + s(g, bs = "re"),
    data = dat,
    method = "REML"
  )
  wave_outcome <- re_outcome_model(wave, dat)
  expect_error(ipw(wave, wave_outcome), class = "propensity_ipw_rank_error")
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(wave, wave_outcome))
})

test_that("a dose model with no shared column is stacked", {
  dat <- sim_re_dose(5, n_clusters = 20, sizes = c(5, 8, 11), tau = 0.5)
  dat$dose <- dat$dose - mean(dat$dose)
  ps_mod <- mgcv::gam(dose ~ 0 + s(g, bs = "re"), data = dat, method = "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  block <- ipw_continuous_model(ps_mod)$re
  expect_lt(block$move, 1e-4)

  result <- re_ipw(ps_mod, outcome_mod)
  expect_identical(
    rownames(stats::vcov(result$wt_mod)),
    c("re_var", "resid_var", "sigma2_d")
  )
  hand <- re_hand_dose_stack(
    dose = dat$dose,
    X = matrix(0, nrow(dat), 0),
    group = dat$g,
    y = dat$y,
    X_out = stats::model.matrix(~dose, dat),
    init = re_hand_gam_init(ps_mod, outcome_mod)
  )
  expect_re_matches_hand(result, hand)
})

test_that("a random intercept on one group is refused", {
  # `mgcv::gam()` fits a factor with one used level when its unused levels
  # are kept. The groups are the clusters, and with one cluster there is no
  # variation between clusters to estimate a variance from.
  dat <- sim_re_dose(1, n_clusters = 1, sizes = 60)
  dat$g <- factor(dat$g, levels = c("1", "2"))
  ps_mod <- mgcv::gam(
    dose ~ x + s(g, bs = "re"),
    data = dat,
    method = "REML",
    drop.unused.levels = FALSE
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)

  expect_re_refusal(
    ipw(ps_mod, outcome_mod),
    "propensity_ipw_re_groups_error"
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(ps_mod, outcome_mod))
})

test_that("a supplied smoothing parameter holds the variance", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(
    dose ~ x + s(g, bs = "re"),
    data = dat,
    method = "REML",
    sp = 4
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)

  # The variance is held, but the intercepts are shrunk all the same, so the
  # shrinkage warning is the one condition raised.
  caught <- re_caught_warnings(ipw(ps_mod, outcome_mod))
  expect_identical(caught$classes, "propensity_ipw_re_shrinkage_warning")
  result <- caught$value

  record <- result$random_intercept
  expect_identical(record$held, "fixed")
  expect_true(is.na(record$std.error))
  expect_equal(record$variance, ps_mod$sig2 / 4, tolerance = 1e-8)
  expect_identical(
    rownames(stats::vcov(result$wt_mod)),
    c("(Intercept)", "x", "sigma2_d")
  )
  expect_re_matches_hand(
    result,
    re_hand_dose_fit(ps_mod, outcome_mod, dat, "held")
  )
})

test_that("a fixed scale holds the residual variance at its value", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(
    dose ~ x + s(g, bs = "re"),
    data = dat,
    method = "REML",
    scale = 1
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)

  # The fit is at the root of the rows that remain.
  block <- ipw_continuous_model(ps_mod)$re
  expect_lt(block$move, 1e-4)
  expect_false("resid_var" %in% names(block$init))
  expect_equal(block$init[["re_var"]], 1 / ps_mod$sp[[1]], tolerance = 1e-10)

  result <- re_ipw(ps_mod, outcome_mod)
  expect_identical(result$random_intercept$residual_variance, 1)
  init <- re_hand_gam_init(ps_mod, outcome_mod, "REML")
  init$tau2 <- 1 / init$lambda
  hand <- re_hand_dose_stack(
    dose = dat$dose,
    X = stats::model.matrix(~x, dat),
    group = dat$g,
    y = dat$y,
    X_out = stats::model.matrix(~dose, dat),
    init = init,
    criterion = "REML",
    scale = 1
  )
  expect_re_matches_hand(result, hand)
})

test_that("the REML stack agrees with one seeded from lme4", {
  skip_if_not_installed("lme4")
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  lmer_mod <- lme4::lmer(dose ~ x + (1 | g), data = dat)
  components <- as.data.frame(lme4::VarCorr(lmer_mod))
  hand <- re_hand_dose_stack(
    dose = dat$dose,
    X = stats::model.matrix(~x, dat),
    group = dat$g,
    y = dat$y,
    X_out = stats::model.matrix(~dose, dat),
    init = list(
      beta = unname(lme4::fixef(lmer_mod)),
      tau2 = components$vcov[[1]],
      sigma2 = components$vcov[[2]],
      gamma = unname(stats::coef(outcome_mod))
    ),
    criterion = "REML"
  )
  expect_re_matches_hand(re_ipw(ps_mod, outcome_mod), hand, tolerance = 1e-4)
})

# ---- when the fit is at the optimum of its criterion --------------------------

test_that("a converged fit with large groups is accepted without a condition", {
  dat <- sim_re_dose(1, n_clusters = 10, sizes = 3000, tau = 0.5)
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  expect_no_condition(result <- ipw(ps_mod, outcome_mod))
  record <- result$random_intercept
  expect_true(is.na(record$held))
  expect_lt(abs(record$variance / record$variance_fit - 1), 0.02)
})

test_that("a variance at the boundary with small groups is held", {
  dat <- sim_re_dose(1, n_clusters = 20, sizes = 8, tau = 0)
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  expect_warning(
    result <- ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_boundary_warning"
  )
  expect_snapshot(invisible(ipw(ps_mod, outcome_mod)))
  record <- result$random_intercept
  expect_identical(record$held, "boundary")
  expect_true(is.na(record$std.error))

  # The held fit's weights are within rounding of those of the model without
  # the random intercept, so its standard error is close to that model's.
  # Over seeds 1, 2, 3, 4, and 6 of `sim_re_dose()`, all at the boundary, the
  # relative difference between the held stack and the model without the
  # random intercept was at most 3.8e-5.
  lm_mod <- lm(dose ~ x, data = dat)
  dat$w_lm <- wt_ate(lm_mod, stabilize = TRUE)
  lm_outcome <- lm(y ~ dose, data = dat, weights = w_lm)
  lm_result <- ipw(lm_mod, lm_outcome, .data = dat, .cluster = g)
  expect_equal(
    result$estimates$std.err,
    lm_result$estimates$std.err,
    tolerance = 2e-4
  )
  expect_re_matches_hand(
    result,
    re_hand_dose_fit(ps_mod, outcome_mod, dat, "held")
  )
})

test_that("a variance at the boundary with large groups is held", {
  dat <- sim_re_dose(1, n_clusters = 20, sizes = 2000, tau = 0)
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  expect_warning(
    result <- ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_boundary_warning"
  )
  expect_identical(result$random_intercept$held, "boundary")
})

test_that("a small variance in the interior is estimated", {
  dat <- sim_re_dose(3, n_clusters = 20, sizes = 10, tau = 0.15)
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  expect_no_warning(result <- re_ipw(ps_mod, outcome_mod))
  expect_true(is.na(result$random_intercept$held))
  expect_re_matches_hand(
    result,
    re_hand_dose_fit(ps_mod, outcome_mod, dat, "REML")
  )
})

test_that("a fit away from the optimum of its criterion is refused", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")

  # The fit made at three times the chosen smoothing parameter, read as
  # though REML had chosen it.
  displaced <- mgcv::gam(
    dose ~ x + s(g, bs = "re"),
    data = dat,
    method = "REML",
    sp = 3 * ps_mod$sp
  )
  displaced$smooth[[1]]$sp <- -1
  outcome_mod <- re_outcome_model(displaced, dat)

  err <- expect_re_refusal(
    ipw(displaced, outcome_mod),
    "propensity_ipw_re_score_error"
  )
  expect_match(conditionMessage(err), "residual standard deviations")
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(displaced, outcome_mod))
})

# ---- other fits ---------------------------------------------------------------

test_that("an additive dose model without a random effect keeps its route", {
  # The penalized route's standard errors are pinned in test-ipw-gam.R.
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(dose ~ s(x), data = dat, method = "REML")
  entry <- ipw_continuous_model(ps_mod)
  expect_identical(entry$kind, "gam")
  expect_null(entry$re)

  result <- ipw(ps_mod, re_outcome_model(ps_mod, dat))
  expect_false(inherits(result, "ipw_clustered"))
  expect_null(result$random_intercept)
})

# ---- the binomial random intercept --------------------------------------------

# A logistic propensity score model with one random intercept is stacked with
# the cluster as the unit: the score of each group's Laplace approximation to
# its marginal (ML) or restricted (REML) likelihood in the shared coefficients
# and the variance, with the predicted intercepts the modes of their groups at
# those parameters. Each test compares the package with
# `re_hand_binary_stack()`, which builds the same system one group at a time
# with no code in common.

# The reported difference of the counterfactual means and its standard error
# beside the hand-built stack's.
expect_re_binary_matches_hand <- function(result, hand, tolerance = 1e-6) {
  effect <- re_effect_row(result)
  expect_equal(effect$estimate, hand$effect, tolerance = tolerance)
  expect_equal(effect$std.err, hand$effect_se, tolerance = tolerance)
}

# A binomial gam with a random intercept on `g`, fit by `method`.
re_binary_gam <- function(dat, method = "REML", formula = z ~ x, ...) {
  mgcv::gam(
    stats::update(formula, . ~ . + s(g, bs = "re")),
    family = binomial(),
    data = dat,
    method = method,
    ...
  )
}

test_that("a binomial random intercept is stacked by cluster under ML and REML", {
  dat <- sim_re_clusters()

  # With mgcv's default tolerance the ML fit's variance is 4e-5 of itself from
  # the optimum of its criterion on these data, which moves the estimate by
  # 3e-6 of itself. The fits here are made to a tighter tolerance, so that the
  # comparison with the outcome model measures the stack.
  control <- mgcv::gam.control(newton = list(conv.tol = 1e-10))
  for (method in c("ML", "REML")) {
    ps_mod <- re_binary_gam(dat, method, control = control)
    outcome_mod <- re_outcome_model(ps_mod, dat)

    result <- re_ipw(ps_mod, outcome_mod)

    # The fit is at its criterion's optimum, so the stack's root is the
    # outcome model the caller fit.
    expect_equal(
      re_effect_row(result)$estimate,
      unname(stats::coef(outcome_mod)[["z"]]),
      tolerance = 1e-6,
      label = method
    )
    expect_re_binary_matches_hand(
      result,
      re_hand_binary_fit(ps_mod, outcome_mod, dat, criterion = method)
    )
    expect_s3_class(result, "ipw_clustered")
    expect_identical(result$n_clusters, 20L)
  }
})

test_that("the binomial cluster rows are the derivatives of mgcv's criterion", {
  # mgcv's REML and ML scores for a binomial fit are the Laplace
  # approximations, with the coefficients at the joint mode for the
  # smoothing parameter supplied. The summed variance row at that mode is
  # their derivative in the variance, read here by central differences of
  # fits made at variances around it.
  dat <- sim_re_clusters()
  X <- stats::model.matrix(~x, dat)
  group <- as.integer(dat$g)
  control <- mgcv::gam.control(epsilon = 1e-14)

  for (method in c("ML", "REML")) {
    reml <- identical(method, "REML")
    fit_at <- function(tau2) {
      re_binary_gam(dat, method, sp = 1 / tau2, control = control)
    }
    for (tau2 in c(0.3, 0.8)) {
      h <- 1e-4 * tau2
      numeric_row <- (fit_at(tau2 - h)$gcv.ubre - fit_at(tau2 + h)$gcv.ubre) /
        (2 * h)
      numeric_row <- as.double(numeric_row)

      fit <- fit_at(tau2)
      beta <- unname(stats::coef(fit)[1:2])
      stats <- ipw_re_binary_stats(X, dat$z, group)
      modes <- ipw_re_binary_modes(stats, beta, tau2)
      delta <- ipw_re_binary_delta(stats, beta, tau2, modes)
      rows <- ipw_re_binary_rows(stats, beta, tau2, delta, reml, modes)$rows
      summed <- unname(colSums(rows))

      label <- paste(method, tau2)
      expect_equal(summed[[3]], numeric_row, tolerance = 1e-6, label = label)
      # The rows of the shared coefficients and of the derivative of the
      # joint mode are at their roots at the fit.
      expect_lt(max(abs(summed[-3])), 1e-6)

      hand <- re_hand_binary_rows(
        beta,
        tau2,
        delta,
        X,
        dat$z,
        group,
        reml = reml
      )
      expect_equal(
        unname(colSums(hand$rows)),
        summed,
        tolerance = 1e-8,
        label = label
      )
    }
  }
})

test_that("the binomial cluster rows are seeded at the fit and settle there", {
  dat <- sim_re_clusters()

  for (method in c("REML", "ML")) {
    ps_mod <- re_binary_gam(dat, method)
    model <- ipw_binary_gam_model(ps_mod)
    expect_identical(model$kind, "gam_re")
    block <- model$re
    expect_identical(block$criterion, method)
    expect_true(is.na(block$held))
    expect_true(is.na(block$refusal))
    expect_lt(block$move, 1e-4)

    lambda <- ps_mod$sp[[1]] * ps_mod$smooth[[1]]$S[[1]][1, 1]
    expect_equal(block$init[["re_var"]], 1 / lambda, tolerance = 1e-12)
    expect_identical(
      names(block$init),
      c("(Intercept)", "x", "re_var", "delta_(Intercept)", "delta_x")
    )
  }
})

test_that("the binomial predicted intercepts in psi are the fit's at the seed", {
  # A fit to a tight tolerance, so that the rows at the seed are at their root
  # to within the precision the test asks of them.
  dat <- sim_re_clusters()
  ps_mod <- re_binary_gam(
    dat,
    "REML",
    control = mgcv::gam.control(newton = list(conv.tol = 1e-10))
  )
  dat$w <- wt_ate(ps_mod)
  outcome_mod <- lm(y ~ z, data = dat, weights = w)

  spec <- ipw_spec_binary(ps_mod, outcome_mod)
  layout <- ipw_theta_layout(spec)
  th_ps <- layout$init[layout$idx$ps]

  intercepts <- grepl("^s\\(g\\)", names(stats::coef(ps_mod)))
  expect_equal(
    spec$ps$re$modes(th_ps),
    unname(stats::coef(ps_mod)[intercepts]),
    tolerance = 1e-10
  )
  expect_equal(
    spec$ps$re$fitted(th_ps),
    as.double(stats::fitted(ps_mod)),
    tolerance = 1e-12
  )
  expect_equal(
    as.double(ipw_weights_at_init(spec, layout)),
    as.double(dat$w),
    tolerance = 1e-10
  )

  # The summed rows are zero at the seed.
  rows <- spec$ps$re$rows(th_ps)
  expect_identical(dim(rows), c(spec$ps$re$n_par, nrow(dat)))
  expect_lt(max(abs(rowSums(rows))), 1e-6)
})

test_that("the result reports the variance of the binomial random intercept", {
  # A fit to a tight tolerance, so that the variance at the stack's root is
  # the fit's to within the precision the test asks of it.
  dat <- sim_re_clusters()
  ps_mod <- re_binary_gam(
    dat,
    "REML",
    control = mgcv::gam.control(newton = list(conv.tol = 1e-10))
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)
  result <- re_ipw(ps_mod, outcome_mod)

  # The propensity score block names the shared coefficients and the
  # variance, and has no row for a predicted intercept or for the derivative
  # of the joint mode.
  expect_identical(
    rownames(stats::vcov(result$wt_mod)),
    c("(Intercept)", "x", "re_var")
  )

  record <- result$random_intercept
  expect_identical(record$group, "g")
  expect_identical(record$n_groups, 20L)
  expect_identical(record$criterion, "REML")
  expect_true(is.na(record$held))
  expect_null(record$residual_variance)
  lambda <- ps_mod$sp[[1]] * ps_mod$smooth[[1]]$S[[1]][1, 1]
  expect_equal(record$variance_fit, 1 / lambda, tolerance = 1e-12)
  expect_equal(record$variance, record$variance_fit, tolerance = 1e-6)
  expect_gt(record$std.error, 0)
  expect_equal(
    record$std.error,
    sqrt(stats::vcov(result$wt_mod)[["re_var", "re_var"]])
  )

  # The shrinkage share is averaged over units: the fraction of a group's
  # summed residual its predicted intercept keeps, tau2 W_j / (tau2 W_j + 1),
  # with W_j the group's summed binomial variance at the fit.
  e <- stats::fitted(ps_mod)
  W <- as.vector(tapply(e * (1 - e), dat$g, sum))[dat$g]
  tau2 <- record$variance
  expect_equal(record$share, mean(tau2 * W / (tau2 * W + 1)), tolerance = 1e-6)
})

test_that("binomial ATT, ATO, and .by fits match the hand-built stack", {
  dat <- sim_re_clusters()
  ps_mod <- re_binary_gam(dat, "REML")

  dat$w_att <- wt_att(ps_mod)
  att_outcome <- lm(y ~ z, data = dat, weights = w_att)
  expect_re_binary_matches_hand(
    re_ipw(ps_mod, att_outcome),
    re_hand_binary_fit(ps_mod, att_outcome, dat, estimand = "att")
  )

  dat$w_ato <- wt_ato(ps_mod)
  ato_outcome <- lm(y ~ z, data = dat, weights = w_ato)
  expect_re_binary_matches_hand(
    re_ipw(ps_mod, ato_outcome),
    re_hand_binary_fit(ps_mod, ato_outcome, dat, estimand = "ato")
  )

  # Three strata of `h` add a mean per exposure level, a contrast, and the
  # differences of the contrasts from the reference stratum's: 11 parameters
  # that enter the count of the CR1 factor.
  dat$w <- wt_ate(ps_mod)
  by_outcome <- lm(y ~ z * h, data = dat, weights = w)
  by_result <- re_ipw(ps_mod, by_outcome, .data = dat, .by = h)
  expect_re_binary_matches_hand(
    by_result,
    re_hand_binary_fit(ps_mod, by_outcome, dat, extra = 11)
  )
})

test_that("a group in which every unit is treated is stacked", {
  dat <- sim_re_clusters()
  dat$z[dat$g == "1"] <- 1
  ps_mod <- re_binary_gam(dat, "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  result <- re_ipw(ps_mod, outcome_mod)
  expect_true(all(is.finite(result$estimates$std.err)))
  expect_re_binary_matches_hand(
    result,
    re_hand_binary_fit(ps_mod, outcome_mod, dat, criterion = "REML")
  )
})

# Ten groups of 500 with an intercept of standard deviation 2 and a low
# intercept in the exposure's linear predictor, and one group with 498 of its
# 500 units treated, with the logistic fit, the statistics of its groups, its
# shared coefficients, variance, and predicted intercepts.
re_nearly_treated <- function(seed) {
  dat <- sim_re_binary(
    seed,
    n_clusters = 10,
    sizes = 500,
    tau = 2,
    intercept = -3
  )
  in_first <- which(dat$g == "1")
  dat$z[in_first] <- 1
  dat$z[in_first[1:2]] <- 0
  ps_mod <- re_binary_gam(dat, "REML")

  coefs <- stats::coef(ps_mod)
  intercepts <- grepl("^s\\(g\\)", names(coefs))
  list(
    stats = ipw_re_binary_stats(
      stats::model.matrix(~x, dat),
      dat$z,
      as.integer(dat$g),
      levels = levels(dat$g),
      group_name = "g"
    ),
    beta = unname(coefs[!intercepts]),
    tau2 = 1 / (ps_mod$sp[[1]] * ps_mod$smooth[[1]]$S[[1]][1, 1]),
    modes = unname(coefs[intercepts])
  )
}

test_that("the predicted intercepts of large groups nearly all treated are found", {
  # The shared coefficients put the probabilities of the nearly treated group
  # low, so a Newton step from zero on that group passes its mode, and without
  # the halving the steps after it do not converge.
  fit <- re_nearly_treated(3328)
  stats <- fit$stats
  beta <- fit$beta
  tau2 <- fit$tau2

  from_zero <- ipw_re_binary_modes(stats, beta, tau2)
  from_fit <- ipw_re_binary_modes(stats, beta, tau2, fit$modes)
  expect_equal(from_zero, fit$modes, tolerance = 1e-10)
  expect_equal(from_fit, fit$modes, tolerance = 1e-10)

  expect_re_refusal(
    ipw_re_binary_modes(stats, beta, tau2, iterations = 3),
    "propensity_ipw_re_mode_error"
  )
  expect_snapshot(
    error = TRUE,
    cnd_class = TRUE,
    ipw_re_binary_modes(stats, beta, tau2, iterations = 3)
  )
})

test_that("the search converges after a step to probabilities that round to 1", {
  # From zero, the first step on the nearly treated group takes its linear
  # predictor past 37, where its probabilities round to 1, and the step back
  # is judged from the probabilities of not being treated.
  fit <- re_nearly_treated(3322)
  expect_equal(
    ipw_re_binary_modes(fit$stats, fit$beta, fit$tau2),
    fit$modes,
    tolerance = 1e-10
  )

  # Starts far on either side of every mode.
  fit <- re_nearly_treated(3328)
  for (start in c(-40, 40)) {
    expect_equal(
      ipw_re_binary_modes(fit$stats, fit$beta, fit$tau2, rep(start, 10)),
      fit$modes,
      tolerance = 1e-10
    )
  }
})

test_that("a value that is not finite in the search for the predicted intercepts is an error", {
  fit <- re_nearly_treated(3328)
  huge <- .Machine$double.xmax

  expect_re_refusal(
    ipw_re_binary_modes(fit$stats, fit$beta, huge),
    "propensity_ipw_re_mode_error"
  )
  expect_snapshot(
    error = TRUE,
    cnd_class = TRUE,
    ipw_re_binary_modes(fit$stats, fit$beta, huge)
  )
})

test_that("a failed search for the predicted intercepts at the fit is an error", {
  # With one step allowed, the search at the fit's own variance does not
  # finish, which is an error of its own and not a fit away from its optimum.
  dat <- sim_re_clusters()
  ps_mod <- re_binary_gam(dat, "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  local_mocked_bindings(ipw_re_mode_iterations = 1L)
  expect_re_refusal(
    ipw(ps_mod, outcome_mod),
    "propensity_ipw_re_mode_error"
  )
})

test_that("a binomial model with no shared column is stacked", {
  dat <- sim_re_binary(
    3325,
    n_clusters = 24,
    sizes = c(6, 8, 10, 12),
    intercept = 0
  )
  control <- mgcv::gam.control(newton = list(conv.tol = 1e-10))
  for (method in c("ML", "REML")) {
    ps_mod <- re_binary_gam(dat, method, formula = z ~ 0, control = control)
    outcome_mod <- re_outcome_model(ps_mod, dat)

    result <- re_ipw(ps_mod, outcome_mod)
    expect_identical(rownames(stats::vcov(result$wt_mod)), "re_var")
    expect_equal(
      re_effect_row(result)$estimate,
      unname(stats::coef(outcome_mod)[["z"]]),
      tolerance = 1e-6
    )
    expect_re_binary_matches_hand(
      result,
      re_hand_binary_fit(
        ps_mod,
        outcome_mod,
        dat,
        criterion = method,
        covariates = ~0
      )
    )
  }
})

test_that("a binomial .cluster coarser than the groups sums their scores", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(
    z ~ x + s(ward, bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML"
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)

  result <- re_ipw(ps_mod, outcome_mod, .data = dat, .cluster = g)
  expect_identical(result$n_clusters, 20L)
  expect_identical(result$random_intercept$n_groups, 40L)
  expect_re_binary_matches_hand(
    result,
    re_hand_binary_fit(
      ps_mod,
      outcome_mod,
      dat,
      criterion = "REML",
      group = dat$ward,
      cluster = dat$g
    )
  )
})

test_that("the robust diagnostic of a binomial random intercept is clustered", {
  dat <- sim_re_clusters()
  ps_mod <- re_binary_gam(dat, "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  robust <- re_ipw(ps_mod, outcome_mod, se_method = "robust")
  expect_s3_class(robust, "ipw_clustered")
  expect_identical(robust$n_clusters, 20L)
  expect_equal(
    robust$estimates,
    re_ipw(
      ps_mod,
      outcome_mod,
      se_method = "robust",
      .data = dat,
      .cluster = g
    )$estimates
  )

  expect_re_refusal(
    ipw(ps_mod, outcome_mod, se_method = "linearization"),
    "propensity_ipw_se_method_unavailable_error"
  )
})

test_that("the binomial ML stack agrees with one seeded from lme4", {
  skip_if_not_installed("lme4")
  dat <- sim_re_clusters()
  ps_mod <- re_binary_gam(dat, "ML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  # `nAGQ = 0` fits the same Laplace system with the fixed effects in the
  # penalized iterations, which leaves it off mgcv's optimum by the tolerance
  # of each fit's iterations.
  glmer_mod <- lme4::glmer(
    z ~ x + (1 | g),
    data = dat,
    family = binomial(),
    nAGQ = 0
  )
  hand <- re_hand_binary_stack(
    z = dat$z,
    X = stats::model.matrix(~x, dat),
    group = dat$g,
    y = dat$y,
    init = list(
      beta = unname(lme4::fixef(glmer_mod)),
      tau2 = as.data.frame(lme4::VarCorr(glmer_mod))$vcov[[1]],
      b = unname(lme4::ranef(glmer_mod)$g[[1]]),
      gamma = unname(stats::coef(outcome_mod))
    ),
    criterion = "ML"
  )
  expect_re_binary_matches_hand(
    re_ipw(ps_mod, outcome_mod),
    hand,
    tolerance = 1e-4
  )
})

test_that("a supplied smoothing parameter holds the binomial variance", {
  dat <- sim_re_clusters()
  ps_mod <- re_binary_gam(dat, "REML", sp = 2)
  outcome_mod <- re_outcome_model(ps_mod, dat)

  # The variance is held, but the intercepts are shrunk all the same, so the
  # shrinkage warning is the one condition raised.
  caught <- re_caught_warnings(ipw(ps_mod, outcome_mod))
  expect_identical(caught$classes, "propensity_ipw_re_shrinkage_warning")
  result <- caught$value

  record <- result$random_intercept
  expect_identical(record$held, "fixed")
  expect_true(is.na(record$std.error))
  expect_equal(record$variance, 1 / 2, tolerance = 1e-12)
  expect_identical(
    rownames(stats::vcov(result$wt_mod)),
    c("(Intercept)", "x")
  )
  expect_re_binary_matches_hand(
    result,
    re_hand_binary_fit(ps_mod, outcome_mod, dat, criterion = "held")
  )
})

test_that("unbalanced binomial groups and a group of one unit are stacked", {
  dat <- sim_re_binary(3321, n_clusters = 18, sizes = c(1, 3, 9, 20, 6, 14))
  ps_mod <- re_binary_gam(dat, "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  result <- re_ipw(ps_mod, outcome_mod)
  expect_identical(result$n_clusters, 18L)
  expect_re_binary_matches_hand(
    result,
    re_hand_binary_fit(ps_mod, outcome_mod, dat, criterion = "REML")
  )
})

test_that("the order of the rows does not change the binomial result", {
  dat <- sim_re_clusters()
  ps_mod <- re_binary_gam(dat, "REML")
  result <- re_ipw(ps_mod, re_outcome_model(ps_mod, dat))

  shuffled <- dat[withr::with_seed(3322, sample(nrow(dat))), ]
  ps_shuffled <- re_binary_gam(shuffled, "REML")
  result_shuffled <- re_ipw(
    ps_shuffled,
    re_outcome_model(ps_shuffled, shuffled)
  )

  expect_equal(result_shuffled$estimates, result$estimates, tolerance = 1e-6)
  expect_equal(
    result_shuffled$random_intercept$variance,
    result$random_intercept$variance,
    tolerance = 1e-6
  )
})

test_that("an offset in the binomial model is added to its linear predictor", {
  dat <- sim_re_clusters()
  dat$off <- 0.2 * dat$x^2
  ps_mod <- mgcv::gam(
    z ~ x + s(g, bs = "re") + offset(off),
    family = binomial(),
    data = dat,
    method = "REML"
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)

  hand <- re_hand_binary_fit(
    ps_mod,
    outcome_mod,
    dat,
    criterion = "REML",
    offset = dat$off
  )
  expect_re_binary_matches_hand(re_ipw(ps_mod, outcome_mod), hand)
  expect_re_binary_matches_hand(re_ipw(ps_mod, outcome_mod, .data = dat), hand)
})

test_that("an aliased column of a binomial shared design is left out", {
  # A binomial fit has a known scale, so neither ML nor the REML of `gam()`
  # has a term for the aliased columns: the rows of the identified columns
  # are at their root at the fit.
  dat <- sim_re_clusters()
  withr::with_seed(3, {
    dat$f1 <- factor(sample(c("a", "b", "c"), nrow(dat), replace = TRUE))
    dat$f2 <- factor(sample(c("u", "v"), nrow(dat), replace = TRUE))
  })
  dat$f2[dat$f1 == "c"] <- "u"
  dat$x2 <- 2 * dat$x

  # Fits to a tight tolerance, so that the comparison with the outcome model
  # measures the stack.
  control <- mgcv::gam.control(newton = list(conv.tol = 1e-10))
  for (method in c("ML", "REML")) {
    ps_mod <- re_binary_gam(
      dat,
      method,
      formula = z ~ x + x2 + f1 * f2,
      control = control
    )
    coefs <- stats::coef(ps_mod)
    intercepts <- grepl("^s\\(g\\)", names(coefs))
    aliased <- names(coefs)[!intercepts & coefs == 0]
    expect_length(aliased, 2)
    shared <- setdiff(names(coefs)[!intercepts], aliased)

    block <- ipw_binary_gam_model(ps_mod)$re
    expect_true(is.na(block$refusal))
    expect_lt(block$move, 1e-4)

    outcome_mod <- re_outcome_model(ps_mod, dat)
    result <- re_ipw(ps_mod, outcome_mod)
    expect_identical(
      rownames(stats::vcov(result$wt_mod)),
      c(shared, "re_var")
    )
    expect_equal(
      re_effect_row(result)$estimate,
      unname(stats::coef(outcome_mod)[["z"]]),
      tolerance = 1e-6
    )
  }
})

test_that("binomial fits with too few groups or dependent columns are refused", {
  one <- sim_re_binary(3323, n_clusters = 1, sizes = 80)
  one$g <- factor(one$g, levels = c("1", "2"))
  one_mod <- re_binary_gam(one, "REML", drop.unused.levels = FALSE)
  one_outcome <- re_outcome_model(one_mod, one)
  expect_re_refusal(
    ipw(one_mod, one_outcome),
    "propensity_ipw_re_groups_error"
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(one_mod, one_outcome))

  dat <- sim_re_clusters()
  dat$x3 <- dat$x + 1e-7 * withr::with_seed(4, stats::rnorm(nrow(dat)))
  near_mod <- re_binary_gam(dat, "REML", formula = z ~ x + x3)
  expect_true(all(stats::coef(near_mod)[c("x", "x3")] != 0))
  expect_error(
    ipw(near_mod, re_outcome_model(near_mod, dat)),
    class = "propensity_ipw_rank_error"
  )

  # A year with two waves is close to a multiple of the intercept.
  dat$wave <- 2019 + withr::with_seed(12, stats::rbinom(nrow(dat), 1, 0.15))
  wave_mod <- re_binary_gam(dat, "REML", formula = z ~ x + wave)
  expect_error(
    ipw(wave_mod, re_outcome_model(wave_mod, dat)),
    class = "propensity_ipw_rank_error"
  )
})

test_that("a binomial fit with large groups is accepted without a condition", {
  dat <- sim_re_binary(3324, n_clusters = 10, sizes = 2000, tau = 0.5)
  ps_mod <- re_binary_gam(dat, "ML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  expect_no_condition(result <- ipw(ps_mod, outcome_mod))
  record <- result$random_intercept
  expect_true(is.na(record$held))
  expect_lt(abs(record$variance / record$variance_fit - 1), 0.02)
})

test_that("a binomial variance at the boundary is held", {
  dat <- sim_re_binary(1, n_clusters = 20, sizes = 8, tau = 0)
  ps_mod <- re_binary_gam(dat, "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  expect_warning(
    result <- ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_boundary_warning"
  )
  record <- result$random_intercept
  expect_identical(record$held, "boundary")
  expect_true(is.na(record$std.error))
  expect_identical(
    rownames(stats::vcov(result$wt_mod)),
    c("(Intercept)", "x")
  )

  # The held fit's weights are within rounding of those of the model without
  # the random intercept, so its standard error is close to that model's.
  # Over seeds 1, 4, 5, 6, and 7 of `sim_re_binary()`, all at the boundary,
  # the relative difference between the held stack and the model without the
  # random intercept was at most 7.1e-6.
  glm_mod <- glm(z ~ x, data = dat, family = binomial())
  dat$w_glm <- wt_ate(glm_mod)
  glm_outcome <- lm(y ~ z, data = dat, weights = w_glm)
  glm_result <- ipw(glm_mod, glm_outcome, .data = dat, .cluster = g)
  expect_equal(
    re_effect_row(result)$std.err,
    re_effect_row(glm_result)$std.err,
    tolerance = 5e-5
  )
  expect_re_binary_matches_hand(
    result,
    re_hand_binary_fit(ps_mod, outcome_mod, dat, criterion = "held")
  )
})

test_that("a binomial fit away from the optimum of its criterion is refused", {
  dat <- sim_re_clusters()
  ps_mod <- re_binary_gam(dat, "REML")

  # The fit made at three times the chosen smoothing parameter, read as
  # though REML had chosen it.
  displaced <- re_binary_gam(dat, "REML", sp = 3 * ps_mod$sp)
  displaced$smooth[[1]]$sp <- -1
  outcome_mod <- re_outcome_model(displaced, dat)

  err <- expect_re_refusal(
    ipw(displaced, outcome_mod),
    "propensity_ipw_re_score_error"
  )
  expect_match(conditionMessage(err), "on the logit scale")
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(displaced, outcome_mod))
})

test_that("ipw() stacks binomial fits with blocks and a default fit of one intercept", {
  dat <- sim_re_clusters()
  fits <- list(
    default = re_binary_gam(dat, "GCV.Cp"),
    slope_and_smooth = mgcv::gam(
      z ~ s(x) + s(g, bs = "re") + s(g, x, bs = "re"),
      family = binomial(),
      data = dat,
      method = "REML"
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
    )
  )
  # A default fit of one random intercept is stacked in its smoothing
  # parameter, chosen by UBRE.
  model <- ipw_binary_gam_model(fits$default)
  expect_identical(model$kind, "gam_re")
  expect_identical(model$re$criterion, "UBRE")
  expect_false(identical(model$re$route, "local"))
  for (name in setdiff(names(fits), "default")) {
    model <- ipw_binary_gam_model(fits[[name]])
    expect_identical(model$kind, "gam_re", label = name)
    expect_identical(model$re$route, "local", label = name)
  }
})

# ---- other smooths beside the random intercept -------------------------------

# A random intercept beside other penalized smooths is stacked as the random
# intercept alone is, with the coefficients of the other smooths among the
# shared ones and their smoothing parameters held at the fit's. The penalty of
# those coefficients is subtracted from the criterion, and its log-determinant
# is taken with the penalty added. The terms of the rows that come from the
# penalty belong to no group and are spread evenly over the units. The tests
# compare the package with `re_hand_dose_stack()` and `re_hand_binary_stack()`
# given the penalty.

# A fit to a tight tolerance, so that the rows at the seed are at their root
# to within the precision the tests ask of them.
re_smooth_control <- function() {
  mgcv::gam.control(newton = list(conv.tol = 1e-10))
}

# A gaussian or binomial gam with `s(x2)` and a random intercept on `g`.
re_smooth_gam <- function(
  dat,
  method = "REML",
  formula = dose ~ x,
  control = re_smooth_control(),
  ...
) {
  mgcv::gam(
    stats::update(formula, . ~ . + s(x2) + s(g, bs = "re")),
    data = dat,
    method = method,
    control = control,
    ...
  )
}

re_smooth_binary <- function(dat, method = "REML", formula = z ~ x, ...) {
  re_smooth_gam(dat, method, formula, family = binomial(), ...)
}

test_that("a dose model with a smooth beside the random intercept is stacked", {
  dat <- sim_re_smooth()
  n <- nrow(dat)
  fits <- list(
    REML = re_smooth_gam(dat, "REML"),
    ML = re_smooth_gam(dat, "ML"),
    fREML = mgcv::bam(
      dose ~ x + s(x2) + s(g, bs = "re"),
      data = dat,
      control = re_smooth_control()
    )
  )
  for (name in names(fits)) {
    ps_mod <- fits[[name]]
    criterion <- if (identical(name, "ML")) "ML" else "REML"
    block <- ipw_continuous_model(ps_mod)$re
    expect_identical(ipw_continuous_model(ps_mod)$kind, "gam_re", label = name)
    expect_identical(block$criterion, criterion, label = name)
    expect_true(is.na(block$held), label = name)
    expect_lt(block$move, 1e-4, label = name)
    # A thin plate spline of ten basis functions has nine columns after one
    # is removed by the sum-to-zero constraint, and the linear one of them is
    # unpenalized.
    expect_identical(block$penalty$rank, 8L, label = name)
    if (identical(criterion, "REML")) {
      expect_equal(
        block$init[["resid_var"]],
        ps_mod$sig2,
        tolerance = 1e-8,
        label = name
      )
    }

    outcome_mod <- re_outcome_model(ps_mod, dat)
    result <- re_ipw(ps_mod, outcome_mod)
    expect_equal(
      result$estimates$estimate[[1]],
      unname(stats::coef(outcome_mod)[["dose"]]),
      tolerance = 1e-6,
      label = name
    )
    expect_re_matches_hand(
      result,
      re_hand_smooth_dose_fit(ps_mod, outcome_mod, dat, criterion)
    )
    smooth_names <- grep("^s\\(x2\\)", names(stats::coef(ps_mod)), value = TRUE)
    expect_identical(
      rownames(stats::vcov(result$wt_mod)),
      c("(Intercept)", "x", smooth_names, "re_var", "resid_var", "sigma2_d"),
      label = name
    )

    # The summed rows are zero at the seed.
    spec <- ipw_spec_continuous(ps_mod, outcome_mod)
    layout <- ipw_theta_layout(spec)
    rows <- spec$ps$re$rows(layout$init[layout$idx$ps])
    expect_identical(dim(rows), c(length(block$init), n), label = name)
    expect_lt(max(abs(rowSums(rows))), 1e-6, label = name)
  }
})

test_that("the dose rows beside a smooth are the derivatives of mgcv's criterion", {
  # With the scale and every smoothing parameter supplied, mgcv's REML and ML
  # scores are the criterion at those variances, the smoothing parameter of
  # `s(x2)` held, and its coefficients at their penalized estimates. The
  # summed variance rows there are its derivatives in the two variances,
  # read here by central differences of fits made around them.
  dat <- sim_re_smooth()
  group <- as.integer(dat$g)

  for (method in c("REML", "ML")) {
    ps_mod <- re_smooth_gam(dat, method)
    block <- ipw_continuous_model(ps_mod)$re
    pieces <- re_hand_gam_pieces(ps_mod)
    X <- unname(pieces$X)
    sp_smooth <- ps_mod$sp[[1]]
    fit_at <- function(tau2, sigma2) {
      re_smooth_gam(
        dat,
        method,
        sp = c(sp_smooth, sigma2 / tau2),
        scale = sigma2
      )
    }
    score_at <- function(tau2, sigma2) -fit_at(tau2, sigma2)$gcv.ubre
    tau2_fit <- block$init[["re_var"]]
    sigma2_fit <- block$init[["resid_var"]]

    for (at in list(c(0.7, 1.2), c(1.3, 0.9))) {
      tau2 <- at[[1]] * tau2_fit
      sigma2 <- at[[2]] * sigma2_fit
      h_tau2 <- 1e-5 * tau2
      h_sigma2 <- 1e-5 * sigma2
      numeric_rows <- c(
        score_at(tau2 + h_tau2, sigma2) - score_at(tau2 - h_tau2, sigma2),
        score_at(tau2, sigma2 + h_sigma2) - score_at(tau2, sigma2 - h_sigma2)
      ) /
        (2 * c(h_tau2, h_sigma2))

      fit <- fit_at(tau2, sigma2)
      beta <- unname(stats::coef(fit)[-pieces$cols])
      stats <- ipw_re_gaussian_stats(X, dat$dose, group, 0L, block$penalty)
      rows <- ipw_re_gaussian_scores(stats, beta, tau2, sigma2, method)$rows
      summed <- unname(colSums(rows))
      p <- ncol(X)

      label <- paste(method, at[[1]], at[[2]])
      expect_equal(
        summed[p + 1:2],
        unname(numeric_rows),
        tolerance = 1e-6,
        label = label
      )
      # The rows of the shared coefficients are at their roots at the fit.
      expect_lt(max(abs(summed[seq_len(p)])), 1e-6)
    }
  }
})

test_that("a binomial model with a smooth beside the random intercept is stacked", {
  dat <- sim_re_smooth()
  n <- nrow(dat)
  for (method in c("REML", "ML")) {
    ps_mod <- re_smooth_binary(dat, method)
    model <- ipw_binary_gam_model(ps_mod)
    block <- model$re
    expect_identical(model$kind, "gam_re", label = method)
    expect_identical(block$criterion, method, label = method)
    expect_true(is.na(block$held), label = method)
    expect_true(is.na(block$refusal), label = method)
    expect_lt(block$move, 1e-4, label = method)
    expect_identical(block$penalty$rank, 8L, label = method)

    outcome_mod <- re_outcome_model(ps_mod, dat)
    result <- re_ipw(ps_mod, outcome_mod)
    expect_equal(
      re_effect_row(result)$estimate,
      unname(stats::coef(outcome_mod)[["z"]]),
      tolerance = 1e-6,
      label = method
    )
    expect_re_binary_matches_hand(
      result,
      re_hand_smooth_binary_fit(ps_mod, outcome_mod, dat, method)
    )
    smooth_names <- grep("^s\\(x2\\)", names(stats::coef(ps_mod)), value = TRUE)
    expect_identical(
      rownames(stats::vcov(result$wt_mod)),
      c("(Intercept)", "x", smooth_names, "re_var"),
      label = method
    )

    spec <- ipw_spec_binary(ps_mod, outcome_mod)
    layout <- ipw_theta_layout(spec)
    rows <- spec$ps$re$rows(layout$init[layout$idx$ps])
    expect_identical(dim(rows), c(spec$ps$re$n_par, n), label = method)
    expect_lt(max(abs(rowSums(rows))), 1e-6, label = method)
  }
})

test_that("the binomial rows beside a smooth are the derivatives of mgcv's criterion", {
  # As for the dose, at the joint mode for the smoothing parameters supplied,
  # with that of `s(x2)` held at the fit's.
  dat <- sim_re_smooth()
  group <- as.integer(dat$g)

  for (method in c("REML", "ML")) {
    reml <- identical(method, "REML")
    ps_mod <- re_smooth_binary(dat, method)
    block <- ipw_binary_gam_model(ps_mod)$re
    pieces <- re_hand_gam_pieces(ps_mod)
    X <- unname(pieces$X)
    p <- ncol(X)
    sp_smooth <- ps_mod$sp[[1]]
    scale_re <- ps_mod$smooth[[2]]$S[[1]][1, 1]
    fit_at <- function(tau2) {
      re_smooth_binary(
        dat,
        method,
        sp = c(sp_smooth, 1 / (tau2 * scale_re)),
        control = mgcv::gam.control(epsilon = 1e-14)
      )
    }
    for (at in c(0.7, 1.3)) {
      tau2 <- at * block$init[["re_var"]]
      h <- 1e-4 * tau2
      numeric_row <- (fit_at(tau2 - h)$gcv.ubre - fit_at(tau2 + h)$gcv.ubre) /
        (2 * h)
      numeric_row <- as.double(numeric_row)

      fit <- fit_at(tau2)
      beta <- unname(stats::coef(fit)[-pieces$cols])
      stats <- ipw_re_binary_stats(X, dat$z, group, penalty = block$penalty)
      modes <- ipw_re_binary_modes(stats, beta, tau2)
      delta <- ipw_re_binary_delta(stats, beta, tau2, modes)
      rows <- ipw_re_binary_rows(stats, beta, tau2, delta, reml, modes)$rows
      summed <- unname(colSums(rows))

      label <- paste(method, at)
      expect_equal(
        summed[[p + 1]],
        numeric_row,
        tolerance = 1e-6,
        label = label
      )
      expect_lt(max(abs(summed[-(p + 1)])), 1e-6)

      hand <- re_hand_binary_rows(
        beta,
        tau2,
        delta,
        X,
        dat$z,
        group,
        reml = reml,
        penalty = unname(pieces$S)
      )
      expect_equal(
        unname(colSums(hand$rows)),
        summed,
        tolerance = 1e-8,
        label = label
      )
    }
  }
})

test_that("ipw() gives the same estimate on the stacked route beside a smooth as on the penalized route", {
  # On both routes the coefficients are the roots of the fit's own equations,
  # so the estimates agree. The standard errors are not the same, even with
  # every smoothing parameter supplied: on the penalized route the penalty of
  # the random intercept is spread evenly over the units and each predicted
  # intercept is counted as a parameter in the CR1 factor, while in the stack
  # the intercepts are profiled out.
  dat <- sim_re_smooth()
  penalized <- function(ps_mod, outcome_mod) {
    testthat::with_mocked_bindings(
      re_ipw(ps_mod, outcome_mod),
      ipw_re_route = function(ps_mod, re) NULL
    )
  }

  fits <- list(gaussian = re_smooth_gam(dat), binomial = re_smooth_binary(dat))
  for (family in names(fits)) {
    ps_mod <- fits[[family]]
    outcome_mod <- re_outcome_model(ps_mod, dat)
    reported <- function(result) {
      if (identical(family, "gaussian")) {
        result$estimates[1, ]
      } else {
        re_effect_row(result)
      }
    }
    stacked <- re_ipw(ps_mod, outcome_mod)
    route <- penalized(ps_mod, outcome_mod)
    expect_false(is.null(stacked$random_intercept), label = family)
    expect_null(route$random_intercept, label = family)
    expect_equal(
      reported(stacked)$estimate,
      reported(route)$estimate,
      tolerance = 1e-6,
      label = family
    )
  }

  # With every smoothing parameter supplied, the stack holds the variance and
  # stacks the rows of the shared coefficients alone.
  fit <- re_smooth_gam(dat)
  held <- re_smooth_gam(dat, sp = fit$sp)
  held_outcome <- re_outcome_model(held, dat)
  expect_identical(ipw_continuous_model(held)$re$held, "fixed")
  held_result <- re_ipw(held, held_outcome)
  expect_re_matches_hand(
    held_result,
    re_hand_smooth_dose_fit(held, held_outcome, dat, "held")
  )

  binary_fit <- re_smooth_binary(dat)
  binary_held <- re_smooth_binary(
    dat,
    sp = binary_fit$sp,
    control = mgcv::gam.control(epsilon = 1e-13)
  )
  binary_outcome <- re_outcome_model(binary_held, dat)
  expect_identical(ipw_binary_gam_model(binary_held)$re$held, "fixed")
  binary_result <- re_ipw(binary_held, binary_outcome)
  expect_re_binary_matches_hand(
    binary_result,
    re_hand_smooth_binary_fit(binary_held, binary_outcome, dat, "held")
  )

  # The held stack is the same as one in which every coefficient, the
  # predicted intercepts included, is a parameter, the penalty of the random
  # intercept is kept in its own group's rows, and the intercepts are left
  # out of the CR1 count. On these data the relative difference in the
  # standard error was 7.4e-8 for the dose and 2.3e-8 for the binary
  # exposure. Over seeds 3311 to 3313, 41, and 42 of `sim_re_smooth()` it was
  # at most 1.0e-6, on seed 3313 for the dose.
  unprofiled <- re_hand_unprofiled_stack(held, dat)
  expect_equal(
    held_result$estimates$estimate[[1]],
    unprofiled$estimate,
    tolerance = 1e-8
  )
  expect_equal(
    held_result$estimates$std.err[[1]],
    unprofiled$std.err,
    tolerance = 1e-6
  )
  binary_unprofiled <- re_hand_unprofiled_stack(binary_held, dat)
  expect_equal(
    re_effect_row(binary_result)$estimate,
    binary_unprofiled$estimate,
    tolerance = 1e-8
  )
  expect_equal(
    re_effect_row(binary_result)$std.err,
    binary_unprofiled$std.err,
    tolerance = 1e-6
  )
})

test_that("a smooth column aliased with a shared one is left out of the stack", {
  # The linear column of `s(x)` is `x`, so the fit holds it at zero and the
  # stack drops it. The REML of `gam()` counts the column; ML does not.
  dat <- sim_re_clusters()
  for (method in c("REML", "ML")) {
    ps_mod <- mgcv::gam(
      dose ~ x + s(x, k = 5) + s(g, bs = "re"),
      data = dat,
      method = method,
      control = re_smooth_control()
    )
    coefs <- stats::coef(ps_mod)
    intercepts <- grepl("^s\\(g\\)", names(coefs))
    held_zero <- names(coefs)[!intercepts & abs(coefs) < 1e-12]
    expect_length(held_zero, 1)
    shared <- setdiff(names(coefs)[!intercepts], held_zero)
    aliased <- if (identical(method, "REML")) 1 else 0

    block <- ipw_continuous_model(ps_mod)$re
    expect_true(is.na(block$refusal), label = method)
    expect_identical(block$aliased, as.integer(aliased), label = method)
    expect_lt(block$move, 1e-4, label = method)

    outcome_mod <- re_outcome_model(ps_mod, dat)
    result <- re_ipw(ps_mod, outcome_mod)
    expect_identical(
      rownames(stats::vcov(result$wt_mod)),
      c(shared, "re_var", "resid_var", "sigma2_d")
    )
    expect_equal(
      result$estimates$estimate[[1]],
      unname(stats::coef(outcome_mod)[["dose"]]),
      tolerance = 1e-6
    )
    expect_re_matches_hand(
      result,
      re_hand_smooth_dose_fit(
        ps_mod,
        outcome_mod,
        dat,
        method,
        shared = shared,
        aliased = aliased
      )
    )
  }
})

test_that("a smooth with columns identified only by its penalty is stacked", {
  # A P-spline of fifteen columns on nine distinct values has a design of
  # lower rank than its number of columns, and the rest are identified by its
  # penalty, as in the fit.
  dat <- sim_re_smooth()
  dat$x5 <- round(dat$x2 * 2) / 2
  expect_warning(
    ps_mod <- mgcv::gam(
      dose ~ x + s(x5, bs = "ps", k = 15) + s(g, bs = "re"),
      data = dat,
      method = "REML"
    ),
    "basis dimension is larger than number of unique covariates"
  )
  block <- ipw_continuous_model(ps_mod)$re
  expect_true(is.na(block$refusal))
  expect_lt(block$move, 1e-6)

  outcome_mod <- re_outcome_model(ps_mod, dat)
  result <- re_ipw(ps_mod, outcome_mod)
  expect_equal(
    result$estimates$estimate[[1]],
    unname(stats::coef(outcome_mod)[["dose"]]),
    tolerance = 1e-6
  )
  expect_re_matches_hand(
    result,
    re_hand_smooth_dose_fit(ps_mod, outcome_mod, dat, "REML")
  )
})

test_that("a shared column dependent on the others beside a smooth is refused", {
  dat <- sim_re_smooth()
  dat$x3 <- dat$x + 1e-7 * withr::with_seed(4, stats::rnorm(nrow(dat)))
  ps_mod <- re_smooth_gam(dat, formula = dose ~ x + x3)
  expect_true(all(stats::coef(ps_mod)[c("x", "x3")] != 0))
  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_error(ipw(ps_mod, outcome_mod), class = "propensity_ipw_rank_error")
})

test_that("a shared design close to a dependent one beside a smooth is refused", {
  dat <- re_scaled_data()
  dat$x2 <- withr::with_seed(13, stats::runif(nrow(dat), -2, 2))
  ps_mod <- re_smooth_gam(dat, formula = dose ~ x + year + I(year^2))
  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_error(ipw(ps_mod, outcome_mod), class = "propensity_ipw_rank_error")
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(ps_mod, outcome_mod))
})

test_that("a smooth with a very large smoothing parameter beside the random intercept is refused", {
  # For a cubic regression spline, the conditioning of the cross-product with
  # the penalty added falls in proportion to the smoothing parameter, which
  # is very large for a smooth estimated as nearly a straight line. The
  # columns alone are far from dependent.
  dat <- sim_re_smooth()
  ps_mod <- mgcv::gam(
    dose ~ x + s(x2, bs = "cr") + s(g, bs = "re"),
    data = dat,
    method = "REML",
    sp = c(1e10, -1)
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)
  err <- expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_rank_error"
  )
  expect_match(
    cli::ansi_strip(conditionMessage(err)),
    "very large smoothing parameter",
    fixed = TRUE
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(ps_mod, outcome_mod))

  binary <- mgcv::gam(
    z ~ x + s(x2, bs = "cr") + s(g, bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML",
    sp = c(1e10, -1)
  )
  err <- expect_error(
    ipw(binary, re_outcome_model(binary, dat)),
    class = "propensity_ipw_rank_error"
  )
  expect_match(
    cli::ansi_strip(conditionMessage(err)),
    "very large smoothing parameter",
    fixed = TRUE
  )
})

test_that("a tensor product with very large smoothing parameters is refused, and the named remedies are accepted", {
  # With thin plate or cubic regression marginals, the conditioning of a
  # tensor product falls in proportion to its smoothing parameters. The
  # remedies named in the refusal are a linear term and `bs = "cs"`, under
  # which the conditioning is bounded.
  dat <- sim_re_smooth()
  dat$x1 <- withr::with_seed(14, stats::runif(nrow(dat), -2, 2))
  large <- c(1e9, 1e9, -1)
  for (bs in c("cr", "tp")) {
    ps_mod <- mgcv::gam(
      dose ~ x + te(x1, x2, bs = bs) + s(g, bs = "re"),
      data = dat,
      method = "REML",
      sp = large
    )
    err <- expect_error(
      ipw(ps_mod, re_outcome_model(ps_mod, dat)),
      class = "propensity_ipw_rank_error"
    )
    message <- cli::ansi_strip(conditionMessage(err))
    expect_match(message, "very large smoothing parameter", fixed = TRUE)
    expect_match(message, "written as a linear term", fixed = TRUE)
    expect_match(message, "bs = \"cs\"", fixed = TRUE)
    expect_no_match(message, "bs = \"tp\"", fixed = TRUE)
  }

  shrunk <- mgcv::gam(
    dose ~ x + te(x1, x2, bs = "cs") + s(g, bs = "re"),
    data = dat,
    method = "REML",
    sp = large
  )
  expect_false(
    identical(ipw_continuous_model(shrunk)$re$refusal, "conditioning")
  )
  expect_s3_class(re_ipw(shrunk, re_outcome_model(shrunk, dat)), "ipw")
  linear <- mgcv::gam(
    dose ~ x + x1 + x2 + s(g, bs = "re"),
    data = dat,
    method = "REML"
  )
  expect_false(
    identical(ipw_continuous_model(linear)$re$refusal, "conditioning")
  )
  expect_s3_class(re_ipw(linear, re_outcome_model(linear, dat)), "ipw")
})

test_that("a smooth identified only by its penalty is refused for its smoothing parameter", {
  # The design of a P-spline of 14 columns after its constraint, on nine
  # distinct values, is singular on its own. At a smaller smoothing parameter
  # the columns are identified by its penalty and the cross-product is far
  # from singular, so the cause is the smoothing parameter and not a
  # duplicated column.
  dat <- sim_re_smooth()
  dat$x5 <- round(dat$x2 * 2) / 2
  expect_warning(
    ps_mod <- mgcv::gam(
      dose ~ x + s(x5, bs = "ps", k = 15) + s(g, bs = "re"),
      data = dat,
      method = "REML",
      sp = c(1e10, -1)
    ),
    "basis dimension is larger than number of unique covariates"
  )
  err <- expect_error(
    ipw(ps_mod, re_outcome_model(ps_mod, dat)),
    class = "propensity_ipw_rank_error"
  )
  message <- cli::ansi_strip(conditionMessage(err))
  expect_match(message, "very large smoothing parameter", fixed = TRUE)
  expect_no_match(message, "nearly duplicates", fixed = TRUE)
  expect_no_match(message, "columns alone", fixed = TRUE)
})

test_that("a random intercept on one group beside a smooth is refused", {
  dat <- sim_re_dose(1, n_clusters = 1, sizes = 60)
  dat$g <- factor(dat$g, levels = c("1", "2"))
  dat$x2 <- withr::with_seed(13, stats::runif(nrow(dat), -2, 2))
  ps_mod <- re_smooth_gam(dat, drop.unused.levels = FALSE)
  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_re_refusal(
    ipw(ps_mod, outcome_mod),
    "propensity_ipw_re_groups_error"
  )

  binary <- sim_re_binary(3323, n_clusters = 1, sizes = 80)
  binary$g <- factor(binary$g, levels = c("1", "2"))
  binary$x2 <- withr::with_seed(13, stats::runif(nrow(binary), -2, 2))
  binary_mod <- re_smooth_binary(
    binary,
    control = mgcv::gam.control(),
    drop.unused.levels = FALSE
  )
  expect_re_refusal(
    ipw(binary_mod, re_outcome_model(binary_mod, binary)),
    "propensity_ipw_re_groups_error"
  )
})

# The data of `sim_re_dose()` or `sim_re_binary()` with a second covariate
# `x2` whose effect on the exposure is not linear, and no random intercept.
re_smooth_boundary_data <- function(seed, binary = FALSE) {
  if (binary) {
    dat <- sim_re_binary(seed, tau = 0)
  } else {
    dat <- sim_re_dose(seed, n_clusters = 20, sizes = 8, tau = 0)
  }
  dat$x2 <- withr::with_seed(seed + 100, stats::runif(nrow(dat), -2, 2))
  if (binary) {
    dat$z <- withr::with_seed(
      seed + 200,
      stats::rbinom(
        nrow(dat),
        1,
        stats::plogis(-0.2 + 0.6 * dat$x + sin(dat$x2))
      )
    )
  } else {
    dat$dose <- dat$dose + 0.5 * sin(dat$x2)
  }
  dat
}

test_that("a variance at the boundary beside a smooth is held", {
  # The held fit's weights are within rounding of those of the model without
  # the random intercept at the same smoothing parameter, so its standard
  # errors are close to that model's. Over the seeds from 1 to 10 at which
  # the variance was at the boundary (1, 2, 3, 4, and 8 for the dose, and 1,
  # 3, 5, 8, and 10 for the binary exposure), the largest relative
  # difference was 9.3e-5 for the dose and 3.7e-5 for the binary exposure.
  dat <- re_smooth_boundary_data(1)
  ps_mod <- mgcv::gam(
    dose ~ x + s(x2) + s(g, bs = "re"),
    data = dat,
    method = "REML"
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_warning(
    result <- ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_boundary_warning"
  )
  expect_identical(result$random_intercept$held, "boundary")

  plain <- mgcv::gam(dose ~ x + s(x2), data = dat, sp = ps_mod$sp[[1]])
  plain_outcome <- re_outcome_model(plain, dat)
  plain_result <- ipw(plain, plain_outcome, .data = dat, .cluster = g)
  expect_equal(
    result$estimates$std.err,
    plain_result$estimates$std.err,
    tolerance = 2e-4
  )

  binary <- re_smooth_boundary_data(1, binary = TRUE)
  binary_mod <- mgcv::gam(
    z ~ x + s(x2) + s(g, bs = "re"),
    family = binomial(),
    data = binary,
    method = "REML"
  )
  binary_outcome <- re_outcome_model(binary_mod, binary)
  expect_warning(
    binary_result <- ipw(binary_mod, binary_outcome),
    class = "propensity_ipw_re_boundary_warning"
  )
  expect_identical(binary_result$random_intercept$held, "boundary")

  binary_plain <- mgcv::gam(
    z ~ x + s(x2),
    family = binomial(),
    data = binary,
    sp = binary_mod$sp[[1]]
  )
  binary_plain_result <- ipw(
    binary_plain,
    re_outcome_model(binary_plain, binary),
    .data = binary,
    .cluster = g
  )
  expect_equal(
    binary_result$estimates$std.err,
    binary_plain_result$estimates$std.err,
    tolerance = 2e-4
  )
})

test_that("a fit beside a smooth away from the optimum of its criterion is refused", {
  dat <- sim_re_smooth()
  ps_mod <- re_smooth_gam(dat)

  # The fit made at three times the chosen smoothing parameter of the random
  # intercept, read as though REML had chosen both.
  displaced <- re_smooth_gam(dat, sp = c(1, 3) * ps_mod$sp)
  displaced$smooth[[1]]$sp <- -1
  displaced$smooth[[2]]$sp <- -1
  outcome_mod <- re_outcome_model(displaced, dat)
  expect_re_refusal(
    ipw(displaced, outcome_mod),
    "propensity_ipw_re_score_error"
  )

  binary <- re_smooth_binary(dat)
  binary_displaced <- re_smooth_binary(dat, sp = c(1, 3) * binary$sp)
  binary_displaced$smooth[[1]]$sp <- -1
  binary_displaced$smooth[[2]]$sp <- -1
  expect_re_refusal(
    ipw(binary_displaced, re_outcome_model(binary_displaced, dat)),
    "propensity_ipw_re_score_error"
  )
})

test_that("ipw() stacks dose fits with blocks beside a smooth", {
  dat <- sim_re_clusters()
  fits <- list(
    slope = mgcv::gam(
      dose ~ s(x) + s(g, bs = "re") + s(g, x, bs = "re"),
      data = dat,
      method = "REML"
    ),
    nested = mgcv::gam(
      dose ~ s(x) + s(g, bs = "re") + s(ward, bs = "re"),
      data = dat,
      method = "REML"
    )
  )
  for (name in names(fits)) {
    entry <- ipw_continuous_model(fits[[name]])
    expect_identical(entry$kind, "gam_re", label = name)
    expect_identical(entry$re$route, "local", label = name)
  }
})

test_that("ipw() warns about shrunk intercepts beside a smooth", {
  dat <- sim_re_smooth()

  ps_mod <- re_smooth_gam(dat)
  outcome_mod <- re_outcome_model(ps_mod, dat)
  cnd <- expect_warning(
    result <- ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_shrinkage_warning"
  )
  # The share is that of the random intercept alone, with the coefficients
  # of the smooth held: each group keeps `n_j tau2 / (sigma2 + n_j tau2)` of
  # its mean residual.
  tau2 <- ps_mod$sig2 / re_hand_gam_pieces(ps_mod)$lambda
  n_j <- as.vector(table(dat$g)[dat$g])
  share <- result$random_intercept$share
  expect_equal(
    share,
    mean(n_j * tau2 / (ps_mod$sig2 + n_j * tau2)),
    tolerance = 1e-6
  )
  message <- cli::ansi_strip(conditionMessage(cnd))
  expect_match(
    message,
    "mgcv::gam(dose ~ x + s(x2) + factor(g))",
    fixed = TRUE
  )
  expect_snapshot(invisible(ipw(ps_mod, outcome_mod)))

  binary <- re_smooth_binary(dat)
  binary_outcome <- re_outcome_model(binary, dat)
  cnd <- expect_warning(
    binary_result <- ipw(binary, binary_outcome),
    class = "propensity_ipw_re_shrinkage_warning"
  )
  tau2 <- 1 / re_hand_gam_pieces(binary)$lambda
  e <- stats::fitted(binary)
  W <- as.vector(tapply(e * (1 - e), dat$g, sum))[dat$g]
  expect_equal(
    binary_result$random_intercept$share,
    mean(tau2 * W / (tau2 * W + 1)),
    tolerance = 1e-6
  )
  # `within_logit()` takes parametric terms only, so the suggested model
  # leaves the smooth out and says so, and the call it suggests runs.
  binary_message <- cli::ansi_strip(conditionMessage(cnd))
  expect_match(
    binary_message,
    "within_logit(z ~ x, cluster = g)",
    fixed = TRUE
  )
  expect_match(binary_message, "takes parametric terms only", fixed = TRUE)
  expect_no_error(re_run_suggested_within(binary_message, dat))
  expect_snapshot(invisible(ipw(binary, binary_outcome)))

  expect_identical(
    re_warning_classes(ipw(binary, binary_outcome, se_method = "robust")),
    "propensity_ipw_re_shrinkage_warning"
  )
})

# ---- the shrinkage warning ---------------------------------------------------

# The shrinkage share of a gaussian random-intercept fit, read from the fit
# alone and averaged over units: each group keeps `n_j tau2 / d_j` of its mean
# residual, with `d_j = sigma2 + n_j tau2`.
re_hand_dose_share <- function(ps_mod, dat) {
  sigma2 <- ps_mod$sig2
  tau2 <- sigma2 / ps_mod$sp[[1]]
  n_j <- as.vector(table(dat$g)[dat$g])
  n_j * tau2 / (sigma2 + n_j * tau2)
}

# The same for a binomial fit: each group keeps `tau2 W_j / (tau2 W_j + 1)`,
# with `W_j` the group's summed binomial variance at the predicted intercepts.
re_hand_binary_share <- function(ps_mod, dat) {
  tau2 <- 1 / (ps_mod$sp[[1]] * ps_mod$smooth[[1]]$S[[1]][1, 1])
  e <- stats::fitted(ps_mod)
  W <- as.vector(tapply(e * (1 - e), dat$g, sum))[dat$g]
  tau2 * W / (tau2 * W + 1)
}

test_that("ipw() warns once about a dose model with shrunk intercepts", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  cnd <- expect_warning(
    result <- ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_shrinkage_warning"
  )
  share <- result$random_intercept$share
  expect_equal(
    share,
    mean(re_hand_dose_share(ps_mod, dat)),
    tolerance = 1e-6
  )
  expect_lt(share, 0.95)

  # The message names the share, the confounding it leaves, and the
  # within-cluster model for the exposure.
  message <- cli::ansi_strip(conditionMessage(cnd))
  kept <- ceiling(round(100 * share, 8))
  expect_match(message, paste0(kept, "% of a group"), fixed = TRUE)
  expect_match(message, paste0(100 - kept, "% or more"), fixed = TRUE)
  expect_match(message, "lm(dose ~ x + factor(g))", fixed = TRUE)
  expect_match(message, ".cluster = g", fixed = TRUE)
  expect_match(message, "?propensity::ipw.glm", fixed = TRUE)
  expect_snapshot(invisible(ipw(ps_mod, outcome_mod)))

  expect_identical(
    re_warning_classes(ipw(ps_mod, outcome_mod)),
    "propensity_ipw_re_shrinkage_warning"
  )
})

test_that("ipw() warns once about a binomial model with shrunk intercepts", {
  dat <- sim_re_clusters()
  ps_mod <- re_binary_gam(
    dat,
    "REML",
    control = mgcv::gam.control(newton = list(conv.tol = 1e-10))
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)

  cnd <- expect_warning(
    result <- ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_shrinkage_warning"
  )
  share <- result$random_intercept$share
  expect_equal(
    share,
    mean(re_hand_binary_share(ps_mod, dat)),
    tolerance = 1e-6
  )
  expect_lt(share, 0.95)

  message <- cli::ansi_strip(conditionMessage(cnd))
  kept <- ceiling(round(100 * share, 8))
  expect_match(message, paste0(kept, "% of a group"), fixed = TRUE)
  expect_match(message, "within_logit(z ~ x, cluster = g)", fixed = TRUE)
  expect_no_match(message, "parametric terms only", fixed = TRUE)
  expect_no_error(re_run_suggested_within(message, dat))
  expect_snapshot(invisible(ipw(ps_mod, outcome_mod)))

  expect_identical(
    re_warning_classes(ipw(ps_mod, outcome_mod)),
    "propensity_ipw_re_shrinkage_warning"
  )
})

test_that("ipw() gives no shrinkage warning at a share of 0.95 or more", {
  dose_dat <- sim_re_dose(11, n_clusters = 10, sizes = 200, tau = 0.6)
  dose_mod <- mgcv::gam(
    dose ~ x + s(g, bs = "re"),
    data = dose_dat,
    method = "REML"
  )
  dose_outcome <- re_outcome_model(dose_mod, dose_dat)
  dose_caught <- re_caught_warnings(ipw(dose_mod, dose_outcome))
  expect_identical(dose_caught$classes, character(0))
  dose_result <- dose_caught$value
  expect_gte(dose_result$random_intercept$share, 0.95)
  expect_equal(
    dose_result$random_intercept$share,
    mean(re_hand_dose_share(dose_mod, dose_dat)),
    tolerance = 1e-6
  )

  binary_dat <- sim_re_binary(12, n_clusters = 10, sizes = 300, tau = 1.5)
  binary_mod <- re_binary_gam(binary_dat, "REML")
  binary_outcome <- re_outcome_model(binary_mod, binary_dat)
  binary_caught <- re_caught_warnings(ipw(binary_mod, binary_outcome))
  expect_identical(binary_caught$classes, character(0))
  expect_gte(binary_caught$value$random_intercept$share, 0.95)
})

test_that("the share is averaged over units, not over clusters", {
  # 80% of the clusters have 3 units and 20% have 100, so most clusters are
  # small while most units are in large ones.
  sizes <- rep(c(3, 100), times = c(40, 10))

  dose_dat <- sim_re_dose(13, n_clusters = 50, sizes = sizes, tau = 0.5)
  dose_mod <- mgcv::gam(
    dose ~ x + s(g, bs = "re"),
    data = dose_dat,
    method = "REML"
  )
  dose_outcome <- re_outcome_model(dose_mod, dose_dat)
  expect_warning(
    dose_result <- ipw(dose_mod, dose_outcome),
    class = "propensity_ipw_re_shrinkage_warning"
  )
  per_unit <- re_hand_dose_share(dose_mod, dose_dat)
  per_cluster <- as.vector(tapply(per_unit, dose_dat$g, `[`, 1))
  share <- dose_result$random_intercept$share
  expect_equal(share, mean(per_unit), tolerance = 1e-6)
  expect_gt(share - stats::median(per_cluster), 0.3)
  expect_gt(share - mean(per_cluster), 0.2)

  binary_dat <- sim_re_binary(14, n_clusters = 50, sizes = sizes, tau = 1.5)
  binary_mod <- re_binary_gam(
    binary_dat,
    "REML",
    control = mgcv::gam.control(newton = list(conv.tol = 1e-10))
  )
  binary_outcome <- re_outcome_model(binary_mod, binary_dat)
  expect_warning(
    binary_result <- ipw(binary_mod, binary_outcome),
    class = "propensity_ipw_re_shrinkage_warning"
  )
  per_unit <- re_hand_binary_share(binary_mod, binary_dat)
  per_cluster <- as.vector(tapply(per_unit, binary_dat$g, mean))
  share <- binary_result$random_intercept$share
  expect_equal(share, mean(per_unit), tolerance = 1e-6)
  expect_gt(share - stats::median(per_cluster), 0.3)
})

test_that("the shrinkage warning is silenced by its class", {
  dat <- sim_re_clusters()
  ps_mod <- re_binary_gam(dat, "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  caught <- re_caught_warnings(
    suppressWarnings(
      ipw(ps_mod, outcome_mod),
      classes = "propensity_ipw_re_shrinkage_warning"
    )
  )
  expect_identical(caught$classes, character(0))
  expect_lt(caught$value$random_intercept$share, 0.95)
})

test_that("ipw() gives the shrinkage warning with se_method = \"robust\"", {
  dat <- sim_re_clusters()
  ps_mod <- re_binary_gam(dat, "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  expect_identical(
    re_warning_classes(ipw(ps_mod, outcome_mod, se_method = "robust")),
    "propensity_ipw_re_shrinkage_warning"
  )
  cnd <- expect_warning(
    ipw(ps_mod, outcome_mod, se_method = "robust"),
    class = "propensity_ipw_re_shrinkage_warning"
  )

  # The share is read at the fit, which is where the stack's root is.
  share <- mean(re_hand_binary_share(ps_mod, dat))
  expect_match(
    cli::ansi_strip(conditionMessage(cnd)),
    paste0(ceiling(round(100 * share, 8)), "% of a group"),
    fixed = TRUE
  )
})

test_that("ipw() gives no shrinkage warning for a variance at the boundary", {
  dose_dat <- sim_re_dose(1, n_clusters = 20, sizes = 8, tau = 0)
  dose_mod <- mgcv::gam(
    dose ~ x + s(g, bs = "re"),
    data = dose_dat,
    method = "REML"
  )
  dose_outcome <- re_outcome_model(dose_mod, dose_dat)
  expect_identical(
    re_warning_classes(ipw(dose_mod, dose_outcome)),
    "propensity_ipw_re_boundary_warning"
  )

  binary_dat <- sim_re_binary(1, n_clusters = 20, sizes = 8, tau = 0)
  binary_mod <- re_binary_gam(binary_dat, "REML")
  binary_outcome <- re_outcome_model(binary_mod, binary_dat)
  expect_identical(
    re_warning_classes(ipw(binary_mod, binary_outcome)),
    "propensity_ipw_re_boundary_warning"
  )
})

test_that("with se_method = \"robust\", ipw() warns about shrinkage at the boundary", {
  # The robust diagnostic stacks nothing about the model, so it has no
  # boundary rule and no boundary warning, and the shrinkage warning is what
  # says that the fit removes almost none of the confounding by cluster.
  dat <- sim_re_binary(1, n_clusters = 20, sizes = 8, tau = 0)
  ps_mod <- re_binary_gam(dat, "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_identical(
    re_warning_classes(ipw(ps_mod, outcome_mod, se_method = "robust")),
    "propensity_ipw_re_shrinkage_warning"
  )
})

test_that("the shrinkage warning starts just below a share of 0.95", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  record <- function(share) {
    list(share = share, group = "g", held = NA_character_)
  }
  message_at <- function(share) {
    cnd <- expect_warning(
      check_ipw_re_shrinkage(record(share), ps_mod, route = "continuous"),
      class = "propensity_ipw_re_shrinkage_warning"
    )
    cli::ansi_strip(conditionMessage(cnd))
  }

  expect_no_warning(
    check_ipw_re_shrinkage(record(0.95), ps_mod, route = "continuous")
  )
  expect_no_warning(
    check_ipw_re_shrinkage(record(NA_real_), ps_mod, route = "continuous")
  )

  # The share is rounded up where the message prints it, so the floor it
  # gives on the confounding that remains is never above one minus the share.
  below <- message_at(0.95 - 1e-12)
  expect_match(below, "95% of a group", fixed = TRUE)
  expect_match(below, "5% or more", fixed = TRUE)
  between <- message_at(0.901683)
  expect_match(between, "91% of a group", fixed = TRUE)
  expect_match(between, "9% or more", fixed = TRUE)
  near_zero <- message_at(2.8e-5)
  expect_match(near_zero, "1% of a group", fixed = TRUE)
  expect_match(near_zero, "99% or more", fixed = TRUE)
  whole <- message_at(0.9)
  expect_match(whole, "90% of a group", fixed = TRUE)
  expect_match(whole, "10% or more", fixed = TRUE)
})

test_that("the suggested within-cluster model leaves out terms constant within groups", {
  dat <- sim_re_clusters()
  dat$size <- withr::with_seed(5, stats::rnorm(nlevels(dat$g)))[dat$g]
  ps_mod <- re_binary_gam(dat, formula = z ~ x + size)
  outcome_mod <- re_outcome_model(ps_mod, dat)

  cnd <- expect_warning(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_shrinkage_warning"
  )
  message <- cli::ansi_strip(conditionMessage(cnd))
  expect_match(message, "within_logit(z ~ x, cluster = g)", fixed = TRUE)
  expect_match(message, "size", fixed = TRUE)
  expect_no_error(re_run_suggested_within(message, dat))
  expect_snapshot(invisible(ipw(ps_mod, outcome_mod)))
})

test_that("the within-cluster model is written for a model with no other term", {
  dat <- sim_re_clusters()
  remedy <- function(ps_mod) {
    cnd <- expect_warning(
      ipw(ps_mod, re_outcome_model(ps_mod, dat)),
      class = "propensity_ipw_re_shrinkage_warning"
    )
    cli::ansi_strip(conditionMessage(cnd))
  }

  dose_mod <- mgcv::gam(dose ~ s(g, bs = "re"), data = dat, method = "REML")
  expect_match(remedy(dose_mod), "lm(dose ~ 1 + factor(g))", fixed = TRUE)

  binary_mod <- re_binary_gam(dat, formula = z ~ 1)
  binary_remedy <- remedy(binary_mod)
  expect_match(binary_remedy, "within_logit(z ~ 1, cluster = g)", fixed = TRUE)
  expect_no_error(re_run_suggested_within(binary_remedy, dat))

  # An offset is kept, and so is a model without an intercept.
  dat$off <- 0.2 * dat$x^2
  offset_mod <- mgcv::gam(
    dose ~ x + s(g, bs = "re") + offset(off),
    data = dat,
    method = "REML"
  )
  expect_match(
    remedy(offset_mod),
    "lm(dose ~ x + offset(off) + factor(g))",
    fixed = TRUE
  )
  only_offset <- mgcv::gam(
    dose ~ s(g, bs = "re") + offset(off),
    data = dat,
    method = "REML"
  )
  expect_match(
    remedy(only_offset),
    "lm(dose ~ offset(off) + factor(g))",
    fixed = TRUE
  )

  # Without an intercept the mean is part of the predicted intercepts, so
  # they are shrunk too little for the warning, and the formula is read
  # directly.
  no_intercept <- mgcv::gam(
    dose ~ x + s(g, bs = "re") - 1,
    data = dat,
    method = "REML"
  )
  expect_identical(ipw_re_fixed_formula(no_intercept, "g"), "dose ~ x - 1")
  nothing <- mgcv::gam(dose ~ s(g, bs = "re") - 1, data = dat, method = "REML")
  expect_identical(ipw_re_fixed_formula(nothing, "g"), "dose ~ 0")
})

test_that("the within-cluster model is written without evaluating the model's terms", {
  # Vectors named like the data's columns are in the environment of the
  # formula, as they are when a script builds its data frame from vectors in
  # the global environment, which is the environment of the formula of a fit
  # made by `mgcv::gam()`. Only calls to the smooth constructors are read to
  # find the random intercept, so the interaction is not evaluated on those
  # vectors.
  dat <- sim_re_clusters()
  dat$re_x <- dat$x
  dat$re_age <- withr::with_seed(21, round(stats::runif(nrow(dat), 30, 60)))
  vectors <- new.env(parent = globalenv())
  vectors$re_x <- dat$re_x
  vectors$re_age <- dat$re_age

  ps_mod <- mgcv::gam(
    dose ~ re_x * re_age + s(g, bs = "re"),
    data = dat,
    method = "REML"
  )
  environment(ps_mod$formula) <- vectors
  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_identical(
    re_warning_classes(ipw(ps_mod, outcome_mod)),
    "propensity_ipw_re_shrinkage_warning"
  )
  cnd <- expect_warning(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_shrinkage_warning"
  )
  expect_match(
    cli::ansi_strip(conditionMessage(cnd)),
    "lm(dose ~ re_x + re_age + re_x:re_age + factor(g))",
    fixed = TRUE
  )

  binary_mod <- re_binary_gam(dat, formula = z ~ re_x:re_age)
  environment(binary_mod$formula) <- vectors
  expect_identical(
    re_warning_classes(ipw(binary_mod, re_outcome_model(binary_mod, dat))),
    "propensity_ipw_re_shrinkage_warning"
  )
})
