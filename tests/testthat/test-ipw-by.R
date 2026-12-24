skip_on_cran()

# Effect modification through `.by` for a binary exposure on the M-estimation
# path. `ipw(wt_mod, outcome_mod, .by = v)` reports three kinds of row:
#
#   * the overall rows the result already reports, keyed by the group label
#     "overall" and still carrying all three effect measures for a binary
#     outcome;
#   * one row per effect measure per stratum of the modifier, keyed by a
#     "var = value" group label, whose counterfactual risks are the tilt-weighted
#     g-computation means taken within that stratum;
#   * the effect-modification rows, each non-reference stratum's effect minus the
#     reference stratum's, keyed by a "var = value vs var = value" group label.
#
# The stratum rows and the effect-modification rows are reported on the rd and
# log(rr) scales for a binary outcome and on the diff scale for a continuous
# one. The odds ratio is noncollapsible, so it is reported for the overall rows
# alone.
#
# The oracle for every point estimate here is the same hand computation: set the
# exposure column of the fitted outcome model's data to each of its values in
# turn, leaving the modifier and the covariates as each unit has them, average
# the predictions over the units of one stratum weighted by the estimand tilt,
# and read the effect measures off the pair of averages. `by_stratum_effects()`
# does that and nothing else, and the first test in the file anchors it against
# the ungrouped estimates a fit already reports, so a disagreement below is a
# disagreement about strata rather than about the oracle.

# ---- data simulators --------------------------------------------------------

# Binary exposure, binary modifier, and both a binomial and a gaussian outcome
# whose effect differs across the strata of the modifier. The modifier is a
# covariate of the propensity score model as well, which is the usual case: a
# variable worth reporting an effect within is usually a variable worth
# adjusting for.
sim_by <- function(seed = 913, n = 400) {
  withr::local_seed(seed)
  x1 <- rnorm(n)
  v <- factor(rbinom(n, 1, 0.5))
  high <- as.numeric(v == "1")
  z <- rbinom(n, 1, plogis(0.3 * x1 - 0.5 * high))
  y <- rbinom(
    n,
    1,
    plogis(-0.4 + 0.9 * z + 0.5 * x1 - 0.3 * high + 0.8 * z * high)
  )
  yc <- 1.5 + 0.8 * z + 0.6 * x1 - 0.4 * high + 1.2 * z * high + rnorm(n)
  data.frame(x1, v, z, y, yc)
}

# Heterogeneous-effect simulator with stored potential outcomes, in the style of
# sim_tilt() in test-ipw-mestimation.R. The individual effect y1 - y0 is 1 in the
# reference stratum and 2.5 in the other, so the difference the effect-
# modification row estimates is exactly 1.5 in the population that generated the
# sample.
sim_by_het <- function(seed = 905, n = 8000) {
  withr::local_seed(seed)
  x <- rnorm(n)
  v <- factor(rbinom(n, 1, 0.5))
  high <- as.numeric(v == "1")
  e <- plogis(0.8 * x - 0.5 * high)
  z <- rbinom(n, 1, e)
  y0 <- x - 0.5 * high + rnorm(n)
  y1 <- y0 + 1 + 1.5 * high
  y <- z * y1 + (1 - z) * y0
  data.frame(x, v, e, z, y0, y1, y)
}

# Continuous exposure, for the guard that refuses `.by` there. The modifier is a
# covariate of the propensity score model so that it is available to be named at
# all and the refusal is about the exposure rather than about a variable that
# could not be found.
sim_by_continuous <- function(seed = 924, n = 300) {
  withr::local_seed(seed)
  x1 <- rnorm(n)
  v <- factor(rbinom(n, 1, 0.5))
  a <- 0.5 + 0.8 * x1 - 0.4 * (v == "1") + rnorm(n)
  yc <- 1 + 0.6 * a + 0.5 * x1 + rnorm(n)
  data.frame(x1, v, a, yc)
}

# ---- model fitting ----------------------------------------------------------

# Fit the propensity score model and a weighted outcome model. The weights stay
# a psw object so the estimand survives into the outcome model frame and is
# detected there. `outcome_rhs` and `ps_rhs` carry the right-hand sides the guard
# tests need, and the binomial outcome model tightens its IRLS tolerance so its
# coefficients sit at the weighted maximum likelihood estimate well below the
# tolerance the point-estimate comparisons use.
fit_by_models <- function(
  dat,
  estimand = "ate",
  outcome_family = "binomial",
  outcome_rhs = "z * v",
  ps_rhs = c("x1", "v"),
  stabilize = NULL,
  stab_score = NULL
) {
  ps_mod <- glm(
    stats::reformulate(ps_rhs, response = "z"),
    data = dat,
    family = binomial()
  )
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    switch(
      estimand,
      ate = wt_ate(
        ps_mod,
        stabilize = stabilize,
        stabilization_score = stab_score
      ),
      att = wt_att(ps_mod)
    )
  )

  outcome_var <- if (outcome_family == "binomial") "y" else "yc"
  fmla <- stats::reformulate(outcome_rhs, response = outcome_var)
  outcome_mod <- if (outcome_family == "binomial") {
    glm(
      fmla,
      data = dat,
      family = quasibinomial(),
      weights = wts,
      control = glm.control(epsilon = 1e-14, maxit = 200)
    )
  } else {
    lm(fmla, data = dat, weights = wts)
  }

  list(ps_mod = ps_mod, outcome_mod = outcome_mod, wts = wts)
}

# The outcome model every point-estimate comparison is made under. The covariate
# is what makes those comparisons discriminating, and it is named here rather
# than repeated so the anchor and the comparisons it anchors cannot drift apart.
#
# Under `y ~ z * v` the counterfactual predictions are constant within a stratum,
# which collapses the candidates the comparisons are meant to tell apart: the
# tilt-weighted stratum mean, the untilted stratum mean, and the mean over the
# exposed units of the stratum all agree to rounding error, so an implementation
# that dropped the tilt or averaged the wrong population would match the oracle
# anyway. With `x1` in the model the predictions vary within the stratum and the
# candidates separate by about 2e-3, several orders above the 1e-8 tolerance
# these comparisons carry.
by_outcome_rhs <- "z * v + x1"

# ---- point-estimate oracle --------------------------------------------------

# Tilt-weighted g-computation within one stratum. `keep` is the stratum
# indicator; the counterfactual predictions come from setting the exposure column
# to each of its values across the whole sample, so a unit's modifier and
# covariates are the ones it has, and the averaging is what restricts the result
# to a stratum. `tilt` is the estimand tilt h(e) evaluated at the fitted
# propensity scores, omitted for ate, whose tilt is the constant one.
by_stratum_effects <- function(
  outcome_mod,
  data,
  keep,
  tilt = NULL,
  exposure_name = "z"
) {
  d1 <- data
  d0 <- data
  d1[[exposure_name]] <- 1
  d0[[exposure_name]] <- 0
  m1 <- predict(outcome_mod, newdata = d1, type = "response")
  m0 <- predict(outcome_mod, newdata = d0, type = "response")

  h <- if (is.null(tilt)) rep(1, nrow(data)) else tilt
  w <- h * as.numeric(keep)
  mu1 <- weighted.mean(m1, w)
  mu0 <- weighted.mean(m0, w)

  # Keyed the way the estimates table keys a row, by the effect measure and the
  # contrast it names together, so a mean row and the contrast built from it are
  # told apart rather than sharing the key "mean".
  means <- c("mean 0" = mu0, "mean 1" = mu1)

  linear <- !inherits(outcome_mod, "glm") ||
    stats::family(outcome_mod)$family == "gaussian"
  if (linear) {
    return(c(means, "diff 1 vs 0" = mu1 - mu0))
  }

  c(
    means,
    "rd 1 vs 0" = mu1 - mu0,
    "log(rr) 1 vs 0" = log(mu1) - log(mu0),
    "log(or) 1 vs 0" = qlogis(mu1) - qlogis(mu0)
  )
}

# The key one row of an estimates table is addressed by in the oracle above.
by_row_key <- function(estimates) {
  paste(estimates$effect, estimates$contrast)
}

# The fitted propensity scores an estimand tilts by. Only att is needed here;
# ate tilts by nothing.
by_fitted_ps <- function(ps_mod) {
  as.double(predict(ps_mod, type = "response"))
}

# One value out of the estimates table, addressed by the pair of columns that
# names a row. A request that matches no row returns an empty vector, which the
# comparison that reads it reports as the mismatch it is.
by_estimate <- function(estimates, effect, group) {
  estimates$estimate[estimates$effect == effect & estimates$group == group]
}

by_std_err <- function(estimates, effect, group) {
  estimates$std.err[estimates$effect == effect & estimates$group == group]
}

# ---- the oracle, anchored against the ungrouped estimates -------------------

test_that("the stratum oracle reproduces the ungrouped estimates over the whole sample", {
  dat <- sim_by()
  whole <- rep(TRUE, nrow(dat))

  # A stratum that holds every unit is the whole sample, so the oracle has to
  # return what the fit already reports. This is what makes the stratum
  # comparisons below tests of the strata rather than of the hand computation.
  #
  # The outcome model is the covariate-bearing one the stratum comparisons use,
  # so the anchoring argument covers the model those comparisons are made under.
  mods <- fit_by_models(dat, outcome_rhs = by_outcome_rhs)
  res <- ipw(mods$ps_mod, mods$outcome_mod)
  ref <- by_stratum_effects(mods$outcome_mod, dat, whole)
  expect_equal(
    res$estimates$estimate,
    unname(ref[by_row_key(res$estimates)]),
    tolerance = 1e-8
  )

  # The same with a tilt, so that the att stratum comparisons rest on an anchored
  # oracle too.
  att <- fit_by_models(dat, estimand = "att", outcome_rhs = by_outcome_rhs)
  res_att <- ipw(att$ps_mod, att$outcome_mod)
  ref_att <- by_stratum_effects(
    att$outcome_mod,
    dat,
    whole,
    tilt = by_fitted_ps(att$ps_mod)
  )
  expect_equal(
    res_att$estimates$estimate,
    unname(ref_att[by_row_key(res_att$estimates)]),
    tolerance = 1e-8
  )
})

test_that("an ungrouped binary fit names no subgroups", {
  mods <- fit_by_models(sim_by())
  res <- ipw(mods$ps_mod, mods$outcome_mod)

  # The frame a fit reports without `.by` carries no group column at all, rather
  # than one repeating a single value down the table, which is the shape `.by`
  # has to leave alone.
  expect_identical(
    res$estimates$effect,
    c("mean", "mean", "rd", "log(rr)", "log(or)")
  )
  expect_null(res$estimates[["group"]])
  expect_identical(
    names(coef(res)),
    c("mean 0", "mean 1", "rd 1 vs 0", "log(rr) 1 vs 0", "log(or) 1 vs 0")
  )
  expect_false("group" %in% names(as.data.frame(res)))

  # Nor does its tidied table carry the `component` column a grouped one repeats
  # its subgroups in, so an ungrouped table is the frame as it stands.
  expect_identical(names(tidy(res)), names(as.data.frame(res)))
})

# ---- the shape of a grouped result ------------------------------------------

test_that("a .by fit orders its rows overall, then by stratum, then by stratum contrast", {
  mods <- fit_by_models(sim_by())
  res <- ipw(mods$ps_mod, mods$outcome_mod, .by = v)

  # The group column follows the contrast column, and both lead the frame in the
  # order a label pastes them. The rest of the frame keeps its order.
  expect_identical(
    names(res$estimates),
    c(
      "effect",
      "contrast",
      "group",
      "estimate",
      "std.err",
      "z",
      "ci.lower",
      "ci.upper",
      "conf.level",
      "p.value"
    )
  )
  expect_identical(
    res$estimates$effect,
    c(
      "mean",
      "mean",
      "rd",
      "log(rr)",
      "log(or)",
      "mean",
      "mean",
      "mean",
      "mean",
      "rd",
      "log(rr)",
      "rd",
      "log(rr)",
      "rd",
      "log(rr)"
    )
  )
  expect_identical(
    res$estimates$contrast,
    c(
      "0",
      "1",
      rep("1 vs 0", 3),
      "0",
      "1",
      "0",
      "1",
      rep("1 vs 0", 6)
    )
  )
  expect_identical(
    res$estimates$group,
    c(
      rep("overall", 5),
      rep("v = 0", 2),
      rep("v = 1", 2),
      rep("v = 0", 2),
      rep("v = 1", 2),
      rep("v = 1 vs v = 0", 2)
    )
  )
  expect_identical(res$estimand, "ate")
})

test_that("a .by fit reports no odds ratio outside its overall rows", {
  mods <- fit_by_models(sim_by())
  res <- ipw(mods$ps_mod, mods$outcome_mod, .by = v)

  # An odds ratio is noncollapsible, so the package reports one for the sample as
  # a whole and reports effect modification on the collapsible scales alone.
  odds <- res$estimates$effect == "log(or)"
  expect_identical(sum(odds), 1L)
  expect_identical(res$estimates$group[odds], "overall")
})

test_that("a .by fit leaves the overall rows it already reported unchanged", {
  mods <- fit_by_models(sim_by())
  baseline <- ipw(mods$ps_mod, mods$outcome_mod)
  grouped <- ipw(mods$ps_mod, mods$outcome_mod, .by = v)

  overall <- grouped$estimates[grouped$estimates$group == "overall", ]
  expect_identical(overall$effect, baseline$estimates$effect)
  expect_equal(
    overall$estimate,
    baseline$estimates$estimate,
    tolerance = 1e-8
  )

  # The stratum parameters and the stratum contrasts are stacked after the
  # overall ones and nothing already in the system depends on them, so the block
  # of the sandwich the overall rows read is the block the ungrouped fit read.
  expect_equal(overall$std.err, baseline$estimates$std.err, tolerance = 1e-6)
})

test_that(".by = NULL reports the frame an ungrouped fit reports", {
  mods <- fit_by_models(sim_by())
  baseline <- ipw(mods$ps_mod, mods$outcome_mod)
  explicit <- ipw(mods$ps_mod, mods$outcome_mod, .by = NULL)

  # The default has to be the absence of the feature rather than a grouping over
  # one stratum, so the whole frame is compared, the covariance it carries
  # included.
  expect_identical(explicit$estimates, baseline$estimates)
})

# ---- point estimates --------------------------------------------------------

test_that("a .by ate fit reports the stratum-specific risk differences and log risk ratios", {
  dat <- sim_by()
  mods <- fit_by_models(dat, outcome_rhs = by_outcome_rhs)
  res <- ipw(mods$ps_mod, mods$outcome_mod, .by = v)

  # The covariate in the outcome model is what makes this a test of the
  # population each mean is taken over: the counterfactual predictions vary
  # within a stratum, so restricting the average to the stratum's units gives an
  # answer that averaging over the whole sample, or over the stratum's exposed
  # units alone, does not.
  for (level in levels(dat$v)) {
    ref <- by_stratum_effects(mods$outcome_mod, dat, dat$v == level)
    group <- paste0("v = ", level)
    expect_equal(
      by_estimate(res$estimates, "rd", group),
      ref[["rd 1 vs 0"]],
      tolerance = 1e-8,
      label = paste("rd", group)
    )
    expect_equal(
      by_estimate(res$estimates, "log(rr)", group),
      ref[["log(rr) 1 vs 0"]],
      tolerance = 1e-8,
      label = paste("log(rr)", group)
    )
  }
})

test_that("a .by ate fit contrasts each stratum against the reference stratum", {
  dat <- sim_by()
  mods <- fit_by_models(dat, outcome_rhs = by_outcome_rhs)
  res <- ipw(mods$ps_mod, mods$outcome_mod, .by = v)

  ref0 <- by_stratum_effects(mods$outcome_mod, dat, dat$v == "0")
  ref1 <- by_stratum_effects(mods$outcome_mod, dat, dat$v == "1")
  group <- "v = 1 vs v = 0"

  expect_equal(
    by_estimate(res$estimates, "rd", group),
    ref1[["rd 1 vs 0"]] - ref0[["rd 1 vs 0"]],
    tolerance = 1e-8
  )
  expect_equal(
    by_estimate(res$estimates, "log(rr)", group),
    ref1[["log(rr) 1 vs 0"]] - ref0[["log(rr) 1 vs 0"]],
    tolerance = 1e-8
  )
})

test_that("a .by att fit weights each stratum mean by the tilt within the stratum", {
  dat <- sim_by()
  mods <- fit_by_models(dat, estimand = "att", outcome_rhs = by_outcome_rhs)
  res <- ipw(mods$ps_mod, mods$outcome_mod, .by = v)
  tilt <- by_fitted_ps(mods$ps_mod)

  expect_identical(res$estimand, "att")

  # The att stratum mean is the counterfactual prediction averaged over the units
  # of the stratum with weight e(x), which is the estimand tilt multiplied by the
  # stratum indicator. The covariate in the outcome model is what separates that
  # from the untilted stratum mean; without it the tilt divides out and this
  # comparison would hold whether or not the implementation applied one.
  refs <- lapply(levels(dat$v), function(level) {
    by_stratum_effects(mods$outcome_mod, dat, dat$v == level, tilt = tilt)
  })
  names(refs) <- levels(dat$v)

  for (level in levels(dat$v)) {
    group <- paste0("v = ", level)
    expect_equal(
      by_estimate(res$estimates, "rd", group),
      refs[[level]][["rd 1 vs 0"]],
      tolerance = 1e-8,
      label = paste("rd", group)
    )
    expect_equal(
      by_estimate(res$estimates, "log(rr)", group),
      refs[[level]][["log(rr) 1 vs 0"]],
      tolerance = 1e-8,
      label = paste("log(rr)", group)
    )
  }

  expect_equal(
    by_estimate(res$estimates, "rd", "v = 1 vs v = 0"),
    refs[["1"]][["rd 1 vs 0"]] - refs[["0"]][["rd 1 vs 0"]],
    tolerance = 1e-8
  )
})

test_that("a .by fit on a continuous outcome reports one diff row per stratum", {
  dat <- sim_by()
  mods <- fit_by_models(dat, outcome_family = "gaussian")
  res <- ipw(mods$ps_mod, mods$outcome_mod, .by = v)

  expect_identical(
    res$estimates$effect,
    c("mean", "mean", "diff", rep("mean", 4), "diff", "diff", "diff")
  )
  expect_identical(
    res$estimates$group,
    c(
      rep("overall", 3),
      rep("v = 0", 2),
      rep("v = 1", 2),
      "v = 0",
      "v = 1",
      "v = 1 vs v = 0"
    )
  )

  # A linear outcome model has m1 - m0 constant within a stratum, so no
  # comparison made under one can pin the weights the stratum mean averages
  # with: the tilted mean, the untilted mean, and the mean over any subset of
  # the stratum all return the same difference. What this test pins is the row
  # shape and the closed form below; the binary-outcome tests above carry the
  # pin on the averaging population and the tilt.
  ref0 <- by_stratum_effects(mods$outcome_mod, dat, dat$v == "0")
  ref1 <- by_stratum_effects(mods$outcome_mod, dat, dat$v == "1")
  expect_equal(
    by_estimate(res$estimates, "diff", "v = 0"),
    ref0[["diff 1 vs 0"]],
    tolerance = 1e-8
  )
  expect_equal(
    by_estimate(res$estimates, "diff", "v = 1"),
    ref1[["diff 1 vs 0"]],
    tolerance = 1e-8
  )

  # A linear outcome model of the form y ~ z * v predicts a within-stratum
  # difference of beta_z in the reference stratum and beta_z + beta_zv in the
  # other, whatever the covariate values are, so the stratum contrast is the
  # fitted interaction coefficient exactly.
  expect_equal(
    by_estimate(res$estimates, "diff", "v = 1 vs v = 0"),
    unname(coef(mods$outcome_mod)[["z:v1"]]),
    tolerance = 1e-8
  )
})

test_that("a .by contrast recovers the simulated difference in effects", {
  dat <- sim_by_het()
  ps_mod <- glm(z ~ x + v, data = dat, family = binomial())
  wts <- withr::with_options(list(propensity.quiet = TRUE), wt_ate(ps_mod))
  outcome_mod <- lm(y ~ z * v + x, data = dat, weights = wts)
  res <- ipw(ps_mod, outcome_mod, .by = v)

  group <- "v = 1 vs v = 0"
  got <- by_estimate(res$estimates, "diff", group)
  se <- by_std_err(res$estimates, "diff", group)

  # The individual effects are stored by the simulator, so the quantity the
  # stratum contrast estimates is available exactly rather than as a target the
  # fit is compared against loosely.
  tau <- dat$y1 - dat$y0
  oracle <- mean(tau[dat$v == "1"]) - mean(tau[dat$v == "0"])
  expect_equal(oracle, 1.5, tolerance = 1e-12)

  # The outcome model is linear, so the contrast the fit reports is the fitted
  # interaction coefficient, which is 1.4934 on this fixture. The comparison
  # against the simulation is therefore a comparison of a known number against a
  # known number, and the tolerances only have to cover sampling noise.
  expect_equal(got, unname(coef(outcome_mod)[["z:v1"]]), tolerance = 1e-8)
  expect_lt(abs(got - oracle), 0.1)
  expect_lt(abs(got - oracle), 3 * se)
})

# ---- standard errors and labels ---------------------------------------------

test_that("a .by fit reports a usable standard error for every row", {
  mods <- fit_by_models(sim_by())
  res <- ipw(mods$ps_mod, mods$outcome_mod, .by = v)
  est <- res$estimates

  expect_true(all(is.finite(est$std.err)))
  expect_true(all(est$std.err > 0))
  expect_true(all(is.finite(est$ci.lower)))
  expect_true(all(is.finite(est$ci.upper)))
  expect_true(all(est$ci.lower < est$ci.upper))

  # The stratum rows and the stratum contrasts are stacked parameters, so the
  # sandwich covers them and the standard errors the table reports are its
  # diagonal.
  expect_equal(sqrt(diag(vcov(res))), est$std.err, ignore_attr = TRUE)
})

test_that("a .by fit's covariance couples the groups it reports", {
  mods <- fit_by_models(sim_by(), outcome_rhs = by_outcome_rhs)
  res <- ipw(mods$ps_mod, mods$outcome_mod, .by = v)
  covariance <- vcov(res)

  # Every reported row is a function of one outcome model and one propensity
  # score model, fit to one sample and solved as one stacked system, so rows from
  # different groups covary. A per-stratum refit assembled into a block-diagonal
  # matrix would report exact zeros in these entries while matching its own
  # standard errors everywhere, so the off-diagonal is what tells the two apart.
  #
  # The floor is absolute and far below any covariance shared parameters
  # generate here, where the variances themselves are of order 1e-3. What it
  # excludes is the structural zero, not a small number.
  couples <- list(
    c("rd 1 vs 0 v = 0", "rd 1 vs 0 v = 1"),
    c("log(rr) 1 vs 0 v = 0", "log(rr) 1 vs 0 v = 1"),
    c("rd 1 vs 0 overall", "rd 1 vs 0 v = 1"),
    c("rd 1 vs 0 v = 1", "rd 1 vs 0 v = 1 vs v = 0"),
    c("mean 1 v = 0", "mean 1 v = 1"),
    c("mean 0 overall", "rd 1 vs 0 v = 1")
  )
  for (pair in couples) {
    entry <- covariance[pair[[1]], pair[[2]]]
    expect_true(is.finite(entry), label = paste(pair, collapse = " with "))
    expect_gt(abs(entry), 1e-8, label = paste(pair, collapse = " with "))
  }

  # The block is a covariance, so it agrees with itself across the diagonal.
  expect_equal(covariance, t(covariance), tolerance = 1e-12)
})

test_that("a .by fit labels its coefficients, covariance, and printed rows alike", {
  mods <- fit_by_models(sim_by())
  res <- ipw(mods$ps_mod, mods$outcome_mod, .by = v)

  # A row's identity is the effect measure, the contrast it names, and the
  # subgroup, in that order, which is what the causalgenerics labelling contract
  # pastes.
  labels <- paste(
    res$estimates$effect,
    res$estimates$contrast,
    res$estimates$group
  )
  expect_identical(anyDuplicated(labels), 0L)
  expect_identical(names(coef(res)), labels)
  expect_identical(dimnames(vcov(res)), list(labels, labels))
  expect_identical(rownames(confint(res)), labels)
  expect_identical(
    dimnames(attr(res$estimates, "ipw_vcov", exact = TRUE)),
    list(labels, labels)
  )

  # Every row is printed exactly once. Without the count, the row for
  # "rd 1 vs 0 v = 1 vs v = 0" would answer for the row for "rd 1 vs 0 v = 1".
  expect_printed_labels_once(res, labels)
})

test_that("the conditional reading of a .by fit is the ungrouped fit's", {
  mods <- fit_by_models(sim_by())
  plain <- causalgenerics::as_conditional(ipw(mods$ps_mod, mods$outcome_mod))
  grouped <- causalgenerics::as_conditional(
    ipw(mods$ps_mod, mods$outcome_mod, .by = v)
  )

  # `.by` adds stacked parameters after the outcome block and nothing in that
  # block depends on them, so the coefficient surface and the covariance the
  # conditional reading reports are the ones the ungrouped fit reports.
  expect_identical(coef(grouped), coef(plain))
  expect_equal(vcov(grouped), vcov(plain), tolerance = 1e-8)
})

# ---- the tidier surfaces ----------------------------------------------------

test_that("as.data.frame() heads its subgroup column after the term column", {
  mods <- fit_by_models(sim_by())
  res <- ipw(mods$ps_mod, mods$outcome_mod, .by = v)

  tbl <- as.data.frame(res)
  expect_identical(
    names(tbl),
    c(
      "term",
      "contrast",
      "group",
      "estimate",
      "std.error",
      "statistic",
      "p.value"
    )
  )
  expect_identical(tbl$term, res$estimates$effect)
  expect_identical(tbl$group, res$estimates$group)

  # An interval is appended to the table rather than rearranging it, so the
  # subgroup column keeps its place.
  bounded <- as.data.frame(res, conf.int = TRUE)
  expect_identical(
    names(bounded),
    c(
      "term",
      "contrast",
      "group",
      "estimate",
      "std.error",
      "statistic",
      "p.value",
      "conf.low",
      "conf.high"
    )
  )
})

test_that("tidy() carries the subgroup column", {
  mods <- fit_by_models(sim_by())
  res <- ipw(mods$ps_mod, mods$outcome_mod, .by = v)

  tidied <- tidy(res)
  expect_s3_class(tidied, "tbl_df")
  expect_identical(
    names(tidied),
    c(
      "term",
      "contrast",
      "group",
      "component",
      "estimate",
      "std.error",
      "statistic",
      "p.value"
    )
  )
  expect_identical(tidied$group, res$estimates$group)

  # `component` repeats the subgroup under the name `mice::pool()` keys on.
  expect_identical(tidied$component, tidied$group)
})

# ---- refusals ---------------------------------------------------------------
#
# Every refusal below is raised before the outcome model is inspected for an
# exposure-by-modifier term, so a fixture that would also draw that warning
# raises the error alone. `expect_no_warning()` pins that order: a request the
# function will not answer is refused rather than diagnosed first.

test_that(".by refuses linearization standard errors", {
  dat <- sim_by()
  mods <- fit_by_models(dat, outcome_rhs = "z")

  expect_no_warning(expect_error(
    ipw(
      mods$ps_mod,
      mods$outcome_mod,
      se_method = "linearization",
      .by = v
    ),
    class = "propensity_ipw_by_method_error"
  ))
  expect_propensity_error(
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization", .by = v)
  )
})

test_that(".by refuses a continuous exposure", {
  dat <- sim_by_continuous()
  ps_mod <- lm(a ~ x1 + v, data = dat)
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(
      as.double(fitted(ps_mod)),
      dat$a,
      exposure_type = "continuous",
      stabilize = TRUE
    )
  )
  msm <- lm(yc ~ a, data = dat, weights = wts)

  expect_no_warning(expect_error(
    ipw(ps_mod, msm, .by = v),
    class = "propensity_ipw_by_exposure_error"
  ))
  expect_propensity_error(ipw(ps_mod, msm, .by = v))
})

test_that(".by refuses a selection that does not name exactly one modifier", {
  dat <- sim_by()
  # Both columns the selection reaches are in the outcome model's frame, so what
  # is wrong with the request is how many it names rather than a name that is
  # not there, which tidyselect reports on its own terms. The model carries no
  # exposure-by-modifier term, so a request that did settle on one column would
  # draw the interaction warning, and `expect_no_warning()` pins that the count
  # is refused before the model is inspected for one.
  mods <- fit_by_models(dat, outcome_rhs = "z + v + x1")

  expect_no_warning(expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, .by = c(v, x1)),
    class = "propensity_ipw_by_arg_error"
  ))
  expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, .by = c(v, x1)),
    class = "propensity_error"
  )
  expect_propensity_error(ipw(mods$ps_mod, mods$outcome_mod, .by = c(v, x1)))

  # A selection reaching no column at all is the same refusal, and it has to be
  # one: `.by` names a modifier or it names nothing, and naming nothing is what
  # the `NULL` default already says. A helper that matched no column would
  # otherwise report the ungrouped fit as though that had been asked for.
  expect_no_warning(expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, .by = starts_with("nomatch")),
    class = "propensity_ipw_by_arg_error"
  ))
  expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, .by = starts_with("nomatch")),
    class = "propensity_error"
  )

  # The remedy has to follow the count. Crossing two variables with
  # `interaction()` is advice for a selection that reached more than one column;
  # a selection that reached none has nothing to cross, and the thing to do is
  # to name a column that is there.
  expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, .by = starts_with("nomatch")),
    regexp = "matched no column"
  )
  expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, .by = c(v, x1)),
    regexp = "interaction"
  )
  expect_propensity_error(
    ipw(mods$ps_mod, mods$outcome_mod, .by = starts_with("nomatch"))
  )
})

test_that(".by refuses a modifier with missing values", {
  dat <- sim_by()
  dat$w <- factor(rep(c("lo", "hi"), length.out = nrow(dat)))
  dat$w[1] <- NA
  mods <- fit_by_models(dat)

  # The modifier is read from `.data` when it is supplied, so a column neither
  # model was fit with can still name the strata, and a missing value in it names
  # a stratum that is not one.
  expect_no_warning(expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, .data = dat, .by = w),
    class = "propensity_ipw_by_missing_error"
  ))
  expect_propensity_error(
    ipw(mods$ps_mod, mods$outcome_mod, .data = dat, .by = w)
  )
})

test_that(".by refuses a numeric modifier", {
  dat <- sim_by()
  # The outcome model carries the exposure-by-modifier term, so the only thing
  # wrong with the request is the type of the modifier.
  mods <- fit_by_models(dat, outcome_rhs = "z * x1")

  expect_no_warning(expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, .by = x1),
    class = "propensity_ipw_by_type_error"
  ))
  expect_propensity_error(ipw(mods$ps_mod, mods$outcome_mod, .by = x1))
})

test_that(".by refuses a stratum missing an exposure level", {
  dat <- sim_by()
  # Every unit of stratum "b" is exposed, so that stratum holds no unexposed arm
  # to contrast against and its effect is not estimable from the data. The
  # propensity score model is fit without the modifier, since a covariate that
  # separates the exposure would leave that model with no finite fit and report
  # something else.
  dat$g <- factor(ifelse(dat$z == 1 & dat$x1 > 0, "b", "a"))
  mods <- fit_by_models(dat, ps_rhs = "x1", outcome_rhs = "z + g")

  expect_no_warning(expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, .data = dat, .by = g),
    class = "propensity_ipw_by_levels_error"
  ))
  # The remedy is a coarser modifier, and the message has to say so: the fit
  # cannot be rescued by refitting either model.
  expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, .data = dat, .by = g),
    regexp = "coars"
  )
  expect_propensity_error(
    ipw(mods$ps_mod, mods$outcome_mod, .data = dat, .by = g)
  )
})

test_that(".by warns when the outcome model has no exposure-by-modifier term", {
  dat <- sim_by()
  mods <- fit_by_models(dat, outcome_rhs = "z + v")

  # An outcome model with no interaction forces the same effect on every
  # stratum, which is almost never what a request for stratum-specific effects
  # means. It is a warning rather than an error: the model as specified is what
  # the g-computation reports, and the fit still returns.
  expect_warning(
    res <- ipw(mods$ps_mod, mods$outcome_mod, .by = v),
    class = "propensity_ipw_by_interaction_warning"
  )
  expect_s3_class(res, "ipw")
  expect_true("group" %in% names(res$estimates))

  expect_propensity_warning(ipw(mods$ps_mod, mods$outcome_mod, .by = v))
})

test_that(".by reports a stabilizer that conditions on nothing", {
  dat <- sim_by()
  mods <- fit_by_models(
    dat,
    outcome_rhs = by_outcome_rhs,
    stabilize = TRUE
  )

  # The default stabilizer is the marginal probability of the exposure, which
  # conditions on nothing: it tightens the weights by the little the whole
  # sample explains and by nothing the modifier explains. A fit reporting
  # effects within the strata of a modifier is the case where a numerator
  # conditioning on that modifier is worth having, so the fit reports what it
  # was given rather than leaving the reader to notice.
  #
  # It is a warning rather than an error, for the reason the missing
  # interaction term is one: a numerator that conditions on nothing is a
  # constant within each exposure arm, which leaves the estimator consistent
  # for the same stratum effects, and the fit still returns.
  expect_warning(
    res <- ipw(mods$ps_mod, mods$outcome_mod, .by = v),
    class = "propensity_ipw_by_stabilizer_warning"
  )
  expect_s3_class(res, "ipw")
  expect_true("group" %in% names(res$estimates))
  expect_true(all(is.finite(res$estimates$estimate)))
})

test_that(".by says nothing about a numerator that reads the modifier", {
  dat <- sim_by()

  # The numerator the `ipw()` documentation recommends here: the probability of
  # the exposure each unit took given the modifier, which conditions on a
  # variable the outcome model reads and on nothing else.
  num_mod <- glm(z ~ v, data = dat, family = binomial())
  p_v <- as.numeric(fitted(num_mod))
  score <- ifelse(dat$z == 1, p_v, 1 - p_v)

  conditional <- fit_by_models(
    dat,
    outcome_rhs = by_outcome_rhs,
    stabilize = TRUE,
    stab_score = score
  )
  expect_no_warning(
    res <- ipw(conditional$ps_mod, conditional$outcome_mod, .by = v),
    class = "propensity_ipw_by_stabilizer_warning"
  )
  expect_s3_class(res, "ipw")

  # Unstabilized weights have no numerator to report on, so they are silent as
  # well.
  plain <- fit_by_models(dat, outcome_rhs = by_outcome_rhs)
  expect_no_warning(
    ipw(plain$ps_mod, plain$outcome_mod, .by = v),
    class = "propensity_ipw_by_stabilizer_warning"
  )

  # So is a stabilized fit that reports no effects within strata.
  stabilized <- fit_by_models(
    dat,
    outcome_rhs = by_outcome_rhs,
    stabilize = TRUE
  )
  expect_no_warning(
    ipw(stabilized$ps_mod, stabilized$outcome_mod),
    class = "propensity_ipw_by_stabilizer_warning"
  )
})

test_that("the stabilizer report names the modifier it was not built on", {
  dat <- sim_by()
  mods <- fit_by_models(
    dat,
    outcome_rhs = by_outcome_rhs,
    stabilize = TRUE
  )

  expect_propensity_warning(ipw(mods$ps_mod, mods$outcome_mod, .by = v))
})

test_that(".by reports a numerator model that does not read the modifier", {
  dat <- sim_by()

  # A model carries the terms it reads, which a score does not, so the report a
  # marginal numerator gets can be made of a model as well: a numerator of the
  # exposure on the covariate alone conditions on nothing the modifier
  # explains, which is the hazard the report exists for, and it is the default
  # stabilizer's hazard whatever shape the numerator arrived in.
  blind <- fit_by_models(
    dat,
    outcome_rhs = by_outcome_rhs,
    stabilize = glm(z ~ x1, data = dat, family = binomial())
  )

  expect_warning(
    res <- ipw(blind$ps_mod, blind$outcome_mod, .by = v),
    class = "propensity_ipw_by_stabilizer_warning"
  )
  expect_s3_class(res, "ipw")
  expect_true(all(is.finite(res$estimates$estimate)))
})

test_that(".by says nothing about a numerator model that reads the modifier", {
  dat <- sim_by()

  reading <- fit_by_models(
    dat,
    outcome_rhs = by_outcome_rhs,
    stabilize = glm(z ~ v, data = dat, family = binomial())
  )
  expect_no_warning(
    ipw(reading$ps_mod, reading$outcome_mod, .by = v),
    class = "propensity_ipw_by_stabilizer_warning"
  )

  # The modifier is read whether it enters the numerator on its own or through
  # a transformation of it, since either way the numerator varies with it.
  transformed <- fit_by_models(
    dat,
    outcome_rhs = by_outcome_rhs,
    stabilize = glm(z ~ x1 + factor(v), data = dat, family = binomial())
  )
  expect_no_warning(
    ipw(transformed$ps_mod, transformed$outcome_mod, .by = v),
    class = "propensity_ipw_by_stabilizer_warning"
  )
})

test_that("the stabilizer report names the terms the numerator model read", {
  dat <- sim_by()
  blind <- fit_by_models(
    dat,
    outcome_rhs = by_outcome_rhs,
    stabilize = glm(z ~ x1, data = dat, family = binomial())
  )

  expect_propensity_warning(ipw(blind$ps_mod, blind$outcome_mod, .by = v))
})

test_that("the stabilizer report reads an intercept-only numerator as marginal", {
  dat <- sim_by()

  # An intercept-only model reports terms and reads none: it is the marginal
  # numerator fit as a model, and the report must say so in a whole sentence
  # rather than interpolating an empty vector where the terms would go.
  marginal_as_model <- fit_by_models(
    dat,
    outcome_rhs = by_outcome_rhs,
    stabilize = glm(z ~ 1, data = dat, family = binomial())
  )

  expect_propensity_warning(ipw(
    marginal_as_model$ps_mod,
    marginal_as_model$outcome_mod,
    .by = v
  ))
})
