skip_on_cran()

# Tests for `ipw()` with an `mgcv::gam()` propensity score model of a continuous
# exposure. The stacked system reads an additive fit as penalized least squares
# with its smoothing parameters held at the values the fit chose: the design is
# `predict(type = "lpmatrix")`, the penalty is the sum of `sp[j] * S[[j]]` over
# the fitted smooths, and the equation the coefficients solve is
#
#   X'(a - X alpha) - S_lambda alpha = 0.
#
# The penalty is not a sum over observations, so it is spread evenly across the
# columns of the psi matrix; the column sums are what the equation says and the
# bread picks up `(X'X + S_lambda) / n`.
#
# Holding the smoothing parameters fixed is what makes the sandwich writable at
# all, and it is also the approximation. A simulation settled the terms before
# the route was opened: on identical data the coverage tracks the `glm` route
# the package already supports to within one to two points, and fixing the
# smoothing choice costs one to three percent of the standard error at n = 500.
# Four limitations came out of it, and the three that can be measured are pinned
# below.
#
#   1. The variance conditions on the smoothing parameters rather than
#      estimating them, so a fit handed those parameters reports what the fit
#      that chose them reports.
#   2. It is the frequentist variance and not mgcv's Bayesian `Vp`, so the
#      propensity score block reads as `vcov(fit, freq = TRUE)` rather than as
#      `vcov(fit)`.
#   3. The envelope is the one the `glm` route has: a gaussian family, an
#      identity or log link, and no prior weights.
#   4. Coverage degrades as the weights grow tails, whatever the dose model is.
#      That is a property of the weights rather than of this route, and no test
#      here can pin it.

# ---- data simulator ---------------------------------------------------------

# A dose whose conditional mean is a cubic in one covariate and a quadratic in
# the other, which is what an additive fit is reached for: smooth, nonlinear,
# and not a term any formula here writes. The scale keeps the marginal dose
# variance below twice the conditional variance, where stabilized density-ratio
# weights have a second moment at all. `Apos` is the same dose shifted to be
# positive everywhere, which a log-link fit needs to start its iteration.
sim_gam_dose <- function(seed = 11, n = 400) {
  withr::local_seed(seed)
  x1 <- runif(n, -2, 2)
  x2 <- runif(n, -2, 2)
  A <- 1 + 0.6 * (0.4 * x1^3 - 0.8 * x1 + 0.6 * x2^2 - 0.5 * x2) + rnorm(n)
  yc <- 2 + A + 0.8 * x1 + 0.5 * x2^2 + rnorm(n)
  data.frame(x1, x2, A, yc, Apos = A + 6)
}

# ---- model fitting ----------------------------------------------------------

gam_dose_weights <- function(fitted_ps, a) {
  withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(fitted_ps, a, exposure_type = "continuous", stabilize = TRUE)
  )
}

# Stabilized continuous ATE weights from a fitted dose model, and the weighted
# marginal structural model they fit. Every fixture in this file is one dose
# model and one marginal structural model of the dose alone, so the reported
# slope is the coefficient the outcome model already holds.
fit_gam_models <- function(dat, ps_mod, exposure = "A", outcome = "yc") {
  wts <- gam_dose_weights(as.double(fitted(ps_mod)), dat[[exposure]])
  outcome_mod <- lm(
    stats::reformulate(exposure, response = outcome),
    data = dat,
    weights = wts
  )

  list(ps_mod = ps_mod, outcome_mod = outcome_mod, wts = wts)
}

# The stabilized normal ratio the weights are, written out by hand: the marginal
# density of the dose over its conditional density at the fit's own mean, both
# spread by the pooled residual root mean square.
gam_hand_weights <- function(mu, a) {
  stats::dnorm(a, mean(a), sqrt(mean((a - mean(a))^2))) /
    stats::dnorm(a, mu, sqrt(mean((a - mu)^2)))
}

# ---- assertion helpers ------------------------------------------------------

# The stacked system is seeded at the fits' own parameters, so every equation in
# it has to be at its root there. A propensity score block written without the
# penalty sits away from zero here, and the solve would walk the coefficients
# off the additive fit and report a dose model nobody fit.
expect_gam_root_seeded <- function(ps_mod, outcome_mod, wts) {
  spec <- ipw_spec_continuous(ps_mod, outcome_mod)
  layout <- ipw_theta_layout(spec)
  mat <- build_ipw_psi(spec, layout)(layout$init)

  testthat::expect_true(is.matrix(mat))
  testthat::expect_identical(dim(mat), c(length(layout$init), spec$n))
  testthat::expect_false(anyNA(mat))
  testthat::expect_true(all(abs(rowSums(mat)) / spec$n < 1e-8))
  testthat::expect_equal(
    as.double(ipw_weights_at_init(spec, layout)),
    as.double(wts),
    tolerance = 1e-12
  )

  invisible(layout)
}

# ---- end to end -------------------------------------------------------------

test_that("ipw() stacks a gam dose model and reports the weighted slope", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()
  ps_mod <- mgcv::gam(A ~ s(x1) + s(x2), data = dat, method = "REML")
  mods <- fit_gam_models(dat, ps_mod)

  # The weights are the ratio the record says they are, computed here from the
  # additive fit's conditional means without going through the package, and the
  # estimate is the slope the model those weights fit already reports.
  hand <- gam_hand_weights(as.double(fitted(ps_mod)), dat$A)
  expect_equal(as.double(mods$wts), hand, tolerance = 1e-12)
  hand_msm <- lm(yc ~ A, data = dat, weights = hand)

  res <- ipw(mods$ps_mod, mods$outcome_mod)

  expect_s3_class(res, "ipw")
  expect_identical(res$se_method, "mestimation")
  expect_identical(res$estimand, "ate")
  expect_identical(nrow(res$estimates), 1L)
  expect_identical(res$estimates$effect, "slope")
  expect_equal(
    res$estimates$estimate,
    unname(coef(hand_msm)[["A"]]),
    tolerance = 1e-8
  )
  expect_true(is.finite(res$estimates$std.err))
  expect_gt(res$estimates$std.err, 0)
})

test_that("the solved system stays on the gam's own coefficients", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()
  ps_mod <- mgcv::gam(A ~ s(x1) + s(x2), data = dat, method = "REML")
  mods <- fit_gam_models(dat, ps_mod)

  expect_gam_root_seeded(mods$ps_mod, mods$outcome_mod, mods$wts)

  res <- ipw(mods$ps_mod, mods$outcome_mod)
  theta <- coef(res$fit)
  ps_block <- theta[seq_along(coef(ps_mod))]
  expect_equal(unname(ps_block), unname(coef(ps_mod)), tolerance = 1e-8)

  # What the penalty is worth: the same basis fit by least squares alone sits
  # well away from where the smoothing put it, so a block written without the
  # penalty would be caught by the comparison above rather than agreeing with it
  # to eight places.
  basis <- stats::predict(ps_mod, type = "lpmatrix")
  unpenalized <- stats::lm.fit(x = basis, y = dat$A)$coefficients
  expect_gt(max(abs(coef(ps_mod) - unpenalized)), 0.05)
})

test_that("a gam dose model reaches the same fit through .data", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()
  ps_mod <- mgcv::gam(A ~ s(x1) + s(x2), data = dat, method = "REML")
  mods <- fit_gam_models(dat, ps_mod)

  # An additive fit's design is a smooth basis rather than the columns its
  # formula names, so a `.data` rebuild has to ask the fit for the basis at the
  # rows it was handed rather than re-evaluating the formula. Both routes read
  # the same rows, so they are the same fit.
  expect_equal(
    ipw(mods$ps_mod, mods$outcome_mod, .data = dat)$estimates,
    ipw(mods$ps_mod, mods$outcome_mod)$estimates,
    tolerance = 1e-10
  )
})

test_that("a gam numerator model is estimated at its own penalized score", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()
  ps_mod <- mgcv::gam(A ~ s(x1) + s(x2), data = dat, method = "REML")
  num_mod <- mgcv::gam(A ~ s(x1), data = dat, method = "REML")

  # A numerator model goes through the registry the propensity score model goes
  # through, so an additive fit is stacked there on the same terms rather than
  # refused in one argument and accepted in the other. Its coefficients are the
  # root of its own penalized score, and a block that dropped the penalty would
  # walk them off the fit and rebuild a numerator nobody estimated.
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(
      as.double(fitted(ps_mod)),
      dat$A,
      exposure_type = "continuous",
      stabilize = num_mod
    )
  )
  outcome_mod <- lm(yc ~ A, data = dat, weights = wts)

  layout <- expect_gam_root_seeded(ps_mod, outcome_mod, wts)

  res <- muffle_coverage_warning(ipw(ps_mod, outcome_mod))
  theta <- coef(res$fit)
  numerator_block <- theta[layout$idx$stab][seq_along(coef(num_mod))]
  expect_equal(
    unname(numerator_block),
    unname(coef(num_mod)),
    tolerance = 1e-8
  )
  expect_equal(
    res$estimates$estimate,
    unname(coef(outcome_mod)[["A"]]),
    tolerance = 1e-8
  )
})

# ---- the design an additive fit is read at ----------------------------------

# The design count comes from `count_gam_designs()` in helper-gam-design.R,
# which the two-model route's file reads as well.

test_that("ipw() reads an additive dose model's design once", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()
  ps_mod <- mgcv::gam(A ~ s(x1) + s(x2), data = dat, method = "REML")
  mods <- fit_gam_models(dat, ps_mod)

  # The design is a property of the fit, so one call needs one of them: the
  # penalized score the registry checks the fit against, and the design the psi
  # function multiplies its coefficients by, are the same matrix. Building it
  # again for each reader is the whole of the difference between this route and
  # the least squares one it otherwise matches.
  counted <- count_gam_designs(ipw(mods$ps_mod, mods$outcome_mod))

  expect_identical(counted$builds, 1L)

  # Counting the builds does not change what the call reports.
  expect_equal(
    counted$value$estimates$estimate,
    unname(coef(mods$outcome_mod)[["A"]]),
    tolerance = 1e-8
  )
})

test_that("ipw() reads each additive model's design once when two are stacked", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()
  ps_mod <- mgcv::gam(A ~ s(x1) + s(x2), data = dat, method = "REML")
  num_mod <- mgcv::gam(A ~ s(x1), data = dat, method = "REML")

  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(
      as.double(fitted(ps_mod)),
      dat$A,
      exposure_type = "continuous",
      stabilize = num_mod
    )
  )
  outcome_mod <- lm(yc ~ A, data = dat, weights = wts)

  # A numerator model is a second additive fit with a design of its own, so the
  # count is one per fit rather than one per call. Reading it off the model it
  # belongs to is also what keeps the two apart: a numerator block multiplied
  # by the propensity score model's design would rebuild a numerator nobody fit.
  counted <- count_gam_designs(muffle_coverage_warning(ipw(
    ps_mod,
    outcome_mod
  )))

  expect_identical(counted$builds, 2L)

  theta <- coef(counted$value$fit)
  layout <- ipw_theta_layout(ipw_spec_continuous(ps_mod, outcome_mod))
  expect_equal(
    unname(theta[layout$idx$stab][seq_along(coef(num_mod))]),
    unname(coef(num_mod)),
    tolerance = 1e-8
  )
})

test_that("the gam route reports the estimates and errors it reports today", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()

  # The values below are what each of the three additive shapes reports on the
  # platform they were recorded on. How often the design is built is arithmetic
  # the answer must not see, so a route that builds it once has to reproduce
  # them; the shapes are pinned together because they read the design in
  # different places. The tolerance is looser than the recording because REML
  # fits drift in their last digits across BLAS implementations, while a design
  # built differently moves these values by orders more than the tolerance or
  # not at all.
  identity_mods <- fit_gam_models(
    dat,
    mgcv::gam(A ~ s(x1) + s(x2), data = dat, method = "REML")
  )
  identity_res <- ipw(identity_mods$ps_mod, identity_mods$outcome_mod)
  expect_equal(identity_res$estimates$estimate, 1.0735436968, tolerance = 1e-4)
  expect_equal(identity_res$estimates$std.err, 0.0534830856, tolerance = 1e-4)

  log_mods <- fit_gam_models(
    dat,
    mgcv::gam(
      Apos ~ s(x1) + s(x2),
      data = dat,
      family = gaussian(link = "log"),
      method = "REML"
    ),
    exposure = "Apos"
  )
  log_res <- ipw(log_mods$ps_mod, log_mods$outcome_mod)
  expect_equal(log_res$estimates$estimate, 1.0722820530, tolerance = 1e-4)
  expect_equal(log_res$estimates$std.err, 0.0528567734, tolerance = 1e-4)

  ps_mod <- mgcv::gam(A ~ s(x1) + s(x2), data = dat, method = "REML")
  num_mod <- mgcv::gam(A ~ s(x1), data = dat, method = "REML")
  num_wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(
      as.double(fitted(ps_mod)),
      dat$A,
      exposure_type = "continuous",
      stabilize = num_mod
    )
  )
  num_res <- muffle_coverage_warning(ipw(
    ps_mod,
    lm(yc ~ A, data = dat, weights = num_wts)
  ))
  expect_equal(num_res$estimates$estimate, 1.1204143741, tolerance = 1e-4)
  expect_equal(num_res$estimates$std.err, 0.0570892981, tolerance = 1e-4)
})

# ---- the least squares route, read as a gam ---------------------------------

test_that("a gam with no penalty reports what the lm route reports", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()

  # Smoothing parameters of zero leave the penalty out of the score, so the
  # additive fit is ordinary least squares on its own basis and the stacked
  # system is the one the `lm` route already writes. That is the single case
  # where the two are the same equations, so it is where the new block can be
  # held to the old one's arithmetic rather than to a band.
  gam_mod <- mgcv::gam(A ~ s(x1) + s(x2), data = dat, sp = c(0, 0))
  gam_fx <- fit_gam_models(dat, gam_mod)
  gam_res <- ipw(gam_fx$ps_mod, gam_fx$outcome_mod)

  basis <- stats::predict(gam_mod, type = "lpmatrix")[, -1, drop = FALSE]
  basis_dat <- as.data.frame(basis)
  names(basis_dat) <- paste0("b", seq_len(ncol(basis_dat)))
  basis_dat$A <- dat$A
  basis_dat$yc <- dat$yc
  lm_mod <- lm(
    stats::reformulate(paste0("b", seq_len(ncol(basis))), response = "A"),
    data = basis_dat
  )
  lm_fx <- fit_gam_models(basis_dat, lm_mod)
  lm_res <- ipw(lm_fx$ps_mod, lm_fx$outcome_mod)

  expect_equal(
    gam_res$estimates$estimate,
    lm_res$estimates$estimate,
    tolerance = 1e-8
  )
  expect_equal(
    gam_res$estimates$std.err,
    lm_res$estimates$std.err,
    tolerance = 1e-5
  )
})

# ---- the classes the registry reads as additive fits ------------------------

test_that("a bam dose model is stacked as the gam it is", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()

  # `bam()` is the same penalized fit computed for larger data, and it reports
  # its basis, its penalties, and its smoothing parameters exactly as `gam()`
  # does, so it is stacked through the same entry rather than refused for the
  # class it adds.
  ps_mod <- mgcv::bam(A ~ s(x1) + s(x2), data = dat, method = "fREML")
  mods <- fit_gam_models(dat, ps_mod)

  expect_gam_root_seeded(mods$ps_mod, mods$outcome_mod, mods$wts)

  res <- ipw(mods$ps_mod, mods$outcome_mod)
  theta <- coef(res$fit)
  expect_equal(
    unname(theta[seq_along(coef(ps_mod))]),
    unname(coef(ps_mod)),
    tolerance = 1e-8
  )
  expect_equal(
    res$estimates$estimate,
    unname(coef(mods$outcome_mod)[["A"]]),
    tolerance = 1e-8
  )
})

test_that("the gam component of a gamm fit is refused for the class it is", {
  skip_if_not_installed("mgcv")
  skip_if_not_installed("nlme")
  dat <- sim_gam_dose()

  # `gamm()` returns its additive part as a bare `gam`, without the `glm` and
  # `lm` classes every route here reads a model through, so it is refused where
  # a class is first read rather than anywhere the additive machinery would
  # recognize it. The remedy is to refit with `gam()` or `bam()`.
  ps_mod <- mgcv::gamm(A ~ s(x1) + s(x2), data = dat)$gam
  expect_identical(class(ps_mod), "gam")
  mods <- fit_gam_models(dat, ps_mod)

  err <- expect_error(
    ipw(mods$ps_mod, mods$outcome_mod),
    class = "propensity_method_error"
  )
  expect_match(conditionMessage(err), "gam", fixed = TRUE)
})

# ---- limitation 1: the variance conditions on the smoothing parameters ------

test_that("a gam handed its own smoothing parameters reports the same fit", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()

  chosen <- mgcv::gam(A ~ s(x1) + s(x2), data = dat, method = "REML")
  pinned <- mgcv::gam(A ~ s(x1) + s(x2), data = dat, sp = chosen$sp)

  # The stacked system reads the smoothing parameters as constants, so a fit
  # given them and a fit that chose them are the same equations and report the
  # same standard error. That is the approximation stated as an equality: the
  # uncertainty of having chosen them is carried by neither.
  #
  # A fit given every smoothing parameter records them in `full.sp` and leaves
  # `sp` empty, so the two are read off the fit rather than off one field.
  expect_length(pinned$sp, 0L)

  chosen_fx <- fit_gam_models(dat, chosen)
  chosen_res <- ipw(chosen_fx$ps_mod, chosen_fx$outcome_mod)
  pinned_fx <- fit_gam_models(dat, pinned)
  pinned_res <- ipw(pinned_fx$ps_mod, pinned_fx$outcome_mod)

  expect_equal(
    pinned_res$estimates$estimate,
    chosen_res$estimates$estimate,
    tolerance = 1e-8
  )
  # The two fits are the same equations rather than the same arithmetic: their
  # coefficients agree to fourteen places and the sandwich's derivatives are
  # taken by finite differences, so the standard errors agree to six rather than
  # exactly. What the limitation would cost if the choice were carried is one to
  # three percent, four orders of magnitude above this.
  expect_equal(
    pinned_res$estimates$std.err,
    chosen_res$estimates$std.err,
    tolerance = 1e-5
  )
})

# ---- limitation 2: the frequentist variance rather than mgcv's Vp -----------

test_that("the propensity score block is the frequentist variance", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()
  ps_mod <- mgcv::gam(A ~ s(x1) + s(x2), data = dat, method = "REML")
  mods <- fit_gam_models(dat, ps_mod)

  res <- ipw(mods$ps_mod, mods$outcome_mod)
  coefs <- seq_along(coef(ps_mod))
  block <- vcov(res$wt_mod)[coefs, coefs]

  # mgcv reports the Bayesian covariance of the smooth by default, which carries
  # the smoothing prior and is the wider of the two. What the sandwich
  # differentiates is the penalized score at fixed smoothing parameters, so the
  # block it reports is the frequentist reading: close to `freq = TRUE` and
  # nothing like the default.
  frequentist <- sqrt(diag(stats::vcov(ps_mod, freq = TRUE)))
  bayesian <- sqrt(diag(stats::vcov(ps_mod)))
  stacked <- sqrt(diag(block))

  expect_true(all(abs(stacked / frequentist - 1) < 0.15))
  expect_lt(min(stacked / bayesian), 0.7)
})

# ---- limitation 3: the envelope the glm route has ---------------------------

test_that("a log-link gam dose model is stacked at its own score", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()

  # A gaussian additive fit through a log link reads its conditional mean as the
  # exponential of the smooth, and its penalized score carries the chain rule,
  # so the equation the coefficients solve is one this system can still write.
  ps_mod <- mgcv::gam(
    Apos ~ s(x1) + s(x2),
    data = dat,
    family = gaussian(link = "log"),
    method = "REML"
  )
  mods <- fit_gam_models(dat, ps_mod, exposure = "Apos")

  expect_gam_root_seeded(mods$ps_mod, mods$outcome_mod, mods$wts)

  res <- ipw(mods$ps_mod, mods$outcome_mod)
  expect_equal(
    unname(coef(res$fit)[seq_along(coef(ps_mod))]),
    unname(coef(ps_mod)),
    tolerance = 1e-8
  )
  expect_true(is.finite(res$estimates$std.err))
  expect_gt(res$estimates$std.err, 0)
})

test_that("the registry refuses an additive fit of another family", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()
  dat$counts <- rpois(nrow(dat), exp(0.3 + 0.2 * dat$x1))

  # The density the weights divide by has one spread, which is what a gaussian
  # family says and no other one does. A `gam` is read through the registry the
  # way every other class is, so the family it was fit with is refused there
  # with the class the rest of the package refuses a family with.
  ps_mod <- mgcv::gam(counts ~ s(x1), data = dat, family = poisson())

  expect_error(
    ipw_continuous_model(ps_mod),
    class = "propensity_model_family_error"
  )

  # The same fit handed to `ipw()` never reaches the additive stack either. The
  # exposure a model implies is read off its family one step before either
  # registry, and a family that is neither of the two is refused there on the
  # family it has rather than on the links of the route it would otherwise have
  # reached.
  mods <- fit_gam_models(dat, ps_mod, exposure = "counts")

  expect_error(
    ipw(mods$ps_mod, mods$outcome_mod),
    class = "propensity_model_family_error"
  )
})

test_that("the registry refuses an additive fit through a link it cannot write", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()

  # The links a gaussian fit can be stacked through are the registry's rather
  # than the additive machinery's: an identity link is least squares, a log link
  # is the score deli writes for a normal model of `exp(X alpha)`, and the
  # remaining gaussian links are refused by name because the coefficients an
  # IRLS iteration stops at under them are not a tight enough root to seed the
  # solve from. An additive fit is held to that envelope and not a wider one.
  ps_mod <- mgcv::gam(
    Apos ~ s(x1) + s(x2),
    data = dat,
    family = gaussian(link = "inverse"),
    method = "REML"
  )

  expect_error(
    ipw_continuous_model(ps_mod),
    class = "propensity_ipw_link_error"
  )

  mods <- fit_gam_models(dat, ps_mod, exposure = "Apos")

  err <- expect_error(
    ipw(mods$ps_mod, mods$outcome_mod),
    class = "propensity_ipw_link_error"
  )
  expect_match(conditionMessage(err), "inverse", fixed = TRUE)
})

test_that("the registry refuses an additive fit whose penalty it cannot place", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()

  # The penalty subtracted from the score is read off the fit's smooth terms,
  # one matrix at a time, at the coefficients each term owns. A penalty attached
  # to a parametric term belongs to no smooth and records a smoothing parameter
  # those terms do not account for, so the fit is refused rather than stacked at
  # a score missing a term of the equation its coefficients solve.
  ps_mod <- mgcv::gam(
    A ~ s(x1) + x2,
    data = dat,
    paraPen = list(x2 = list(diag(1))),
    method = "REML"
  )
  mods <- fit_gam_models(dat, ps_mod)

  err <- expect_error(
    ipw(mods$ps_mod, mods$outcome_mod),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_s3_class(err, "propensity_method_error")

  expect_propensity_error(ipw(mods$ps_mod, mods$outcome_mod))
})

test_that("the registry refuses a parametric penalty held at a fixed value", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()

  # A fit handed some of its smoothing parameters records every penalty it holds
  # in `full.sp` and only the ones it chose in `sp`, so a parametric penalty
  # held fixed leaves `sp` exactly as long as the smooth terms are. Counting
  # against `sp` there would read the fit as one this path can place, and the
  # score it stacked would be missing the parametric penalty; the count is taken
  # against the full record whenever the fit keeps one.
  ps_mod <- mgcv::gam(
    A ~ s(x1) + x2,
    data = dat,
    paraPen = list(x2 = list(diag(1))),
    sp = c(2, -1),
    method = "REML"
  )
  expect_length(ps_mod$sp, 1L)
  expect_length(ps_mod$full.sp, 2L)

  mods <- fit_gam_models(dat, ps_mod)

  err <- expect_error(
    ipw(mods$ps_mod, mods$outcome_mod),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_s3_class(err, "propensity_method_error")
})

test_that("a gam handed some of its smoothing parameters is stacked", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()

  # Every penalty in this fit belongs to a smooth term, so it is stacked even
  # though one smoothing parameter was handed to it and the other was chosen.
  # `full.sp` holds both, in the order the penalties are placed, and the penalty
  # built from it puts the fit's own coefficients at the root of the score.
  ps_mod <- mgcv::gam(
    A ~ s(x1) + s(x2),
    data = dat,
    sp = c(0.5, -1),
    method = "REML"
  )
  expect_length(ps_mod$sp, 1L)
  expect_length(ps_mod$full.sp, 2L)
  expect_equal(unname(ps_mod$full.sp[[1]]), 0.5)

  mods <- fit_gam_models(dat, ps_mod)

  expect_gam_root_seeded(mods$ps_mod, mods$outcome_mod, mods$wts)

  res <- ipw(mods$ps_mod, mods$outcome_mod)
  expect_equal(
    unname(coef(res$fit)[seq_along(coef(ps_mod))]),
    unname(coef(ps_mod)),
    tolerance = 1e-8
  )
})

test_that("the registry refuses a gam holding a smoothing floor", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()

  # `min.sp` is a floor under the smoothing parameters, and the fit adds its
  # contribution to the penalty without recording it anywhere: `full.sp` is
  # documented as excluding that contribution, and the fitted object carries no
  # field holding it. The smoothing parameters read off such a fit therefore
  # rebuild a penalty the fit was never made under, its own coefficients are not
  # at the root of the score built from it, and a solve seeded there would walk
  # the propensity score block off the fit while reporting estimates that look
  # like any other. The count of the smoothing parameters says nothing about it,
  # so what catches it is the score itself.
  ps_mod <- mgcv::gam(
    A ~ s(x1) + s(x2),
    data = dat,
    min.sp = c(5, 5),
    method = "REML"
  )
  # Which shape the omission takes depends on the mgcv version: a newer fit
  # reports `full.sp` equal to `sp`, an older one reports no `full.sp` at all.
  # Under neither is the floor's contribution recorded, which is the fact the
  # refusal below rests on.
  expect_true(
    is.null(ps_mod$full.sp) ||
      isTRUE(all.equal(unname(ps_mod$full.sp), unname(ps_mod$sp)))
  )

  expect_false(ipw_continuous_model(ps_mod)$stackable)

  mods <- fit_gam_models(dat, ps_mod)

  err <- expect_error(
    ipw(mods$ps_mod, mods$outcome_mod),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_s3_class(err, "propensity_method_error")
  expect_match(conditionMessage(err), "min.sp", fixed = TRUE)

  expect_propensity_error(ipw(mods$ps_mod, mods$outcome_mod))
})

test_that("the registry refuses a smoothing floor too small to see", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()

  # The unrecorded contribution is the floor itself, so a floor small enough to
  # leave the fit close to the one it would have been moves the score by little.
  # The refusal is on whether the record reproduces the score rather than on how
  # far off it is, so a floor four orders of magnitude below the smoothing
  # parameters the fit chose is refused the same way.
  ps_mod <- mgcv::gam(
    A ~ s(x1) + s(x2),
    data = dat,
    min.sp = c(1e-4, 1e-4),
    method = "REML"
  )
  mods <- fit_gam_models(dat, ps_mod)

  expect_error(
    ipw(mods$ps_mod, mods$outcome_mod),
    class = "propensity_ipw_se_method_unavailable_error"
  )
})

test_that("a bam handed a smoothing floor is stacked as the fit it made", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()

  # `bam()` does not implement a smoothing floor under its default fREML
  # criterion: it says so and drops the argument, so what it returns is the fit
  # its recorded smoothing parameters describe. The check reads the score rather
  # than the arguments the call was written with, so this fit stacks. Under
  # REML, GCV.Cp, or ML `bam()` honors the floor, and such a fit is refused as a
  # `gam()` with one is.
  expect_warning(
    ps_mod <- mgcv::bam(
      A ~ s(x1) + s(x2),
      data = dat,
      min.sp = c(5, 5),
      method = "fREML"
    ),
    "min.sp"
  )

  mods <- fit_gam_models(dat, ps_mod)

  expect_gam_root_seeded(mods$ps_mod, mods$outcome_mod, mods$wts)

  res <- ipw(mods$ps_mod, mods$outcome_mod)
  expect_equal(
    unname(coef(res$fit)[seq_along(coef(ps_mod))]),
    unname(coef(ps_mod)),
    tolerance = 1e-8
  )
})

test_that("ipw() refuses a gam dose model fit with case weights", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()
  dat$w <- rep(c(1, 2), length.out = nrow(dat))

  # The stacked penalized score is unweighted, so a fit made under prior weights
  # is not at its root and the system would walk away from the coefficients the
  # user has. The refusal is the one the rest of the continuous path makes.
  ps_mod <- mgcv::gam(A ~ s(x1) + s(x2), data = dat, weights = w)
  mods <- fit_gam_models(dat, ps_mod)

  expect_error(
    ipw(mods$ps_mod, mods$outcome_mod),
    class = "propensity_ipw_ps_weights_error"
  )
})

# ---- the weights side -------------------------------------------------------

test_that("wt_ate() reads a gam fit and records the ratio it built", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()
  ps_mod <- mgcv::gam(A ~ s(x1) + s(x2), data = dat, method = "REML")

  # Pins behavior the package already has, which the stacked system now depends
  # on: the weights a `gam` gives are the ones its conditional means give, and
  # the record they carry is what the sandwich rebuilds them from.
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_mod, dat$A, exposure_type = "continuous", stabilize = TRUE)
  )

  expect_equal(
    as.double(wts),
    gam_hand_weights(as.double(fitted(ps_mod)), dat$A),
    tolerance = 1e-12
  )
  expect_identical(exposure_type(wts), "continuous")
  expect_true(is_stabilized(wts))
  expect_identical(density_meta(wts)$sigma, "pooled")
  expect_identical(density_meta(wts)$numerator, "marginal")
  expect_identical(format(density_meta(wts)$density), "normal")
})

# ---- an additive model of a binary exposure ---------------------------------
#
# A binomial `mgcv::gam()` reaches the binary route, which stacks it the way the
# continuous route stacks a gaussian one: at the penalized score its
# coefficients solve, with its smoothing parameters held at the values the fit
# reports. The design is `predict(type = "lpmatrix")`, the penalty is the sum of
# `sp[j] * S[[j]]` over the fitted smooths, and the equation is
#
#   X'(z - e(X alpha)) - S_lambda alpha = 0,
#
# spread across the columns of the psi matrix the way the gaussian route spreads
# its penalty. The variance is the frequentist sandwich of that system, and it
# carries none of the uncertainty of having chosen the smoothing parameters.

sim_gam_binary <- function(seed = 12, n = 500) {
  withr::local_seed(seed)
  x1 <- runif(n, -2, 2)
  x2 <- runif(n, -2, 2)
  x3 <- rnorm(n)
  z <- rbinom(n, 1, plogis(0.4 * x1^2 - 0.9 * x1 + 0.5 * x2 + 0.3 * x3))
  y <- rbinom(n, 1, plogis(-0.4 + 0.9 * z + 0.5 * x1 - 0.3 * x2))
  yc <- 1 + z + 0.5 * x1^2 - 0.3 * x2 + rnorm(n)
  data.frame(x1, x2, x3, z, y, yc)
}

gam_binary_ps <- function(dat, ...) {
  mgcv::gam(
    z ~ s(x1) + s(x2) + x3,
    data = dat,
    family = binomial(),
    method = "REML",
    ...
  )
}

# Weights built from the additive fit itself, and the marginal outcome model
# they fit. The weight function is the estimand's own, so every estimand the
# binary route reports is reached the way a user reaches it.
fit_gam_binary <- function(
  dat,
  ps_mod = gam_binary_ps(dat),
  wt_fn = wt_ate,
  outcome = "y",
  ...
) {
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_fn(ps_mod, dat$z, ...)
  )
  fmla <- stats::reformulate("z", response = outcome)
  outcome_mod <- if (identical(outcome, "y")) {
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

# The penalty an additive fit was made under, written out from its smooth terms
# rather than read through the package: each term's penalty matrices scaled by
# their smoothing parameters and placed at the coefficients the term owns.
gam_hand_penalty <- function(ps_mod) {
  p <- length(coef(ps_mod))
  penalty <- matrix(0, p, p)
  sp <- ps_mod$full.sp
  if (is.null(sp)) {
    sp <- ps_mod$sp
  }
  k <- 0L
  for (smooth in ps_mod$smooth) {
    idx <- smooth$first.para:smooth$last.para
    for (S in smooth$S) {
      k <- k + 1L
      penalty[idx, idx] <- penalty[idx, idx] + sp[[k]] * S
    }
  }
  penalty
}

# An independent oracle for the stacked risk difference: the penalized logistic
# score, the two Hajek means the weights give, and their difference, solved and
# sandwiched by deli directly. The outcome model the package stacks is saturated
# in the exposure, so its means are these Hajek means reparameterized, and the
# sandwich of the difference is the same.
#
# `case_weights` are the prior weights the propensity score model was fit with,
# which multiply each unit's logistic score and leave the penalty, a property of
# the fit rather than of any unit, as it is. `observed` marks the units with an
# outcome: a unit without one enters the propensity score equations alone, with
# its weight and its outcome read as zero in the mean equations.
gam_binary_oracle <- function(
  ps_mod,
  dat,
  estimand = "ate",
  outcome = "y",
  case_weights = rep(1, nrow(dat)),
  observed = rep(TRUE, nrow(dat))
) {
  X <- stats::predict(ps_mod, type = "lpmatrix")
  S <- gam_hand_penalty(ps_mod)
  z <- dat$z
  y <- ifelse(observed, dat[[outcome]], 0)
  n <- length(z)
  p <- ncol(X)

  weight <- function(e) {
    switch(
      estimand,
      ate = z / e + (1 - z) / (1 - e),
      att = z + (1 - z) * e / (1 - e),
      ato = z * (1 - e) + (1 - z) * e
    )
  }

  psi <- function(theta) {
    alpha <- theta[3 + seq_len(p)]
    e <- plogis(as.vector(X %*% alpha))
    w <- weight(e) * observed
    ps <- t(case_weights * X * (z - e)) - as.vector(S %*% alpha) / n
    rbind(
      theta[[2]] - theta[[3]] - theta[[1]],
      z * w * (y - theta[[2]]),
      (1 - z) * w * (y - theta[[3]]),
      ps
    )
  }

  w <- weight(as.double(fitted(ps_mod))) * observed
  mu1 <- weighted.mean(y[z == 1], w[z == 1])
  mu0 <- weighted.mean(y[z == 0], w[z == 0])
  fit <- deli::m_estimate(
    stacked_equations = psi,
    init = c(mu1 - mu0, mu1, mu0, unname(coef(ps_mod)))
  )

  list(
    estimate = unname(coef(fit)[[1]]),
    std.err = sqrt(unname(vcov(fit)[1, 1])),
    alpha = unname(coef(fit)[3 + seq_len(p)])
  )
}

gam_binary_rd <- function(res) {
  est <- res$estimates
  est[est$effect %in% c("rd", "diff"), , drop = FALSE]
}

test_that("ipw() stacks a binomial gam at the coefficients it was fit at", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()
  mods <- fit_gam_binary(dat)

  res <- ipw(mods$ps_mod, mods$outcome_mod)

  expect_s3_class(res, "ipw")
  expect_identical(res$se_method, "mestimation")
  expect_identical(res$estimand, "ate")

  # The propensity score block solves the penalized score, so it settles on the
  # additive fit's own coefficients rather than on the unpenalized logistic fit
  # of the same basis, which sits well away from them.
  theta <- coef(res$fit)
  alpha <- unname(theta[seq_along(coef(mods$ps_mod))])
  expect_equal(alpha, unname(coef(mods$ps_mod)), tolerance = 1e-8)

  basis <- stats::predict(mods$ps_mod, type = "lpmatrix")
  unpenalized <- stats::glm.fit(x = basis, y = dat$z, family = binomial())
  expect_gt(max(abs(coef(mods$ps_mod) - unpenalized$coefficients)), 0.05)

  # The estimates are the ones the weighted outcome model already holds.
  rd <- gam_binary_rd(res)
  hand_w <- as.double(mods$wts)
  hand <- weighted.mean(dat$y[dat$z == 1], hand_w[dat$z == 1]) -
    weighted.mean(dat$y[dat$z == 0], hand_w[dat$z == 0])
  expect_equal(rd$estimate, hand, tolerance = 1e-8)
  expect_true(all(is.finite(res$estimates$std.err)))
})

test_that("the stacked psi is at its root at the additive fit's parameters", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()
  mods <- fit_gam_binary(dat)

  spec <- ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
  layout <- ipw_theta_layout(spec)
  mat <- build_ipw_psi(spec, layout)(layout$init)

  expect_false(anyNA(mat))
  expect_true(all(abs(rowSums(mat)) / spec$n < 1e-8))
  expect_equal(spec$ps$penalty, gam_hand_penalty(mods$ps_mod))
  expect_equal(
    as.double(ipw_weights_at_init(spec, layout)),
    as.double(mods$wts),
    tolerance = 1e-12
  )
})

test_that("the binomial gam route matches a hand-built penalized psi", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_binary()

  # The oracle is written against deli directly, so it shares nothing with the
  # package but the estimating equations themselves. A binary and a continuous
  # outcome are both checked, the second through the least squares outcome
  # score.
  cases <- list(
    list(estimand = "ate", wt_fn = wt_ate, outcome = "y"),
    list(estimand = "att", wt_fn = wt_att, outcome = "y"),
    list(estimand = "ato", wt_fn = wt_ato, outcome = "yc")
  )

  for (case in cases) {
    mods <- fit_gam_binary(dat, wt_fn = case$wt_fn, outcome = case$outcome)
    oracle <- gam_binary_oracle(
      mods$ps_mod,
      dat,
      estimand = case$estimand,
      outcome = case$outcome
    )

    res <- ipw(mods$ps_mod, mods$outcome_mod)
    rd <- gam_binary_rd(res)

    expect_equal(
      oracle$alpha,
      unname(coef(mods$ps_mod)),
      tolerance = 1e-8,
      label = paste(case$estimand, "oracle coefficients")
    )
    expect_equal(
      rd$estimate,
      oracle$estimate,
      tolerance = 1e-8,
      label = paste(case$estimand, "estimate")
    )
    expect_equal(
      rd$std.err,
      oracle$std.err,
      tolerance = 1e-5,
      label = paste(case$estimand, "standard error")
    )
  }
})

test_that("a binomial gam with no penalty reports what the glm route reports", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_binary()

  # With no smooth term there is no penalty, and the additive fit is the
  # logistic regression the glm route already stacks. Every method reports the
  # same estimates and standard errors through either class.
  gam_ps <- mgcv::gam(z ~ x1 + x2 + x3, data = dat, family = binomial())
  glm_ps <- glm(z ~ x1 + x2 + x3, data = dat, family = binomial())
  gam_mods <- fit_gam_binary(dat, ps_mod = gam_ps)
  glm_mods <- fit_gam_binary(dat, ps_mod = glm_ps)

  for (method in c("mestimation", "linearization", "robust")) {
    from_gam <- ipw(gam_mods$ps_mod, gam_mods$outcome_mod, se_method = method)
    from_glm <- ipw(glm_mods$ps_mod, glm_mods$outcome_mod, se_method = method)
    expect_equal(
      from_gam$estimates$estimate,
      from_glm$estimates$estimate,
      tolerance = 1e-8,
      label = paste(method, "estimates")
    )
    expect_equal(
      from_gam$estimates$std.err,
      from_glm$estimates$std.err,
      tolerance = 1e-6,
      label = paste(method, "standard errors")
    )
  }
})

test_that("an unpenalized smooth reports what the glm of its basis reports", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_binary()

  # `fx = TRUE` keeps the smooth basis and drops its penalty, so the fit is a
  # logistic regression on the basis columns. A glm handed those columns is the
  # same model, and the two routes report the same fit.
  gam_ps <- mgcv::gam(
    z ~ s(x1, k = 5, fx = TRUE) + x3,
    data = dat,
    family = binomial()
  )
  basis <- stats::predict(gam_ps, type = "lpmatrix")
  dat$B <- basis[, colnames(basis) != "(Intercept)" & colnames(basis) != "x3"]
  glm_ps <- glm(z ~ x3 + B, data = dat, family = binomial())
  expect_equal(
    unname(coef(glm_ps)),
    unname(coef(gam_ps)),
    tolerance = 1e-6
  )

  gam_mods <- fit_gam_binary(dat, ps_mod = gam_ps)
  glm_mods <- fit_gam_binary(dat, ps_mod = glm_ps)

  from_gam <- ipw(gam_mods$ps_mod, gam_mods$outcome_mod)
  from_glm <- ipw(glm_mods$ps_mod, glm_mods$outcome_mod)
  expect_equal(
    from_gam$estimates$estimate,
    from_glm$estimates$estimate,
    tolerance = 1e-6
  )
  expect_equal(
    from_gam$estimates$std.err,
    from_glm$estimates$std.err,
    tolerance = 1e-5
  )
})

test_that("every binary estimand is stacked from a binomial gam", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_binary()
  ps_mod <- gam_binary_ps(dat)

  wt_fns <- list(
    ate = wt_ate,
    att = wt_att,
    atu = wt_atu,
    ato = wt_ato,
    atm = wt_atm,
    entropy = wt_entropy
  )

  for (estimand in names(wt_fns)) {
    mods <- fit_gam_binary(dat, ps_mod = ps_mod, wt_fn = wt_fns[[estimand]])
    res <- ipw(mods$ps_mod, mods$outcome_mod)
    expect_identical(res$estimand, estimand)
    expect_true(
      all(is.finite(res$estimates$std.err)),
      label = paste(estimand, "standard errors are finite")
    )
    expect_equal(
      unname(coef(res$fit)[seq_along(coef(ps_mod))]),
      unname(coef(ps_mod)),
      tolerance = 1e-8,
      label = paste(estimand, "propensity score block")
    )
  }

  # Stabilized weights estimate the marginal proportion alongside everything
  # else, as they do for a glm.
  mods <- fit_gam_binary(dat, ps_mod = ps_mod, stabilize = TRUE)
  res <- ipw(mods$ps_mod, mods$outcome_mod)
  expect_true(all(is.finite(res$estimates$std.err)))
  plain <- fit_gam_binary(dat, ps_mod = ps_mod)
  unstabilized <- ipw(plain$ps_mod, plain$outcome_mod)
  expect_equal(
    gam_binary_rd(res)$estimate,
    gam_binary_rd(unstabilized)$estimate,
    tolerance = 1e-8
  )
})

test_that("a binomial gam reaches the same fit through .data", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()
  mods <- fit_gam_binary(dat)

  for (method in c("mestimation", "linearization", "robust")) {
    expect_equal(
      ipw(
        mods$ps_mod,
        mods$outcome_mod,
        .data = dat,
        se_method = method
      )$estimates,
      ipw(mods$ps_mod, mods$outcome_mod, se_method = method)$estimates,
      tolerance = 1e-10,
      label = paste(method, "estimates")
    )
  }
})

test_that("ipw() reads a binomial gam's design once", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()
  mods <- fit_gam_binary(dat)

  # The design the penalized score is checked at and the design the psi function
  # multiplies are the same matrix, so the call builds it once.
  counted <- count_gam_designs(ipw(mods$ps_mod, mods$outcome_mod))
  expect_identical(counted$builds, 1L)
})

test_that("probit and cloglog binomial gams are stacked at their own score", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_binary()

  for (link in c("probit", "cloglog")) {
    ps_mod <- mgcv::gam(
      z ~ s(x1) + s(x2) + x3,
      data = dat,
      family = binomial(link = link),
      method = "REML"
    )
    mods <- fit_gam_binary(dat, ps_mod = ps_mod)
    res <- ipw(mods$ps_mod, mods$outcome_mod)
    expect_equal(
      unname(coef(res$fit)[seq_along(coef(ps_mod))]),
      unname(coef(ps_mod)),
      tolerance = 1e-6,
      label = paste(link, "propensity score block")
    )
    expect_true(all(is.finite(res$estimates$std.err)))
  }
})

test_that("binomial gams with several penalties match the hand-built psi", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_binary()
  dat$f <- factor(rep(c("a", "b"), length.out = nrow(dat)))
  n <- nrow(dat)

  # A tensor product and a smooth under `select = TRUE` each carry two penalty
  # matrices with a smoothing parameter apiece, and a by-factor smooth is one
  # smooth term per level. Each penalty is placed at the coefficients its own
  # term owns, so every one of them is read off the fit rather than one per
  # term, and a `bam()` reports them the way a `gam()` does.
  fits <- list(
    te = mgcv::gam(
      z ~ te(x1, x2) + x3,
      data = dat,
      family = binomial(),
      method = "REML"
    ),
    by = mgcv::gam(
      z ~ f + s(x1, by = f) + x3,
      data = dat,
      family = binomial(),
      method = "REML"
    ),
    select = gam_binary_ps(dat, select = TRUE),
    bam = mgcv::bam(z ~ s(x1) + s(x2) + x3, data = dat, family = binomial())
  )
  expect_length(fits$te$smooth[[1]]$S, 2)
  expect_length(fits$select$smooth[[1]]$S, 2)
  expect_length(fits$by$smooth, 2)

  for (name in names(fits)) {
    mods <- fit_gam_binary(dat, ps_mod = fits[[name]])
    oracle <- gam_binary_oracle(mods$ps_mod, dat)

    mest <- gam_binary_rd(ipw(mods$ps_mod, mods$outcome_mod))
    expect_equal(
      oracle$alpha,
      unname(coef(mods$ps_mod)),
      tolerance = 1e-8,
      label = paste(name, "oracle coefficients")
    )
    expect_equal(
      mest$estimate,
      oracle$estimate,
      tolerance = 1e-8,
      label = paste(name, "estimate")
    )
    expect_equal(
      mest$std.err,
      oracle$std.err,
      tolerance = 1e-5,
      label = paste(name, "standard error")
    )

    # The linearization reads the same penalized information, and rescales the
    # variance by n / (n - 1).
    lin <- gam_binary_rd(ipw(
      mods$ps_mod,
      mods$outcome_mod,
      se_method = "linearization"
    ))
    expect_equal(
      lin$std.err,
      oracle$std.err * sqrt(n / (n - 1)),
      tolerance = 1e-4,
      label = paste(name, "linearization standard error")
    )
  }
})

test_that("a binomial gam through a link the binary route refuses is refused", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()

  # The links are the ones a binary glm is read through, and a fit through
  # another is refused the way a glm through it is.
  ps_mod <- mgcv::gam(
    z ~ s(x1) + x3,
    data = dat,
    family = binomial(link = "cauchit"),
    method = "REML"
  )
  mods <- fit_gam_binary(dat, ps_mod = ps_mod)

  for (method in c("mestimation", "linearization")) {
    err <- expect_error(
      ipw(mods$ps_mod, mods$outcome_mod, se_method = method),
      class = "propensity_ipw_link_error"
    )
    expect_match(conditionMessage(err), "cauchit", fixed = TRUE)
  }

  # Linearization takes the link from the fit alone, so the remedy it offers is
  # a refit and not a value of the deprecated `ps_link`.
  err <- expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization"),
    class = "propensity_ipw_link_error"
  )
  expect_no_match(conditionMessage(err), "ps_link", fixed = TRUE)

  # The diagnostic reads the weights as known constants and never the link the
  # scores were fit through.
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "robust")
  expect_true(all(is.finite(res$estimates$std.err)))
})

test_that("a binomial gam holding a parametric penalty is refused", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()

  # The same refusal the gaussian route makes: the penalty on `x3` belongs to no
  # smooth term, so a score built from the smooth terms would be missing it.
  ps_mod <- gam_binary_ps(dat, paraPen = list(x3 = list(diag(1))))
  mods <- fit_gam_binary(dat, ps_mod = ps_mod)

  for (method in c("mestimation", "linearization")) {
    err <- expect_error(
      ipw(mods$ps_mod, mods$outcome_mod, se_method = method),
      class = "propensity_ipw_se_method_unavailable_error"
    )
    expect_s3_class(err, "propensity_method_error")
    expect_identical(
      condition_call_name(
        ipw(mods$ps_mod, mods$outcome_mod, se_method = method)
      ),
      "ipw"
    )
  }

  expect_propensity_error(ipw(mods$ps_mod, mods$outcome_mod))
})

test_that("a binomial gam holding a smoothing floor is refused", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()

  ps_mod <- gam_binary_ps(dat, min.sp = c(5, 5))
  mods <- fit_gam_binary(dat, ps_mod = ps_mod)

  for (method in c("mestimation", "linearization")) {
    err <- expect_error(
      ipw(mods$ps_mod, mods$outcome_mod, se_method = method),
      class = "propensity_ipw_se_method_unavailable_error"
    )
    expect_s3_class(err, "propensity_method_error")
    expect_match(conditionMessage(err), "min.sp", fixed = TRUE)
  }

  expect_propensity_error(ipw(mods$ps_mod, mods$outcome_mod))
})

test_that("a binomial gam whose record misses its score is refused", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()
  dat$off <- rep(c(-0.1, 0.1), length.out = nrow(dat))

  # A smoothing floor is one way for the penalty a fit records to miss the
  # score its coefficients solve, and not the only one: a `t2()` smooth, an
  # offset, and a fixed penalty from `H` leave the same gap, and the refusal
  # names the gap rather than any one of them.
  fits <- list(
    t2 = mgcv::gam(
      z ~ t2(x1, x2) + x3,
      data = dat,
      family = binomial(),
      method = "REML"
    ),
    offset = mgcv::gam(
      z ~ s(x1) + s(x2) + x3 + offset(off),
      data = dat,
      family = binomial(),
      method = "REML"
    ),
    H = mgcv::gam(
      z ~ s(x1) + x3,
      data = dat,
      family = binomial(),
      method = "REML",
      H = diag(c(0, rep(0.5, 9), 0))
    )
  )

  for (name in names(fits)) {
    mods <- fit_gam_binary(dat, ps_mod = fits[[name]])
    for (method in c("mestimation", "linearization")) {
      err <- expect_error(
        ipw(mods$ps_mod, mods$outcome_mod, se_method = method),
        class = "propensity_ipw_se_method_unavailable_error",
        label = paste(name, method)
      )
      expect_s3_class(err, "propensity_method_error")
      expect_match(
        cli::ansi_strip(conditionMessage(err)),
        "is not zero",
        fixed = TRUE,
        label = paste(name, method)
      )
    }
  }
})

test_that("a separated binomial gam is refused as a separated glm is", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()

  # A covariate that predicts the exposure without error drives the fitted
  # probabilities to 0 and 1, where the fit's iterations stop short of its
  # score. The refusal is for the separation, as it is for a glm, rather than
  # for the score gap the separation leaves.
  dat$xs <- ifelse(dat$z == 1, abs(dat$x1) + 0.2, -abs(dat$x1) - 0.2)
  ps_mod <- suppressWarnings(mgcv::gam(
    z ~ s(x1) + xs,
    data = dat,
    family = binomial(),
    method = "REML"
  ))
  wts <- suppressWarnings(wt_ate(as.double(fitted(ps_mod)), dat$z))
  outcome_mod <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts
  )

  for (method in c("mestimation", "linearization", "robust")) {
    expect_error(
      ipw(ps_mod, outcome_mod, se_method = method),
      class = "propensity_ipw_separation_error",
      label = method
    )
  }
})

test_that("linearization refuses a quasi-separated binomial gam", {
  skip_if_not_installed("mgcv")

  # A cell of `xs` holds unexposed units only. The fit converges with linear
  # predictors near -70 there, whose probabilities are tiny but not 0, so the
  # saturation guard and the score check both pass it. The units in the cell
  # carry no information about the coefficients, and the penalty does not reach
  # the unpenalized coefficient of `xs`, so the information the influence
  # functions invert is singular. That is the separation, refused as such
  # rather than left to the solve that cannot be made.
  dat <- quasi_separation_data("lower")
  ps_mod <- suppressWarnings(mgcv::gam(
    z ~ s(x1) + xs,
    data = dat,
    family = binomial(),
    method = "REML"
  ))
  expect_true(ps_mod$converged)
  expect_gt(min(stats::plogis(ps_mod$linear.predictors)), 0)
  expect_lt(min(ps_mod$linear.predictors), -40)
  mods <- quasi_separation_models(dat, ps_mod)

  err <- expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization"),
    class = "propensity_ipw_separation_error"
  )
  msg <- gsub("[[:space:]]+", " ", cli::ansi_strip(conditionMessage(err)))
  expect_match(msg, "singular", fixed = TRUE)
  expect_identical(
    condition_call_name(
      ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization")
    ),
    "ipw"
  )

  # The mirrored cell, all exposed, saturates in double precision and is
  # refused by the saturation guard with the same class under every method.
  upper <- quasi_separation_data("upper")
  upper_mods <- quasi_separation_models(
    upper,
    suppressWarnings(mgcv::gam(
      z ~ s(x1) + xs,
      data = upper,
      family = binomial(),
      method = "REML"
    ))
  )
  for (method in c("mestimation", "linearization", "robust")) {
    expect_error(
      ipw(upper_mods$ps_mod, upper_mods$outcome_mod, se_method = method),
      class = "propensity_ipw_separation_error",
      label = method
    )
  }
})

test_that("the robust diagnostic reads a binomial gam whose score is refused", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()

  # The diagnostic reads the weights as known constants and never the score of
  # the propensity score model, so a penalty the stacked system cannot place is
  # no reason to refuse it. What it reports is the sandwich of the two Hajek
  # means with the weights held fixed, written here against deli directly.
  ps_mod <- gam_binary_ps(dat, min.sp = c(5, 5))
  mods <- fit_gam_binary(dat, ps_mod = ps_mod)
  rd <- gam_binary_rd(
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "robust")
  )

  z <- dat$z
  y <- dat$y
  w <- as.double(mods$wts)
  known <- deli::m_estimate(
    stacked_equations = function(theta) {
      rbind(
        theta[[2]] - theta[[3]] - theta[[1]],
        z * w * (y - theta[[2]]),
        (1 - z) * w * (y - theta[[3]])
      )
    },
    init = c(0, 0.5, 0.5)
  )

  expect_equal(rd$estimate, unname(coef(known)[[1]]), tolerance = 1e-8)
  expect_equal(rd$std.err, sqrt(unname(vcov(known)[1, 1])), tolerance = 1e-6)
})

test_that("ipw() refuses a binomial gam fit with case weights", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()
  dat$w <- rep(c(1, 2), length.out = nrow(dat))

  ps_mod <- mgcv::gam(
    z ~ s(x1) + s(x2) + x3,
    data = dat,
    family = binomial(),
    weights = w,
    method = "REML"
  )
  mods <- fit_gam_binary(dat, ps_mod = ps_mod)

  expect_error(
    ipw(mods$ps_mod, mods$outcome_mod),
    class = "propensity_ipw_ps_weights_error"
  )
})

test_that("linearization reads a case-weighted binomial gam at its own score", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_binary()
  dat$w <- 1 + (dat$x2 > 0) + 2 * (dat$x1 > 1)
  n <- nrow(dat)

  # A fit made with case weights solves the weighted logistic score less the
  # penalty, which is not weighted, since it belongs to the fit rather than to
  # any unit. The linearization's propensity score correction is the influence
  # function of that fit, so its information is the case-weighted one plus the
  # penalty, and its standard error is the hand-built sandwich of the weighted
  # penalized score rescaled by n / (n - 1).
  ps_mod <- mgcv::gam(
    z ~ s(x1) + s(x2) + x3,
    data = dat,
    family = binomial(),
    weights = w,
    method = "REML"
  )
  mods <- fit_gam_binary(dat, ps_mod = ps_mod)
  oracle <- gam_binary_oracle(mods$ps_mod, dat, case_weights = dat$w)
  unweighted <- gam_binary_oracle(mods$ps_mod, dat)

  for (data in list(NULL, dat)) {
    lin <- gam_binary_rd(ipw(
      mods$ps_mod,
      mods$outcome_mod,
      .data = data,
      se_method = "linearization"
    ))
    expect_equal(lin$estimate, oracle$estimate, tolerance = 1e-8)
    expect_equal(
      lin$std.err,
      oracle$std.err * sqrt(n / (n - 1)),
      tolerance = 1e-4
    )
  }

  # What the case weights are worth to the correction: read without them, the
  # same sandwich is far enough off that the agreement above could not come from
  # it.
  expect_gt(abs(oracle$std.err - unweighted$std.err) / oracle$std.err, 0.01)

  # The diagnostic reads none of the propensity score model, and M-estimation
  # stacks the unweighted score, which a case-weighted fit is not at the root
  # of, so it refuses the fit.
  expect_no_error(
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "robust")
  )
  expect_error(
    ipw(mods$ps_mod, mods$outcome_mod),
    class = "propensity_ipw_ps_weights_error"
  )
})

test_that("linearization checks the case weights of a binomial gam in .data", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()
  dat$w <- 1 + (dat$x2 > 0) + 2 * (dat$x1 > 1)

  ps_mod <- mgcv::gam(
    z ~ s(x1) + s(x2) + x3,
    data = dat,
    family = binomial(),
    weights = w,
    method = "REML"
  )
  mods <- fit_gam_binary(dat, ps_mod = ps_mod)

  # The weights read from `.data` are checked by the weighted score at the
  # fitted coefficients, and an additive fit's is the penalized one. Read
  # without its penalty, the fit's own score is far from zero, and a column
  # holding the fit's weights on other units would pass beside it.
  shifted <- dat
  shifted$w <- dat$w[c(seq(2, nrow(dat)), 1)]
  expect_error(
    ipw(
      mods$ps_mod,
      mods$outcome_mod,
      .data = shifted,
      se_method = "linearization"
    ),
    class = "propensity_ipw_ps_weights_error"
  )
})

test_that("a binomial gam fit with a constant case weight is read at its scale", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_binary()
  n <- nrow(dat)

  # A penalty does not scale with the case weights, so a constant weight c
  # other than 1 does not cancel from an additive fit's score as it does from a
  # glm's: the fit solves c times the logistic score less the penalty, and its
  # information is c times the logistic one plus the penalty.
  for (weight in c(2, 50)) {
    dat$wc <- weight
    ps_mod <- mgcv::gam(
      z ~ s(x1) + s(x2) + x3,
      data = dat,
      family = binomial(),
      weights = wc,
      method = "REML"
    )
    mods <- fit_gam_binary(dat, ps_mod = ps_mod)
    oracle <- gam_binary_oracle(mods$ps_mod, dat, case_weights = dat$wc)
    unit <- gam_binary_oracle(mods$ps_mod, dat)

    # The scale is worth enough to the sandwich that the agreement below could
    # not come from reading the weights as 1.
    expect_gt(abs(oracle$std.err - unit$std.err) / oracle$std.err, 1e-4)

    for (data in list(NULL, dat)) {
      lin <- gam_binary_rd(ipw(
        mods$ps_mod,
        mods$outcome_mod,
        .data = data,
        se_method = "linearization"
      ))
      expect_equal(lin$estimate, oracle$estimate, tolerance = 1e-8)
      expect_equal(
        lin$std.err,
        oracle$std.err * sqrt(n / (n - 1)),
        tolerance = 1e-6,
        label = paste("constant weight", weight)
      )
    }

    # M-estimation stacks the unweighted score, which a fit at any other weight
    # is not at the root of, and the diagnostic reads none of the model.
    expect_error(
      ipw(mods$ps_mod, mods$outcome_mod),
      class = "propensity_ipw_ps_weights_error"
    )
    expect_no_error(
      ipw(mods$ps_mod, mods$outcome_mod, se_method = "robust")
    )
  }
})

# The sandwich of the risk difference the linearization reports for a binomial
# additive fit through any of the links it reads, written out at the fit's own
# coefficients rather than solved again. The propensity score block is the
# case-weighted score through the link less the penalty, and its derivative is
# the expected information the linearization inverts, case-weighted, plus the
# penalty. The mean equations are those of the two Hajek means under `ate`
# weights, differentiated through the link by hand.
gam_binary_link_sandwich <- function(ps_mod, dat, case_weights) {
  X <- stats::predict(ps_mod, type = "lpmatrix")
  S <- gam_hand_penalty(ps_mod)
  link <- stats::make.link(ps_mod$family$link)
  z <- dat$z
  y <- dat$y
  n <- length(z)
  p <- ncol(X)

  alpha <- unname(coef(ps_mod))
  eta <- as.vector(X %*% alpha)
  e <- link$linkinv(eta)
  d_e <- link$mu.eta(eta)
  w <- z / e + (1 - z) / (1 - e)
  mu1 <- sum(z * w * y) / sum(z * w)
  mu0 <- sum((1 - z) * w * y) / sum((1 - z) * w)

  score <- case_weights * (z - e) * d_e / (e * (1 - e)) * X
  score <- sweep(score, 2, as.vector(S %*% alpha) / n)
  psi <- cbind(z * w * (y - mu1), (1 - z) * w * (y - mu0), score)

  bread <- matrix(0, p + 2, p + 2)
  bread[1, 1] <- sum(z * w) / n
  bread[2, 2] <- sum((1 - z) * w) / n
  bread[1, -(1:2)] <- colSums(z / e^2 * d_e * (y - mu1) * X) / n
  bread[2, -(1:2)] <- -colSums((1 - z) / (1 - e)^2 * d_e * (y - mu0) * X) / n
  bread[-(1:2), -(1:2)] <- (crossprod(
    X,
    case_weights * d_e^2 / (e * (1 - e)) * X
  ) +
    S) /
    n

  # The gap the score check reads: each element of the penalized score per
  # unit of case weight, divided by the root mean square of its design column
  # and by the root mean square of the score's per-unit factor over every unit,
  # so that it is read in the units of its own column. `gap` is the largest
  # element of the same score per observation, which moves with those units
  # and with the case weights.
  residual <- (z - e) * d_e / (e * (1 - e))
  rms <- function(v) sqrt(sum(case_weights * v^2) / sum(case_weights))
  scale <- apply(X, 2, rms) * rms(residual)

  bread_inv <- solve(bread)
  vcov <- bread_inv %*% (crossprod(psi) / n) %*% t(bread_inv) / n
  list(
    estimate = mu1 - mu0,
    std.err = sqrt(vcov[1, 1] + vcov[2, 2] - 2 * vcov[1, 2]),
    gap = max(abs(colSums(score))) / n,
    relative_gap = max(abs(colSums(score)) / (sum(case_weights) * scale))
  )
}

test_that("linearization reads a probit or cloglog bam at a heavy case weight", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_binary()
  dat$wc <- 50
  n <- nrow(dat)

  # `bam()` stops its iterations on the relative change in the deviance, which
  # leaves a fit short of the root of its score. A looser `epsilon` than the
  # default leaves each fit here a gap, as the check reads it, more than an
  # order of magnitude above the tolerance a `gam()` is held to and a few times
  # below the one a probit or cloglog `bam()` is held to, which the premise
  # below pins. Under weights of 50 the gap in absolute terms is above both, so
  # only a check read per unit of weight passes these fits. Both are read
  # under linearization, at the coefficients the fit reports, as the
  # hand-built sandwich is.
  epsilon <- c(probit = 1e-4, cloglog = 1e-5)
  for (link in names(epsilon)) {
    ps_mod <- mgcv::bam(
      z ~ s(x1) + s(x2) + x3,
      data = dat,
      family = binomial(link = link),
      weights = wc,
      control = mgcv::gam.control(epsilon = epsilon[[link]])
    )
    mods <- fit_gam_binary(dat, ps_mod = ps_mod)
    hand <- gam_binary_link_sandwich(mods$ps_mod, dat, case_weights = dat$wc)
    expect_gt(hand$gap, ipw_bam_score_tolerance, label = paste(link, "gap"))
    expect_gt(
      hand$relative_gap,
      3 * ipw_gam_score_tolerance,
      label = paste(link, "relative gap")
    )
    expect_lt(
      hand$relative_gap,
      ipw_bam_score_tolerance / 3,
      label = paste(link, "relative gap")
    )

    for (data in list(NULL, dat)) {
      lin <- gam_binary_rd(ipw(
        mods$ps_mod,
        mods$outcome_mod,
        .data = data,
        se_method = "linearization"
      ))
      expect_equal(lin$estimate, hand$estimate, tolerance = 1e-8, label = link)
      expect_equal(
        lin$std.err,
        hand$std.err * sqrt(n / (n - 1)),
        tolerance = 1e-6,
        label = paste(link, "standard error")
      )
    }
  }
})

test_that("M-estimation keeps a bam to the tolerance a gam is held to", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_binary()
  bam_fit <- function(link, epsilon) {
    mgcv::bam(
      z ~ s(x1) + s(x2) + x3,
      data = dat,
      family = binomial(link = link),
      control = mgcv::gam.control(epsilon = epsilon)
    )
  }
  gap <- function(mods) {
    gam_binary_link_sandwich(mods$ps_mod, dat, rep(1, nrow(dat)))$relative_gap
  }

  # Stopped at a looser `epsilon` than the default, this probit `bam()` sits an
  # order of magnitude above the tolerance a `gam()` is held to and a few times
  # below the one a probit `bam()` is held to. The linearization reads it at the
  # coefficients it reports, so a gap of that size is no reason to refuse it.
  # The stacked system would solve for the coefficients again and settle away
  # from the fit, so M-estimation refuses it and names the remedy, a tighter
  # convergence criterion, which it then reads.
  mods <- fit_gam_binary(dat, ps_mod = bam_fit("probit", 1e-4))
  expect_gt(gap(mods), 3 * ipw_gam_score_tolerance)
  expect_lt(gap(mods), ipw_bam_score_tolerance / 3)

  err <- expect_error(
    ipw(mods$ps_mod, mods$outcome_mod),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_match(cli::ansi_strip(conditionMessage(err)), "epsilon", fixed = TRUE)
  lin <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization")
  expect_true(all(is.finite(lin$estimates$std.err)))

  tight <- bam_fit("probit", 1e-12)
  tight_mods <- fit_gam_binary(dat, ps_mod = tight)
  res <- ipw(tight_mods$ps_mod, tight_mods$outcome_mod)
  expect_equal(
    unname(coef(res$fit)[seq_along(coef(tight))]),
    unname(coef(tight)),
    tolerance = 1e-6
  )

  # Stopped far enough short that the gap is an order of magnitude above the
  # wider tolerance as well, a cloglog `bam()` is refused under linearization
  # too, with the same remedy.
  loose <- fit_gam_binary(dat, ps_mod = bam_fit("cloglog", 0.1))
  expect_gt(gap(loose), 10 * ipw_bam_score_tolerance)
  err <- expect_error(
    ipw(loose$ps_mod, loose$outcome_mod, se_method = "linearization"),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_match(cli::ansi_strip(conditionMessage(err)), "epsilon", fixed = TRUE)
})

test_that("linearization holds a logit bam to the tolerance a gam is held to", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_binary()
  dat$wc <- 50

  # The wider tolerance is for the slow convergence of a non-canonical link. A
  # logit `bam()` iterates by Newton steps and sits far below 1e-6 at the
  # default `epsilon`, so it is held to the tolerance a `gam()` is held to
  # under every method. Stopped here at a looser `epsilon`, its gap lies well
  # between the two tolerances, and the linearization refuses it as
  # M-estimation would, naming the convergence criterion as a cause.
  ps_mod <- mgcv::bam(
    z ~ s(x1) + s(x2) + x3,
    data = dat,
    family = binomial(),
    weights = wc,
    control = mgcv::gam.control(epsilon = 1e-4)
  )
  mods <- fit_gam_binary(dat, ps_mod = ps_mod)
  gap <- gam_binary_link_sandwich(mods$ps_mod, dat, dat$wc)$relative_gap
  expect_gt(gap, 3 * ipw_gam_score_tolerance)
  expect_lt(gap, ipw_bam_score_tolerance / 3)

  err <- expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization"),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_match(cli::ansi_strip(conditionMessage(err)), "epsilon", fixed = TRUE)
})

test_that("linearization reads a logit bam with a covariate in natural units", {
  skip_if_not_installed("mgcv")
  skip_on_cran()

  # The score of a parametric column is on the scale of that column, and so is
  # what `bam()` leaves of it when its iterations stop, so a covariate entered
  # in dollars or as a calendar year can leave a gap per unit of case weight
  # above the tolerance that the same fit with the covariate centered and
  # scaled does not. How far it does depends on the iteration at which `bam()`
  # stopped, from rounding to hundreds of times the tolerance across seeds of
  # this fixture, so no premise is placed on that gap here. Each fit is an
  # ordinary logit `bam()` at the default `epsilon`, well inside the tolerance
  # once each element is read against the scale of its column and of the
  # residuals, and the linearization reads each at the coefficients it reports.
  cases <- list(
    price = list(n = 20000, weight = 1, column = \(x) 300000 + 150000 * x),
    income = list(n = 2000, weight = 50, column = \(x) 50000 + 25000 * x),
    year = list(n = 2000, weight = 50, column = \(x) 2008 + round(4 * x))
  )
  for (name in names(cases)) {
    case <- cases[[name]]
    dat <- sim_gam_binary(n = case$n)
    dat$v <- case$column(dat$x3)
    dat$wc <- case$weight
    ps_mod <- mgcv::bam(
      z ~ s(x1) + s(x2) + v,
      data = dat,
      family = binomial(),
      weights = wc
    )
    mods <- fit_gam_binary(dat, ps_mod = ps_mod)
    hand <- gam_binary_link_sandwich(mods$ps_mod, dat, case_weights = dat$wc)
    expect_lt(
      hand$relative_gap,
      ipw_gam_score_tolerance / 10,
      label = paste(name, "relative gap")
    )

    for (data in list(NULL, dat)) {
      lin <- gam_binary_rd(ipw(
        mods$ps_mod,
        mods$outcome_mod,
        .data = data,
        se_method = "linearization"
      ))
      expect_equal(lin$estimate, hand$estimate, tolerance = 1e-8, label = name)
      expect_equal(
        lin$std.err,
        hand$std.err * sqrt(case$n / (case$n - 1)),
        tolerance = 1e-6,
        label = paste(name, "standard error")
      )
    }
  }
})

test_that("the score check refuses a record that misses in natural units", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_binary()
  dat$income <- 50000 + 25000 * dat$x3
  dat$off <- rep(c(-0.1, 0.1), length.out = nrow(dat))

  # Reading each element of the score against the scale of its column and of
  # the residuals takes the units of a column out of the check, and nothing
  # else: a smoothing floor, a fixed penalty, a `t2()` smooth, and an offset
  # beside a covariate in dollars are refused at every scale of the case
  # weights, as they are beside the covariate standardized. The floor in the
  # cloglog `bam()` is placed well above the smoothing parameters that fit
  # chooses at every weight here, so its gap is above the wider tolerance a
  # cloglog `bam()` is allowed under linearization at every weight: about 51
  # times that tolerance at a weight of 50, the narrowest margin, and more than
  # 240 times it at the other two.
  muffle_non_integer <- function(expr) {
    withCallingHandlers(
      expr,
      warning = function(w) {
        if (
          grepl("non-integer #successes", conditionMessage(w), fixed = TRUE)
        ) {
          invokeRestart("muffleWarning")
        }
      }
    )
  }
  for (weight in c(1, 50, 0.02)) {
    dat$wc <- weight
    fits <- muffle_non_integer(list(
      min.sp = mgcv::gam(
        z ~ s(x1) + s(x2) + income,
        data = dat,
        family = binomial(),
        weights = wc,
        method = "REML",
        min.sp = c(5, 5)
      ),
      H = mgcv::gam(
        z ~ s(x1) + income,
        data = dat,
        family = binomial(),
        weights = wc,
        method = "REML",
        H = diag(c(0, 0, rep(0.5, 9)))
      ),
      t2 = mgcv::gam(
        z ~ t2(x1, x2) + income,
        data = dat,
        family = binomial(),
        weights = wc,
        method = "REML"
      ),
      offset = mgcv::bam(
        z ~ s(x1) + s(x2) + income + offset(off),
        data = dat,
        family = binomial(),
        weights = wc
      ),
      bam_min.sp = mgcv::bam(
        z ~ s(x1) + s(x2) + income,
        data = dat,
        family = binomial(link = "cloglog"),
        weights = wc,
        method = "REML",
        min.sp = c(50, 50)
      )
    ))

    for (name in names(fits)) {
      label <- paste(name, "at weight", weight)
      mods <- fit_gam_binary(dat, ps_mod = fits[[name]])
      for (method in c("mestimation", "linearization")) {
        if (weight != 1 && method == "mestimation") {
          next
        }
        err <- expect_error(
          ipw(mods$ps_mod, mods$outcome_mod, se_method = method),
          class = "propensity_ipw_se_method_unavailable_error",
          label = paste(label, method)
        )
        expect_match(
          cli::ansi_strip(conditionMessage(err)),
          "is not zero",
          fixed = TRUE,
          label = paste(label, method)
        )
      }
    }
  }
})

test_that("a gam dose model in natural units is stacked as it is in standard ones", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_dose()
  n <- nrow(dat)
  dat$v <- withr::with_seed(5, rnorm(n))
  dat$income <- 5e6 + 2.5e6 * dat$v
  dat$A_large <- 1e6 * dat$A

  # The gaussian score is the design column times the residual, so it is on
  # the scale of the column and of the dose both, and so is the rounding the
  # fit leaves in it. With an income in cents and a dose a million times its
  # standard scale, that rounding is above the tolerance per observation, which
  # the premise pins; it was more than a thousand times the tolerance at every
  # seed of the fixture tried. Read against the scale of its column and of the
  # residuals, each element of the score is the one the fit in standard units
  # leaves, and the fit is stacked as that one is: the weights are the same
  # ratio, and the slope and its standard error are the standard ones divided
  # by the scale of the dose.
  natural <- mgcv::gam(
    A_large ~ s(x1) + s(x2) + income,
    data = dat,
    method = "REML"
  )
  standard <- mgcv::gam(A ~ s(x1) + s(x2) + v, data = dat, sp = natural$sp)

  X <- stats::predict(natural, type = "lpmatrix")
  score <- crossprod(X, dat$A_large - X %*% coef(natural)) -
    gam_hand_penalty(natural) %*% coef(natural)
  expect_gt(max(abs(score)) / n, ipw_gam_score_tolerance)

  std_mods <- fit_gam_models(dat, standard)
  nat_mods <- fit_gam_models(dat, natural, exposure = "A_large")
  expect_equal(
    as.double(nat_mods$wts),
    as.double(std_mods$wts),
    tolerance = 1e-6
  )

  std_res <- ipw(std_mods$ps_mod, std_mods$outcome_mod)$estimates
  nat_res <- ipw(nat_mods$ps_mod, nat_mods$outcome_mod)$estimates
  expect_equal(1e6 * nat_res$estimate, std_res$estimate, tolerance = 1e-6)
  expect_equal(1e6 * nat_res$std.err, std_res$std.err, tolerance = 1e-5)
})

test_that("a gam dose model with a column supported on one unit is stacked", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_dose()
  n <- nrow(dat)
  dat$site <- factor(
    c("rare", rep(c("a", "b"), length.out = n - 1)),
    levels = c("a", "b", "rare")
  )
  dat$flag <- as.numeric(seq_len(n) == 7)

  # A factor level held by a single unit, and an indicator of one unit, give a
  # design column that is zero everywhere but there. The fit puts that unit's
  # residual at zero, so the score of the column is zero whatever its scale,
  # and a check that read the element against the contributions summed into it
  # alone would read the rounding left at that one unit against a scale that
  # vanishes with it. These are ordinary fits at the root of their score, and
  # each is stacked there.
  fits <- list(
    level = mgcv::gam(A ~ s(x1) + s(x2) + site, data = dat, method = "REML"),
    indicator = mgcv::gam(
      A ~ s(x1) + s(x2) + flag,
      data = dat,
      method = "REML"
    ),
    bam_level = mgcv::bam(A ~ s(x1) + s(x2) + site, data = dat)
  )
  for (name in names(fits)) {
    ps_mod <- fits[[name]]
    mods <- fit_gam_models(dat, ps_mod)
    res <- ipw(mods$ps_mod, mods$outcome_mod)
    expect_equal(
      unname(coef(res$fit)[seq_along(coef(ps_mod))]),
      unname(coef(ps_mod)),
      tolerance = 1e-6,
      label = name
    )
    expect_true(all(is.finite(res$estimates$std.err)), label = name)
  }
})

test_that("a binomial gam with a level held by few unexposed units is read", {
  skip_if_not_installed("mgcv")
  skip_on_cran()

  # A factor level whose units are all unexposed is quasi-separated: the fit
  # drives their probabilities toward zero, and the score of the level's column
  # is summed over those units alone. A `gam()` carries them to within
  # rounding of zero, which the linearization refuses for the separation, as it
  # refuses a separated `glm`, and which M-estimation reads. A `bam()` stops
  # further from zero. The linearization reads it at the coefficients it
  # reports, and M-estimation solves again from there, moving the level's
  # coefficient further toward minus infinity; on these data the solver also
  # reports that it found no unique root, which is muffled here because the
  # estimates, not that report, are what this test asserts. At this sample
  # size none of these fits is short of the root of its score as the check
  # reads it, so none is refused for the score check. A default `bam()` with a
  # single unit in the level is refused for it at larger samples, which the
  # next test covers.
  for (k in c(1, 8)) {
    dat <- sim_gam_binary(n = 700)
    cell <- which(dat$z == 0)[seq_len(k)]
    others <- rep(c("a", "b"), length.out = 700)
    dat$site <- factor(
      ifelse(seq_len(700) %in% cell, "rare", others),
      levels = c("a", "b", "rare")
    )
    for (fn in c("gam", "bam")) {
      label <- paste(fn, "with", k, "units in the level")
      ps_mod <- if (fn == "gam") {
        mgcv::gam(
          z ~ s(x1) + s(x2) + x3 + site,
          data = dat,
          family = binomial(),
          method = "REML"
        )
      } else {
        mgcv::bam(
          z ~ s(x1) + s(x2) + x3 + site,
          data = dat,
          family = binomial()
        )
      }
      mods <- fit_gam_binary(dat, ps_mod = ps_mod, outcome = "yc")

      if (fn == "gam") {
        res <- ipw(mods$ps_mod, mods$outcome_mod)
        expect_true(all(is.finite(res$estimates$std.err)), label = label)
        expect_error(
          ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization"),
          class = "propensity_ipw_separation_error",
          label = label
        )
      } else {
        res <- withCallingHandlers(
          ipw(mods$ps_mod, mods$outcome_mod),
          propensity_ipw_solver_warning = function(w) {
            invokeRestart("muffleWarning")
          }
        )
        expect_true(all(is.finite(res$estimates$estimate)), label = label)
        expect_true(all(is.finite(res$estimates$std.err)), label = label)
        lin <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization")
        expect_true(all(is.finite(lin$estimates$std.err)), label = label)
        expect_equal(
          res$estimates$estimate,
          lin$estimates$estimate,
          tolerance = 1e-6,
          label = label
        )
      }
    }
  }
})

test_that("a default logit bam with a single unexposed unit in a level is refused at larger samples", {
  skip_if_not_installed("mgcv")
  skip_on_cran()

  # `bam()` stops its iterations on the relative change in the deviance, and a
  # level held by one unexposed unit leaves that unit's probability on a slow
  # approach toward zero, along which the deviance changes little. At the
  # default `epsilon` the fit therefore stops short of the root of its score.
  # On this fixture the gap is below the tolerance a logit fit is held to up to
  # about 800 units and above it, under either method, from about 850, at
  # roughly two times the tolerance here; such fits have been seen with gaps
  # between about 1e-6 and 1e-5 from about 850 units on. The refusal is
  # accurate, and its remedy, a smaller `epsilon`, gives a fit at the root that
  # both methods read. An `epsilon` of `1e-8` leaves a gap about ten times below
  # the tolerance and stops with the smallest probability near `1e-6`, where
  # the information the linearization inverts has a reciprocal condition number
  # about thirty times the machine epsilon.
  n <- 1000
  dat <- sim_gam_binary(n = n)
  cell <- which(dat$z == 0)[1]
  dat$site <- factor(
    ifelse(seq_len(n) == cell, "rare", rep(c("a", "b"), length.out = n)),
    levels = c("a", "b", "rare")
  )
  fit_bam <- function(epsilon) {
    mgcv::bam(
      z ~ s(x1) + s(x2) + x3 + site,
      data = dat,
      family = binomial(),
      control = mgcv::gam.control(epsilon = epsilon)
    )
  }

  default <- fit_gam_binary(dat, ps_mod = fit_bam(1e-7), outcome = "yc")
  for (se_method in c("mestimation", "linearization")) {
    expect_error(
      ipw(default$ps_mod, default$outcome_mod, se_method = se_method),
      class = "propensity_ipw_se_method_unavailable_error",
      label = se_method
    )
  }

  # M-estimation, solving again from the refit, moves the level's coefficient
  # further toward minus infinity, as in the test above, and leaves every other
  # coefficient where the fit put it.
  refit <- fit_gam_binary(dat, ps_mod = fit_bam(1e-8), outcome = "yc")
  res <- ipw(refit$ps_mod, refit$outcome_mod)
  lin <- ipw(refit$ps_mod, refit$outcome_mod, se_method = "linearization")
  others <- names(coef(refit$ps_mod)) != "siterare"
  expect_equal(
    unname(coef(res$fit)[seq_along(coef(refit$ps_mod))][others]),
    unname(coef(refit$ps_mod)[others]),
    tolerance = 1e-6
  )
  expect_true(all(is.finite(res$estimates$std.err)))
  expect_true(all(is.finite(lin$estimates$std.err)))
  expect_equal(res$estimates$estimate, lin$estimates$estimate, tolerance = 1e-6)
})

test_that("linearization reads a quasi-separated bam far from the machine epsilon as separated", {
  skip_if_not_installed("mgcv")
  skip_on_cran()

  # The same level held by one unexposed unit, refit with an `epsilon` of
  # `1e-12`. Each further iteration takes about one off that unit's linear
  # predictor, and here they stop with its probability near `1.6e-10`, where it
  # carries next to nothing of the information. The smooths' columns leave the
  # information of this fit far less well conditioned than a glm's, so that is
  # enough to make it singular in double precision, although the probability
  # is far above the machine epsilon and above where a glm's information turns
  # singular. The information is singular from about `2e-8` down, so the fit
  # reads the same if it stops a few iterations sooner or later. The
  # singularity is the separation, and the remedy for it is not the centering
  # or rescaling a badly scaled column would need.
  n <- 1000
  dat <- sim_gam_binary(n = n)
  cell <- which(dat$z == 0)[1]
  dat$site <- factor(
    ifelse(seq_len(n) == cell, "rare", rep(c("a", "b"), length.out = n)),
    levels = c("a", "b", "rare")
  )
  ps_mod <- mgcv::bam(
    z ~ s(x1) + s(x2) + x3 + site,
    data = dat,
    family = binomial(),
    control = mgcv::gam.control(epsilon = 1e-12)
  )
  expect_gt(min(fitted(ps_mod)), 1e-12)
  mods <- fit_gam_binary(dat, ps_mod = ps_mod, outcome = "yc")

  err <- expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization"),
    class = "propensity_ipw_separation_error"
  )
  expect_false(inherits(err, "propensity_ipw_precision_error"))
  msg <- gsub("[[:space:]]+", " ", cli::ansi_strip(conditionMessage(err)))
  expect_match(msg, "singular", fixed = TRUE)
})

test_that("linearization reads a bam that a fixed smoothing parameter keeps singular as imprecise", {
  skip_if_not_installed("mgcv")
  skip_on_cran()

  # The level held by one unexposed unit of the test above, beside a smooth
  # whose smoothing parameter is fixed at 1e15, fit with an `epsilon` of
  # `1e-10`. The iterations stop with that unit's probability near 2e-8, and
  # the information is singular. Giving that unit the largest share lifts the
  # standardized information by a factor of about 1e7, as far as it lifts a
  # separated fit's, but only to about 0.01 times the machine epsilon: the
  # fixed smoothing parameter, whose penalty dwarfs the rest of the
  # information, keeps it singular whatever that unit carries. The fit is
  # refused for its precision, and the remedy is to let the fit choose its
  # smoothing parameters.
  n <- 1000
  dat <- sim_gam_binary(n = n)
  cell <- which(dat$z == 0)[1]
  dat$site <- factor(
    ifelse(seq_len(n) == cell, "rare", rep(c("a", "b"), length.out = n)),
    levels = c("a", "b", "rare")
  )
  ps_mod <- mgcv::bam(
    z ~ s(x1, sp = 1e15) + s(x2) + x3 + site,
    data = dat,
    family = binomial(),
    control = mgcv::gam.control(epsilon = 1e-10)
  )
  expect_gt(min(fitted(ps_mod)), 1e-10)

  cause <- ps_singular_information_cause(
    weight_matrix = predict(ps_mod, type = "lpmatrix"),
    ps = as.double(fitted(ps_mod)),
    ps_link = "logit",
    n = n,
    penalty = gam_hand_penalty(ps_mod)
  )
  expect_identical(cause$replaced, 1L)
  expect_gt(cause$lift, 1e5)
  expect_lt(cause$rebuilt_rcond, 0.1 * .Machine$double.eps)
  expect_identical(cause$cause, "precision")

  mods <- fit_gam_binary(dat, ps_mod = ps_mod, outcome = "yc")
  err <- expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization"),
    class = "propensity_ipw_precision_error"
  )
  expect_false(inherits(err, "propensity_ipw_separation_error"))
})

test_that("linearization reads a quasi-separated gam beside a calendar year as separated", {
  skip_if_not_installed("mgcv")
  skip_on_cran()

  # A calendar year entered as it is, beside a site held by one unexposed unit,
  # fit at the default control. The year's column sits near 2015 and varies by
  # a few units, so the information of the same model without the site is
  # invertible but poorly conditioned, and that model reads as any other. With
  # the site, the iterations run that unit's probability down near the machine
  # epsilon, and the information is singular. With every column centered and
  # scaled to unit size it is still singular, its reciprocal condition number
  # about 2.0e-23, so rescaling the year would not resolve it. Giving that unit
  # the largest share lifts that by a factor of about 8.5e14, some fifteen
  # orders of magnitude, to about 1.7e-8. It is that one unit that makes the
  # information singular, so the fit is separated.
  withr::local_seed(12)
  n <- 500
  x1 <- runif(n, -2, 2)
  x2 <- runif(n, -2, 2)
  x3 <- rnorm(n)
  year <- sample(2010:2020, n, replace = TRUE)
  z <- rbinom(
    n,
    1,
    plogis(0.4 * x1^2 - 0.9 * x1 + 0.5 * x2 + 0.3 * x3 + 0.04 * (year - 2015))
  )
  yc <- 1 + z + 0.5 * x1^2 - 0.3 * x2 + rnorm(n)
  dat <- data.frame(x1, x2, x3, year, z, yc)
  cell <- which(dat$z == 0)[1]
  dat$site <- factor(
    ifelse(seq_len(n) == cell, "rare", rep(c("a", "b"), length.out = n)),
    levels = c("a", "b", "rare")
  )

  ps_mod <- mgcv::gam(
    z ~ s(x1) + s(x2) + x3 + year + site,
    data = dat,
    family = binomial(),
    method = "REML"
  )
  mods <- fit_gam_binary(dat, ps_mod = ps_mod, outcome = "yc")
  err <- expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization"),
    class = "propensity_ipw_separation_error"
  )
  expect_false(inherits(err, "propensity_ipw_precision_error"))

  without_site <- mgcv::gam(
    z ~ s(x1) + s(x2) + x3 + year,
    data = dat,
    family = binomial(),
    method = "REML"
  )
  mods <- fit_gam_binary(dat, ps_mod = without_site, outcome = "yc")
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization")
  expect_true(all(is.finite(res$estimates$std.err)))
})

test_that("the score check refuses a smoothing floor at any case weight scale", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_binary()
  dat$off <- rep(c(-0.1, 0.1), length.out = nrow(dat))

  # The score of a case-weighted fit is on the scale of its weights, and so is
  # the gap a record that misses it leaves, so the check reads the gap per unit
  # of case weight. Under weights of 0.02 the floor's gap is below the tolerance
  # in absolute terms and above it per unit of weight; under weights of 50 it
  # is above it either way. An offset in a logit `bam()` is refused alike at
  # both scales, under the tolerance a `gam()` is held to.
  #
  # A binomial fit warns that weights of 0.02 make its counts of successes
  # non-integer, which is the fixture working as intended, so that warning and
  # no other is muffled.
  muffle_non_integer <- function(expr) {
    withCallingHandlers(
      expr,
      warning = function(w) {
        if (
          grepl("non-integer #successes", conditionMessage(w), fixed = TRUE)
        ) {
          invokeRestart("muffleWarning")
        }
      }
    )
  }
  for (weight in c(50, 0.02)) {
    dat$wc <- weight
    fits <- muffle_non_integer(list(
      min.sp = mgcv::gam(
        z ~ s(x1) + s(x2) + x3,
        data = dat,
        family = binomial(),
        weights = wc,
        method = "REML",
        min.sp = c(5, 5)
      ),
      offset = mgcv::bam(
        z ~ s(x1) + s(x2) + x3 + offset(off),
        data = dat,
        family = binomial(),
        weights = wc
      )
    ))

    for (name in names(fits)) {
      label <- paste(name, "at weight", weight)
      mods <- fit_gam_binary(dat, ps_mod = fits[[name]])
      err <- expect_error(
        ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization"),
        class = "propensity_ipw_se_method_unavailable_error",
        label = label
      )
      expect_match(
        cli::ansi_strip(conditionMessage(err)),
        "is not zero",
        fixed = TRUE,
        label = label
      )
    }
  }
})

test_that("case weights read from .data are put on a binomial gam's scale", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_binary()
  dat$w <- 1 + (dat$x2 > 0) + 2 * (dat$x1 > 1)
  n <- nrow(dat)

  ps_mod <- mgcv::gam(
    z ~ s(x1) + s(x2) + x3,
    data = dat,
    family = binomial(),
    weights = w,
    method = "REML"
  )
  mods <- fit_gam_binary(dat, ps_mod = ps_mod)
  oracle <- gam_binary_oracle(mods$ps_mod, dat, case_weights = dat$w)

  # A column holding the fit's weights times a constant is accepted as the
  # fit's weights, and it is the fit's own scale that the penalized score is
  # read at, whatever the multiple.
  for (multiple in c(2, 100, 0.01, 1e-4)) {
    scaled <- dat
    scaled$w <- dat$w * multiple
    lin <- gam_binary_rd(ipw(
      mods$ps_mod,
      mods$outcome_mod,
      .data = scaled,
      se_method = "linearization"
    ))
    expect_equal(
      lin$std.err,
      oracle$std.err * sqrt(n / (n - 1)),
      tolerance = 1e-6,
      label = paste("multiple", multiple)
    )
  }

  # A glm has no penalty, so the multiple cancels from it outright.
  glm_mod <- glm(
    z ~ x1 + x2 + x3,
    data = dat,
    family = quasibinomial(),
    weights = w
  )
  glm_mods <- fit_gam_binary(dat, ps_mod = glm_mod)
  base <- gam_binary_rd(ipw(
    glm_mods$ps_mod,
    glm_mods$outcome_mod,
    .data = dat,
    se_method = "linearization"
  ))
  scaled <- dat
  scaled$w <- dat$w * 100
  moved <- gam_binary_rd(ipw(
    glm_mods$ps_mod,
    glm_mods$outcome_mod,
    .data = scaled,
    se_method = "linearization"
  ))
  expect_equal(moved$std.err, base$std.err, tolerance = 1e-10)
})

test_that("linearization reads a case-weighted binomial gam under na.exclude", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()
  dat$w <- 1 + (dat$x2 > 0) + 2 * (dat$x1 > 1)
  dat$x1[c(5, 17)] <- NA
  kept <- dat[stats::complete.cases(dat), ]

  ps_exclude <- mgcv::gam(
    z ~ s(x1) + s(x2) + x3,
    data = dat,
    family = binomial(),
    weights = w,
    method = "REML",
    na.action = na.exclude
  )
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_exclude, dat$z)
  )
  outcome_exclude <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    na.action = na.exclude,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )
  omitted <- fit_gam_binary(
    kept,
    ps_mod = mgcv::gam(
      z ~ s(x1) + s(x2) + x3,
      data = kept,
      family = binomial(),
      weights = w,
      method = "REML"
    )
  )
  expected <- ipw(
    omitted$ps_mod,
    omitted$outcome_mod,
    se_method = "linearization"
  )$estimates

  for (data in list(NULL, dat)) {
    expect_equal(
      ipw(
        ps_exclude,
        outcome_exclude,
        .data = data,
        se_method = "linearization"
      )$estimates,
      expected,
      tolerance = 1e-6
    )
  }
})

test_that("the gam component of a binomial gamm fit is refused for its class", {
  skip_if_not_installed("mgcv")
  skip_if_not_installed("nlme")
  skip_if_not_installed("MASS")
  dat <- sim_gam_binary()

  ps_mod <- suppressMessages(
    mgcv::gamm(
      z ~ s(x1) + x3,
      data = dat,
      family = binomial(),
      verbosePQL = FALSE
    )
  )$gam
  expect_identical(class(ps_mod), "gam")

  # `wt_ate()` has no method for a bare `gam` either, so the weights are built
  # from its fitted probabilities.
  mods <- fit_gam_binary(dat, ps_mod = as.double(fitted(ps_mod)))
  mods$ps_mod <- ps_mod

  err <- expect_error(
    ipw(mods$ps_mod, mods$outcome_mod),
    class = "propensity_method_error"
  )
  expect_match(conditionMessage(err), "gam", fixed = TRUE)
})

test_that("a binomial gam numerator model is still refused", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()
  ps_mod <- gam_binary_ps(dat)

  # A numerator model is stacked by the binary numerator block, which the joint
  # route shares and which still writes the unpenalized logistic score, so an
  # additive numerator is refused rather than stacked at the wrong equation.
  num_mod <- mgcv::gam(z ~ s(x1), data = dat, family = binomial())
  mods <- fit_gam_binary(dat, ps_mod = ps_mod, stabilize = num_mod)

  expect_error(
    muffle_coverage_warning(ipw(mods$ps_mod, mods$outcome_mod)),
    class = "propensity_ipw_se_method_unavailable_error"
  )
})

# ---- fits made under na.exclude ---------------------------------------------

test_that("a binomial gam fit under na.exclude is read over the rows it kept", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()
  dat$x1[c(5, 17)] <- NA
  kept <- dat[stats::complete.cases(dat), ]

  # `model.matrix()` on an additive fit pads its design back to the full data
  # under `na.exclude`, while its response and its coefficients belong to the
  # rows it kept. Read over those rows, the fit is the one made on them
  # directly, under every method.
  ps_exclude <- gam_binary_ps(dat, na.action = na.exclude)
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_exclude, dat$z)
  )
  outcome_exclude <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    na.action = na.exclude,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )
  omitted <- fit_gam_binary(kept)

  for (method in c("mestimation", "linearization", "robust")) {
    expect_equal(
      ipw(ps_exclude, outcome_exclude, se_method = method)$estimates,
      ipw(omitted$ps_mod, omitted$outcome_mod, se_method = method)$estimates,
      tolerance = 1e-6,
      label = paste(method, "estimates")
    )
  }
})

test_that("a gam dose model fit under na.exclude is read over the rows it kept", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()
  dat$x1[c(5, 17)] <- NA

  ps_mod <- mgcv::gam(
    A ~ s(x1) + s(x2),
    data = dat,
    method = "REML",
    na.action = na.exclude
  )
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_mod, dat$A, exposure_type = "continuous", stabilize = TRUE)
  )
  outcome_mod <- lm(yc ~ A, data = dat, weights = wts, na.action = na.exclude)

  res <- ipw(ps_mod, outcome_mod)
  expect_equal(
    unname(coef(res$fit)[seq_along(coef(ps_mod))]),
    unname(coef(ps_mod)),
    tolerance = 1e-8
  )
  expect_equal(
    res$estimates$estimate,
    unname(coef(outcome_mod)[["A"]]),
    tolerance = 1e-8
  )
})

test_that("a bam dose model fit under na.exclude is stacked over its rows", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_dose()
  dat$x1[c(5, 17)] <- NA
  kept <- dat[stats::complete.cases(dat), ]

  # Unlike `gam()`, `bam()` returns its design over the rows it kept under
  # `na.exclude` rather than padding it back to the full data, so there are no
  # rows to drop from it, and dropping them anyway would leave a design shorter
  # than the response. Read over the rows it kept, the fit is the one made on
  # them directly.
  ps_mod <- mgcv::bam(
    A ~ s(x1) + s(x2),
    data = dat,
    method = "fREML",
    na.action = na.exclude
  )
  expect_identical(nrow(stats::model.matrix(ps_mod)), length(ps_mod$y))
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_mod, dat$A, exposure_type = "continuous", stabilize = TRUE)
  )
  outcome_mod <- lm(yc ~ A, data = dat, weights = wts, na.action = na.exclude)

  omitted <- fit_gam_models(
    kept,
    mgcv::bam(A ~ s(x1) + s(x2), data = kept, method = "fREML")
  )

  expect_equal(
    ipw(ps_mod, outcome_mod)$estimates,
    ipw(omitted$ps_mod, omitted$outcome_mod)$estimates,
    tolerance = 1e-6
  )
})

test_that("a binomial bam fit under na.exclude is read over the rows it kept", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()
  dat$x1[c(5, 17)] <- NA
  kept <- dat[stats::complete.cases(dat), ]

  ps_exclude <- mgcv::bam(
    z ~ s(x1) + s(x2) + x3,
    data = dat,
    family = binomial(),
    na.action = na.exclude
  )
  expect_identical(
    nrow(stats::model.matrix(ps_exclude)),
    length(ps_exclude$y)
  )
  # The weights are built from the fitted probabilities padded back to the full
  # data, one per row of it, which is what `fitted()` returns for this fit.
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(as.double(fitted(ps_exclude)), dat$z)
  )
  outcome_exclude <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    na.action = na.exclude,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )
  omitted <- fit_gam_binary(
    kept,
    ps_mod = mgcv::bam(
      z ~ s(x1) + s(x2) + x3,
      data = kept,
      family = binomial()
    )
  )

  for (method in c("mestimation", "linearization", "robust")) {
    expect_equal(
      ipw(ps_exclude, outcome_exclude, se_method = method)$estimates,
      ipw(omitted$ps_mod, omitted$outcome_mod, se_method = method)$estimates,
      tolerance = 1e-6,
      label = paste(method, "estimates")
    )
  }
})

# ---- linearization for a binomial gam ---------------------------------------

test_that("linearization reads a binomial gam at its penalized information", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_binary()

  # The linearization's propensity score correction is the influence function
  # of the penalized fit, whose bread is the penalized information. It agrees
  # with the stacked sandwich the way the glm route's linearization does, to
  # well under a percent.
  for (case in list(list("ate", wt_ate), list("att", wt_att))) {
    mods <- fit_gam_binary(dat, wt_fn = case[[2]])
    lin <- gam_binary_rd(ipw(
      mods$ps_mod,
      mods$outcome_mod,
      se_method = "linearization"
    ))
    mest <- gam_binary_rd(ipw(mods$ps_mod, mods$outcome_mod))

    expect_equal(lin$estimate, mest$estimate, tolerance = 1e-8)
    expect_lt(abs(lin$std.err - mest$std.err) / mest$std.err, 0.005)
  }
})

test_that("linearization of a binomial gam differs from the unpenalized reading", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_binary()
  mods <- fit_gam_binary(dat)

  # What the penalty is worth to the correction: the same influence function
  # read at the unpenalized information of the same basis gives a standard
  # error far enough from the penalized one that the agreement above could not
  # come from it.
  lin <- gam_binary_rd(ipw(
    mods$ps_mod,
    mods$outcome_mod,
    se_method = "linearization"
  ))
  basis <- stats::predict(mods$ps_mod, type = "lpmatrix")
  ps <- as.double(fitted(mods$ps_mod))
  z <- dat$z
  marginal_means <- estimate_marginal_means(
    mods$outcome_mod,
    mods$wts,
    z,
    "z"
  )
  uncorrected <- linearize_variables_for_wts(z, dat$y, mods$wts, marginal_means)
  unpenalized <- linearize_variables_for_ps(
    exposure = z,
    outcome = dat$y,
    wts = mods$wts,
    ps = ps,
    estimand = "ate",
    weight_matrix = basis,
    marginal_means = marginal_means,
    uncorrected_lin_vars = uncorrected,
    ps_link = "logit"
  )
  unpenalized_se <- sqrt(var(unpenalized$l1 - unpenalized$l0) / length(z))

  expect_gt(abs(lin$std.err - unpenalized_se) / lin$std.err, 0.01)
})

test_that("linearization reads a binomial gam over rows with no outcome", {
  skip_if_not_installed("mgcv")
  skip_on_cran()
  dat <- sim_gam_binary()
  dat$y[c(3, 9, 40)] <- NA
  n <- nrow(dat)

  # The propensity score model keeps the rows the outcome model drops for a
  # missing outcome, and with `.data` holding them the linearization reads the
  # propensity score equations over every row that model was fit to. A unit
  # with no outcome enters those equations alone, which is the system the
  # hand-built sandwich solves.
  mods <- fit_gam_binary(dat)
  oracle <- gam_binary_oracle(mods$ps_mod, dat, observed = !is.na(dat$y))

  lin <- gam_binary_rd(ipw(
    mods$ps_mod,
    mods$outcome_mod,
    .data = dat,
    se_method = "linearization"
  ))
  expect_equal(lin$estimate, oracle$estimate, tolerance = 1e-8)
  expect_equal(
    lin$std.err,
    oracle$std.err * sqrt(n / (n - 1)),
    tolerance = 1e-4
  )
})

# ---- modified propensity scores from a binomial gam -------------------------

test_that("trimmed, truncated, and refit scores from a binomial gam are refused", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()
  ps_mod <- gam_binary_ps(dat)

  # The binary route refuses a modified propensity score whatever model it came
  # from, and an additive fit is no exception. A refit is refused as the trimmed
  # score it is, which matters more here than for a glm: refitting an additive
  # model re-chooses its smoothing parameters on the retained rows.
  trimmed <- ps_trim(ps_mod, lower = 0.1, upper = 0.9)
  refit <- ps_refit(trimmed, ps_mod)
  truncated <- ps_trunc(ps_mod, lower = 0.1, upper = 0.9)

  cases <- list(
    list(trimmed, "propensity_ipw_trimmed_error"),
    list(refit, "propensity_ipw_trimmed_error"),
    list(truncated, "propensity_ipw_truncated_error")
  )

  for (case in cases) {
    # A trimmed score that was not refit is reported as such when the weights
    # are built, which is the package's existing advice rather than this test's
    # subject.
    wts <- withr::with_options(
      list(propensity.quiet = TRUE),
      withCallingHandlers(
        wt_ate(case[[1]], dat$z),
        propensity_no_refit_warning = function(w) {
          invokeRestart("muffleWarning")
        }
      )
    )
    outcome_mod <- glm(
      y ~ z,
      data = dat,
      family = quasibinomial(),
      weights = wts
    )
    for (method in c("mestimation", "linearization", "robust")) {
      expect_error(
        ipw(ps_mod, outcome_mod, se_method = method),
        class = case[[2]]
      )
    }
  }
})

# ---- the weights side -------------------------------------------------------

test_that("wt_ate() reads a binary gam and ipw() checks the weights against it", {
  skip_if_not_installed("mgcv")
  dat <- sim_gam_binary()
  ps_mod <- gam_binary_ps(dat)

  # The weights an additive fit of a binary exposure gives are the fit's own
  # fitted probabilities read through the estimand.
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_mod, dat$z, exposure_type = "binary")
  )
  fitted_ps <- as.double(fitted(ps_mod))
  expect_equal(
    as.double(wts),
    dat$z / fitted_ps + (1 - dat$z) / (1 - fitted_ps),
    tolerance = 1e-12
  )

  # Weights from another model are caught by the preflight that rebuilds them
  # from the additive fit, on every method that reads the scores.
  other <- glm(z ~ x1 + x2 + x3, data = dat, family = binomial())
  mods <- fit_gam_binary(dat, ps_mod = other)
  for (method in c("mestimation", "linearization")) {
    expect_error(
      ipw(ps_mod, mods$outcome_mod, se_method = method),
      class = "propensity_ipw_weights_mismatch_error"
    )
  }
})
