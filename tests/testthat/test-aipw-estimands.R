# The estimands other than the ate. Each is the normalized augmented estimator
# of its target population: the att and atu in their sample form, in which the
# focal arm is its own target, and the ato, atm, and entropy as the augmented
# balancing-weight estimators of Mao, Li, and Greene (2019).

aipw_tilted_estimands <- c("att", "atu", "ato", "atm", "entropy")

aipw_estimands_fixture <- function() {
  dat <- aipw_sim_data()
  list(
    dat = dat,
    ps_mod = glm(z ~ x1 + I(x1^2) + x2 + x3, family = binomial(), data = dat),
    out_lin = lm(y ~ z * (x1 + x2 + x3), data = dat),
    out_bin = glm(yb ~ z + x1 + x2 + x3, family = binomial(), data = dat)
  )
}

# A confounded sample whose covariates are all numeric, so the designs hold no
# factor or `I()` columns and PSweight, which builds its own designs from the
# formulas it is given, reads the same columns the fitted models do.
aipw_numeric_data <- function(n = 600, seed = 11) {
  withr::with_seed(seed, {
    x1 <- stats::rnorm(n)
    x2 <- stats::rnorm(n)
    x3 <- stats::runif(n)
    z <- stats::rbinom(
      n,
      1,
      stats::plogis(-0.2 + 0.8 * x1 - 0.5 * x2 + 0.6 * x3)
    )
    y <- 1 + 2 * z + x1 + 0.5 * x2 - x3 + z * x1 + stats::rnorm(n)
    data.frame(x1 = x1, x2 = x2, x3 = x3, z = z, y = y)
  })
}

# ---- the estimator's own definition --------------------------------------------

test_that("aipw() accepts every estimand ipw() does", {
  fx <- aipw_estimands_fixture()

  for (estimand in c("ate", aipw_tilted_estimands)) {
    res <- aipw(fx$ps_mod, fx$out_lin, estimand = estimand)
    expect_s3_class(res, "aipw")
    expect_identical(res$estimand, estimand)
  }
})

test_that("every estimand reports the augmented means the models define", {
  fx <- aipw_estimands_fixture()

  for (estimand in c("ate", aipw_tilted_estimands)) {
    for (out in list(fx$out_lin, fx$out_bin)) {
      plugin <- aipw_plugin_means(
        fx$ps_mod,
        out,
        fx$dat,
        estimand = estimand
      )
      est <- aipw(fx$ps_mod, out, estimand = estimand)$estimates

      expect_equal(
        est$estimate[1:2],
        unname(plugin[c("mu0", "mu1")]),
        tolerance = 1e-8,
        label = estimand
      )
      expect_equal(
        est$estimate[[3]],
        plugin[["mu1"]] - plugin[["mu0"]],
        tolerance = 1e-8,
        label = estimand
      )
    }
  }
})

test_that("the focal arm of the att and atu is its observed mean", {
  fx <- aipw_estimands_fixture()
  y <- fx$dat$y
  z <- fx$dat$z

  att <- aipw(fx$ps_mod, fx$out_lin, estimand = "att")$estimates
  atu <- aipw(fx$ps_mod, fx$out_lin, estimand = "atu")$estimates

  expect_equal(att$estimate[[2]], mean(y[z == 1]), tolerance = 1e-10)
  expect_equal(atu$estimate[[1]], mean(y[z == 0]), tolerance = 1e-10)
})

# A sample in which the focal arm's outcome never varies: every treated unit
# has the event for the att, and no control does for the atu. The focal arm's
# augmented risk is then its observed mean, 1 or 0. The att's is a sum of two
# ratios of sums, the mean prediction and the mean of `1 - m`, that lands a
# rounding error to either side of 1 depending on the order of the rows. The
# atu's residuals are its negated predictions, so its two sums cancel exactly.
aipw_bound_data <- function(estimand, n = 300, seed = 11) {
  withr::with_seed(seed, {
    x <- stats::rnorm(n)
    x2 <- stats::rnorm(n)
    z <- stats::rbinom(n, 1, stats::plogis(0.6 * x - 0.3 * x2))
    y <- stats::rbinom(n, 1, stats::plogis(0.3 * x))
    if (identical(estimand, "att")) {
      y[z == 1] <- 1
    } else {
      y[z == 0] <- 0
    }
    data.frame(x = x, x2 = x2, z = z, y = y)
  })
}

# Fit the att or atu on `dat` and keep every aipw() contrast warning it raises.
# Every warning the fit raises is the package's own, so a warning from base R
# or from a dependency fails the test.
aipw_bound_fit <- function(dat, estimand) {
  ps_mod <- glm(z ~ x + x2, family = binomial(), data = dat)
  out_mod <- suppressWarnings(
    glm(y ~ z + x + x2, family = binomial(), data = dat)
  )

  seen <- new.env(parent = emptyenv())
  seen$raised <- list()
  res <- withCallingHandlers(
    aipw(ps_mod, out_mod, estimand = estimand),
    warning = function(cnd) {
      seen$raised <- c(seen$raised, list(cnd))
      invokeRestart("muffleWarning")
    }
  )
  for (cnd in seen$raised) {
    expect_s3_class(cnd, "propensity_warning")
  }
  contrast <- Filter(
    function(cnd) inherits(cnd, "propensity_aipw_contrast_warning"),
    seen$raised
  )

  list(res = res, contrast = contrast, raised = seen$raised)
}

# The first warning of `class` among `raised`.
aipw_raised <- function(raised, class) {
  Find(function(cnd) inherits(cnd, class), raised)
}

test_that("a focal arm whose outcome never varies is on the boundary in any row order", {
  # The bound is a property of the outcomes, so the fit must not depend on
  # which side of it the rounding falls. The att is fitted in its rows' own
  # order and in eight shuffles of them; on this platform those shuffles land
  # its focal risk on both sides of 1.
  cases <- list(
    att = list(level = "1", bound = 1, undefined = "log(or)", shuffles = 8),
    atu = list(
      level = "0",
      bound = 0,
      undefined = c("log(rr)", "log(or)"),
      shuffles = 0
    )
  )

  for (estimand in names(cases)) {
    case <- cases[[estimand]]
    dat <- aipw_bound_data(estimand)
    orders <- c(
      list(seq_len(nrow(dat))),
      withr::with_seed(
        1,
        lapply(seq_len(case$shuffles), function(i) sample(nrow(dat)))
      )
    )

    for (i in seq_along(orders)) {
      label <- paste0(estimand, ", row order ", i)
      fit <- aipw_bound_fit(dat[orders[[i]], ], estimand)
      est <- fit$res$estimates
      focal <- est$estimate[est$effect == "mean" & est$contrast == case$level]

      expect_equal(focal, case$bound, tolerance = 1e-12, label = label)
      expect_true(
        all(is.na(est$estimate[est$effect %in% case$undefined])),
        label = label
      )
      expect_false(anyNA(est$std.err[est$effect == "rd"]), label = label)
      expect_length(fit$contrast, 1L)
      message <- conditionMessage(fit$contrast[[1]])
      expect_match(message, "on the boundary of (0, 1)", fixed = TRUE)
      expect_no_match(message, "exceeds")
      expect_no_match(message, "below 0")
      expect_no_match(message, "weighted mean of its residuals")
    }

    expect_snapshot(writeLines(message))
  }
})

test_that("an arm whose outcome never varies reports its collapsed standard errors as such", {
  # The focal mean is fixed at the bound, so its variance is zero up to a
  # rounding error of either sign, and the outcome model's coefficients along
  # that arm are driven toward infinity.
  atu <- aipw_bound_fit(aipw_bound_data("atu"), "atu")
  est <- atu$res$estimates
  focal <- est$effect == "mean" & est$contrast == "0"
  expect_identical(est$std.err[focal], 0)
  degenerate <- aipw_raised(atu$raised, "propensity_ipw_degenerate_se_warning")
  expect_s3_class(degenerate, "propensity_ipw_degenerate_se_warning")
  expect_match(conditionMessage(degenerate), '"mean for 0"', fixed = TRUE)

  # The coefficients whose variance came back negative are reported as
  # missing, and named.
  conditional <- tidy(as_conditional(atu$res))
  missing <- conditional$term[is.na(conditional$std.error)]
  expect_true(all(c("(Intercept)", "z") %in% missing))
  component <- aipw_raised(atu$raised, "propensity_aipw_component_se_warning")
  expect_s3_class(component, "propensity_aipw_component_se_warning")
  for (term in missing) {
    expect_match(
      conditionMessage(component),
      paste0('"', term, '"'),
      fixed = TRUE
    )
  }
  expect_snapshot(writeLines(conditionMessage(component)))

  # A coefficient whose standard error collapsed is kept, and named.
  att <- aipw_bound_fit(aipw_bound_data("att"), "att")
  component <- aipw_raised(att$raised, "propensity_aipw_component_se_warning")
  expect_s3_class(component, "propensity_aipw_component_se_warning")
  expect_match(conditionMessage(component), '"z"', fixed = TRUE)
  expect_match(conditionMessage(component), "so small", fixed = TRUE)
  # The balanced solve leaves this fit to the direct one, which compares no
  # step sizes, so the warning claims no such comparison.
  expect_no_match(conditionMessage(component), "step sizes", fixed = TRUE)
  expect_snapshot(writeLines(conditionMessage(component)))
})

test_that("a collapsed mean is reported as zero whichever side of zero its rounding falls", {
  # The focal mean of the atu is fixed at 0, so its variance is zero up to
  # rounding, and the order of the rows decides the sign of that rounding. In
  # the rows' own order it comes out negative on some platforms and positive on
  # others, and in these shuffles it comes out positive on some. The standard
  # error is reported as exactly zero either way, and the row is named as one
  # whose standard error carries no information.
  dat <- aipw_bound_data("atu")
  for (shuffle in c(0, 3, 5, 9, 10, 12)) {
    rows <- if (shuffle == 0) {
      seq_len(nrow(dat))
    } else {
      withr::with_seed(shuffle, sample(nrow(dat)))
    }
    atu <- aipw_bound_fit(dat[rows, ], "atu")
    est <- atu$res$estimates
    focal <- est$effect == "mean" & est$contrast == "0"
    label <- paste("shuffle", shuffle)
    expect_identical(est$std.err[focal], 0, label = label)
    expect_true(all(est$std.err[!focal] > 1e-3, na.rm = TRUE), label = label)
    degenerate <- aipw_raised(
      atu$raised,
      "propensity_ipw_degenerate_se_warning"
    )
    expect_s3_class(degenerate, "propensity_ipw_degenerate_se_warning")
    expect_match(conditionMessage(degenerate), '"mean for 0"', fixed = TRUE)
  }
})

test_that("every estimand is the stack written from deli's own functions", {
  skip_on_cran()
  fx <- aipw_estimands_fixture()

  for (estimand in aipw_tilted_estimands) {
    for (out in list(fx$out_lin, fx$out_bin)) {
      oracle <- aipw_oracle(fx$ps_mod, out, fx$dat, estimand = estimand)
      res <- aipw_result_rows(aipw(fx$ps_mod, out, estimand = estimand))

      expect_identical(res$term, oracle$term)
      expect_equal(res$estimate, oracle$estimate, tolerance = 1e-6)
      expect_equal(res$std.err, oracle$std.err, tolerance = 1e-6)
    }
  }
})

test_that("the standard errors are the analytic influence function's", {
  fx <- aipw_estimands_fixture()

  for (estimand in c("ate", aipw_tilted_estimands)) {
    analytic <- aipw_influence_se(
      fx$ps_mod,
      fx$out_lin,
      fx$dat,
      estimand = estimand
    )
    res <- aipw(fx$ps_mod, fx$out_lin, estimand = estimand)

    expect_equal(
      res$estimates$std.err,
      unname(analytic),
      tolerance = 1e-6,
      label = estimand
    )
  }
})

test_that("the att focal level is the second level of the exposure", {
  fx <- aipw_estimands_fixture()
  dat <- fx$dat
  dat$arm <- factor(
    ifelse(dat$z == 1, "treated", "control"),
    levels = c("control", "treated")
  )
  # Ordered the other way, the second level is the unexposed group, so the att
  # of this coding is the atu of the first.
  dat$arm_rev <- factor(dat$arm, levels = c("treated", "control"))

  ps_arm <- glm(arm ~ x1 + I(x1^2) + x2 + x3, family = binomial(), data = dat)
  out_arm <- lm(y ~ arm * (x1 + x2 + x3), data = dat)
  ps_rev <- glm(
    arm_rev ~ x1 + I(x1^2) + x2 + x3,
    family = binomial(),
    data = dat
  )
  out_rev <- lm(y ~ arm_rev * (x1 + x2 + x3), data = dat)

  att <- aipw(fx$ps_mod, fx$out_lin, estimand = "att")$estimates
  atu <- aipw(fx$ps_mod, fx$out_lin, estimand = "atu")$estimates
  att_arm <- aipw(ps_arm, out_arm, estimand = "att")$estimates
  att_rev <- aipw(ps_rev, out_rev, estimand = "att")$estimates

  expect_equal(att_arm$estimate, att$estimate, tolerance = 1e-8)
  expect_equal(att_arm$std.err, att$std.err, tolerance = 1e-6)
  expect_identical(att_rev$contrast[[3]], "control vs treated")
  expect_equal(att_rev$estimate[[3]], -atu$estimate[[3]], tolerance = 1e-8)
  expect_equal(att_rev$std.err[[3]], atu$std.err[[3]], tolerance = 1e-6)
})

test_that("a probit propensity score model carries its tilt", {
  fx <- aipw_estimands_fixture()
  ps_probit <- glm(
    z ~ x1 + I(x1^2) + x2 + x3,
    family = binomial("probit"),
    data = fx$dat
  )

  for (estimand in c("ato", "att")) {
    oracle <- aipw_oracle(ps_probit, fx$out_lin, fx$dat, estimand = estimand)
    res <- aipw_result_rows(aipw(ps_probit, fx$out_lin, estimand = estimand))

    expect_equal(res$estimate, oracle$estimate, tolerance = 1e-6)
    expect_equal(res$std.err, oracle$std.err, tolerance = 1e-6)
  }
})

# ---- PSweight ---------------------------------------------------------------------

# PSweight's augmented estimator for each estimand, with the outcome model fit
# separately within each arm, which is the fit of the full exposure-by-covariate
# interaction. Its `treated` weight is the tilt h = e rather than the sample form
# `aipw()` uses for the att; see the test below for when the two agree.
aipw_psweight <- function(dat, estimand) {
  weight <- c(
    ate = "IPW",
    ato = "overlap",
    atm = "matching",
    entropy = "entropy",
    att = "treated"
  )[[estimand]]
  fit <- PSweight::PSweight(
    ps.formula = z ~ x1 + x2 + x3,
    yname = "y",
    data = dat,
    weight = weight,
    augmentation = TRUE,
    out.formula = y ~ x1 + x2 + x3
  )
  contrast <- c(-1, 1)
  list(
    mu = unname(fit$muhat[c("0", "1")]),
    se_diff = sqrt(drop(
      contrast %*% fit$covmu[c("0", "1"), c("0", "1")] %*% contrast
    ))
  )
}

test_that("aipw() reproduces PSweight's augmented estimates", {
  skip_on_cran()
  skip_if_not_installed("PSweight")

  # The att is included because these designs make the two forms one
  # estimator. The tilt form standardizes the predictions over h = e and the
  # sample form over h = z, and the two averages differ by the sum of
  # (e - z) m_a. A logistic score sets the sum of (z - e) times every column of
  # the propensity score design to zero, so the difference vanishes whenever
  # each arm's prediction is a linear combination of those columns: here the
  # outcome model is linear in the same covariates within each arm.
  dat <- aipw_numeric_data()
  ps_mod <- glm(z ~ x1 + x2 + x3, family = binomial(), data = dat)
  out_mod <- lm(y ~ z * (x1 + x2 + x3), data = dat)

  for (estimand in c("ate", "ato", "atm", "entropy", "att")) {
    psw <- aipw_psweight(dat, estimand)
    est <- aipw(ps_mod, out_mod, estimand = estimand)$estimates

    expect_equal(est$estimate[1:2], psw$mu, tolerance = 1e-6, label = estimand)
  }
})

test_that("aipw() reproduces PSweight's standard errors on numeric designs", {
  skip_on_cran()
  skip_if_not_installed("PSweight")

  dat <- aipw_numeric_data()
  ps_mod <- glm(z ~ x1 + x2 + x3, family = binomial(), data = dat)
  out_mod <- lm(y ~ z * (x1 + x2 + x3), data = dat)

  for (estimand in c("ate", "ato", "atm", "entropy", "att")) {
    psw <- aipw_psweight(dat, estimand)
    est <- aipw(ps_mod, out_mod, estimand = estimand)$estimates

    expect_equal(
      est$std.err[[3]],
      psw$se_diff,
      tolerance = 1e-6,
      label = estimand
    )
  }
})

# ---- double robustness ------------------------------------------------------------

# A sample in the style of Kang and Schafer (2007), with one confounder, `c1`,
# that drives both the exposure and the outcome, and three that are modeled
# correctly throughout. The effect is 10 - 6 c1 + 6 c1^2, an even function of
# the exposure's main driver plus an odd one, smallest at c1 = 0.5. The overlap
# population sits where the score is near one half, around c1 = 0, close to that
# minimum, and the treated, with c1 mostly below zero, sit where the effect is
# largest, so the ate, att, atu, and ato are four different effects. `c1` is bounded so that no
# score comes close enough to 0 or 1 to make the odds weights of the att and atu
# dominate a sample of this size.
#
# Each wrong model sees `c1` only through its sign, which leaves confounding
# within each half that it cannot remove.
aipw_double_robust_data <- function(n = 3000, seed = 2007) {
  withr::with_seed(seed, {
    c1 <- stats::runif(n, -2, 2)
    c2 <- stats::rnorm(n)
    c3 <- stats::rnorm(n)
    c4 <- stats::rnorm(n)
    e <- stats::plogis(-c1 + 0.5 * c2 - 0.25 * c3 - 0.1 * c4)
    z <- stats::rbinom(n, 1, e)
    tau <- 10 - 6 * c1 + 6 * c1^2
    y <- 210 + 15 * c1 + 13.7 * (c2 + c3 + c4) + z * tau + stats::rnorm(n)
    data.frame(
      c1 = c1,
      c2 = c2,
      c3 = c3,
      c4 = c4,
      z = z,
      y = y,
      e = e,
      tau = tau
    )
  })
}

aipw_double_robust_fits <- function(dat) {
  list(
    ps_right = glm(z ~ c1 + c2 + c3 + c4, family = binomial(), data = dat),
    ps_wrong = glm(
      z ~ I(c1 > 0) + c2 + c3 + c4,
      family = binomial(),
      data = dat
    ),
    out_right = lm(y ~ z * (c1 + I(c1^2) + c2 + c3 + c4), data = dat),
    out_wrong = lm(y ~ z * (I(c1 > 0) + c2 + c3 + c4), data = dat)
  )
}

# The mean of `x` over the population an estimand's tilt defines, with the
# tilt of the ato taken at the scores `e`.
aipw_tilted_mean <- function(x, estimand, z, e) {
  h <- aipw_arm_weights(e, z, estimand)$h
  sum(h * x) / sum(h)
}

# Each test below holds the augmented estimate to three of its standard errors
# of the target, and first requires the estimators that should fail to miss the
# target by more than that: the single model that is wrong used alone, and the
# augmented estimator with both models wrong. An estimator that dropped either
# half of the augmentation would then fail.

test_that("a right propensity score model rescues a wrong outcome model", {
  skip_on_cran()
  dat <- aipw_double_robust_data()
  fits <- aipw_double_robust_fits(dat)
  e_fit <- unname(stats::fitted(fits$ps_right))

  # The sample effect each estimand averages, with the ato's tilt taken at the
  # true scores: with the propensity score model right, the estimate is
  # consistent for the overlap estimand itself.
  targets <- vapply(
    c("ate", "att", "atu", "ato"),
    function(estimand) aipw_tilted_mean(dat$tau, estimand, dat$z, dat$e),
    numeric(1)
  )
  # The wrong outcome model alone, standardized to each estimand's population.
  effect_wrong <- stats::predict(fits$out_wrong, transform(dat, z = 1)) -
    stats::predict(fits$out_wrong, transform(dat, z = 0))

  for (estimand in names(targets)) {
    target <- targets[[estimand]]
    est <- aipw(fits$ps_right, fits$out_wrong, estimand = estimand)$estimates
    tolerance <- 3 * est$std.err[[3]]
    outcome_only <- aipw_tilted_mean(effect_wrong, estimand, dat$z, e_fit)
    both_wrong <- aipw(
      fits$ps_wrong,
      fits$out_wrong,
      estimand = estimand
    )$estimates$estimate[[3]]

    expect_gt(abs(outcome_only - target), tolerance, label = estimand)
    expect_gt(abs(both_wrong - target), tolerance, label = estimand)
    expect_lt(abs(est$estimate[[3]] - target), tolerance, label = estimand)

    # This test carries the ato's separation from the ate and att: an
    # estimator that ignored the ato's tilt and returned either of those would
    # miss this target by more than the tolerance.
    if (identical(estimand, "ato")) {
      expect_gt(abs(target - targets[["ate"]]), tolerance)
      expect_gt(abs(target - targets[["att"]]), tolerance)
    }
  }
})

test_that("a right outcome model rescues a wrong propensity score model", {
  skip_on_cran()
  dat <- aipw_double_robust_data()
  fits <- aipw_double_robust_fits(dat)
  e_wrong <- unname(stats::fitted(fits$ps_wrong))

  # The ate, att, and atu populations do not depend on the scores, so their
  # targets are the sample effects. The overlap population does: with only the
  # outcome model right, the residual means vanish and what is left is the true
  # effect averaged over the tilt of the misspecified scores, the population
  # the fitted model defines rather than the true overlap population.
  targets <- c(
    vapply(
      c("ate", "att", "atu"),
      function(estimand) aipw_tilted_mean(dat$tau, estimand, dat$z, dat$e),
      numeric(1)
    ),
    ato = aipw_tilted_mean(dat$tau, "ato", dat$z, e_wrong)
  )
  true_ato <- aipw_tilted_mean(dat$tau, "ato", dat$z, dat$e)

  for (estimand in names(targets)) {
    target <- targets[[estimand]]
    est <- aipw(fits$ps_wrong, fits$out_right, estimand = estimand)$estimates
    tolerance <- 3 * est$std.err[[3]]
    # The wrong scores alone: the difference of the arms' weighted means.
    arms <- aipw_arm_weights(e_wrong, dat$z, estimand)
    weighting_only <- sum(arms$w1 * dat$y) /
      sum(arms$w1) -
      sum(arms$w0 * dat$y) / sum(arms$w0)
    both_wrong <- aipw(
      fits$ps_wrong,
      fits$out_wrong,
      estimand = estimand
    )$estimates$estimate[[3]]

    expect_gt(abs(weighting_only - target), tolerance, label = estimand)
    expect_gt(abs(both_wrong - target), tolerance, label = estimand)
    expect_lt(abs(est$estimate[[3]] - target), tolerance, label = estimand)

    # The ato's separation from the ate and att is checked in the test above.
    # Here the guard is that the overlap population of the wrong scores is not
    # the true one, so an estimator that reached the true ato would fail.
    if (identical(estimand, "ato")) {
      expect_gt(abs(target - true_ato), tolerance)
    }
  }
})
