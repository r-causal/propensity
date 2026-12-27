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
# factor or `I()` columns. PSweight's closed-form standard error is written for
# such designs; with a factor or a polynomial term it does not reproduce the
# sandwich variance of the stacked equations.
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

test_that("every estimand is the stack written from deli's own functions", {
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

# A sample in the style of Kang and Schafer (2007). Four standard normal
# confounders drive both the exposure and the outcome, and each model is
# misspecified by fitting it to their nonlinear transformations instead. The
# exposure effect varies with `c2`, so the estimands target different effects.
aipw_kang_schafer_data <- function(n = 1500, seed = 2007) {
  withr::with_seed(seed, {
    c1 <- stats::rnorm(n)
    c2 <- stats::rnorm(n)
    c3 <- stats::rnorm(n)
    c4 <- stats::rnorm(n)
    e <- stats::plogis(-c1 + 0.5 * c2 - 0.25 * c3 - 0.1 * c4)
    z <- stats::rbinom(n, 1, e)
    tau <- 10 + 4 * c2
    y <- 210 + 27.4 * c1 + 13.7 * (c2 + c3 + c4) + z * tau + stats::rnorm(n)
    data.frame(
      c1 = c1,
      c2 = c2,
      c3 = c3,
      c4 = c4,
      m1 = exp(c1 / 2),
      m2 = c2 / (1 + exp(c1)) + 10,
      m3 = (c1 * c3 / 25 + 0.6)^3,
      m4 = (c2 + c4 + 20)^2,
      z = z,
      y = y,
      e = e,
      tau = tau
    )
  })
}

test_that("the ate, att, and atu survive either model being wrong", {
  skip_on_cran()
  dat <- aipw_kang_schafer_data()
  ps_right <- glm(z ~ c1 + c2 + c3 + c4, family = binomial(), data = dat)
  ps_wrong <- glm(z ~ m1 + m2 + m3 + m4, family = binomial(), data = dat)
  out_right <- lm(y ~ z * (c1 + c2 + c3 + c4), data = dat)
  out_wrong <- lm(y ~ z * (m1 + m2 + m3 + m4), data = dat)

  # The effect each estimand averages, over the sample at hand.
  targets <- c(
    ate = mean(dat$tau),
    att = mean(dat$tau[dat$z == 1]),
    atu = mean(dat$tau[dat$z == 0])
  )
  # The outcome model alone, fit wrong, misses the ate by far more than the
  # error the augmented estimator is allowed below.
  gcomp <- mean(
    stats::predict(out_wrong, transform(dat, z = 1)) -
      stats::predict(out_wrong, transform(dat, z = 0))
  )
  expect_gt(abs(gcomp - targets[["ate"]]), 1)

  for (estimand in names(targets)) {
    for (pair in list(list(ps_right, out_wrong), list(ps_wrong, out_right))) {
      est <- aipw(pair[[1]], pair[[2]], estimand = estimand)$estimates
      expect_lt(
        abs(est$estimate[[3]] - targets[[estimand]]),
        4 * est$std.err[[3]],
        label = estimand
      )
    }
  }
})

test_that("the ato targets the overlap population the fitted scores define", {
  skip_on_cran()
  dat <- aipw_kang_schafer_data()
  ps_right <- glm(z ~ c1 + c2 + c3 + c4, family = binomial(), data = dat)
  ps_wrong <- glm(z ~ m1 + m2 + m3 + m4, family = binomial(), data = dat)
  out_right <- lm(y ~ z * (c1 + c2 + c3 + c4), data = dat)
  out_wrong <- lm(y ~ z * (m1 + m2 + m3 + m4), data = dat)
  overlap_mean <- function(e) {
    h <- e * (1 - e)
    sum(h * dat$tau) / sum(h)
  }

  # With the propensity score model right, the estimate is consistent for the
  # overlap estimand itself, whose tilt is the true score's.
  est <- aipw(ps_right, out_wrong, estimand = "ato")$estimates
  expect_lt(
    abs(est$estimate[[3]] - overlap_mean(dat$e)),
    4 * est$std.err[[3]]
  )

  # With only the outcome model right, the residual means vanish and what is
  # left is the true effect averaged over the tilt of the misspecified score:
  # the overlap population the fitted model defines, not the true one.
  e_wrong <- unname(stats::fitted(ps_wrong))
  est <- aipw(ps_wrong, out_right, estimand = "ato")$estimates
  expect_lt(
    abs(est$estimate[[3]] - overlap_mean(e_wrong)),
    4 * est$std.err[[3]]
  )
})
