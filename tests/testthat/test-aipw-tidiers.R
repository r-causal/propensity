# The tidiers, the pooling, and the printing of an aipw() result. The result
# has the class `c("aipw", "ipw")`, so every method an ipw() result answers to
# reaches it. Those methods were written for an outcome model fit with the
# propensity score weights, and these tests pin what each one reports for an
# outcome model fit without them.

aipw_tidiers_fixture <- function() {
  dat <- aipw_sim_data()
  list(
    dat = dat,
    ps_mod = glm(z ~ x1 + I(x1^2) + x2 + x3, family = binomial(), data = dat),
    out_lin = lm(y ~ z * (x1 + x2), data = dat),
    out_bin = glm(yb ~ z + x1 + x2 + x3, family = binomial(), data = dat)
  )
}

# The negative-risk sample of the undefined-ratio tests, whose unexposed risk
# is below 0, so both ratios are reported as missing.
aipw_tidiers_na_fit <- function(dat = NULL) {
  if (is.null(dat)) {
    dat <- aipw_tidiers_na_data()
  }
  ps_mod <- glm(z ~ x, family = binomial(), data = dat)
  out_mod <- glm(yb ~ z + x, family = binomial(), data = dat)
  suppressWarnings(
    aipw(ps_mod, out_mod),
    classes = "propensity_aipw_contrast_warning"
  )
}

aipw_tidiers_na_data <- function() {
  withr::with_seed(13, {
    n <- 150
    x <- stats::rnorm(n)
    z <- stats::rbinom(n, 1, stats::plogis(1.5 * x))
    yb <- stats::rbinom(
      n,
      1,
      ifelse(z == 1, stats::plogis(-2 + 2 * x), 0.03)
    )
    data.frame(x = x, z = z, yb = yb)
  })
}

# ---- tidy() and glance() -------------------------------------------------------

test_that("tidy() reports the augmented estimates in the ipw() columns", {
  fx <- aipw_tidiers_fixture()
  res <- aipw(fx$ps_mod, fx$out_bin, estimand = "att")
  est <- res$estimates

  tidied <- tidy(res)
  expect_s3_class(tidied, "tbl_df")
  expect_named(
    tidied,
    c("term", "contrast", "estimate", "std.error", "statistic", "p.value")
  )
  expect_identical(tidied$term, c("mean", "mean", "rd", "log(rr)", "log(or)"))
  expect_identical(tidied$contrast, c("0", "1", rep("1 vs 0", 3)))
  expect_equal(tidied$estimate, est$estimate)
  expect_equal(tidied$std.error, est$std.err)

  # An interval at another level is rebuilt from the estimate and its standard
  # error, and the ratio rows alone are exponentiated.
  wide <- tidy(res, conf.int = TRUE, conf.level = 0.9, exponentiate = TRUE)
  q <- stats::qnorm(0.95)
  log_scale <- c(FALSE, FALSE, FALSE, TRUE, TRUE)
  expect_identical(wide$term, c("mean", "mean", "rd", "rr", "or"))
  expect_equal(
    wide$conf.low,
    ifelse(
      log_scale,
      exp(est$estimate - q * est$std.err),
      est$estimate - q * est$std.err
    )
  )
  expect_equal(
    wide$estimate,
    ifelse(log_scale, exp(est$estimate), est$estimate)
  )
  expect_equal(wide$std.error, est$std.err)
})

test_that("the conditional reading of tidy() is the unweighted outcome model's", {
  fx <- aipw_tidiers_fixture()
  res <- aipw(fx$ps_mod, fx$out_bin)

  tidied <- tidy(res, effects = "conditional", conf.int = TRUE)
  expect_named(
    tidied,
    c(
      "term",
      "estimate",
      "std.error",
      "statistic",
      "p.value",
      "conf.low",
      "conf.high"
    )
  )
  expect_identical(tidied$term, names(stats::coef(fx$out_bin)))
  expect_equal(tidied$estimate, unname(stats::coef(fx$out_bin)))
  expect_equal(
    tidied$std.error,
    unname(sqrt(diag(stats::vcov(res$outcome_mod))))
  )

  # A logit link puts every coefficient on the log odds scale.
  expd <- tidy(res, effects = "conditional", exponentiate = TRUE)
  expect_equal(expd$estimate, unname(exp(stats::coef(fx$out_bin))))
  expect_equal(expd$std.error, tidied$std.error)

  # An identity link puts none of them on a scale an exponential undoes.
  lin <- aipw(fx$ps_mod, fx$out_lin)
  expect_error(
    tidy(lin, effects = "conditional", exponentiate = TRUE),
    class = "propensity_exponentiate_error"
  )
})

test_that("glance() reports the fit's counts and no weight summary", {
  fx <- aipw_tidiers_fixture()

  for (estimand in c("ate", "att", "ato")) {
    res <- aipw(fx$ps_mod, fx$out_bin, estimand = estimand)
    glanced <- glance(res)

    expect_s3_class(glanced, "tbl_df")
    expect_named(glanced, c("estimand", "nobs", "df.residual"))
    expect_identical(nrow(glanced), 1L)
    expect_identical(glanced$estimand, estimand)
    expect_identical(glanced$nobs, nrow(fx$dat))
    expect_identical(glanced$df.residual, stats::df.residual(res))

    # Every unit enters the augmented system, so its residual degrees of
    # freedom are the sample less its parameters: both models' coefficients,
    # the two standardized means and the two residual means, the two augmented
    # means, and the three contrasts.
    n_par <- length(stats::coef(fx$ps_mod)) +
      length(stats::coef(fx$out_bin)) +
      6L +
      3L
    expect_identical(glanced$df.residual, nrow(fx$dat) - n_par)
  }
})

# ---- augment() -----------------------------------------------------------------

# The columns of `augment()` against their definitions, for the estimands in
# `estimands`. The three on CRAN cover each form of the tilt: the constant, the
# focal arm's indicator, and a function of the score.
expect_aipw_augment_columns <- function(estimands) {
  fx <- aipw_tidiers_fixture()
  dat <- fx$dat
  e <- unname(stats::fitted(fx$ps_mod))
  m1 <- unname(stats::predict(
    fx$out_bin,
    newdata = transform(dat, z = 1),
    type = "response"
  ))
  m0 <- unname(stats::predict(
    fx$out_bin,
    newdata = transform(dat, z = 0),
    type = "response"
  ))

  for (estimand in estimands) {
    res <- aipw(fx$ps_mod, fx$out_bin, estimand = estimand)
    aug <- augment(res)
    arms <- aipw_arm_weights(e, dat$z, estimand)

    expect_s3_class(aug, "tbl_df")
    expect_named(
      aug,
      c(
        names(stats::model.frame(fx$out_bin)),
        ".propensity",
        ".tilt",
        ".weights",
        ".fitted_0",
        ".fitted_1",
        ".fitted",
        ".resid"
      )
    )
    expect_identical(nrow(aug), nrow(dat))
    expect_equal(aug$.propensity, e, tolerance = 1e-12, label = estimand)
    expect_equal(aug$.tilt, arms$h, tolerance = 1e-12, label = estimand)
    expect_equal(
      as.numeric(aug$.weights),
      arms$w1 + arms$w0,
      tolerance = 1e-12,
      label = estimand
    )
    expect_s3_class(aug$.weights, "psw")
    expect_identical(estimand(aug$.weights), estimand)
    expect_equal(aug$.fitted_1, m1, tolerance = 1e-12, label = estimand)
    expect_equal(aug$.fitted_0, m0, tolerance = 1e-12, label = estimand)
    expect_equal(aug$.fitted, unname(stats::fitted(fx$out_bin)))
    expect_equal(aug$.resid, dat$yb - unname(stats::fitted(fx$out_bin)))
  }
}

test_that("augment() reports the scores, the weights, and both predictions", {
  expect_aipw_augment_columns(c("ate", "att", "ato"))
})

test_that("augment() reports the columns of the other estimands", {
  skip_on_cran()
  expect_aipw_augment_columns(c("atu", "atm", "entropy"))
})

# Each arm's mean is its prediction averaged over the tilt, plus its residuals
# averaged with the weights over the units observed in it. The factual
# prediction of such a unit is its prediction in its own arm.
expect_aipw_augment_means <- function(estimands) {
  fx <- aipw_tidiers_fixture()

  for (estimand in estimands) {
    res <- aipw(fx$ps_mod, fx$out_lin, estimand = estimand)
    aug <- augment(res)
    z <- aug$z

    mu1 <- stats::weighted.mean(aug$.fitted_1, aug$.tilt) +
      stats::weighted.mean(aug$.resid[z == 1], aug$.weights[z == 1])
    mu0 <- stats::weighted.mean(aug$.fitted_0, aug$.tilt) +
      stats::weighted.mean(aug$.resid[z == 0], aug$.weights[z == 0])

    means <- res$estimates$estimate[res$estimates$effect == "mean"]
    expect_equal(c(mu0, mu1), means, tolerance = 1e-8, label = estimand)
  }
}

test_that("the augmented columns rebuild the augmented means", {
  expect_aipw_augment_means(c("ate", "att", "ato"))
})

test_that("the augmented columns rebuild the other estimands' means", {
  skip_on_cran()
  expect_aipw_augment_means(c("atu", "atm", "entropy"))
})

test_that("augment() carries a supplied frame and its covariates", {
  fx <- aipw_tidiers_fixture()
  res <- aipw(fx$ps_mod, fx$out_lin)

  aug <- augment(res, data = fx$dat)
  expect_named(
    aug,
    c(
      names(fx$dat),
      ".propensity",
      ".tilt",
      ".weights",
      ".fitted_0",
      ".fitted_1",
      ".fitted",
      ".resid"
    )
  )
  expect_identical(aug$x3, fx$dat$x3)
  expect_equal(aug$.fitted, augment(res)$.fitted)

  # A frame without the outcome has no residual to report.
  aug_x <- augment(res, data = fx$dat[c("x1", "x3")])
  expect_false(".resid" %in% names(aug_x))
})

test_that("augment() refuses a frame it cannot carry the fit's columns on", {
  fx <- aipw_tidiers_fixture()
  res <- aipw(fx$ps_mod, fx$out_lin)

  expect_error(
    augment(res, data = fx$dat[-1, ]),
    class = "propensity_augment_data_error"
  )

  clashing <- fx$dat
  clashing$.tilt <- 1
  expect_error(
    augment(res, data = clashing),
    class = "propensity_augment_column_error"
  )
  expect_error(augment(res, newdata = fx$dat), class = "rlib_error_dots")
})

test_that("augment() refuses a supplied frame holding the rows in another order", {
  fx <- aipw_tidiers_fixture()
  res <- aipw(fx$ps_mod, fx$out_lin)
  shuffled <- fx$dat[withr::with_seed(3, sample(nrow(fx$dat))), ]

  expect_error(
    augment(res, data = shuffled),
    class = "propensity_augment_data_error"
  )
  expect_snapshot(augment(res, data = shuffled), error = TRUE)

  # The same outcome read back to within rounding is the same outcome.
  nudged <- fx$dat
  nudged$y <- nudged$y * (1 + 1e-14)
  expect_no_error(augment(res, data = nudged))

  # A frame without the outcome has nothing to compare.
  expect_no_error(augment(res, data = shuffled[c("x1", "x3")]))
})

test_that("weights() and model.frame() read the unweighted outcome model", {
  fx <- aipw_tidiers_fixture()

  res <- aipw(fx$ps_mod, fx$out_lin)
  expect_null(stats::weights(res))
  expect_named(stats::model.frame(res), c("y", "z", "x1", "x2"))
  expect_equal(
    as.list(stats::model.frame(res)),
    as.list(stats::model.frame(fx$out_lin)),
    ignore_attr = TRUE
  )

  # An outcome model fit with unit weights reports them, and its frame is read
  # without the column that records them.
  unit <- lm(y ~ z * (x1 + x2), data = fx$dat, weights = rep(1, nrow(fx$dat)))
  res_unit <- aipw(fx$ps_mod, unit)
  expect_identical(unname(stats::weights(res_unit)), rep(1, nrow(fx$dat)))
  expect_named(stats::model.frame(res_unit), c("y", "z", "x1", "x2"))
})

test_that("augment() names the predictions by the exposure's levels", {
  dat <- aipw_sim_data()
  dat$arm <- factor(ifelse(dat$z == 1, "treated", "control"))
  ps_mod <- glm(arm ~ x1 + x2, family = binomial(), data = dat)
  out_mod <- lm(y ~ arm + x1 + x2, data = dat)

  aug <- augment(aipw(ps_mod, out_mod))
  expect_true(all(c(".fitted_control", ".fitted_treated") %in% names(aug)))
  expect_equal(
    aug$.fitted_treated,
    unname(stats::predict(out_mod, newdata = transform(dat, arm = "treated")))
  )
})

test_that("augment() on an outcome model fit with unit weights drops them", {
  fx <- aipw_tidiers_fixture()
  out_mod <- lm(y ~ z * (x1 + x2), data = fx$dat, weights = rep(1, 400))
  res <- aipw(fx$ps_mod, out_mod)

  aug <- augment(res)
  expect_false("(weights)" %in% names(aug))
  expect_equal(aug$.fitted_1, augment(aipw(fx$ps_mod, fx$out_lin))$.fitted_1)
})

# ---- pooling -----------------------------------------------------------------

test_that("pool_ipw() combines aipw results by Rubin's rules", {
  skip_on_cran()
  skip_if_not_installed("mice", "3.18.0")
  dat <- aipw_sim_data()
  dat$x1[withr::with_seed(5, stats::rbinom(nrow(dat), 1, 0.15)) == 1] <- NA
  imp <- withr::with_preserve_seed(
    mice::mice(dat, m = 3, print = FALSE, seed = 1)
  )
  fits <- with(imp, {
    ps <- glm(z ~ x1 + x2, family = binomial())
    om <- glm(yb ~ z + x1 + x2, family = binomial())
    aipw(ps, om, estimand = "att")
  })

  pooled <- pool_ipw(fits)
  expect_s3_class(pooled, c("aipw_pooled", "ipw_pooled"))
  expect_identical(pooled$m, 3L)
  expect_identical(pooled$estimand, "att")

  estimates <- sapply(fits$analyses, function(f) f$estimates$estimate)
  variances <- sapply(fits$analyses, function(f) f$estimates$std.err^2)
  within <- rowMeans(variances)
  between <- apply(estimates, 1, stats::var)

  tidied <- tidy(pooled)
  expect_named(
    tidied,
    c(
      "term",
      "contrast",
      "estimate",
      "std.error",
      "statistic",
      "df",
      "p.value"
    )
  )
  expect_equal(tidied$estimate, rowMeans(estimates))
  expect_equal(tidied$std.error, sqrt(within + (1 + 1 / 3) * between))

  # mice reaches each result through tidy() and pools the same table.
  mice_pooled <- summary(mice::pool(fits))
  expect_equal(mice_pooled$estimate, tidied$estimate)
  expect_equal(mice_pooled$std.error, tidied$std.error)

  glanced <- glance(pooled)
  expect_named(glanced, c("estimand", "nobs", "m", "dfcom"))
  expect_identical(glanced$estimand, "att")
  expect_identical(glanced$m, 3L)
  expect_identical(
    glanced$dfcom,
    as.numeric(stats::df.residual(fits$analyses[[1]]))
  )

  conditional <- tidy(pooled, effects = "conditional")
  expect_identical(conditional$term, c("(Intercept)", "z", "x1", "x2"))
  expect_equal(
    conditional$estimate,
    unname(rowMeans(sapply(fits$analyses, function(f) {
      stats::coef(f$outcome_mod)
    })))
  )
})

# ---- an undefined ratio --------------------------------------------------------

test_that("an undefined ratio passes through tidy(), confint(), and glance()", {
  res <- aipw_tidiers_na_fit()
  ratio <- c(FALSE, FALSE, FALSE, TRUE, TRUE)

  tidied <- tidy(res, conf.int = TRUE, exponentiate = TRUE)
  expect_identical(tidied$term, c("mean", "mean", "rd", "rr", "or"))
  expect_identical(is.na(tidied$estimate), ratio)
  expect_identical(is.na(tidied$conf.low), ratio)
  expect_identical(is.na(tidied$p.value), ratio)

  ci <- stats::confint(res)
  expect_identical(unname(is.na(ci[, 1])), ratio)
  expect_identical(unname(is.na(ci[, 2])), ratio)

  expect_identical(nrow(glance(res)), 1L)
  expect_identical(nrow(augment(res)), 150L)
})

test_that("an undefined ratio pools to an undefined ratio", {
  dat <- aipw_tidiers_na_data()
  fits <- list(
    aipw_tidiers_na_fit(dat),
    aipw_tidiers_na_fit(dat[-1, ]),
    aipw_tidiers_na_fit(dat[-2, ])
  )
  ratio <- c(FALSE, FALSE, FALSE, TRUE, TRUE)

  pooled <- pool_ipw(fits)
  expect_s3_class(pooled, "aipw_pooled")
  tidied <- tidy(pooled, conf.int = TRUE)
  expect_identical(is.na(tidied$estimate), ratio)
  expect_identical(is.na(tidied$std.error), ratio)
  expect_identical(is.na(tidied$conf.low), ratio)
  expect_true(all(is.finite(tidied$df[!ratio])))
  expect_identical(unname(is.na(stats::confint(pooled)[, 1])), ratio)
})

# ---- printing ------------------------------------------------------------------

test_that("an aipw result prints in both readings", {
  fx <- aipw_tidiers_fixture()
  res <- aipw(fx$ps_mod, fx$out_bin, estimand = "ato")

  expect_snapshot(print(res))
  expect_snapshot(print(as_conditional(res)))
})

test_that("an aipw result with an undefined ratio prints its missing rows", {
  expect_snapshot(print(aipw_tidiers_na_fit()))
})
