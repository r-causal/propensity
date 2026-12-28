# The augmented estimator at the scale of its outcome. Multiplying the outcome
# by a constant multiplies every mean, every difference, and every standard
# error by that constant, and leaves the propensity score model as it was, so
# an outcome in units of 1e9 is the same analysis as one in units of 1.

aipw_scale_fixture <- function() {
  dat <- aipw_sim_data()
  dat$y_big <- dat$y * 1e9
  list(
    dat = dat,
    ps_mod = glm(z ~ x1 + x2, family = binomial(), data = dat),
    small = lm(y ~ z * (x1 + x2), data = dat),
    big = lm(y_big ~ z * (x1 + x2), data = dat)
  )
}

# The largest relative distance between `big / 1e9` and `small`.
aipw_scale_gap <- function(big, small) {
  max(abs(big / 1e9 - small) / abs(small))
}

test_that("aipw() scales with the outcome for every estimand", {
  skip_on_cran()
  fx <- aipw_scale_fixture()

  for (estimand in c("ate", "att", "atu", "ato", "atm", "entropy")) {
    small <- aipw(fx$ps_mod, fx$small, estimand = estimand)
    expect_no_warning(
      big <- aipw(fx$ps_mod, fx$big, estimand = estimand)
    )

    marginal <- list(small = small$estimates, big = big$estimates)
    expect_lt(
      aipw_scale_gap(marginal$big$estimate, marginal$small$estimate),
      1e-6,
      label = paste(estimand, "estimates")
    )
    expect_lt(
      aipw_scale_gap(marginal$big$std.err, marginal$small$std.err),
      1e-6,
      label = paste(estimand, "standard errors")
    )

    # The conditional reading reports the outcome model's coefficients, which
    # scale the same way.
    conditional <- list(
      small = tidy(as_conditional(small)),
      big = tidy(as_conditional(big))
    )
    expect_lt(
      aipw_scale_gap(conditional$big$estimate, conditional$small$estimate),
      1e-6,
      label = paste(estimand, "conditional estimates")
    )
    expect_lt(
      aipw_scale_gap(conditional$big$std.error, conditional$small$std.error),
      1e-6,
      label = paste(estimand, "conditional standard errors")
    )
  }
})

test_that("aipw() scales with the outcome on a trimmed sample", {
  fx <- aipw_scale_fixture()
  trimmed <- ps_trim(fitted(fx$ps_mod), lower = 0.2, upper = 0.8)
  kept <- fx$dat[!is_unit_trimmed(trimmed), ]
  ps_kept <- glm(z ~ x1 + x2, family = binomial(), data = kept)

  small <- aipw(ps_kept, lm(y ~ z * (x1 + x2), data = kept))
  expect_no_warning(
    big <- aipw(ps_kept, lm(y_big ~ z * (x1 + x2), data = kept))
  )
  expect_lt(
    aipw_scale_gap(big$estimates$estimate, small$estimates$estimate),
    1e-6
  )
  expect_lt(
    aipw_scale_gap(big$estimates$std.err, small$estimates$std.err),
    1e-6
  )
})

test_that("trimmed and truncated scores are refused in their own terms at any scale", {
  withr::local_options(propensity.quiet = TRUE)
  fx <- aipw_scale_fixture()
  trimmed <- ps_trim(fitted(fx$ps_mod), lower = 0.2, upper = 0.8)
  refit <- ps_refit(trimmed, model = fx$ps_mod)
  truncated <- ps_trunc(fitted(fx$ps_mod), lower = 0.1, upper = 0.9)

  for (scores in list(refit, truncated)) {
    expect_error(aipw(scores, fx$big), class = "propensity_method_error")
  }
})
