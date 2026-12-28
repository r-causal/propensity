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

# Evaluate `expr`, keeping the warnings it raises and the error it refuses
# with, if any.
aipw_scale_attempt <- function(expr) {
  seen <- new.env(parent = emptyenv())
  seen$warnings <- list()
  out <- tryCatch(
    withCallingHandlers(
      expr,
      warning = function(cnd) {
        seen$warnings <- c(seen$warnings, list(cnd))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(cnd) cnd
  )
  list(out = out, warnings = seen$warnings)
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

test_that("aipw() follows an outcome multiplied far past 1e9, or says it cannot", {
  # The att and atu fix the focal arm's weighted residual mean at zero, a
  # parameter whose equation adds it to residuals on the outcome's scale.
  # Each fit either scales with the outcome or says that its standard errors
  # are not to be read.
  skip_on_cran()
  fx <- aipw_scale_fixture()
  for (estimand in c("att", "atu")) {
    small <- aipw(fx$ps_mod, fx$small, estimand = estimand)$estimates
    for (multiplier in c(1e10, 1e11, 1e12)) {
      label <- paste(estimand, "outcome times", multiplier)
      dat <- fx$dat
      dat$y_big <- dat$y * multiplier
      attempt <- aipw_scale_attempt(
        aipw(
          fx$ps_mod,
          lm(y_big ~ z * (x1 + x2), data = dat),
          estimand = estimand
        )
      )
      big <- attempt$out
      warnings <- attempt$warnings
      if (inherits(big, "error")) {
        expect_s3_class(big, "propensity_error")
        next
      }
      for (cnd in warnings) {
        expect_s3_class(cnd, "propensity_warning")
      }
      said <- vapply(
        warnings,
        function(cnd) {
          inherits(cnd, "propensity_ipw_solver_warning") ||
            inherits(cnd, "propensity_ipw_degenerate_se_warning")
        },
        logical(1)
      )
      if (any(said)) {
        next
      }
      gap <- function(big, small) {
        max(abs(big / multiplier - small) / abs(small))
      }
      expect_lt(
        gap(big$estimates$estimate, small$estimate),
        1e-6,
        label = label
      )
      expect_lt(gap(big$estimates$std.err, small$std.err), 1e-6, label = label)
    }
  }
})

test_that("a small standard error that is resolved is not read as collapsed", {
  # An outcome in units of 1e-12 gives standard errors near 1e-13. They are
  # small, but the steps resolve them, and they are of the same size as the
  # estimates beside them. They are reported as computed, with no warning
  # that they carry no information.
  dat <- aipw_sim_data()
  ps_mod <- glm(z ~ x1 + x2, family = binomial(), data = dat)
  reference <- aipw(ps_mod, lm(y ~ z * (x1 + x2), data = dat))
  dat$y_tiny <- dat$y * 1e-12
  tiny <- expect_no_warning(
    aipw(ps_mod, lm(y_tiny ~ z * (x1 + x2), data = dat))
  )
  expect_true(all(tiny$estimates$std.err > 0))
  expect_lt(
    max(abs(tiny$estimates$std.err / 1e-12 / reference$estimates$std.err - 1)),
    1e-6
  )

  ipw_reference <- withr::with_options(
    list(propensity.quiet = TRUE),
    {
      dat$w <- wt_ate(ps_mod)
      ipw(ps_mod, lm(y ~ z, data = dat, weights = w))
    }
  )
  ipw_tiny <- withr::with_options(
    list(propensity.quiet = TRUE),
    expect_no_warning(ipw(ps_mod, lm(y_tiny ~ z, data = dat, weights = w)))
  )
  expect_true(all(ipw_tiny$estimates$std.err > 0))
  expect_lt(
    max(abs(
      ipw_tiny$estimates$std.err / 1e-12 / ipw_reference$estimates$std.err - 1
    )),
    1e-6
  )
})

test_that("a standard error the degenerate report names is kept where the steps resolve it", {
  # An outcome shifted far from zero reports standard errors below what the
  # degenerate report reads as informative beside estimates near the shift.
  # The steps still resolve them, so they are reported as computed rather
  # than as zero, and they keep the values of the unshifted fit.
  dat <- aipw_sim_data()
  ps_mod <- glm(z ~ x1 + x2, family = binomial(), data = dat)
  reference <- aipw(ps_mod, lm(y ~ z * (x1 + x2), data = dat))$estimates
  named <- 0
  for (shift in c(1e9, 1e10, 1e11)) {
    label <- paste("outcome shifted by", shift)
    dat$y_far <- dat$y + shift
    attempt <- aipw_scale_attempt(
      aipw(ps_mod, lm(y_far ~ z * (x1 + x2), data = dat))
    )
    if (inherits(attempt$out, "error")) {
      expect_s3_class(attempt$out, "propensity_error")
      next
    }
    for (cnd in attempt$warnings) {
      expect_s3_class(cnd, "propensity_warning")
    }
    raised <- function(class) {
      any(vapply(attempt$warnings, inherits, logical(1), class))
    }
    if (
      raised("propensity_ipw_solver_warning") ||
        !raised("propensity_ipw_degenerate_se_warning")
    ) {
      next
    }
    named <- named + 1
    std.err <- attempt$out$estimates$std.err
    expect_true(all(std.err > 0), label = label)
    expect_lt(max(abs(std.err / reference$std.err - 1)), 1e-4, label = label)
  }
  expect_gt(named, 0)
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

# A covariate far from zero beside its spread puts its coefficient and the
# intercept beside it in near cancellation, in both models. The estimates
# table is resolved on its own, and the coefficients behind it are compared at
# the steps it settled on.
aipw_shifted_covariate_fixture <- function(shift) {
  withr::with_seed(2026, {
    n <- 400
    x1 <- stats::rnorm(n)
    x2 <- stats::rbinom(n, 1, 0.4)
    z <- stats::rbinom(n, 1, stats::plogis(-0.3 + 0.7 * x1 - 0.5 * x2))
    y <- 1 + 2 * z + 0.8 * x1 + 0.5 * x2 + 0.5 * z * x1 + stats::rnorm(n)
  })
  dat <- data.frame(x1 = x1 + shift, x2 = x2, z = z, y = y)
  list(
    ps_mod = glm(z ~ x1 + x2, family = binomial(), data = dat),
    out_mod = lm(y ~ z * (x1 + x2), data = dat)
  )
}

# The standard errors of a model's coefficients as `vcov()` reports them.
aipw_component_se <- function(model, terms) {
  sqrt(diag(stats::vcov(model)))[terms]
}

test_that("aipw() reports a coefficient's standard error only where it is resolved", {
  skip_on_cran()
  centered <- aipw_shifted_covariate_fixture(0)
  reference <- aipw(centered$ps_mod, centered$out_mod)
  shifted <- aipw_shifted_covariate_fixture(1e5)

  attempt <- aipw_scale_attempt(aipw(shifted$ps_mod, shifted$out_mod))
  res <- attempt$out
  warnings <- attempt$warnings
  for (cnd in warnings) {
    expect_s3_class(cnd, "propensity_aipw_component_se_warning")
  }
  message <- paste(vapply(warnings, conditionMessage, ""), collapse = "\n")

  # Shifting a covariate moves the intercepts, and the exposure's coefficient
  # beside its interaction with that covariate, and leaves the rest of each
  # model's coefficients as they were. A standard error that is reported is
  # compared with the unshifted one at the agreement of about half a percent
  # that the step sizes behind the estimates table are held to.
  blocks <- list(
    wt_mod = list(model = "wt_mod", terms = c("x1", "x2")),
    outcome_mod = list(
      model = "outcome_mod",
      terms = c("x1", "x2", "z:x1", "z:x2")
    )
  )
  for (block in blocks) {
    got <- aipw_component_se(res[[block$model]], block$terms)
    want <- aipw_component_se(reference[[block$model]], block$terms)
    for (term in block$terms) {
      label <- paste(block$model, term)
      if (is.na(got[[term]])) {
        expect_match(message, block$model, fixed = TRUE, label = label)
        expect_match(message, paste0('"', term, '"'), fixed = TRUE)
      } else {
        expect_lt(abs(got[[term]] / want[[term]] - 1), 5e-3, label = label)
      }
    }
  }

  # The conditional reading reports what `vcov()` does.
  conditional <- tidy(as_conditional(res))
  expect_identical(
    is.na(conditional$std.error),
    unname(is.na(diag(stats::vcov(res$outcome_mod))))
  )

  expect_lt(
    max(abs(res$estimates$std.err / reference$estimates$std.err - 1)),
    5e-3
  )

  # This fit was solved at several step sizes, so the warning says what they
  # were checked against.
  expect_match(message, "two neighboring step sizes agree", fixed = TRUE)

  # Each model's covariance is symmetric, as a sandwich is, at either shift.
  for (fit in list(reference, res)) {
    for (model in c("wt_mod", "outcome_mod")) {
      v <- stats::vcov(fit[[model]])
      expect_identical(v, t(v), label = model)
    }
  }
})
