skip_on_cran()
skip_if_not_installed("mgcv")

# Tests for `ipw()` with a propensity score model that has one random
# intercept and is fit by `mgcv::gam()`'s default criterion: GCV for a
# gaussian dose model and UBRE for a binomial model. The stack's parameter is
# the smoothing parameter of the random intercept. Each fitted route is
# compared with an independent stack of the same rows, and each fit with a
# smoothing parameter at either end of its range is held there or refused.

# The derivative of `f` at `x` by central differences with one Richardson
# step.
re_numeric_derivative <- function(f, x) {
  h <- 1e-3 * x
  diff_at <- function(step) (f(x + step) - f(x - step)) / (2 * step)
  (4 * diff_at(h / 2) - diff_at(h)) / 3
}

# ---- GCV ---------------------------------------------------------------------

test_that("the GCV row of the smoothing parameter is the score's derivative", {
  # The summed row of `lambda` is the derivative of the GCV score, `n RSS /
  # (n - tr A)^2`, times `(n - tr A)^3 / n^2`, at the profiled coefficients
  # and helpers.
  dat <- sim_re_clusters()
  X <- stats::model.matrix(~x, dat)
  group <- as.integer(dat$g)
  n <- nrow(dat)
  stats <- ipw_re_gaussian_stats(X, dat$dose, group)

  for (lambda in c(0.3, 2, 8)) {
    beta <- ipw_re_gaussian_gls(stats, 1, lambda)
    helpers <- ipw_re_gcv_helpers(stats, beta, lambda)
    rows <- ipw_re_gcv_rows(
      stats,
      beta,
      lambda,
      helpers$delta,
      helpers$rho,
      helpers$nu
    )
    summed <- unname(colSums(rows))

    numeric_row <- re_numeric_derivative(
      function(l) re_hand_gcv_score(l, dat$dose, X, group),
      lambda
    ) *
      (n - n * helpers$nu)^3 /
      n^2
    expect_equal(summed[[3]], numeric_row, tolerance = 1e-8)
    expect_lt(max(abs(summed[-3])), 1e-8)
  }
})

test_that("a default gaussian fit is stacked in its smoothing parameter", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat)
  expect_identical(ps_mod$method, "GCV")

  block <- ipw_continuous_model(ps_mod)$re
  expect_identical(block$criterion, "GCV")
  expect_true(is.na(block$held))
  expect_true(is.na(block$refusal))
  expect_lt(block$move, 1e-4)
  lambda <- re_hand_lambda(ps_mod)
  expect_equal(block$init[["re_sp"]], lambda, tolerance = 1e-12)
  expect_identical(
    names(block$init),
    c(
      "(Intercept)",
      "x",
      "re_sp",
      "delta_(Intercept)",
      "delta_x",
      "rss_per_unit",
      "edf_per_unit"
    )
  )

  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_no_warning(result <- re_ipw(ps_mod, outcome_mod))
  # The helpers are stacked but not reported.
  expect_identical(
    rownames(stats::vcov(result$wt_mod)),
    c("(Intercept)", "x", "re_sp", "sigma2_d")
  )
  hand <- re_hand_gcv_dose_fit(ps_mod, outcome_mod, dat)
  expect_re_default_matches_hand(result, hand)

  # The variance of the random intercept is `sigma2 / lambda`, with the
  # residual variance `rho / (1 - nu)`, which is the fit's scale.
  record <- result$random_intercept
  expect_identical(record$criterion, "GCV")
  expect_true(is.na(record$held))
  residual <- hand$rho / (1 - hand$nu)
  expect_equal(record$residual_variance, residual, tolerance = 1e-8)
  expect_equal(record$residual_variance, ps_mod$sig2, tolerance = 1e-6)
  expect_equal(record$variance, residual / hand$lambda, tolerance = 1e-8)
  expect_equal(record$variance_fit, ps_mod$sig2 / lambda, tolerance = 1e-8)

  # Its standard error is the delta method's over `(rho, nu, lambda)`.
  p <- 2
  position <- c(2 * p + 1, 2 * p + 2, 2 * p + 3)
  gradient <- c(
    1 / (hand$lambda * (1 - hand$nu)),
    hand$rho / (hand$lambda * (1 - hand$nu)^2),
    -residual / hand$lambda^2
  )
  V <- hand$vcov[position, position]
  expect_equal(
    record$std.error,
    sqrt(sum(gradient * (V %*% gradient))),
    tolerance = 1e-6
  )
})

test_that("a gaussian fit by bam() with GCV is stacked as gam()'s is", {
  dat <- sim_re_clusters()
  fit <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat)
  fast <- mgcv::bam(dose ~ x + s(g, bs = "re"), data = dat, method = "GCV.Cp")
  expect_identical(fast$method, "GCV")

  block <- ipw_continuous_model(fast)$re
  expect_identical(block$criterion, "GCV")
  expect_lt(block$move, 1e-4)

  outcome_mod <- re_outcome_model(fast, dat)
  result <- re_ipw(fast, outcome_mod)
  expect_re_default_matches_hand(
    result,
    re_hand_gcv_dose_fit(fit, outcome_mod, dat)
  )
})

test_that("a default gaussian fit is stacked at a root its row resolves", {
  # With large groups and a small smoothing parameter, rounding in the summed
  # row of the smoothing parameter keeps the Newton steps from getting smaller
  # than about 1e-9 of it once they reach the root. The root is still found,
  # and the fit is stacked there rather than held at the end where the
  # intercepts are not shrunk, with the standard errors of the hand-built
  # stack.
  dat <- sim_re_dose(14006, n_clusters = 20, sizes = 50, tau = 10)
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat)
  X <- stats::model.matrix(~x, dat)
  stats <- ipw_re_gaussian_stats(X, dat$dose, as.integer(dat$g))
  summed <- function(lambda) {
    beta <- ipw_re_gaussian_gls(stats, 1, lambda)
    helpers <- ipw_re_gcv_helpers(stats, beta, lambda)
    rows <- ipw_re_gcv_rows(
      stats,
      beta,
      lambda,
      helpers$delta,
      helpers$rho,
      helpers$nu
    )
    sum(rows[, 3])
  }
  root <- stats::uniroot(summed, c(1e-6, 100), tol = 1e-14)$root

  block <- ipw_continuous_model(ps_mod)$re
  expect_true(is.na(block$held))
  expect_true(is.na(block$refusal))
  expect_equal(block$root, root, tolerance = 1e-6)
  expect_lt(block$move, 0.01)

  # The dose varies far more between the groups than within them, so
  # stabilized normal weights have no finite variance, which the weights
  # report.
  expect_message(
    outcome_mod <- re_outcome_model(ps_mod, dat),
    class = "propensity_density_variance_message"
  )
  expect_no_warning(result <- re_ipw(ps_mod, outcome_mod))
  expect_true(is.na(result$random_intercept$held))
  hand <- re_hand_gcv_dose_fit(ps_mod, outcome_mod, dat)
  expect_re_default_matches_hand(result, hand, tolerance = 1e-5)
  expect_equal(
    sqrt(stats::vcov(result$wt_mod)[["re_sp", "re_sp"]]),
    hand$lambda_se,
    tolerance = 1e-3
  )
})

test_that("a default gaussian fit far from its root is stacked at the root", {
  # GCV is nearly flat in the smoothing parameter here, and mgcv stops at
  # about a quarter of the root. The summed row is the difference of large
  # terms, so its slope there is read with a step wide enough to rise above
  # their rounding, and the Newton steps reach the root.
  dat <- sim_re_dose(15013, n_clusters = 20, sizes = 500, tau = 10)
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat)
  X <- stats::model.matrix(~x, dat)
  stats <- ipw_re_gaussian_stats(X, dat$dose, as.integer(dat$g))
  summed <- function(lambda) {
    beta <- ipw_re_gaussian_gls(stats, 1, lambda)
    helpers <- ipw_re_gcv_helpers(stats, beta, lambda)
    rows <- ipw_re_gcv_rows(
      stats,
      beta,
      lambda,
      helpers$delta,
      helpers$rho,
      helpers$nu
    )
    sum(rows[, 3])
  }
  root <- stats::uniroot(summed, c(1e-6, 100), tol = 1e-14)$root
  expect_gt(root / ps_mod$sp[[1]], 2)

  block <- ipw_continuous_model(ps_mod)$re
  expect_true(is.na(block$held))
  expect_true(is.na(block$refusal))
  expect_equal(block$root, root, tolerance = 1e-6)
  expect_lt(block$move, 0.01)
})

test_that("a default gaussian fit solved directly has the standard errors of the hand-built stack", {
  # mgcv stops this fit at about a third of its root, and the solve in
  # balanced coordinates from the fit takes the smoothing parameter below
  # zero, so the system is solved directly. Its variance is then built again
  # in balanced coordinates at the root, with the columns of the bread for the
  # random intercept's block taken one parameter at a time.
  dat <- sim_re_dose(62024, n_clusters = 20, sizes = 500, tau = 10)
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat)
  expect_message(
    outcome_mod <- re_outcome_model(ps_mod, dat),
    class = "propensity_density_variance_message"
  )
  balanced <- ipw_solve_balanced
  seen <- new.env(parent = emptyenv())
  seen$kept <- logical(0)
  local_mocked_bindings(
    ipw_solve_balanced = function(...) {
      out <- balanced(...)
      seen$kept <- c(seen$kept, !is.null(out))
      out
    }
  )
  expect_no_warning(result <- re_ipw(ps_mod, outcome_mod))
  expect_false(seen$kept[[1]])
  expect_true(is.na(result$random_intercept$held))

  hand <- re_hand_gcv_dose_fit(ps_mod, outcome_mod, dat)
  expect_re_default_matches_hand(result, hand, tolerance = 1e-5)
  expect_equal(
    sqrt(stats::vcov(result$wt_mod)[["re_sp", "re_sp"]]),
    hand$lambda_se,
    tolerance = 1e-3
  )
  p <- 2
  position <- c(2 * p + 1, 2 * p + 2, 2 * p + 3)
  residual <- hand$rho / (1 - hand$nu)
  gradient <- c(
    1 / (hand$lambda * (1 - hand$nu)),
    hand$rho / (hand$lambda * (1 - hand$nu)^2),
    -residual / hand$lambda^2
  )
  V <- hand$vcov[position, position]
  expect_equal(
    result$random_intercept$std.error,
    sqrt(sum(gradient * (V %*% gradient))),
    tolerance = 1e-3
  )
})

test_that("a default gaussian fit has a slope standard error that does not depend on where the dose is centered", {
  # With the dose far from zero beside its residual SD, a step in the
  # intercept that is a fixed fraction of it moves the mean dose of every unit
  # by most of a residual SD. The weights are exponential in that mean, so the
  # difference across such a step does not measure the derivative of the
  # outcome rows. The step of each shared coefficient is bounded by its move
  # of the linear predictor in residual SDs. Away from zero the rest of the
  # stack agrees with itself only to a few thousandths, so the tolerance is a
  # hundredth; the unbounded step is off by about five hundredths.
  dat <- sim_re_clusters()
  shifted <- dat
  shifted$dose <- shifted$dose + 2000
  estimates <- lapply(list(dat, shifted), function(d) {
    ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = d)
    re_ipw(ps_mod, re_outcome_model(ps_mod, d))$estimates
  })
  expect_equal(
    estimates[[2]]$estimate[[1]],
    estimates[[1]]$estimate[[1]],
    tolerance = 1e-6
  )
  expect_equal(
    estimates[[2]]$std.err[[1]],
    estimates[[1]]$std.err[[1]],
    tolerance = 1e-2
  )
})

test_that("a default gaussian fit has a slope standard error that does not depend on the units of the dose", {
  # In thousands of its units, the dose has a residual SD near 0.001, and a
  # step in a shared coefficient of a thousandth of the unit change in the
  # linear predictor moves the mean dose by about a residual SD.
  dat <- sim_re_dose(3304, n_clusters = 20, sizes = 12, tau = 0.6)
  scaled <- dat
  scaled$dose <- scaled$dose * 0.001
  estimates <- lapply(list(dat, scaled), function(d) {
    ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = d)
    re_ipw(ps_mod, re_outcome_model(ps_mod, d))$estimates
  })
  expect_equal(
    estimates[[2]]$estimate[[1]] * 0.001,
    estimates[[1]]$estimate[[1]],
    tolerance = 1e-6
  )
  expect_equal(
    estimates[[2]]$std.err[[1]] * 0.001,
    estimates[[1]]$std.err[[1]],
    tolerance = 1e-3
  )
})

test_that("a default gaussian fit with a rare indicator has a slope standard error that does not depend on the units of the dose", {
  # Five of 2000 units have the indicator, so its column's root mean square
  # is near 0.05 and its largest value is 1. A step bounded by a tenth of a
  # residual SD at the root mean square moves the mean dose of those five
  # units by about two residual SDs, so the step of each shared coefficient
  # is bounded by its move of the linear predictor at the column's largest
  # value.
  dat <- withr::with_seed(15, {
    g <- factor(rep(seq_len(40), each = 50))
    n <- length(g)
    u <- stats::rnorm(40)
    x <- stats::rnorm(n)
    r <- stats::rbinom(n, 1, 0.003)
    dose <- 1 + 0.3 * x + 0.8 * r + 0.6 * u[g] + stats::rnorm(n)
    y <- 1 + 0.3 * dose + 0.3 * x + 0.5 * r + u[g] + stats::rnorm(n)
    data.frame(g, x, r, dose, y)
  })
  scaled <- dat
  scaled$dose <- scaled$dose * 0.001
  estimates <- lapply(list(dat, scaled), function(d) {
    ps_mod <- mgcv::gam(dose ~ x + r + s(g, bs = "re"), data = d)
    re_ipw(ps_mod, re_outcome_model(ps_mod, d))$estimates
  })
  expect_equal(
    estimates[[2]]$estimate[[1]] * 0.001,
    estimates[[1]]$estimate[[1]],
    tolerance = 1e-6
  )
  expect_equal(
    estimates[[2]]$std.err[[1]] * 0.001,
    estimates[[1]]$std.err[[1]],
    tolerance = 1e-3
  )
})

test_that("a large gaussian smoothing parameter is held at the boundary", {
  # With no group effect in the dose, the GCV estimate of the smoothing
  # parameter is near 1e11, where the fit is the model without the random
  # intercept.
  dat <- sim_re_dose(1, n_clusters = 20, sizes = 12, tau = 0)
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat)
  expect_gt(re_hand_lambda(ps_mod), 1e8)
  block <- ipw_continuous_model(ps_mod)$re
  expect_identical(block$held, "boundary")
  expect_identical(block$end, "zero")

  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_warning(
    result <- re_ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_boundary_warning"
  )
  record <- result$random_intercept
  expect_identical(record$held, "boundary")
  expect_identical(record$variance, record$variance_fit)
  expect_true(is.na(record$std.error))
  expect_identical(
    rownames(stats::vcov(result$wt_mod)),
    c("(Intercept)", "x", "sigma2_d")
  )
  expect_re_default_matches_hand(
    result,
    re_hand_dose_fit(ps_mod, outcome_mod, dat, "held")
  )
})

test_that("a gaussian smoothing parameter near zero is held unshrunk", {
  dat <- sim_re_clusters()
  ps_mod <- re_pushed_gam(dose ~ x + s(g, bs = "re"), dat, sp = 1e-4)
  block <- ipw_continuous_model(ps_mod)$re
  expect_identical(block$held, "boundary")
  expect_identical(block$end, "unshrunk")
  expect_lt(block$move, 0.01)

  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_warning(
    result <- re_ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_boundary_warning"
  )
  expect_snapshot(invisible(re_ipw(ps_mod, outcome_mod)))
  record <- result$random_intercept
  expect_identical(record$held, "boundary")
  expect_true(is.na(record$std.error))
  expect_re_default_matches_hand(
    result,
    re_hand_dose_fit(ps_mod, outcome_mod, dat, "held")
  )
})

test_that("a gaussian fit away from the optimum of GCV is refused", {
  dat <- sim_re_clusters()
  ps_mod <- re_pushed_gam(dose ~ x + s(g, bs = "re"), dat, sp = 1e-3)
  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_error(
    re_ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_score_error"
  )
})

test_that("a gaussian default fit with a known scale is refused", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, scale = 1)
  expect_identical(ps_mod$method, "UBRE")
  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_method_error"
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(ps_mod, outcome_mod))
})

# ---- UBRE --------------------------------------------------------------------

test_that("the UBRE row of the smoothing parameter is the score's derivative", {
  # The summed row of `lambda` is `n / 2` times the derivative of the UBRE
  # score, `dev / n + 2 tr A / n - 1`, along the joint mode.
  dat <- sim_re_clusters()
  X <- stats::model.matrix(~x, dat)
  group <- as.integer(dat$g)
  n <- nrow(dat)
  stats <- ipw_re_binary_stats(X, dat$z, group)

  for (lambda in c(0.3, 1.5, 6)) {
    mode <- re_hand_joint_mode(lambda, X, dat$z, group)
    delta <- ipw_re_ubre_delta(stats, mode$beta, lambda, mode$b)
    rows <- ipw_re_ubre_rows(stats, mode$beta, lambda, delta, mode$b)$rows
    summed <- unname(colSums(rows))

    numeric_row <- re_numeric_derivative(
      function(l) re_hand_ubre_score(l, X, dat$z, group),
      lambda
    ) *
      n /
      2
    expect_equal(summed[[3]], numeric_row, tolerance = 1e-8)
    expect_lt(max(abs(summed[-3])), 1e-8)

    hand <- re_hand_ubre_rows(mode$beta, lambda, delta, mode$b, X, dat$z, group)
    expect_equal(unname(colSums(hand)), summed, tolerance = 1e-8)
  }
})

test_that("a default binomial fit is stacked in its smoothing parameter", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(z ~ x + s(g, bs = "re"), data = dat, family = binomial())
  expect_identical(ps_mod$method, "UBRE")

  block <- ipw_binary_gam_model(ps_mod)$re
  expect_identical(block$criterion, "UBRE")
  expect_true(is.na(block$held))
  expect_true(is.na(block$refusal))
  expect_lt(block$move, 1e-4)
  lambda <- re_hand_lambda(ps_mod)
  expect_equal(block$init[["re_sp"]], lambda, tolerance = 1e-12)
  expect_identical(
    names(block$init),
    c("(Intercept)", "x", "re_sp", "delta_(Intercept)", "delta_x")
  )

  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_no_warning(result <- re_ipw(ps_mod, outcome_mod))
  expect_identical(
    rownames(stats::vcov(result$wt_mod)),
    c("(Intercept)", "x", "re_sp")
  )
  hand <- re_hand_ubre_binary_fit(ps_mod, outcome_mod, dat)
  effect <- re_effect_row(result)
  expect_equal(effect$estimate, hand$effect, tolerance = 1e-6)
  expect_equal(effect$std.err, hand$effect_se, tolerance = 1e-6)

  # The variance of the random intercept is `1 / lambda`.
  record <- result$random_intercept
  expect_identical(record$criterion, "UBRE")
  expect_equal(record$variance, 1 / hand$lambda, tolerance = 1e-8)
  expect_equal(record$variance_fit, 1 / lambda, tolerance = 1e-8)
  expect_equal(
    record$std.error,
    hand$lambda_se / hand$lambda^2,
    tolerance = 1e-6
  )
})

test_that("a default binomial fit has standard errors that do not depend on where its covariate is centered", {
  # Each pair compares a fit with its covariate shifted far from zero beside
  # its spread with the unshifted fit. For the shifted fit of the first pair,
  # the first solve in balanced coordinates is reported as failed, so the
  # system is solved directly and its variance built again in balanced
  # coordinates at the root, with the columns of the bread for the random
  # intercept's block taken one parameter at a time. In the second pair the
  # covariate's coefficient is near 7, and a step of a thousandth of it moves
  # the linear predictor by about two and a half units at the shifted
  # covariate, which the weights do not take, so the step of each shared
  # coefficient is bounded by its move of the linear predictor.
  fit <- function(d) {
    ps_mod <- mgcv::gam(z ~ x + s(g, bs = "re"), data = d, family = binomial())
    re_ipw(ps_mod, re_outcome_model(ps_mod, d))
  }
  fit_solved_directly <- function(d) {
    balanced <- ipw_solve_balanced
    seen <- new.env(parent = emptyenv())
    seen$calls <- 0L
    local_mocked_bindings(
      ipw_solve_balanced = function(...) {
        seen$calls <- seen$calls + 1L
        if (seen$calls == 1L) NULL else balanced(...)
      }
    )
    result <- fit(d)
    expect_identical(seen$calls, 2L)
    result
  }
  expect_same_fit <- function(slope, shift, fit_shifted) {
    dat <- sim_re_binary(4242, sizes = 30, tau = 1, slope = slope)
    shifted <- dat
    shifted$x <- shifted$x + shift
    results <- list(fit(dat), fit_shifted(shifted))
    effects <- lapply(results, re_effect_row)
    expect_equal(effects[[2]]$estimate, effects[[1]]$estimate, tolerance = 1e-6)
    expect_equal(effects[[2]]$std.err, effects[[1]]$std.err, tolerance = 1e-4)
    ps_se <- lapply(results, function(result) {
      sqrt(diag(stats::vcov(result$wt_mod)))[c("x", "re_sp")]
    })
    expect_equal(ps_se[[2]][["x"]], ps_se[[1]][["x"]], tolerance = 1e-4)
    expect_equal(ps_se[[2]][["re_sp"]], ps_se[[1]][["re_sp"]], tolerance = 1e-4)
  }

  expect_same_fit(0.6, 300, fit_solved_directly)
  expect_same_fit(8, 350, fit)
})

test_that("a large binomial smoothing parameter is held at the boundary", {
  dat <- sim_re_binary(3, tau = 0)
  ps_mod <- mgcv::gam(z ~ x + s(g, bs = "re"), data = dat, family = binomial())
  expect_gt(re_hand_lambda(ps_mod), 1e4)
  block <- ipw_binary_gam_model(ps_mod)$re
  expect_identical(block$held, "boundary")
  expect_identical(block$end, "zero")

  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_warning(
    result <- re_ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_boundary_warning"
  )
  record <- result$random_intercept
  expect_identical(record$held, "boundary")
  expect_identical(record$variance, record$variance_fit)
  expect_true(is.na(record$std.error))
  expect_identical(rownames(stats::vcov(result$wt_mod)), c("(Intercept)", "x"))
  hand <- re_hand_binary_fit(ps_mod, outcome_mod, dat, "held")
  effect <- re_effect_row(result)
  expect_equal(effect$estimate, hand$effect, tolerance = 1e-6)
  expect_equal(effect$std.err, hand$effect_se, tolerance = 1e-6)
})

test_that("a binomial smoothing parameter near zero is held unshrunk", {
  # Every group of these data has both exposures. Below about 1e-5 the summed
  # row of the smoothing parameter is flat to within its rounding, so no root
  # is found from there.
  dat <- sim_re_binary(7, sizes = 30)
  expect_true(all(tapply(dat$z, dat$g, function(z) length(unique(z)) == 2)))
  ps_mod <- re_pushed_gam(
    z ~ x + s(g, bs = "re"),
    dat,
    sp = 1e-6,
    family = binomial()
  )
  block <- ipw_binary_gam_model(ps_mod)$re
  expect_identical(block$held, "boundary")
  expect_identical(block$end, "unshrunk")
  expect_lt(block$move, 0.01)

  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_warning(
    result <- re_ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_boundary_warning"
  )
  expect_snapshot(invisible(re_ipw(ps_mod, outcome_mod)))
  record <- result$random_intercept
  expect_identical(record$held, "boundary")
  expect_true(is.na(record$std.error))
  hand <- re_hand_binary_fit(ps_mod, outcome_mod, dat, "held")
  effect <- re_effect_row(result)
  expect_equal(effect$estimate, hand$effect, tolerance = 1e-6)
  expect_equal(effect$std.err, hand$effect_se, tolerance = 1e-6)
})

test_that("a binomial smoothing parameter where its row is lost in rounding is given no root", {
  # Very close to zero, the summed row of a binomial fit is computed with a
  # variance so large that its rounding swamps it and changes sign at random.
  # Such a sign change is not taken for a root, so the fit is held at the end
  # where its intercepts are not shrunk.
  dat <- sim_re_binary(7, sizes = 30)
  for (sp in c(1e-9, 1e-11)) {
    ps_mod <- re_pushed_gam(
      z ~ x + s(g, bs = "re"),
      dat,
      sp = sp,
      family = binomial()
    )
    block <- ipw_binary_gam_model(ps_mod)$re
    expect_identical(block$held, "boundary")
    expect_identical(block$end, "unshrunk")
  }
})

test_that("a binomial smoothing parameter near zero with a cluster of one exposure is refused", {
  # At this smoothing parameter the slope of the summed row is lost in its
  # rounding, so no positive root is found, and the fit is read at the end
  # where its intercepts are not shrunk.
  dat <- sim_re_binary(7, sizes = 30)
  dat$z[dat$g %in% c("3", "8")] <- 1
  ps_mod <- re_pushed_gam(
    z ~ x + s(g, bs = "re"),
    dat,
    sp = 1e-10,
    family = binomial()
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_single_exposure_cluster_error"
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(ps_mod, outcome_mod))
})

test_that("a binomial fit with a cluster of one exposure and a root away from it is refused by its move", {
  # At these smoothing parameters a positive root is found far from the fit,
  # so the fit is refused for its move to the root, whose remedy is a tighter
  # tolerance, rather than for its clusters of one exposure.
  dat <- sim_re_binary(7, sizes = 30)
  dat$z[dat$g %in% c("3", "8")] <- 1
  for (sp in c(1e-6, 1e-4)) {
    ps_mod <- re_pushed_gam(
      z ~ x + s(g, bs = "re"),
      dat,
      sp = sp,
      family = binomial()
    )
    outcome_mod <- re_outcome_model(ps_mod, dat)
    expect_error(
      ipw(ps_mod, outcome_mod),
      class = "propensity_ipw_re_score_error"
    )
  }
})

test_that("a binomial fit well above its root with clusters of one exposure is judged by its move to the root", {
  # The summed row of the smoothing parameter is much flatter at this fit than
  # near its root, so the first Newton step passes zero. The root is found
  # below the fit by halving toward zero and bisection, and the fit is refused
  # for its move to the root, whose remedy is a tighter tolerance, rather than
  # for its clusters of one exposure.
  dat <- sim_re_binary(7, sizes = 30)
  dat$z[dat$g %in% c("3", "8")] <- 1
  ps_mod <- re_pushed_gam(
    z ~ x + s(g, bs = "re"),
    dat,
    sp = 1e-2,
    family = binomial()
  )
  X <- stats::model.matrix(~x, dat)
  group <- as.integer(dat$g)
  optimum <- stats::optimize(
    function(l) re_hand_ubre_score(l, X, dat$z, group),
    c(1e-3, 1e-2),
    tol = 1e-12
  )$minimum

  intercepts <- grepl("^s\\(g\\)", names(stats::coef(ps_mod)))
  judged <- ipw_re_ubre_judge(
    ipw_re_binary_stats(X, dat$z, group),
    unname(stats::coef(ps_mod)[!intercepts]),
    re_hand_lambda(ps_mod),
    unname(stats::coef(ps_mod)[intercepts])
  )
  expect_identical(judged$kind, "refuse")
  expect_equal(judged$root, optimum, tolerance = 1e-5)
  expect_gt(judged$move, 0.01)

  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_score_error"
  )
})

test_that("a default binomial fit stopped well above its root is refused for its move", {
  # With mgcv's default tolerance this fit stops at about three times the
  # root of its row, where a Newton step passes zero. The root is found below
  # the fit, so the fit is refused for its move to the root rather than for
  # its cluster of one exposure, and the remedy that refusal names, a tighter
  # tolerance, gives a fit that is stacked at that root.
  dat <- sim_re_binary(90105, sizes = 1000, tau = 3)
  single <- tapply(dat$z, dat$g, function(z) length(unique(z)) == 1)
  expect_gt(sum(single), 0L)

  ps_mod <- mgcv::gam(z ~ x + s(g, bs = "re"), data = dat, family = binomial())
  expect_error(
    ipw(ps_mod, re_outcome_model(ps_mod, dat)),
    class = "propensity_ipw_re_score_error"
  )

  tight <- mgcv::gam(
    z ~ x + s(g, bs = "re"),
    data = dat,
    family = binomial(),
    control = mgcv::gam.control(newton = list(conv.tol = 1e-10))
  )
  expect_lt(re_hand_lambda(tight), re_hand_lambda(ps_mod) / 2)
  X <- stats::model.matrix(~x, dat)
  intercepts <- grepl("^s\\(g\\)", names(stats::coef(ps_mod)))
  judged <- ipw_re_ubre_judge(
    ipw_re_binary_stats(X, dat$z, as.integer(dat$g)),
    unname(stats::coef(ps_mod)[!intercepts]),
    re_hand_lambda(ps_mod),
    unname(stats::coef(ps_mod)[intercepts])
  )
  expect_identical(judged$kind, "refuse")
  expect_equal(judged$root, re_hand_lambda(tight), tolerance = 1e-3)

  block <- ipw_binary_gam_model(tight)$re
  expect_true(is.na(block$held))
  expect_true(is.na(block$refusal))
  expect_no_warning(result <- re_ipw(tight, re_outcome_model(tight, dat)))
  expect_true(is.na(result$random_intercept$held))
})

test_that("a default binomial fit with clusters of one exposure is stacked at its root", {
  # Clusters 3 and 8 have one exposure, and the fit's smoothing parameter is
  # small. The standard errors of the smoothing parameter and of the variance
  # match the hand-built stack's.
  dat <- sim_re_binary(7, sizes = 30)
  dat$z[dat$g %in% c("3", "8")] <- 1
  ps_mod <- mgcv::gam(z ~ x + s(g, bs = "re"), data = dat, family = binomial())
  expect_lt(re_hand_lambda(ps_mod), 0.01)
  block <- ipw_binary_gam_model(ps_mod)$re
  expect_true(is.na(block$held))
  expect_true(is.na(block$refusal))

  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_no_warning(result <- re_ipw(ps_mod, outcome_mod))
  hand <- re_hand_ubre_binary_fit(ps_mod, outcome_mod, dat)
  effect <- re_effect_row(result)
  expect_equal(effect$estimate, hand$effect, tolerance = 1e-6)
  expect_equal(effect$std.err, hand$effect_se, tolerance = 1e-4)
  expect_equal(
    sqrt(stats::vcov(result$wt_mod)[["re_sp", "re_sp"]]),
    hand$lambda_se,
    tolerance = 1e-3
  )
  record <- result$random_intercept
  expect_equal(record$variance, 1 / hand$lambda, tolerance = 1e-6)
  expect_equal(
    record$std.error,
    hand$lambda_se / hand$lambda^2,
    tolerance = 1e-3
  )
})

test_that("a default binomial fit with a cluster of one exposure is judged by its move to the root", {
  # With mgcv's default tolerance, this fit's smoothing parameter is a few
  # percent from the root, which moves a linear predictor by more than 0.01,
  # so the fit is refused for its move. Refit with a tighter tolerance, it is
  # stacked at the root, with the standard errors of the hand-built stack.
  dat <- sim_re_binary(15024, sizes = 50, tau = 3)
  single <- tapply(dat$z, dat$g, function(z) length(unique(z)) == 1)
  expect_identical(sum(single), 1L)

  ps_mod <- mgcv::gam(z ~ x + s(g, bs = "re"), data = dat, family = binomial())
  expect_error(
    ipw(ps_mod, re_outcome_model(ps_mod, dat)),
    class = "propensity_ipw_re_score_error"
  )

  tight <- mgcv::gam(
    z ~ x + s(g, bs = "re"),
    data = dat,
    family = binomial(),
    control = mgcv::gam.control(
      epsilon = 1e-12,
      maxit = 500,
      newton = list(conv.tol = 1e-11)
    )
  )
  block <- ipw_binary_gam_model(tight)$re
  expect_true(is.na(block$refusal))
  expect_true(is.na(block$held))
  outcome_mod <- re_outcome_model(tight, dat)
  expect_no_warning(result <- re_ipw(tight, outcome_mod))
  hand <- re_hand_ubre_binary_fit(tight, outcome_mod, dat)
  effect <- re_effect_row(result)
  expect_equal(effect$estimate, hand$effect, tolerance = 1e-6)
  expect_equal(effect$std.err, hand$effect_se, tolerance = 1e-4)
  expect_equal(
    result$random_intercept$std.error,
    hand$lambda_se / hand$lambda^2,
    tolerance = 1e-3
  )
})

test_that("a binomial fit away from the optimum of UBRE is refused", {
  dat <- sim_re_binary(7, sizes = 30)
  ps_mod <- re_pushed_gam(
    z ~ x + s(g, bs = "re"),
    dat,
    sp = 1e-3,
    family = binomial()
  )
  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_score_error"
  )
})

test_that("a binomial default fit with an estimated scale is refused", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(
    z ~ x + s(g, bs = "re"),
    data = dat,
    family = binomial(),
    scale = -1
  )
  expect_identical(ps_mod$method, "GCV")
  outcome_mod <- re_outcome_model(ps_mod, dat)
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_method_error"
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(ps_mod, outcome_mod))
})

# ---- the columns of the bread ------------------------------------------------

test_that("columns of the bread that cannot be computed give no replacement", {
  # A derivative that cannot be computed leaves the bread with the short
  # steps, which the replacement exists to correct, so none is returned.
  x <- c(0.3, 1.2, -0.4, 2.1, 0.8)
  fit <- deli::estimate(deli::MEstimator(
    stacked_equations = function(theta) rbind(x - theta[[1]]),
    init = c(mu = 0)
  ))
  coordinates <- list(row_scale = 1, T = matrix(1), T_inv = matrix(1))
  columns <- list(positions = 1L, steps = function(theta) 1e-3)
  expect_null(ipw_solve_columns(
    fit,
    function(theta) stop("cannot be evaluated"),
    mean(x),
    columns,
    coordinates
  ))
  expect_null(ipw_solve_columns(
    fit,
    function(theta) NaN,
    mean(x),
    columns,
    coordinates
  ))
})

test_that("columns of the bread that leave it singular resolve no step of the ladder", {
  x <- c(0.3, 1.2, -0.4, 2.1, 0.8)
  psi <- function(theta) rbind(x - theta[[1]], (x - theta[[1]])^2 - theta[[2]])
  fit <- deli::estimate(deli::MEstimator(
    stacked_equations = psi,
    init = c(mu = 0, sigma2 = 1)
  ))
  summed <- function(phi) rowSums(psi(phi))
  singular <- function(bread) {
    bread[, 1] <- 0
    bread
  }
  expect_null(ipw_solve_variance(
    summed,
    fit,
    diag(2),
    fit@theta,
    patch = singular
  ))
  expect_false(is.null(ipw_solve_variance(summed, fit, diag(2), fit@theta)))
})

test_that("a default fit whose columns of the bread cannot be replaced is refused as imprecise", {
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat)
  outcome_mod <- re_outcome_model(ps_mod, dat)
  # A continuous exposure takes the delete-one-cluster variance, whose columns
  # are replaced in each cluster's derivatives rather than in the bread.
  local_mocked_bindings(
    ipw_solve_columns = function(...) NULL,
    ipw_solve_cluster_columns = function(...) NULL
  )
  expect_error(
    re_ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_precision_error"
  )
})
