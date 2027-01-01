# The paper's estimands, checked by simulation
#
# The package differs from the paper's simulation (`scripts/sim_cow_full.py`) in
# two deliberate ways: the dose range is the empirical quantiles of the
# exposure, and doses outside it have weight 0. Neither changes what is
# estimated, and the doses -2, 0, and 2 are inside the range in every scenario.
# The targets come from `paper_targets()`, with the true densities and the true
# quantiles. Every test here is slow and runs only off CRAN.

# ---- weighted moments and their Monte Carlo standard errors -------------------

# The weighted mean of `u`, and its standard error over draws of the units, from
# the linearization of a ratio of two means.
weighted_mean_se <- function(u, w) {
  est <- sum(w * u) / sum(w)
  influence <- w * (u - est) / mean(w)
  c(est = est, se = stats::sd(influence) / sqrt(length(u)))
}

# The weighted covariance of `u` and `v`, and its standard error in the same
# way, with the two weighted means held at their estimates.
weighted_cov_se <- function(u, v, w) {
  u_c <- u - sum(w * u) / sum(w)
  v_c <- v - sum(w * v) / sum(w)
  weighted_mean_se(u_c * v_c, w)
}

# The weighted variance of `u`, and its standard error in the same way.
weighted_var_se <- function(u, w) {
  weighted_cov_se(u, u, w)
}

# ---- Proposition 3 with the true densities ------------------------------------

test_that("overlap weights built from the true densities make the dose independent of the covariates", {
  skip_on_cran()
  # One draw of 200,000 units from the good scenario. The weight functions
  # estimate the dose range and the marginal moments, so the weights are
  # assembled by the arithmetic `wt_ato()` and `ipw()` share, given the true
  # conditional means, the true conditional scale, the true marginal moments,
  # and the true quantiles. In the weighted population the dose then has the
  # marginal density restricted to the range, independently of the
  # covariates, whose density is the true one times the tilt.
  targets <- paper_targets("good")
  model <- targets$model
  dose_range <- targets$dose_range
  data <- paper_scenario("good", 2e5, 1)
  x <- as.matrix(data[paste0("x", 1:5)])
  mu <- drop(x %*% model$coef)
  a <- data$a

  inside <- a >= dose_range[1] & a <= dose_range[2]
  parts <- ato_continuous_log_parts(
    exposure = a[inside],
    mu = mu[inside],
    sigma = model$sigma,
    density = dens_normal(),
    mu_a = 0,
    sigma_a = model$tau,
    dose_range = dose_range
  )
  log_w <- parts$log_tilt + parts$log_ratio
  w <- numeric(length(a))
  w[inside] <- exp(log_w - max(log_w))

  joint <- dose_overlap_marginal_weights(
    exposure = a,
    mu = mu,
    sigma = model$sigma,
    density = dens_normal(),
    mu_a = 0,
    sigma_a = model$tau
  )

  covariates <- list(
    x1 = x[, 1],
    x2 = x[, 2],
    x1_squared = x[, 1]^2,
    x1_x2 = x[, 1] * x[, 2]
  )
  z_ato <- list()
  z_joint <- list()
  for (name in names(covariates)) {
    for (power in 1:2) {
      key <- paste0("a", power, "_", name)
      cov_ato <- weighted_cov_se(a^power, covariates[[name]], w)
      cov_joint <- weighted_cov_se(a^power, covariates[[name]], joint)
      z_ato[[key]] <- cov_ato[["est"]] / cov_ato[["se"]]
      z_joint[[key]] <- cov_joint[["est"]] / cov_joint[["se"]]
    }
  }

  # Each covariance is within 4 Monte Carlo standard errors of zero. Measured:
  # at most 1.68 standard errors, for the dose and x2.
  for (key in names(z_ato)) {
    expect_lt(abs(z_ato[[key]]), 4, label = key)
  }

  # The dose has the mean and the variance of the marginal normal density
  # restricted to the range, which is symmetric about 0. Measured: 0.66 and 1.01
  # standard errors away.
  z <- stats::qnorm(0.99)
  truncated_var <- model$tau^2 * (1 - 2 * z * stats::dnorm(z) / 0.98)
  mean_a <- weighted_mean_se(a, w)
  var_a <- weighted_var_se(a, w)
  expect_lt(abs(mean_a[["est"]] / mean_a[["se"]]), 4)
  expect_lt(abs((var_a[["est"]] - truncated_var) / var_a[["se"]]), 4)

  # The covariates have the density the tilt gives them. Given the true mean
  # `m`, x1 has mean `coef_1 m / b^2` and variance `1 - coef_1^2 / b^2`, so the
  # mean of its square follows from the tilt's second moment of `m`. Measured:
  # 0.83822 against 0.83672, 0.51 standard errors away.
  coef_1 <- model$coef[[1]]
  b <- model$b
  x1_squared <- 1 -
    coef_1^2 / b^2 +
    coef_1^2 * targets$tilt_moments[[2]] / b^4
  mean_x1_squared <- weighted_mean_se(x[, 1]^2, w)
  expect_lt(
    abs((mean_x1_squared[["est"]] - x1_squared) / mean_x1_squared[["se"]]),
    4
  )

  # Under dose-overlap weights the dose and the covariates are not independent
  # (Proposition 4), which is why a balance table misreads those weights: the
  # covariance of the dose with each covariate of the dose model is far from
  # zero. Measured: 79.7 standard errors for x1 and 78.6 for x2. The other six
  # covariances are not asserted. Four are zero by the symmetry of the scenario,
  # whose weighted density does not change when the dose and the covariates all
  # change sign, and the covariances of the squared dose with x1^2 and with
  # x1 x2 were 5.3 and 8.7 standard errors from zero.
  expect_gt(abs(z_joint[["a1_x1"]]), 10)
  expect_gt(abs(z_joint[["a1_x2"]]), 10)
})

# ---- the paper's targets at a small scale -------------------------------------

# The errors of the paper's local-linear estimator at the doses -2, 0, and 2
# over `replicates` samples of `n` units, with overlap weights (`"ato"`, against
# `mu_h`) or dose-overlap weights (`"dose_overlap"`, against `mu_J`) built from
# the working dose model, a linear model of the exposure on the five
# covariates. One matrix per estimand, one row per replicate.
paper_errors <- function(scenario, estimands, replicates = 40, n = 2000) {
  targets <- paper_targets(scenario)
  errors <- lapply(estimands, function(estimand) {
    matrix(NA_real_, replicates, length(paper_doses))
  })
  names(errors) <- estimands

  for (seed in seq_len(replicates)) {
    data <- paper_scenario(scenario, n, seed)
    dm <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)
    for (estimand in estimands) {
      w <- switch(
        estimand,
        ato = wt_ato(dm),
        dose_overlap = wt_dose_overlap(dm)
      )
      target <- switch(
        estimand,
        ato = targets$mu_h,
        dose_overlap = targets$mu_j
      )
      estimate <- vapply(
        paper_doses,
        paper_local_linear,
        numeric(1),
        a = data$a,
        y = data$y,
        w = as.double(w)
      )
      errors[[estimand]][seed, ] <- estimate - target
    }
  }

  errors
}

# The mean error at each dose is within 3 Monte Carlo standard errors of zero
# plus 0.05 for the smoothing bias of the local-linear estimator, and the root
# mean squared error is within a factor of 2 of the paper's table, either way.
expect_paper_errors <- function(errors, paper) {
  replicates <- nrow(errors)
  bias <- colMeans(errors)
  se <- apply(errors, 2, stats::sd) / sqrt(replicates)
  rmse <- sqrt(colMeans(errors^2))

  expect_true(all(abs(bias) <= 3 * se + 0.05))
  expect_true(all(rmse <= 2 * paper))
  expect_true(all(rmse >= paper / 2))
}

test_that("overlap weights estimate the paper's targets under good and moderate overlap", {
  skip_on_cran()
  # 40 samples of 2,000 units per scenario, the paper's sample size. The
  # allowance of 0.05 and the factor of 2 are set against the paper's own table.
  # Measured, mean error over 3 Monte Carlo standard errors plus 0.05 at the
  # doses -2, 0, and 2, and the root mean squared error over the paper's:
  #
  # - good, "ato": 0.014 of 0.094, 0.010 of 0.071, 0.007 of 0.087; 1.04, 1.00,
  #   0.95;
  # - good, "dose_overlap": 0.027 of 0.089, 0.008 of 0.072, 0.028 of 0.084;
  #   1.08, 1.00, 0.94;
  # - moderate, "ato": 0.004 of 0.241, 0.004 of 0.079, 0.037 of 0.162; 1.09,
  #   0.96, 1.03;
  # - moderate, "dose_overlap": 0.039 of 0.099, 0.040 of 0.074, 0.017 of 0.082;
  #   1.23, 1.10, 0.94.
  #
  # The mean errors of the dose-overlap curve are mostly the smoothing bias of
  # the estimator, because `mu_J` is curved: its population value at
  # bandwidth 0.7 is above `mu_J` by 0.030, 0.039, and 0.023 in the moderate
  # scenario. `mu_h` is a line, which the local-linear estimator has no bias
  # for.
  for (scenario in c("good", "moderate")) {
    errors <- paper_errors(scenario, c("ato", "dose_overlap"))
    expect_paper_errors(errors$ato, paper_rmse[[scenario]]$ato)
    expect_paper_errors(
      errors$dose_overlap,
      paper_rmse[[scenario]]$dose_overlap
    )
  }
})

test_that("dose-overlap weights estimate the paper's target under poor overlap", {
  skip_on_cran()
  # The paper's root mean squared error for the dose-overlap curve under poor
  # overlap is at most 0.10. Measured, as above: 0.026 of 0.103, 0.032 of
  # 0.075, 0.029 of 0.084; 1.09, 0.84, 0.93. The covariate overlap tilt is
  # not run here: the paper's own errors for it exceed 2 in the tails.
  errors <- paper_errors("poor", "dose_overlap")
  expect_paper_errors(errors$dose_overlap, paper_rmse$poor$dose_overlap)
})

test_that("one large sample estimates both curves at dose 0 under moderate overlap", {
  skip_on_cran()
  # 50,000 units, one draw. Measured: 0.7217 against `mu_h` of 0.7323, and
  # 0.7600 against `mu_J` of 0.7224, a difference of 0.038, most of which is
  # the smoothing bias of 0.039 at this dose. That difference does not shrink
  # with the sample, so this assertion has a margin of about one standard
  # deviation of the estimate at this size: over seeds 2 to 5 the difference
  # was 0.057, 0.043, 0.024, and 0.040.
  targets <- paper_targets("moderate")
  data <- paper_scenario("moderate", 5e4, 1)
  dm <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)

  ato <- paper_local_linear(0, data$a, data$y, as.double(wt_ato(dm)))
  joint <- paper_local_linear(0, data$a, data$y, as.double(wt_dose_overlap(dm)))

  expect_lt(abs(ato - targets$mu_h[[2]]), 0.05)
  expect_lt(abs(joint - targets$mu_j[[2]]), 0.05)
})
