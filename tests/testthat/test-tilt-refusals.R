# What overlap weights for a continuous exposure refuse, and how they meet the
# rest of the package: `alpha` and where it applies, the integral over every
# dose, a range of no width, a trimmed dose model and the other modified
# scores, a kernel density, joint weights, weight truncation, and censoring
# weights. Every refusal is tested by class and has a snapshot of its message.

refusal_data <- function(n = 300, seed = 202, scenario = "good") {
  dat <- paper_scenario(scenario, n, seed)
  dat$mu <- unname(fitted(lm(a ~ x1 + x2 + x3, data = dat)))
  dat
}

# ---- 10.4.1: alpha -----------------------------------------------------------

test_that("alpha must be a single number in [0, 0.5)", {
  dat <- refusal_data()

  for (bad in list(-0.1, 0.5, NA, c(0.01, 0.05), "a")) {
    expect_error(
      wt_ato(dat$mu, dat$a, alpha = bad),
      class = "propensity_tilt_alpha_error",
      label = deparse(bad)
    )
  }

  expect_propensity_error(wt_ato(dat$mu, dat$a, alpha = 0.5))
})

# ---- 10.4.2: alpha with an exposure that is not continuous --------------------

test_that("alpha other than the default is refused for a binary exposure", {
  dat <- refusal_data()
  z <- withr::with_seed(9, rbinom(nrow(dat), 1, plogis(0.5 * dat$x1)))
  fit <- glm(z ~ x1, data = dat, family = binomial())
  ps <- unname(fitted(fit))

  expect_error(
    wt_ato(ps, z, alpha = 0.05),
    class = "propensity_tilt_alpha_error"
  )
  expect_error(
    wt_ato(fit, alpha = 0.05),
    class = "propensity_tilt_alpha_error"
  )
  expect_error(
    wt_ato(data.frame(p = ps), z, alpha = 0.05),
    class = "propensity_tilt_alpha_error"
  )
  expect_no_error(wt_ato(ps, z))
  expect_no_error(wt_ato(fit))

  expect_propensity_error(wt_ato(ps, z, alpha = 0.05))

  withr::local_seed(10)
  n_cl <- 25
  clustered <- data.frame(cl = rep(seq_len(n_cl), each = 8))
  u <- rnorm(n_cl)[clustered$cl]
  clustered$x <- rnorm(nrow(clustered)) + 0.5 * u
  clustered$z <- rbinom(nrow(clustered), 1, plogis(0.5 * clustered$x + u))

  fit_within <- within_logit(z ~ x, cluster = cl, data = clustered)
  expect_error(
    wt_ato(fit_within, alpha = 0.05),
    class = "propensity_tilt_alpha_error"
  )
  expect_no_error(wt_ato(fit_within))

  skip_if_not_installed("lme4")
  fit_glmer <- lme4::glmer(
    z ~ x + (1 | cl),
    data = clustered,
    family = binomial()
  )
  expect_error(
    wt_ato(fit_glmer, alpha = 0.05),
    class = "propensity_tilt_alpha_error"
  )
  expect_no_error(wt_ato(fit_glmer))
})

test_that("alpha other than the default is refused for a categorical exposure", {
  dat <- refusal_data()
  k <- factor(withr::with_seed(11, sample(c("a", "b", "c"), nrow(dat), TRUE)))
  ps <- matrix(1 / 3, nrow(dat), 3, dimnames = list(NULL, c("a", "b", "c")))

  expect_error(
    wt_ato(ps, k, alpha = 0.05),
    class = "propensity_tilt_alpha_error"
  )
  expect_no_error(wt_ato(ps, k))
})

test_that("the continuous arguments are refused for a binary or categorical exposure", {
  dat <- refusal_data()
  z <- withr::with_seed(9, rbinom(nrow(dat), 1, plogis(0.5 * dat$x1)))
  ps <- unname(fitted(glm(z ~ x1, data = dat, family = binomial())))
  k <- factor(withr::with_seed(11, sample(c("a", "b", "c"), nrow(dat), TRUE)))
  ps_k <- matrix(1 / 3, nrow(dat), 3, dimnames = list(NULL, c("a", "b", "c")))

  expect_error(wt_ato(ps, z, .sigma = 1), class = "propensity_sigma_error")
  expect_error(
    wt_ato(ps, z, .density = "laplace"),
    class = "propensity_density_error"
  )
  expect_error(
    wt_ato(ps, z, numerator = "integrated"),
    class = "propensity_numerator_error"
  )
  expect_error(wt_ato(ps_k, k, .sigma = 1), class = "propensity_sigma_error")
  expect_error(
    wt_ato(ps_k, k, .density = dens_t(4)),
    class = "propensity_density_error"
  )
  expect_error(
    wt_ato(ps_k, k, numerator = "integrated"),
    class = "propensity_numerator_error"
  )

  # The defaults, written out, are accepted.
  expect_no_error(wt_ato(ps, z, .density = "normal", numerator = "marginal"))
})

# ---- 10.4.3 and 10.4.4: no trimming ------------------------------------------

test_that("alpha = 0 is refused for the normal family when the model explains over half", {
  # R^2 = 0.76 in the population: coef (1.2, 1.2, 0.6) and sigma 1.
  dat <- refusal_data(n = 1000, scenario = "moderate")

  expect_error(
    wt_ato(dat$mu, dat$a, alpha = 0),
    class = "propensity_tilt_divergent_error"
  )
  cnd <- rlang::catch_cnd(wt_ato(dat$mu, dat$a, alpha = 0))
  expect_match(conditionMessage(cnd), "the limit is 50%", fixed = TRUE)

  expect_propensity_error(wt_ato(dat$mu, dat$a, alpha = 0))
})

test_that("alpha = 0 is refused for Laplace, a density function, and the integrated numerator", {
  dat <- refusal_data(n = 1000, scenario = "moderate")

  expect_error(
    wt_ato(dat$mu, dat$a, alpha = 0, .density = dens_laplace()),
    class = "propensity_tilt_divergent_error"
  )
  expect_error(
    wt_ato(dat$mu, dat$a, alpha = 0, .density = function(z) stats::dt(z, 4)),
    class = "propensity_tilt_divergent_error"
  )
  expect_error(
    wt_ato(dat$mu, dat$a, alpha = 0, numerator = "integrated"),
    class = "propensity_tilt_divergent_error"
  )
})

test_that("alpha = 0 is accepted where the integral over every dose is finite", {
  dat <- refusal_data()

  expect_no_error(wt_ato(dat$mu, dat$a, alpha = 0))
  expect_no_error(wt_ato(dat$mu, dat$a, alpha = 0, .density = dens_t(4)))
  expect_no_error(wt_ato(dat$mu, dat$a, alpha = 0, .density = dens_laplace()))
})

# ---- 10.4.5: a range of no width ---------------------------------------------

test_that("a constant exposure and one with three distinct values are refused", {
  n <- 202
  mu <- withr::with_seed(12, rnorm(n))

  expect_error(
    wt_ato(mu, rep(1, n), exposure_type = "continuous"),
    class = "propensity_tilt_alpha_error"
  )
  expect_propensity_error(wt_ato(mu, rep(1, n), exposure_type = "continuous"))

  three <- c(0, rep(1, 200), 2)
  expect_error(
    wt_ato(mu, three, exposure_type = "continuous"),
    class = "propensity_tilt_alpha_error"
  )
  expect_propensity_error(wt_ato(mu, three, exposure_type = "continuous"))
})

test_that("a dose range with every exposure missing is refused", {
  mu <- c(0.1, 0.2, 0.3)

  expect_error(
    wt_ato(mu, rep(NA_real_, 3), exposure_type = "continuous"),
    class = "propensity_tilt_exposure_error"
  )
})

test_that("fitted means missing for every unit are not reported as a missing exposure", {
  dat <- refusal_data()
  none <- rep(NA_real_, nrow(dat))

  for (level in c(0.01, 0)) {
    cnd <- rlang::catch_cnd(
      wt_ato(none, dat$a, exposure_type = "continuous", alpha = level)
    )
    expect_s3_class(cnd, "propensity_tilt_exposure_error")
    expect_match(conditionMessage(cnd), "fitted means are missing")
    expect_no_match(conditionMessage(cnd), "exposure is missing")
  }

  expect_propensity_error(
    wt_ato(none, dat$a, exposure_type = "continuous")
  )
  expect_propensity_error(
    wt_ato(dat$mu, none, exposure_type = "continuous")
  )
})

test_that("an exposure and fitted means that no unit has together are refused", {
  dat <- refusal_data()
  first <- seq_len(nrow(dat)) <= 150
  mu <- ifelse(first, dat$mu, NA)
  a <- ifelse(first, NA, dat$a)

  expect_error(
    wt_ato(mu, a, exposure_type = "continuous"),
    class = "propensity_tilt_exposure_error"
  )
  expect_propensity_error(wt_ato(mu, a, exposure_type = "continuous"))
})

test_that("one unit with an exposure and a fitted mean is reported as missing fitted means", {
  dat <- refusal_data()
  mu <- rep(NA_real_, nrow(dat))
  mu[3] <- dat$mu[3]

  for (level in c(0.01, 0)) {
    cnd <- rlang::catch_cnd(
      wt_ato(mu, dat$a, exposure_type = "continuous", alpha = level)
    )
    expect_s3_class(cnd, "propensity_tilt_exposure_error")
    expect_match(conditionMessage(cnd), "fitted means are missing")
    expect_no_match(conditionMessage(cnd), "distinct values")
  }

  expect_propensity_error(wt_ato(mu, dat$a, exposure_type = "continuous"))
})

test_that("one unit with an exposure, the rest with none, is reported by the exposure", {
  dat <- refusal_data()
  a <- rep(NA_real_, nrow(dat))
  a[3] <- dat$a[3]

  cnd <- rlang::catch_cnd(wt_ato(dat$mu, a, exposure_type = "continuous"))
  expect_s3_class(cnd, "propensity_tilt_alpha_error")
  expect_no_match(conditionMessage(cnd), "fitted means are missing")

  cnd <- rlang::catch_cnd(
    wt_dose_overlap(dat$mu, a, exposure_type = "continuous")
  )
  expect_s3_class(cnd, "propensity_density_error")
  expect_match(conditionMessage(cnd), "does not vary")
  expect_no_match(conditionMessage(cnd), "fitted means are missing")

  expect_propensity_error(wt_ato(dat$mu, a, exposure_type = "continuous"))
  expect_propensity_error(
    wt_dose_overlap(dat$mu, a, exposure_type = "continuous")
  )
})

# ---- a range that holds no unit ----------------------------------------------

test_that("a dose range that no unit's dose lies inside is refused", {
  # Both quantiles fall strictly between the same two doses.
  four <- c(1, 2, 3, 4)
  mu_four <- c(1.5, 1.5, 3.5, 3.5)
  many <- as.numeric(1:200)
  mu_many <- many + rep(c(-1, 1), 100)

  expect_error(
    expect_no_warning(
      wt_ato(mu_four, four, exposure_type = "continuous", alpha = 0.45)
    ),
    class = "propensity_tilt_alpha_error"
  )
  expect_error(
    expect_no_warning(
      wt_ato(mu_many, many, exposure_type = "continuous", alpha = 0.4999)
    ),
    class = "propensity_tilt_alpha_error"
  )

  expect_propensity_error(
    wt_ato(mu_four, four, exposure_type = "continuous", alpha = 0.45)
  )
  expect_propensity_error(
    wt_ato(mu_many, many, exposure_type = "continuous", alpha = 0.4999)
  )
})

# ---- 10.4.6 and 10.4.7: modified scores --------------------------------------

test_that("a density-trimmed dose model is refused, refit or not", {
  dat <- refusal_data()
  fit <- lm(a ~ x1 + x2 + x3, data = dat)
  trimmed <- ps_trim(fit, method = "density", lower = 0.05)
  refit <- ps_refit(trimmed, fit)
  resid <- ps_trim(fit, method = "resid", upper = 2)

  expect_error(
    wt_ato(trimmed, dat$a),
    class = "propensity_tilt_modified_error"
  )
  expect_error(
    wt_ato(refit, dat$a),
    class = "propensity_tilt_modified_error"
  )
  expect_error(
    wt_ato(resid, dat$a),
    class = "propensity_tilt_modified_error"
  )
  expect_error(
    wt_ato(data.frame(ps = refit), dat$a),
    class = "propensity_tilt_modified_error"
  )

  expect_propensity_error(wt_ato(refit, dat$a))
})

test_that("truncated and calibrated scores are refused for a dose", {
  dat <- refusal_data()
  scores <- plogis(dat$mu)

  expect_error(
    wt_ato(
      ps_trunc(scores, method = "ps", lower = 0.2, upper = 0.8),
      dat$a
    ),
    class = "propensity_modified_continuous_error"
  )
  expect_error(
    wt_ato(
      ps_calibrate(scores, withr::with_seed(16, rbinom(nrow(dat), 1, scores))),
      dat$a
    ),
    class = "propensity_modified_continuous_error"
  )
  expect_error(
    wt_ato(ps_trim(scores, method = "ps", lower = 0.2, upper = 0.8), dat$a),
    class = "propensity_modified_continuous_error"
  )
})

test_that("wt_ato() points modified scores back to the untrimmed dose model", {
  dat <- refusal_data()
  scores <- plogis(dat$mu)
  events <- withr::with_seed(16, rbinom(nrow(dat), 1, scores))
  truncated <- ps_trunc(scores, method = "ps", lower = 0.2, upper = 0.8)
  trimmed <- ps_trim(scores, method = "ps", lower = 0.2, upper = 0.8)
  calibrated <- ps_calibrate(scores, events)

  # A trimmed dose model is refused by `wt_ato()`, so the remedy is not to
  # trim one.
  for (modified in list(truncated, trimmed, calibrated)) {
    cnd <- rlang::catch_cnd(wt_ato(modified, dat$a))
    expect_s3_class(cnd, "propensity_modified_continuous_error")
    expect_match(conditionMessage(cnd), "untrimmed\\s+dose\\s+model")
    expect_no_match(conditionMessage(cnd), "ps_trim(method", fixed = TRUE)
  }

  expect_propensity_error(wt_ato(truncated, dat$a))
  expect_propensity_error(wt_ato(trimmed, dat$a))
  expect_propensity_error(wt_ato(calibrated, dat$a))
})

# ---- 10.2.5: a kernel density ------------------------------------------------

test_that("a kernel density is refused for overlap weights of a dose", {
  dat <- refusal_data()

  expect_error(
    wt_ato(dat$mu, dat$a, .density = "kernel"),
    class = "propensity_tilt_kernel_error"
  )
  expect_error(
    wt_ato(lm(a ~ x1 + x2 + x3, data = dat), .density = dens_kernel()),
    class = "propensity_tilt_kernel_error"
  )
  expect_propensity_error(wt_ato(dat$mu, dat$a, .density = "kernel"))
})

# ---- the integrated numerator ------------------------------------------------

test_that("the integrated numerator is refused with alpha = 0 and with .sigma as elsewhere", {
  dat <- refusal_data()

  # No trimming: the message is the one ps_tilt() gives for the same tilt.
  expect_error(
    wt_ato(dat$mu, dat$a, numerator = "integrated", alpha = 0),
    class = "propensity_tilt_divergent_error"
  )
  expect_identical(
    conditionMessage(rlang::catch_cnd(
      wt_ato(dat$mu, dat$a, numerator = "integrated", alpha = 0)
    )),
    conditionMessage(rlang::catch_cnd(
      ps_tilt(
        dat$mu,
        "ato",
        .exposure = dat$a,
        numerator = "integrated",
        alpha = 0
      )
    ))
  )
  expect_propensity_error(
    wt_ato(dat$mu, dat$a, numerator = "integrated", alpha = 0)
  )

  # A spread of one's own: the message is the one wt_ate() and
  # wt_dose_overlap() give.
  expect_error(
    wt_ato(dat$mu, dat$a, numerator = "integrated", .sigma = 1),
    class = "propensity_numerator_error"
  )
  sigma_message <- conditionMessage(rlang::catch_cnd(
    wt_ato(dat$mu, dat$a, numerator = "integrated", .sigma = 1)
  ))
  expect_identical(
    sigma_message,
    conditionMessage(rlang::catch_cnd(
      wt_ate(
        dat$mu,
        dat$a,
        stabilize = TRUE,
        numerator = "integrated",
        .sigma = 1
      )
    ))
  )
  expect_identical(
    sigma_message,
    conditionMessage(rlang::catch_cnd(
      wt_dose_overlap(dat$mu, dat$a, numerator = "integrated", .sigma = 1)
    ))
  )
  expect_propensity_error(
    wt_ato(dat$mu, dat$a, numerator = "integrated", .sigma = 1)
  )
})

# ---- 10.4.8: joint weights ---------------------------------------------------

test_that("wt_joint() refuses an overlap component", {
  dat <- refusal_data()
  withr::local_seed(13)
  z <- rbinom(nrow(dat), 1, plogis(0.3 * dat$x1))
  dat$d <- 0.4 * dat$x1 - 0.5 * z + rnorm(nrow(dat))

  w_z <- wt_ate(glm(z ~ x1, data = dat, family = binomial()))
  w_d <- wt_ato(lm(d ~ z * x1, data = dat))

  expect_error(
    wt_joint(w_z, w_d, exposure_type = c("binary", "continuous")),
    class = "propensity_wt_joint_estimand_error"
  )
})

# ---- 10.4.11: the existing refusals ------------------------------------------

test_that("the existing refusals of a continuous exposure reach wt_ato()", {
  dat <- refusal_data()
  a <- dat$a

  expect_error(
    wt_ato(dat$mu, a, numerator = "integrated", .sigma = 1),
    class = "propensity_numerator_error"
  )

  a[4] <- Inf
  expect_error(wt_ato(dat$mu, a), class = "propensity_density_error")

  # A bounded density covers a unit's own dose only within 1.2 scales of its
  # fitted mean, so a unit with a larger residual has a conditional density of
  # zero at its own dose.
  uniform <- dens_fn(function(z) stats::dunif(z, -sqrt(3), sqrt(3)))
  expect_error(
    wt_ato(dat$mu, dat$a, .density = uniform),
    class = "propensity_density_error"
  )
})

test_that("a .sigma that is not numeric is reported without a position", {
  dat <- refusal_data()

  # `.sigma` comes after `...` in `wt_ato()` and `wt_dose_overlap()`, so no
  # value supplied by position reaches it there.
  for (cnd in list(
    rlang::catch_cnd(wt_ato(dat$mu, dat$a, .sigma = "1")),
    rlang::catch_cnd(wt_dose_overlap(dat$mu, dat$a, .sigma = "1")),
    rlang::catch_cnd(
      wt_ate(dat$mu, dat$a, .sigma = "1", exposure_type = "continuous")
    )
  )) {
    expect_s3_class(cnd, "propensity_sigma_error")
    expect_match(conditionMessage(cnd), ".sigma", fixed = TRUE)
    expect_no_match(conditionMessage(cnd), "third argument", fixed = TRUE)
  }

  expect_propensity_error(wt_ato(dat$mu, dat$a, .sigma = "1"))
  expect_propensity_error(wt_dose_overlap(dat$mu, dat$a, .sigma = "1"))
})

test_that("a per-unit scale is accepted", {
  dat <- refusal_data()
  sigma_i <- withr::with_seed(14, runif(nrow(dat), 1.2, 1.8))

  w <- wt_ato(dat$mu, dat$a, .sigma = sigma_i)
  expect_true(all(as.numeric(w) >= 0))
  expect_identical(density_meta(w)$sigma, "supplied")
  expect_null(density_meta(w)$sigma_value)

  w1 <- wt_ato(dat$mu, dat$a, .sigma = 1.5)
  expect_identical(density_meta(w1)$sigma_value, 1.5)
})

# ---- 10.4.12: weight truncation ----------------------------------------------

test_that("wt_trunc() leaves the zeros of the units outside the range alone", {
  dat <- refusal_data(n = 600)
  w <- wt_ato(dat$mu, dat$a)
  x <- as.numeric(w)
  zero <- x == 0

  truncated <- wt_trunc(w, method = "pctl", lower = 0.05, upper = 0.95)
  bounds <- stats::quantile(x[!zero], c(0.05, 0.95), names = FALSE)

  expect_identical(as.numeric(truncated)[zero], rep(0, sum(zero)))
  expect_equal(
    as.numeric(truncated)[!zero],
    pmin(pmax(x[!zero], bounds[1]), bounds[2])
  )
})

# ---- 10.4.13: censoring weights ----------------------------------------------

test_that("a product with censoring weights targets the uncensored overlap population", {
  dat <- refusal_data()
  withr::local_seed(15)
  censored <- rbinom(nrow(dat), 1, plogis(-1.5 + 0.3 * dat$x2))
  w_c <- wt_cens(glm(censored ~ x2, data = dat, family = binomial()))
  w <- wt_ato(dat$mu, dat$a)

  # The two record different exposure types, and the product keeps neither.
  expect_warning(
    product <- w * w_c,
    class = "propensity_metadata_conflict_warning"
  )
  expect_identical(estimand(product), "ato, uncensored")
})
