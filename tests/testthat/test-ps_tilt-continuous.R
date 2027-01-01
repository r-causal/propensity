# The tilts of a continuous exposure, from `ps_tilt()`:
#
#   "ate"           1
#   "ato"           h_i = 1 / I_i, relative to its largest value in the sample
#   "dose_overlap"  T(a, x_i) = f(a | x_i) f(a) / (f(a | x_i) + f(a))
#
# Each is checked against the weight function it is the numerator of, through
# the identities the documentation states:
#
#   wt_ato()          = 1{A in range} * c * ps_tilt(., "ato") * f(A) / f(A | x)
#   wt_dose_overlap() = ps_tilt(., "dose_overlap") / f(A | x)
#   wt_ate(stabilize = FALSE) = ps_tilt(., "ate") / f(A | x)
#
# with the densities written out here from each family's formula, and against
# the integral of `helper-tilt.R` for the tilt itself.

tilt_dose_data <- function(n = 500, seed = 404, scenario = "good") {
  dat <- paper_scenario(scenario, n, seed)
  dat$mu <- unname(fitted(lm(a ~ x1 + x2 + x3, data = dat)))
  dat
}

# The log of each family's standardized density, written out from its formula.
# A kernel has no formula, and is read the way the weights read it: fit on the
# standardized residuals it is evaluated at.
tilt_log_density <- function(spec, z) {
  switch(
    spec$family,
    normal = stats::dnorm(z, log = TRUE),
    t = stats::dt(z, df = spec$params$df, log = TRUE),
    laplace = -abs(z) - log(2),
    `function` = log(spec$fn(z)),
    kernel = {
      out <- rep(NA_real_, length(z))
      present <- !is.na(z)
      out[present] <- log(density_eval(spec, z[present]))
      out
    }
  )
}

# The conditional and marginal log densities at each unit's own dose, with the
# scales each family's estimator gives over the units with an exposure and a
# fitted mean.
tilt_hand_densities <- function(a, mu, spec) {
  kept <- !is.na(a) & !is.na(mu)
  sigma <- density_scale_estimate((a - mu)[kept], spec)
  mu_a <- mean(a[kept])
  sigma_a <- density_scale_estimate(a[kept] - mu_a, spec)

  list(
    log_cond = tilt_log_density(spec, (a - mu) / sigma) - log(sigma),
    log_marginal = tilt_log_density(spec, (a - mu_a) / sigma_a) - log(sigma_a),
    sigma = sigma,
    mu_a = mu_a,
    sigma_a = sigma_a
  )
}

# The families each weight function accepts. `wt_ato()` refuses a kernel.
tilt_ato_families <- function() {
  list(
    normal = dens_normal(),
    t = dens_t(4),
    t_rms = dens_t(4, sigma_method = "rms"),
    laplace = dens_laplace(),
    `function` = dens_fn(function(z) stats::dt(z, 4))
  )
}

tilt_all_families <- function() {
  c(tilt_ato_families(), list(kernel = dens_kernel()))
}

# A categorical score matrix, for the tilts that read levels.
tilt_ps_matrix_continuous <- function() {
  matrix(
    c(0.2, 0.5, 0.3, 0.25, 0.5, 0.25),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(NULL, c("a", "b", "c"))
  )
}

# ---- "ato" -------------------------------------------------------------------

test_that("the ato tilt is the integral's tilt for every unit, largest value 1", {
  dat <- tilt_dose_data()
  tilt <- ps_tilt(dat$mu, "ato", .exposure = dat$a)

  sigma <- sqrt(mean((dat$a - dat$mu)^2))
  mu_a <- mean(dat$a)
  sigma_a <- sqrt(mean((dat$a - mu_a)^2))
  range <- stats::quantile(dat$a, c(0.01, 0.99), type = 7, names = FALSE)
  log_i <- tilt_log_integral(
    dat$mu,
    sigma,
    dens_normal(),
    mu_a,
    sigma_a,
    range
  )$log_i
  hand <- exp(-log_i - max(-log_i))

  expect_type(tilt, "double")
  expect_null(attributes(tilt))
  expect_length(tilt, nrow(dat))
  expect_identical(max(tilt), 1)
  expect_true(all(tilt > 0 & tilt <= 1))
  # Both sides are the same arithmetic, so what is left is rounding.
  expect_equal(tilt, hand, tolerance = 1e-12)
})

test_that("the ato tilt carries no in-range indicator", {
  dat <- tilt_dose_data()
  tilt <- ps_tilt(dat$mu, "ato", .exposure = dat$a)
  range <- stats::quantile(dat$a, c(0.01, 0.99), type = 7, names = FALSE)
  outside <- dat$a < range[1] | dat$a > range[2]

  expect_gt(sum(outside), 0)
  expect_true(all(tilt[outside] > 0))

  # The tilt is a function of the fitted mean alone: a unit outside the range
  # and a unit inside it that share a fitted mean share a tilt.
  out_unit <- which(outside)[[1]]
  in_unit <- which(!outside)[[1]]
  mu <- dat$mu
  mu[in_unit] <- mu[out_unit]
  shared <- ps_tilt(mu, "ato", .exposure = dat$a)
  expect_identical(shared[in_unit], shared[out_unit])
})

test_that("wt_ato() is the in-range ato tilt times the density ratio, up to one constant", {
  for (scenario in c("good", "moderate", "poor")) {
    dat <- tilt_dose_data(scenario = scenario)
    fit <- lm(a ~ x1 + x2 + x3, data = dat)
    fit_glm <- glm(a ~ x1 + x2 + x3, data = dat, family = gaussian())

    for (family in names(tilt_ato_families())) {
      spec <- tilt_ato_families()[[family]]
      label <- paste(scenario, family)
      hand <- tilt_hand_densities(dat$a, dat$mu, spec)
      range <- stats::quantile(dat$a, c(0.01, 0.99), type = 7, names = FALSE)
      inside <- dat$a >= range[1] & dat$a <= range[2]

      routes <- list(
        numbers = list(
          w = wt_ato(dat$mu, dat$a, .density = spec),
          tilt = ps_tilt(dat$mu, "ato", .exposure = dat$a, .density = spec)
        ),
        lm = list(
          w = wt_ato(fit, .density = spec),
          tilt = ps_tilt(fit, "ato", .density = spec)
        ),
        glm = list(
          w = wt_ato(fit_glm, .density = spec),
          tilt = ps_tilt(fit_glm, "ato", .density = spec)
        )
      )

      for (route in names(routes)) {
        w <- as.numeric(routes[[route]]$w)
        tilt <- routes[[route]]$tilt
        ratio <- tilt * exp(hand$log_marginal - hand$log_cond)
        c_hat <- w[inside] / ratio[inside]

        # Both sides are the same arithmetic in a different order, so what is
        # left is rounding.
        expect_lt(
          max(abs(c_hat / c_hat[1] - 1)),
          1e-12,
          label = paste(label, route)
        )
        expect_identical(w[!inside], rep(0, sum(!inside)))
      }

      # The model routes read the same fitted means the numbers are.
      expect_identical(routes$lm$tilt, routes$numbers$tilt, label = label)
      expect_equal(
        routes$glm$tilt,
        routes$numbers$tilt,
        tolerance = 1e-12,
        label = label
      )
    }
  }
})

test_that("ps_tilt() reads a robust linear model and a gaussian gam as it reads their fitted means", {
  skip_if_not_installed("MASS")
  skip_if_not_installed("mgcv")
  dat <- tilt_dose_data()

  robust <- MASS::rlm(a ~ x1 + x2 + x3, data = dat)
  expect_identical(
    ps_tilt(robust, "ato"),
    ps_tilt(unname(fitted(robust)), "ato", .exposure = dat$a)
  )

  smooth <- mgcv::gam(a ~ s(x1) + x2 + x3, data = dat)
  expect_identical(
    ps_tilt(smooth, "dose_overlap"),
    ps_tilt(as.vector(fitted(smooth)), "dose_overlap", .exposure = dat$a)
  )
})

test_that("ps_tilt() reports the dose range of the ato tilt", {
  withr::local_options(propensity.quiet = FALSE)
  dat <- tilt_dose_data()

  cnd <- rlang::catch_cnd(
    ps_tilt(dat$mu, "ato", .exposure = dat$a, exposure_type = "continuous"),
    classes = "propensity_tilt_dose_range_message"
  )
  expect_s3_class(cnd, "propensity_tilt_dose_range_message")
  expect_match(conditionMessage(cnd), "^Overlap tilt for doses from")
  expect_no_match(conditionMessage(cnd), "weight of 0", fixed = TRUE)
  expect_no_match(conditionMessage(cnd), "effective sample size", fixed = TRUE)
  expect_match(conditionMessage(cnd), "was not supplied", fixed = TRUE)
  expect_identical(
    cnd$dose_range,
    stats::quantile(dat$a, c(0.01, 0.99), type = 7, names = FALSE)
  )

  supplied <- rlang::catch_cnd(
    ps_tilt(
      dat$mu,
      "ato",
      .exposure = dat$a,
      alpha = 0.01,
      exposure_type = "continuous"
    ),
    classes = "propensity_tilt_dose_range_message"
  )
  expect_no_match(conditionMessage(supplied), "was not supplied", fixed = TRUE)

  fit <- lm(a ~ x1 + x2 + x3, data = dat)
  from_model <- rlang::catch_cnd(
    ps_tilt(
      fit,
      "ato",
      .exposure = dat$a,
      alpha = 0.01,
      exposure_type = "continuous"
    ),
    classes = "propensity_tilt_dose_range_message"
  )
  expect_no_match(
    conditionMessage(from_model),
    "was not supplied",
    fixed = TRUE
  )

  expect_snapshot(tilt <- ps_tilt(dat$mu, "ato", .exposure = dat$a))
  expect_snapshot(
    tilt <- ps_tilt(dat$mu, "ato", .exposure = dat$a, alpha = 0)
  )

  # The other continuous tilts have no dose range to report.
  expect_no_message(
    ps_tilt(
      dat$mu,
      "dose_overlap",
      .exposure = dat$a,
      exposure_type = "continuous"
    ),
    class = "propensity_tilt_dose_range_message"
  )
  expect_no_message(
    ps_tilt(dat$mu, "ate", .exposure = dat$a, exposure_type = "continuous"),
    class = "propensity_tilt_dose_range_message"
  )
})

test_that("the dose range message of the tilt is silenced by propensity.quiet", {
  withr::local_options(propensity.quiet = TRUE)
  dat <- tilt_dose_data()

  expect_silent(ps_tilt(dat$mu, "ato", .exposure = dat$a))
})

test_that("the ato tilt does not change when the exposure is rescaled", {
  dat <- tilt_dose_data()
  tilt <- ps_tilt(dat$mu, "ato", .exposure = dat$a)

  for (k in c(1000, 1e-6)) {
    expect_equal(
      ps_tilt(dat$mu * k, "ato", .exposure = dat$a * k),
      tilt,
      tolerance = 1e-9,
      label = paste("scale", k)
    )
  }
})

test_that("the ato tilt with alpha = 0 integrates over every dose", {
  dat <- tilt_dose_data()
  tilt <- ps_tilt(dat$mu, "ato", .exposure = dat$a, alpha = 0)
  w <- as.numeric(wt_ato(dat$mu, dat$a, alpha = 0))
  hand <- tilt_hand_densities(dat$a, dat$mu, dens_normal())

  c_hat <- w / (tilt * exp(hand$log_marginal - hand$log_cond))
  expect_lt(max(abs(c_hat / c_hat[1] - 1)), 1e-12)
})

# ---- "dose_overlap" ----------------------------------------------------------

test_that("wt_dose_overlap() is the dose_overlap tilt over the conditional density", {
  for (scenario in c("good", "poor")) {
    dat <- tilt_dose_data(scenario = scenario)

    for (family in names(tilt_all_families())) {
      spec <- tilt_all_families()[[family]]
      hand <- tilt_hand_densities(dat$a, dat$mu, spec)

      for (numerator in c("marginal", "integrated")) {
        label <- paste(scenario, family, numerator)
        w <- as.numeric(wt_dose_overlap(
          dat$mu,
          dat$a,
          .density = spec,
          numerator = numerator
        ))
        tilt <- ps_tilt(
          dat$mu,
          "dose_overlap",
          .exposure = dat$a,
          .density = spec,
          numerator = numerator
        )

        expect_equal(
          tilt / exp(hand$log_cond),
          w,
          tolerance = 1e-12,
          label = label
        )
      }
    }
  }
})

test_that("the dose_overlap tilt is T(A, x) from the formula", {
  dat <- tilt_dose_data()
  hand <- tilt_hand_densities(dat$a, dat$mu, dens_normal())
  f_cond <- stats::dnorm(dat$a, dat$mu, hand$sigma)
  f_marginal <- stats::dnorm(dat$a, hand$mu_a, hand$sigma_a)

  expect_equal(
    ps_tilt(dat$mu, "dose_overlap", .exposure = dat$a),
    f_cond * f_marginal / (f_cond + f_marginal),
    tolerance = 1e-12
  )
})

test_that("the dose_overlap tilt is the same from numbers, lm(), and a gaussian glm()", {
  dat <- tilt_dose_data()
  fit <- lm(a ~ x1 + x2 + x3, data = dat)
  fit_glm <- glm(a ~ x1 + x2 + x3, data = dat, family = gaussian())
  for (family in c("normal", "t")) {
    spec <- tilt_all_families()[[family]]
    hand <- tilt_hand_densities(dat$a, dat$mu, spec)

    from_numbers <- ps_tilt(
      dat$mu,
      "dose_overlap",
      .exposure = dat$a,
      .density = spec
    )
    from_lm <- ps_tilt(fit, "dose_overlap", .density = spec)
    from_glm <- ps_tilt(fit_glm, "dose_overlap", .density = spec)

    expect_identical(from_lm, from_numbers, label = family)
    expect_equal(from_glm, from_numbers, tolerance = 1e-12, label = family)
    expect_equal(
      from_lm / exp(hand$log_cond),
      as.numeric(wt_dose_overlap(fit, .density = spec)),
      tolerance = 1e-12,
      label = family
    )
    expect_equal(
      from_glm / exp(hand$log_cond),
      as.numeric(wt_dose_overlap(fit_glm, .density = spec)),
      tolerance = 1e-12,
      label = family
    )
  }
})

test_that("the dose_overlap tilt at a dose is T(a0, x) from the formula", {
  dat <- tilt_dose_data()
  a0 <- 0.7

  for (family in names(tilt_ato_families())) {
    spec <- tilt_ato_families()[[family]]
    hand <- tilt_hand_densities(dat$a, dat$mu, spec)
    log_cond <- tilt_log_density(spec, (a0 - dat$mu) / hand$sigma) -
      log(hand$sigma)
    log_marginal <- tilt_log_density(spec, (a0 - hand$mu_a) / hand$sigma_a) -
      log(hand$sigma_a)
    f_cond <- exp(log_cond)
    f_marginal <- exp(log_marginal)

    expect_equal(
      ps_tilt(
        dat$mu,
        "dose_overlap",
        .exposure = dat$a,
        .density = spec,
        .at = a0
      ),
      f_cond * f_marginal / (f_cond + f_marginal),
      tolerance = 1e-12,
      label = family
    )

    # Under the integrated numerator the marginal density at one dose is the
    # average of the conditional densities there, taken exactly.
    f_integrated <- mean(f_cond)
    expect_equal(
      ps_tilt(
        dat$mu,
        "dose_overlap",
        .exposure = dat$a,
        .density = spec,
        numerator = "integrated",
        .at = a0
      ),
      f_cond * f_integrated / (f_cond + f_integrated),
      tolerance = 1e-12,
      label = paste(family, "integrated")
    )
  }
})

test_that("the dose_overlap tilt at a unit's own dose is its tilt there", {
  dat <- tilt_dose_data()
  own <- ps_tilt(dat$mu, "dose_overlap", .exposure = dat$a)

  for (k in c(1, 17, 250)) {
    at_k <- ps_tilt(dat$mu, "dose_overlap", .exposure = dat$a, .at = dat$a[k])
    expect_equal(at_k[k], own[k], tolerance = 1e-12, label = paste("unit", k))
  }
})

test_that("the dose_overlap tilt at a dose standardizes a g-computation estimate", {
  dat <- tilt_dose_data()
  dose_model <- lm(a ~ x1 + x2 + x3, data = dat)
  outcome_model <- lm(y ~ a * x1 + x2 + I(x3^2), data = dat)
  a0 <- -0.5

  predicted <- predict(outcome_model, transform(dat, a = a0))
  tilt <- ps_tilt(dose_model, "dose_overlap", .at = a0)
  estimate <- weighted.mean(predicted, tilt)

  hand <- tilt_hand_densities(dat$a, dat$mu, dens_normal())
  f_cond <- stats::dnorm(a0, dat$mu, hand$sigma)
  f_marginal <- stats::dnorm(a0, hand$mu_a, hand$sigma_a)
  t_hand <- f_cond * f_marginal / (f_cond + f_marginal)

  expect_equal(
    estimate,
    sum(t_hand * predicted) / sum(t_hand),
    tolerance = 1e-12
  )
  # The population differs at each dose, so the estimate is not the one
  # standardized to everyone.
  expect_false(isTRUE(all.equal(estimate, mean(predicted))))
})

test_that("the dose_overlap tilt at a dose reads a kernel at that dose", {
  dat <- tilt_dose_data()

  for (numerator in c("marginal", "integrated")) {
    tilt <- ps_tilt(
      dat$mu,
      "dose_overlap",
      .exposure = dat$a,
      .density = dens_kernel(),
      numerator = numerator,
      .at = 0.3
    )
    expect_length(tilt, nrow(dat))
    expect_true(all(is.finite(tilt) & tilt >= 0), label = numerator)
    expect_true(any(tilt > 0), label = numerator)
  }
})

# The tilt at a dose under a kernel, from `stats::density()` directly: each
# estimate is fit on the standardized residuals over a range that reaches the
# point it is read at. Far from the residuals an estimate is zero, or what is
# left of zero by the rounding of the Fourier transform it is computed with, so
# which units have a tilt of exactly 0 is taken from the estimate itself.
tilt_kernel_at <- function(a, mu, a0, numerator) {
  read <- function(z, fit_on) {
    fit <- stats::density(fit_on, from = min(fit_on, z), to = max(fit_on, z))
    stats::approxfun(fit$x, fit$y)(z)
  }
  hand <- tilt_hand_densities(a, mu, dens_kernel())
  f_cond <- read((a0 - mu) / hand$sigma, (a - mu) / hand$sigma) / hand$sigma
  f_marginal <- if (numerator == "integrated") {
    mean(f_cond)
  } else {
    read((a0 - hand$mu_a) / hand$sigma_a, (a - hand$mu_a) / hand$sigma_a) /
      hand$sigma_a
  }

  ifelse(
    f_cond > 0 & f_marginal > 0,
    f_cond * f_marginal / (f_cond + f_marginal),
    0
  )
}

expect_kernel_tilt_at <- function(a, mu, a0, numerator) {
  label <- paste(numerator, "at", signif(a0, 3))
  expect_no_condition(
    tilt <- ps_tilt(
      mu,
      "dose_overlap",
      .exposure = a,
      .density = dens_kernel(),
      numerator = numerator,
      .at = a0
    )
  )
  hand <- tilt_kernel_at(a, mu, a0, numerator)

  expect_length(tilt, length(a))
  expect_true(all(is.finite(tilt) & tilt >= 0), label = label)
  expect_identical(tilt == 0, hand == 0, label = label)
  expect_true(
    all(abs(tilt[hand > 0] / hand[hand > 0] - 1) < 1e-12),
    label = label
  )
  # Nothing here is within reach of an observed dose.
  expect_true(all(tilt < 1e-12), label = label)
}

test_that("the dose_overlap tilt at a dose beyond a kernel's reach is 0", {
  dat <- withr::with_seed(21, {
    x <- matrix(stats::rnorm(3000), 1000, 3)
    a <- drop(x %*% c(0.9, 0.9, 0.45)) + stats::rnorm(1000)
    data.frame(x, a = a)
  })
  mu <- unname(fitted(lm(a ~ X1 + X2 + X3, data = dat)))

  # The marginal estimate is zero at the first dose, which used to be refused.
  for (a0 in c(max(dat$a) + c(5, 20), min(dat$a) - 20)) {
    for (numerator in c("marginal", "integrated")) {
      expect_kernel_tilt_at(dat$a, mu, a0, numerator)
    }
  }
})

test_that("a conditional kernel estimate of zero for every unit gives tilts of 0", {
  # With one fitted mean for every unit, the conditional estimate is read at
  # one point, so it can be zero for all of them at once.
  dat <- tilt_dose_data()
  mu <- rep(mean(dat$a), nrow(dat))

  for (a0 in max(dat$a) + c(5, 7, 8, 10, 20, 50)) {
    for (numerator in c("marginal", "integrated")) {
      expect_kernel_tilt_at(dat$a, mu, a0, numerator)
    }
  }
})

test_that("the weights still refuse a density that is zero everywhere", {
  dat <- tilt_dose_data()
  zero <- dens_fn(function(z) rep(0, length(z)))

  expect_error(
    wt_ate(dat$mu, dat$a, .density = zero),
    "must not be zero everywhere",
    class = "propensity_density_error"
  )
  expect_error(
    wt_ato(dat$mu, dat$a, .density = zero),
    class = "propensity_density_error"
  )
  expect_error(
    wt_dose_overlap(dat$mu, dat$a, .density = zero),
    class = "propensity_density_error"
  )
})

# ---- "ate" -------------------------------------------------------------------

test_that("the ate tilt over the conditional density is the unstabilized weight", {
  dat <- tilt_dose_data()
  fit <- lm(a ~ x1 + x2 + x3, data = dat)
  fit_glm <- glm(a ~ x1 + x2 + x3, data = dat, family = gaussian())

  for (family in names(tilt_all_families())) {
    spec <- tilt_all_families()[[family]]
    hand <- tilt_hand_densities(dat$a, dat$mu, spec)

    routes <- list(
      numbers = list(
        w = wt_ate(dat$mu, dat$a, stabilize = FALSE, .density = spec),
        tilt = ps_tilt(dat$mu, "ate", .exposure = dat$a, .density = spec)
      ),
      lm = list(
        w = wt_ate(fit, stabilize = FALSE, .density = spec),
        tilt = ps_tilt(fit, "ate", .density = spec)
      ),
      glm = list(
        w = wt_ate(fit_glm, stabilize = FALSE, .density = spec),
        tilt = ps_tilt(fit_glm, "ate", .density = spec)
      )
    )

    for (route in names(routes)) {
      tilt <- routes[[route]]$tilt
      expect_identical(tilt, rep(1, nrow(dat)))
      expect_equal(
        tilt / exp(hand$log_cond),
        as.numeric(routes[[route]]$w),
        tolerance = 1e-12,
        label = paste(family, route)
      )
    }
  }
})

# ---- missing values ----------------------------------------------------------

test_that("a unit with no fitted mean has a missing tilt and is not counted", {
  dat <- tilt_dose_data()
  mu <- dat$mu
  a <- dat$a
  mu[c(3, 40)] <- NA
  a[c(7, 90)] <- NA
  kept <- !is.na(a) & !is.na(mu)

  ato <- ps_tilt(mu, "ato", .exposure = a)
  dose <- ps_tilt(mu, "dose_overlap", .exposure = a)
  at <- ps_tilt(mu, "dose_overlap", .exposure = a, .at = 0.2)
  ate <- ps_tilt(mu, "ate", .exposure = a)

  for (tilt in list(ato, dose, at, ate)) {
    expect_true(all(is.na(tilt[c(3, 40)])))
  }

  # The ato tilt is a function of the fitted mean, so a unit with a fitted mean
  # and no exposure still has one; the tilt at a unit's own dose does not.
  expect_false(anyNA(ato[c(7, 90)]))
  expect_false(anyNA(at[c(7, 90)]))
  expect_false(anyNA(ate[c(7, 90)]))
  expect_true(all(is.na(dose[c(7, 90)])))

  # The range, the moments, and the scales run over the units with both.
  sigma <- sqrt(mean((a - mu)[kept]^2))
  mu_a <- mean(a[kept])
  sigma_a <- sqrt(mean((a[kept] - mu_a)^2))
  range <- stats::quantile(a[kept], c(0.01, 0.99), type = 7, names = FALSE)
  log_i <- tilt_log_integral(
    mu,
    sigma,
    dens_normal(),
    mu_a,
    sigma_a,
    range
  )$log_i
  expect_equal(ato, exp(-log_i - max(-log_i, na.rm = TRUE)), tolerance = 1e-12)

  w <- as.numeric(wt_dose_overlap(mu, a))
  f_cond <- stats::dnorm(a, mu, sigma)
  expect_equal(dose / f_cond, w, tolerance = 1e-12)
})

# ---- refusals ----------------------------------------------------------------

test_that("a unit alone in its cluster has a missing tilt and moves no other unit's", {
  dat <- sim_within_dose_far()
  alone <- within_dose_alone(dat)
  models <- within_dose_models(dat)
  rest <- within_dose_models(droplevels(dat[!alone, ]))$lm

  # The dose model fits such a unit exactly whatever its dose, so it has no
  # score, as in the weights the tilt is the numerator of. The tilts of the
  # other units are those from the data without it.
  for (estimand in c("ate", "ato", "dose_overlap")) {
    for (numerator in c("marginal", "integrated")) {
      for (model in names(models)) {
        label <- paste(estimand, numerator, model)
        tilt <- ps_tilt(models[[model]], estimand, numerator = numerator)
        expect_identical(is.na(tilt), alone, label = label)
        expect_equal(
          tilt[!alone],
          ps_tilt(rest, estimand, numerator = numerator),
          tolerance = 1e-10,
          label = label
        )
      }
    }
  }
  expect_equal(
    ps_tilt(models$lm, "dose_overlap", .at = 0.5)[!alone],
    ps_tilt(rest, "dose_overlap", .at = 0.5),
    tolerance = 1e-10
  )

  # Over the conditional density, the tilt is the weight.
  a <- dat$a[!alone]
  mu <- unname(stats::fitted(models$lm))[!alone]
  f_cond <- stats::dnorm(a, mu, sqrt(mean((a - mu)^2)))
  expect_equal(
    ps_tilt(models$lm, "dose_overlap")[!alone] / f_cond,
    as.double(wt_dose_overlap(models$lm))[!alone],
    tolerance = 1e-10
  )

  withr::local_options(propensity.quiet = FALSE)
  expect_snapshot(
    invisible(ps_tilt(models$lm, "dose_overlap", .exposure = dat$a))
  )
})

test_that("an exposure that is binary or categorical is refused with a numeric score", {
  ps <- withr::with_seed(5, stats::runif(200, 0.2, 0.8))
  z <- withr::with_seed(6, stats::rbinom(200, 1, ps))
  arm <- withr::with_seed(7, sample(c("a", "b", "c"), 200, replace = TRUE))

  expect_error(
    ps_tilt(ps, "ato", .exposure = z),
    class = "propensity_tilt_exposure_error"
  )
  expect_error(
    ps_tilt(ps, "ato", .exposure = arm),
    class = "propensity_tilt_exposure_error"
  )
  expect_propensity_error(ps_tilt(ps, "ato", .exposure = z))
})

test_that("exposure_type = 'continuous' needs an exposure", {
  dat <- tilt_dose_data()

  expect_error(
    ps_tilt(dat$mu, "ato", exposure_type = "continuous"),
    class = "propensity_tilt_exposure_error"
  )
  expect_propensity_error(ps_tilt(dat$mu, "ato", exposure_type = "continuous"))
})

test_that("a dose with few distinct values is refused under auto and accepted when named", {
  dat <- tilt_dose_data(n = 400)
  few <- rep(1:4, length.out = nrow(dat))

  expect_error(
    ps_tilt(dat$mu, "ato", .exposure = few),
    class = "propensity_tilt_exposure_error"
  )
  expect_propensity_error(ps_tilt(dat$mu, "ato", .exposure = few))

  tilt <- ps_tilt(
    dat$mu,
    "ato",
    .exposure = few,
    exposure_type = "continuous"
  )
  expect_identical(max(tilt), 1)
  expect_true(all(tilt > 0))
})

test_that(".at is refused for every tilt but dose_overlap, and must be one finite number", {
  dat <- tilt_dose_data()

  expect_error(
    ps_tilt(dat$mu, "ato", .exposure = dat$a, .at = 0),
    class = "propensity_tilt_at_error"
  )
  expect_error(
    ps_tilt(dat$mu, "ate", .exposure = dat$a, .at = 0),
    class = "propensity_tilt_at_error"
  )
  expect_error(
    ps_tilt(dat$mu[1:10] / 10 + 0.5, "ato", .at = 0),
    class = "propensity_tilt_at_error"
  )
  for (bad in list(c(0, 1), NA_real_, Inf, "a", numeric())) {
    expect_error(
      ps_tilt(dat$mu, "dose_overlap", .exposure = dat$a, .at = bad),
      class = "propensity_tilt_at_error"
    )
  }

  expect_propensity_error(ps_tilt(dat$mu, "ato", .exposure = dat$a, .at = 0))
  expect_propensity_error(
    ps_tilt(dat$mu, "dose_overlap", .exposure = dat$a, .at = c(0, 1))
  )
})

test_that("the tilts that need levels are refused for a dose, and dose_overlap for levels", {
  dat <- tilt_dose_data()
  fit <- lm(a ~ x1 + x2 + x3, data = dat)
  ps <- withr::with_seed(5, stats::runif(20, 0.2, 0.8))

  for (estimand in c("att", "atu", "atm", "entropy")) {
    expect_error(
      ps_tilt(fit, estimand),
      class = "propensity_unknown_estimand_error"
    )
  }
  expect_error(
    ps_tilt(ps, "dose_overlap"),
    class = "propensity_unknown_estimand_error"
  )
  expect_error(
    ps_tilt(tilt_ps_matrix_continuous(), "dose_overlap"),
    class = "propensity_unknown_estimand_error"
  )

  expect_propensity_error(ps_tilt(fit, "att"))
  expect_propensity_error(ps_tilt(ps, "dose_overlap"))
})

test_that("alpha is refused for the tilts that read no dose range", {
  dat <- tilt_dose_data()

  for (estimand in c("ate", "dose_overlap")) {
    expect_error(
      ps_tilt(dat$mu, estimand, .exposure = dat$a, alpha = 0.05),
      class = "propensity_tilt_alpha_error"
    )
    # The default is let through, as for a binary exposure.
    expect_no_error(
      ps_tilt(dat$mu, estimand, .exposure = dat$a, alpha = 0.01)
    )
  }
  for (bad in list(-0.1, 0.5, NA_real_, c(0.01, 0.05), "a")) {
    expect_error(
      ps_tilt(dat$mu, "ato", .exposure = dat$a, alpha = bad),
      class = "propensity_tilt_alpha_error"
    )
  }

  expect_propensity_error(
    ps_tilt(dat$mu, "dose_overlap", .exposure = dat$a, alpha = 0.05)
  )
})

test_that("the ato tilt refuses what wt_ato() refuses", {
  dat <- tilt_dose_data()
  narrow <- tilt_dose_data(scenario = "poor")

  expect_error(
    ps_tilt(dat$mu, "ato", .exposure = dat$a, .density = "kernel"),
    class = "propensity_tilt_kernel_error"
  )
  expect_error(
    ps_tilt(
      dat$mu,
      "ato",
      .exposure = dat$a,
      numerator = "integrated",
      alpha = 0
    ),
    class = "propensity_tilt_divergent_error"
  )
  expect_error(
    ps_tilt(narrow$mu, "ato", .exposure = narrow$a, alpha = 0),
    class = "propensity_tilt_divergent_error"
  )
  expect_error(
    ps_tilt(
      narrow$mu,
      "ato",
      .exposure = narrow$a,
      alpha = 0,
      .density = dens_fn(stats::dnorm)
    ),
    class = "propensity_tilt_divergent_error"
  )

  # The messages are those of wt_ato().
  expect_identical(
    conditionMessage(rlang::catch_cnd(
      ps_tilt(dat$mu, "ato", .exposure = dat$a, .density = "kernel")
    )),
    conditionMessage(rlang::catch_cnd(
      wt_ato(dat$mu, dat$a, .density = "kernel")
    ))
  )
  expect_identical(
    conditionMessage(rlang::catch_cnd(
      ps_tilt(narrow$mu, "ato", .exposure = narrow$a, alpha = 0)
    )),
    conditionMessage(rlang::catch_cnd(
      wt_ato(narrow$mu, narrow$a, alpha = 0)
    ))
  )

  expect_propensity_error(
    ps_tilt(dat$mu, "ato", .exposure = dat$a, .density = "kernel")
  )
  expect_propensity_error(
    ps_tilt(narrow$mu, "ato", .exposure = narrow$a, alpha = 0)
  )
})

test_that("an exposure that does not vary is refused by every continuous tilt", {
  mu <- withr::with_seed(8, stats::rnorm(200))
  flat <- rep(1, 200)

  expect_error(
    ps_tilt(mu, "ato", .exposure = flat, exposure_type = "continuous"),
    class = "propensity_tilt_alpha_error"
  )
  expect_error(
    ps_tilt(
      mu,
      "ato",
      .exposure = flat,
      exposure_type = "continuous",
      alpha = 0
    ),
    class = "propensity_density_error"
  )
  expect_error(
    ps_tilt(mu, "dose_overlap", .exposure = flat, exposure_type = "continuous"),
    class = "propensity_density_error"
  )
  expect_error(
    ps_tilt(
      mu,
      "dose_overlap",
      .exposure = flat,
      exposure_type = "continuous",
      .at = 1
    ),
    class = "propensity_density_error"
  )

  expect_propensity_error(
    ps_tilt(
      mu,
      "ato",
      .exposure = flat,
      exposure_type = "continuous",
      alpha = 0
    )
  )
  expect_propensity_error(
    ps_tilt(
      mu,
      "dose_overlap",
      .exposure = flat,
      exposure_type = "continuous",
      .at = 1
    )
  )
})

test_that("wt_ato() names an exposure that does not vary when alpha = 0", {
  mu <- withr::with_seed(8, stats::rnorm(200))
  flat <- rep(1, 200)

  expect_error(
    wt_ato(mu, flat, exposure_type = "continuous", alpha = 0),
    class = "propensity_density_error"
  )
  expect_propensity_error(
    wt_ato(mu, flat, exposure_type = "continuous", alpha = 0)
  )
})

test_that("one unit with an exposure and a fitted mean is refused for its missing fitted means", {
  dat <- tilt_dose_data(n = 200)
  mu <- rep(NA_real_, 200)
  mu[5] <- dat$mu[5]

  for (estimand in c("ato", "dose_overlap")) {
    expect_error(
      ps_tilt(mu, estimand, .exposure = dat$a),
      class = "propensity_tilt_exposure_error"
    )
  }
  expect_error(
    ps_tilt(mu, "dose_overlap", .exposure = dat$a, .at = 0),
    class = "propensity_tilt_exposure_error"
  )
  expect_error(
    ps_tilt(rep(NA_real_, 200), "dose_overlap", .exposure = dat$a, .at = 0),
    class = "propensity_tilt_exposure_error"
  )
})

test_that("a named or vector integrated numerator gives a dose model the tilt of the string", {
  dat <- offset_intercept_data(1.7e9, 100)
  for (estimand in c("ato", "dose_overlap")) {
    tilt <- function(numerator) {
      ps_tilt(dat$fit, estimand, numerator = numerator, .density = "laplace")
    }
    plain <- tilt("integrated")

    expect_identical(tilt(c(method = "integrated")), plain, label = estimand)
    expect_identical(tilt(c("integrated", "marginal")), plain, label = estimand)
  }
})

test_that("the existing refusals of a continuous exposure reach ps_tilt()", {
  dat <- tilt_dose_data()
  a_inf <- dat$a
  a_inf[4] <- Inf

  expect_error(
    ps_tilt(dat$mu, "dose_overlap", .exposure = a_inf),
    class = "propensity_density_error"
  )
  expect_error(
    ps_tilt(dat$mu, "ato", .exposure = a_inf),
    class = "propensity_density_error"
  )
  expect_error(
    ps_tilt(
      dat$mu,
      "dose_overlap",
      .exposure = dat$a,
      .sigma = 1,
      numerator = "integrated"
    ),
    class = "propensity_numerator_error"
  )
  expect_error(
    ps_tilt(dat$mu, "ato", .exposure = dat$a, .sigma = "a"),
    class = "propensity_sigma_error"
  )
  expect_error(
    ps_tilt(dat$mu, "ato", .exposure = dat$a[-1]),
    class = "propensity_length_error"
  )

  # A conditional density of zero at a unit's own dose.
  uniform <- dens_fn(function(z) stats::dunif(z, -1.5, 1.5))
  expect_error(
    ps_tilt(dat$mu, "dose_overlap", .exposure = dat$a, .density = uniform),
    class = "propensity_density_error"
  )
})

test_that("a focal level is refused for a continuous tilt", {
  dat <- tilt_dose_data()

  expect_error(
    ps_tilt(dat$mu, "ato", .exposure = dat$a, .focal_level = 1),
    class = "propensity_tilt_focal_error"
  )
  expect_propensity_error(
    ps_tilt(dat$mu, "ato", .exposure = dat$a, .focal_level = 1)
  )
})

test_that("a per-unit scale is accepted by the continuous tilts", {
  dat <- tilt_dose_data()
  sigma <- withr::with_seed(9, stats::runif(nrow(dat), 0.9, 1.2))

  tilt <- ps_tilt(dat$mu, "dose_overlap", .exposure = dat$a, .sigma = sigma)
  w <- as.numeric(wt_dose_overlap(dat$mu, dat$a, .sigma = sigma))
  expect_equal(
    tilt / stats::dnorm(dat$a, dat$mu, sigma),
    w,
    tolerance = 1e-12
  )

  ato <- ps_tilt(dat$mu, "ato", .exposure = dat$a, .sigma = sigma)
  expect_identical(max(ato), 1)
})

# ---- binary and categorical tilts --------------------------------------------

test_that("the continuous arguments are refused for a binary or categorical tilt", {
  ps <- withr::with_seed(5, stats::runif(20, 0.2, 0.8))
  probs <- tilt_ps_matrix_continuous()

  for (scores in list(ps, probs)) {
    expect_error(
      ps_tilt(scores, "ato", .sigma = 1),
      class = "propensity_sigma_error"
    )
    expect_error(
      ps_tilt(scores, "ato", .density = "laplace"),
      class = "propensity_density_error"
    )
    expect_error(
      ps_tilt(scores, "ato", numerator = "integrated"),
      class = "propensity_numerator_error"
    )
    expect_error(
      ps_tilt(scores, "ato", alpha = 0.05),
      class = "propensity_tilt_alpha_error"
    )
    expect_error(
      ps_tilt(scores, "ato", .at = 1),
      class = "propensity_tilt_at_error"
    )
  }

  expect_error(
    ps_tilt(probs, "ato", .exposure = c("a", "b")),
    class = "propensity_tilt_exposure_error"
  )
  expect_error(
    ps_tilt(probs, "ato", exposure_type = "continuous"),
    class = "propensity_tilt_exposure_error"
  )
  expect_error(
    ps_tilt(as.data.frame(probs), "ato", .exposure = c("a", "b")),
    class = "propensity_tilt_exposure_error"
  )

  expect_propensity_error(ps_tilt(ps, "ato", .sigma = 1))
  expect_propensity_error(ps_tilt(ps, "ato", .density = "laplace"))
  expect_propensity_error(ps_tilt(ps, "ato", numerator = "integrated"))
  expect_propensity_error(ps_tilt(ps, "ato", alpha = 0.05))
  expect_propensity_error(ps_tilt(probs, "ato", .exposure = c("a", "b")))
})

test_that("the defaults of the continuous arguments are accepted for a binary tilt", {
  ps <- withr::with_seed(5, stats::runif(20, 0.2, 0.8))

  expect_identical(
    ps_tilt(
      ps,
      "ato",
      .density = dens_normal(),
      numerator = "marginal",
      alpha = 0.01
    ),
    ps_tilt(ps, "ato")
  )
})

test_that("a binomial fit reads no exposure and takes no continuous route", {
  dat <- tilt_dose_data(n = 200)
  dat$z <- withr::with_seed(10, stats::rbinom(200, 1, stats::plogis(dat$x1)))
  fit <- glm(z ~ x1, data = dat, family = binomial())

  expect_error(
    ps_tilt(fit, "ato", .exposure = dat$z),
    class = "propensity_tilt_exposure_error"
  )
  expect_error(
    ps_tilt(fit, "ato", exposure_type = "continuous"),
    class = "propensity_tilt_exposure_error"
  )
  expect_error(
    ps_tilt(fit, "ato", .sigma = 1),
    class = "propensity_sigma_error"
  )
  expect_propensity_error(ps_tilt(fit, "ato", exposure_type = "continuous"))
})

test_that("a gaussian glm of a binary exposure keeps its family refusal", {
  dat <- tilt_dose_data(n = 200)
  dat$z <- withr::with_seed(10, stats::rbinom(200, 1, stats::plogis(dat$x1)))
  fit <- glm(z ~ x1, data = dat, family = gaussian())

  expect_error(ps_tilt(fit, "ato"), class = "propensity_model_family_error")
  expect_error(
    ps_tilt(fit, "ato", .exposure = dat$z),
    class = "propensity_tilt_exposure_error"
  )
})
