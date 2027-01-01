# Overlap weights for a continuous exposure, from `wt_ato()`:
#
#   w_i = 1{q_lo <= A_i <= q_hi} * h_i * f(A_i) / f(A_i | x_i),
#
# with h_i = 1 / I_i the tilt of the integral tested in `test-tilt-integral.R`,
# taken relative to its largest value among the units inside the dose range,
# and q_lo and q_hi the `alpha` and `1 - alpha` quantiles of the exposure. The
# weights are checked against `hand_ato_normal()` in `helper-tilt.R`, which
# assembles them from the formula, and against what the record and the message
# report about them.

# `wt_*()` on a trimmed propensity score warns that the model was never refit,
# which is beside the point of the stored weights.
muffle_no_refit <- function(expr) {
  withCallingHandlers(
    expr,
    propensity_no_refit_warning = function(cnd) invokeRestart("muffleWarning")
  )
}

ato_data <- function(n = 500, seed = 101, scenario = "good") {
  dat <- paper_scenario(scenario, n, seed)
  dat$mu <- unname(fitted(lm(a ~ x1 + x2 + x3, data = dat)))
  dat
}

# ---- 10.3.1: every route gives the same weights ------------------------------

test_that("wt_ato() gives the same weights from a model, fitted means, and a data frame", {
  dat <- ato_data()
  fit <- lm(a ~ x1 + x2 + x3, data = dat)

  from_model <- wt_ato(fit)
  from_means <- wt_ato(dat$mu, dat$a)
  from_frame <- wt_ato(data.frame(mu = dat$mu), dat$a)
  from_glm <- wt_ato(glm(a ~ x1 + x2 + x3, data = dat, family = gaussian()))

  expect_s3_class(from_model, "psw")
  expect_identical(as.numeric(from_means), as.numeric(from_model))
  expect_identical(as.numeric(from_frame), as.numeric(from_model))
  expect_equal(as.numeric(from_glm), as.numeric(from_model), tolerance = 1e-12)
  expect_identical(
    as.numeric(wt_ato(dat$mu, dat$a, exposure_type = "continuous")),
    as.numeric(from_model)
  )
})

test_that("wt_ato() reads a robust linear model as it reads lm()", {
  skip_if_not_installed("MASS")
  dat <- ato_data()
  fit <- MASS::rlm(a ~ x1 + x2 + x3, data = dat)

  expect_identical(
    as.numeric(wt_ato(fit)),
    as.numeric(wt_ato(unname(fitted(fit)), dat$a))
  )
})

# ---- 10.3.2: the weights are the formula -------------------------------------

test_that("wt_ato() is the in-range tilt times the density ratio, up to one constant", {
  for (scenario in c("good", "moderate")) {
    dat <- ato_data(scenario = scenario)
    w <- as.numeric(wt_ato(dat$mu, dat$a))
    hand <- hand_ato_normal(dat$a, dat$mu)

    tilt_ratio <- exp(-hand$log_i) *
      stats::dnorm(dat$a, hand$mu_a, hand$sigma_a) /
      stats::dnorm(dat$a, dat$mu, hand$sigma)
    inside <- hand$inside & tilt_ratio > 0
    c_hat <- w[inside] / tilt_ratio[inside]

    # Both sides are the same arithmetic in a different order, so what is left
    # is rounding.
    expect_lt(max(abs(c_hat / c_hat[1] - 1)), 1e-12, label = scenario)
    expect_equal(w, hand$weights, tolerance = 1e-12, info = scenario)
  }
})

test_that("the largest in-range tilt sets the scale of the weights", {
  dat <- ato_data()
  w <- wt_ato(dat$mu, dat$a)
  hand <- hand_ato_normal(dat$a, dat$mu)

  expect_identical(density_meta(w)$log_tilt_max, hand$log_tilt_max)
  expect_identical(max(-hand$log_i[hand$inside] - hand$log_tilt_max), 0)
})

# ---- 10.3.3: the units outside the range -------------------------------------

test_that("units outside the dose range have weight exactly 0", {
  expected <- c(`1000` = 20L, `1002` = 22L, `137` = 4L, `1001` = 20L)

  for (n in as.integer(names(expected))) {
    dat <- ato_data(n = n, seed = n)
    w <- wt_ato(dat$mu, dat$a)
    range <- stats::quantile(dat$a, c(0.01, 0.99), type = 7, names = FALSE)
    outside <- dat$a < range[1] | dat$a > range[2]

    expect_identical(as.numeric(w)[outside], rep(0, sum(outside)))
    expect_true(all(as.numeric(w)[!outside] > 0))
    expect_identical(density_meta(w)$n_outside, sum(outside))
    expect_identical(
      density_meta(w)$n_outside,
      unname(expected[as.character(n)]),
      label = paste("n =", n)
    )
  }

  n <- withr::with_seed(7, sample(150:3000, 1))
  dat <- ato_data(n = n, seed = 8)
  expect_lte(abs(density_meta(wt_ato(dat$mu, dat$a))$n_outside - 0.02 * n), 2)
})

test_that("a heaped dose counts only the units strictly outside the range", {
  dat <- ato_data(n = 1000, seed = 31)
  rounded <- round(dat$a, 1)

  w <- wt_ato(dat$mu, rounded, exposure_type = "continuous")
  range <- stats::quantile(rounded, c(0.01, 0.99), type = 7, names = FALSE)
  strictly <- sum(rounded < range[1] | rounded > range[2])

  expect_identical(density_meta(w)$n_outside, strictly)
  expect_lt(strictly, 20)
  expect_identical(sum(as.numeric(w) == 0), strictly)
})

test_that("a heaped dose is read as categorical unless the type is named", {
  dat <- ato_data(n = 1000, seed = 31)
  rounded <- round(dat$a, 1)

  expect_identical(
    causalgenerics::detect_exposure_type(rounded, announce = FALSE),
    "categorical"
  )
  expect_error(wt_ato(dat$mu, rounded), class = "propensity_error")
})

# ---- 10.3.4: the record ------------------------------------------------------

test_that("overlap weights for a dose record the dose range they were built on", {
  dat <- ato_data()
  w <- wt_ato(dat$mu, dat$a)
  meta <- density_meta(w)
  hand <- hand_ato_normal(dat$a, dat$mu)

  expect_identical(estimand(w), "ato")
  expect_identical(exposure_type(w), "continuous")
  expect_false(is_stabilized(w))

  expect_s3_class(meta, "propensity_density_meta")
  expect_identical(meta$density$family, "normal")
  expect_identical(meta$numerator, "marginal")
  expect_identical(meta$sigma, "pooled")
  expect_null(meta$sigma_value)
  expect_identical(meta$alpha, 0.01)
  expect_identical(meta$dose_range, hand$dose_range)
  expect_identical(meta$n_outside, sum(!hand$inside))
  expect_identical(meta$log_tilt_max, hand$log_tilt_max)

  expect_identical(
    vctrs::vec_ptype_full(w),
    "psw{estimand = ato, alpha = 0.01}"
  )
  expect_identical(vctrs::vec_ptype_abbr(w), "psw{ato}")

  expect_snapshot(print(meta))
})

test_that("a dose range of every dose is recorded and printed as such", {
  dat <- ato_data()
  w <- wt_ato(dat$mu, dat$a, alpha = 0)
  meta <- density_meta(w)

  expect_identical(meta$alpha, 0)
  expect_identical(meta$dose_range, c(-Inf, Inf))
  expect_identical(meta$n_outside, 0L)
  expect_true(all(as.numeric(w) > 0))
  expect_identical(vctrs::vec_ptype_full(w), "psw{estimand = ato, alpha = 0}")

  expect_snapshot(print(meta))
})

test_that("binary and categorical overlap weights print no dose range", {
  ps <- withr::with_seed(3, stats::runif(20, 0.2, 0.8))
  z <- withr::with_seed(4, stats::rbinom(20, 1, ps))

  expect_identical(
    vctrs::vec_ptype_full(wt_ato(ps, z)),
    "psw{estimand = ato}"
  )
  expect_null(density_meta(wt_ato(ps, z)))
})

test_that("the record of ATE weights and of a joint dose component is unchanged", {
  dat <- ato_data()
  w <- muffle_variance_warning(wt_ate(dat$mu, dat$a, stabilize = TRUE))
  ate_names <- c(
    "density",
    "numerator",
    "sigma",
    "sigma_value",
    "numerator_model"
  )

  expect_identical(names(density_meta(w)), ate_names)
  expect_identical(density_meta(w)$numerator, "marginal")
  expect_identical(density_meta(w)$sigma, "pooled")
  expect_null(density_meta(w)$sigma_value)
  expect_null(density_meta(w)$numerator_model)

  withr::local_seed(5)
  z <- rbinom(nrow(dat), 1, plogis(0.3 * dat$x1))
  dat$d <- 0.4 * dat$x1 - 0.5 * z + rnorm(nrow(dat))
  w_z <- wt_ate(glm(z ~ x1, data = dat, family = binomial()))
  w_d <- muffle_variance_warning(
    wt_ate(lm(d ~ z * x1, data = dat), stabilize = TRUE)
  )
  joint <- wt_joint(w_z, w_d, exposure_type = c("binary", "continuous"))
  component <- attr(joint, "joint_wt_meta")$density[[2]]

  expect_identical(names(component), ate_names)
  expect_identical(component$numerator, "marginal")
  expect_identical(component$sigma, "pooled")
})

test_that("subsetting keeps the record", {
  dat <- ato_data()
  w <- wt_ato(dat$mu, dat$a)

  expect_identical(density_meta(w[1:10]), density_meta(w))
})

# ---- 10.3.5: weights built at two values of alpha ----------------------------

test_that("weights built at two values of alpha do not combine their records", {
  dat <- ato_data()
  w1 <- wt_ato(dat$mu, dat$a)
  w5 <- wt_ato(dat$mu, dat$a, alpha = 0.05)

  expect_warning(
    product <- w1 * w5,
    class = "propensity_metadata_conflict_warning"
  )
  expect_null(density_meta(product))

  expect_warning(
    combined <- c(w1, w5),
    class = "propensity_coercion_warning"
  )
  expect_false(inherits(combined, "psw"))
  expect_type(combined, "double")

  expect_warning(
    ptype <- vctrs::vec_ptype2(w1, w5),
    class = "propensity_coercion_warning"
  )
  expect_identical(ptype, double())

  # Weights built the same way agree, and keep their record when combined.
  again <- wt_ato(dat$mu, dat$a)
  expect_identical(density_meta(w1 * again)$alpha, 0.01)
  expect_identical(density_meta(c(w1, again))$alpha, 0.01)
})

# ---- 10.3.6: the message -----------------------------------------------------

test_that("wt_ato() reports the dose range and the effective sample size", {
  withr::local_options(propensity.quiet = FALSE)
  dat <- ato_data()

  # Catching the message stops the call, so the weights come from a second one.
  w <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ato(dat$mu, dat$a, exposure_type = "continuous")
  )
  cnd <- rlang::catch_cnd(
    wt_ato(dat$mu, dat$a, exposure_type = "continuous"),
    classes = "propensity_tilt_dose_range_message"
  )
  expect_s3_class(cnd, "propensity_tilt_dose_range_message")

  inside <- as.numeric(w)[as.numeric(w) > 0]
  ess <- sum(inside)^2 / sum(inside^2)
  expect_equal(cnd$ess, ess, tolerance = 1e-12)
  expect_identical(cnd$n_inside, length(inside))
  expect_identical(cnd$n_outside, density_meta(w)$n_outside)
  expect_match(conditionMessage(cnd), as.character(round(ess)), fixed = TRUE)
  expect_match(conditionMessage(cnd), "was not supplied", fixed = TRUE)

  supplied <- rlang::catch_cnd(
    wt_ato(dat$mu, dat$a, exposure_type = "continuous", alpha = 0.01),
    classes = "propensity_tilt_dose_range_message"
  )
  expect_no_match(conditionMessage(supplied), "was not supplied", fixed = TRUE)

  expect_snapshot(
    w <- wt_ato(dat$mu, dat$a, exposure_type = "continuous")
  )
  expect_snapshot(
    w <- wt_ato(dat$mu, dat$a, exposure_type = "continuous", alpha = 0.05)
  )
  expect_snapshot(
    w <- wt_ato(dat$mu, dat$a, exposure_type = "continuous", alpha = 0)
  )
})

test_that("the model and data frame routes know whether alpha was supplied", {
  withr::local_options(propensity.quiet = FALSE)
  dat <- ato_data()
  fit <- lm(a ~ x1 + x2 + x3, data = dat)
  fit_glm <- glm(a ~ x1 + x2 + x3, data = dat, family = gaussian())

  defaulted <- function(expr) {
    cnd <- rlang::catch_cnd(
      expr,
      classes = "propensity_tilt_dose_range_message"
    )
    grepl("was not supplied", conditionMessage(cnd), fixed = TRUE)
  }

  # The exposure is passed so the model route announces nothing else.
  expect_true(defaulted(wt_ato(fit, dat$a, exposure_type = "continuous")))
  expect_false(defaulted(wt_ato(
    fit,
    dat$a,
    exposure_type = "continuous",
    alpha = 0.01
  )))
  expect_true(defaulted(wt_ato(fit_glm, dat$a, exposure_type = "continuous")))
  expect_false(defaulted(wt_ato(
    fit_glm,
    dat$a,
    exposure_type = "continuous",
    alpha = 0.01
  )))
  expect_true(defaulted(
    wt_ato(data.frame(mu = dat$mu), dat$a, exposure_type = "continuous")
  ))
  expect_false(defaulted(
    wt_ato(
      data.frame(mu = dat$mu),
      dat$a,
      exposure_type = "continuous",
      alpha = 0.02
    )
  ))
})

test_that("the dose range message is silenced by propensity.quiet", {
  withr::local_options(propensity.quiet = TRUE)
  dat <- ato_data()

  expect_silent(wt_ato(dat$mu, dat$a))
})

# ---- 10.3.10: missing values -------------------------------------------------

test_that("a unit with no exposure or fitted mean has a missing weight and is not counted", {
  dat <- ato_data()
  a <- dat$a
  mu <- dat$mu
  a[3] <- NA
  mu[c(7, 11)] <- NA

  w <- wt_ato(mu, a, exposure_type = "continuous")
  kept <- !is.na(a) & !is.na(mu)
  complete <- wt_ato(mu[kept], a[kept], exposure_type = "continuous")

  expect_identical(which(is.na(as.numeric(w))), c(3L, 7L, 11L))
  expect_identical(as.numeric(w)[kept], as.numeric(complete))
  expect_identical(
    density_meta(w)$dose_range,
    density_meta(complete)$dose_range
  )
  expect_identical(density_meta(w)$n_outside, density_meta(complete)$n_outside)
})

# ---- 10.3.11: binary and categorical weights are unchanged -------------------

test_that("a unit alone in its cluster has a missing weight and is in neither the range nor the moments", {
  dat <- sim_within_dose_far()
  alone <- within_dose_alone(dat)
  models <- within_dose_models(dat)
  rest <- within_dose_models(droplevels(dat[!alone, ]))$lm

  # The dose model fits such a unit exactly whatever its dose, so it has no
  # score. The weights of the other units, and all that is recorded with them,
  # are those from the data without it.
  for (numerator in c("marginal", "integrated")) {
    reference <- wt_ato(rest, numerator = numerator)
    for (model in names(models)) {
      label <- paste(numerator, model)
      w <- wt_ato(models[[model]], numerator = numerator)
      expect_identical(is.na(as.double(w)), alone, label = label)
      expect_equal(
        as.double(w)[!alone],
        as.double(reference),
        tolerance = 1e-10,
        label = label
      )
      meta <- density_meta(w)
      expected <- density_meta(reference)
      expect_identical(meta$dose_range, expected$dose_range, label = label)
      expect_identical(meta$n_outside, expected$n_outside, label = label)
      expect_equal(
        meta$log_tilt_max,
        expected$log_tilt_max,
        tolerance = 1e-10,
        label = label
      )
    }
  }

  # By hand, from the fitted means of the 150 units that have a score.
  a <- dat$a[!alone]
  hand <- hand_ato_normal(a, unname(stats::fitted(models$lm))[!alone])
  w <- wt_ato(models$lm)
  expect_equal(as.double(w)[!alone], hand$weights, tolerance = 1e-10)
  expect_identical(density_meta(w)$dose_range, hand$dose_range)
  expect_identical(density_meta(w)$n_outside, 4L)

  withr::local_options(propensity.quiet = FALSE)
  expect_message(
    wt_ato(models$lm, .exposure = dat$a, alpha = 0.01),
    "3 units are fit exactly",
    class = "propensity_wt_within_dropped_message"
  ) |>
    suppressMessages()
})

test_that("binary and categorical overlap weights equal the stored ones", {
  fixture <- readRDS(test_path("fixtures", "ato-binary-categorical.rds"))
  binary <- fixture$binary
  stored <- fixture$weights

  fit_glm <- glm(z ~ x, data = binary, family = binomial())
  ps <- unname(fitted(fit_glm))

  expect_identical(wt_ato(ps, binary$z), stored$numeric)
  expect_identical(wt_ato(ps, binary$z, .focal_level = 0), stored$numeric_focal)
  expect_identical(
    wt_ato(data.frame(p0 = 1 - ps, p1 = ps), binary$z),
    stored$data_frame
  )
  expect_identical(wt_ato(fit_glm), stored$glm)
  expect_identical(
    muffle_no_refit(
      wt_ato(ps_trim(ps, lower = 0.3, upper = 0.7), binary$z)
    ),
    stored$trimmed
  )
  expect_identical(
    wt_ato(ps_trunc(ps, lower = 0.3, upper = 0.7), binary$z),
    stored$truncated
  )

  skip_if_not_installed("nnet")
  fit_multinom <- nnet::multinom(k ~ x, data = binary, trace = FALSE)
  expect_identical(
    wt_ato(fitted(fit_multinom), binary$k, exposure_type = "categorical"),
    stored$categorical
  )
  expect_identical(wt_ato(fit_multinom), stored$multinom)

  clustered <- fixture$clustered
  fit_within <- within_logit(z ~ x, cluster = cl, data = clustered)
  expect_identical(wt_ato(fit_within), stored$within_logit)

  skip_if_not_installed("lme4")
  fit_glmer <- lme4::glmer(
    z ~ x + (1 | cl),
    data = clustered,
    family = binomial()
  )
  expect_identical(wt_ato(fit_glmer), stored$glmer)
})

# ---- 10.3.12: the scale ------------------------------------------------------

test_that("a unit outside the range with the largest tilt does not set the scale", {
  dat <- ato_data(n = 400, seed = 12, scenario = "poor")
  mu <- dat$mu
  a <- dat$a

  # The unit with the largest dose is outside the range. A conditional scale
  # ten times the others' gives it by far the largest tilt, while the moments
  # and the range, which a scale per unit does not enter, stay as they were.
  sigma <- rep(sqrt(mean((a - mu)^2)), length(a))
  j <- which.max(a)
  sigma[j] <- 10 * sigma[j]

  hand <- hand_ato_normal(a, mu, sigma = sigma)
  everyone <- tilt_log_integral(
    mu,
    sigma,
    dens_normal(),
    hand$mu_a,
    hand$sigma_a,
    hand$dose_range
  )$log_i
  expect_identical(which.min(everyone), j)
  expect_false(hand$inside[j])
  # Measured log tilts: 3.4 against -126 for the largest one inside the range.
  expect_gt(-everyone[j], hand$log_tilt_max + 100)

  w <- as.numeric(wt_ato(mu, a, .sigma = sigma))
  expect_identical(w[j], 0)
  expect_equal(max(w), max(hand$weights), tolerance = 1e-12)
  expect_equal(w, hand$weights, tolerance = 1e-12)

  # No in-range weight is zero that the log-scale assembly makes positive.
  expect_identical(w[hand$inside] == 0, hand$weights[hand$inside] == 0)
  expect_true(all(is.finite(w)))
})

# ---- 10.3.2: the integrated numerator ----------------------------------------
#
# Under `numerator = "integrated"` the marginal density is the average of the
# conditional densities of the units with a fitted mean. The tilt integral
# reads it exactly at each node, and the factor f(A_i) reads it from the
# 50-point grid and spline `wt_ate()` uses, so the two places read two slightly
# different functions.

test_that("wt_ato() under the integrated numerator is the tilt times the interpolated ratio", {
  for (scenario in c("good", "moderate")) {
    dat <- ato_data(scenario = scenario)
    w <- wt_ato(dat$mu, dat$a, numerator = "integrated")
    tilt <- as.numeric(
      ps_tilt(dat$mu, "ato", .exposure = dat$a, numerator = "integrated")
    )

    s <- sqrt(mean((dat$a - dat$mu)^2))
    range <- stats::quantile(dat$a, c(0.01, 0.99), type = 7, names = FALSE)
    inside <- dat$a >= range[1] & dat$a <= range[2]
    ratio <- tilt *
      hand_integrated_marginal(dat$a, dat$mu, s) /
      stats::dnorm(dat$a, dat$mu, s)
    c_hat <- as.numeric(w)[inside] / ratio[inside]

    # Both sides are the same arithmetic in a different order, so what is left
    # is rounding.
    expect_lt(max(abs(c_hat / c_hat[1] - 1)), 1e-12, label = scenario)
    expect_identical(as.numeric(w)[!inside], rep(0, sum(!inside)))
    expect_identical(max(tilt), 1)

    meta <- density_meta(w)
    expect_identical(meta$numerator, "integrated")
    expect_identical(meta$alpha, 0.01)
    expect_identical(meta$dose_range, range)
    expect_identical(meta$n_outside, sum(!inside))
    expect_true(is.finite(meta$log_tilt_max))
  }
})

test_that("the interpolated average is within 1e-4 of the exact one at every in-range dose", {
  # Measured on the design's stack: at most 1.5e-5 relative over the in-range
  # units, in good and moderate overlap. The figure is read off the package's
  # weights: with the tilt and the conditional density divided out, what is
  # left is the constant times the interpolated average.
  for (scenario in c("good", "moderate")) {
    data <- tilt_stack_data(1, scenario)
    dm <- stats::lm(a ~ x1 + x2 + x3 + x4 + x5, data = data)
    mu <- unname(stats::fitted(dm))
    s <- sqrt(mean(stats::residuals(dm)^2))
    w <- as.numeric(wt_ato(dm, numerator = "integrated"))
    tilt <- as.numeric(ps_tilt(dm, "ato", numerator = "integrated"))

    inside <- w > 0
    read <- w[inside] * stats::dnorm(data$a, mu, s)[inside] / tilt[inside]
    spline <- hand_integrated_marginal(data$a, mu, s)[inside]
    exact <- hand_integrated_marginal(data$a, mu, s, exact = TRUE)[inside]
    c_hat <- stats::median(read / spline)

    expect_lt(max(abs(read / c_hat / exact - 1)), 1e-4, label = scenario)
  }
})

test_that("wt_ato() under the integrated numerator takes every family but the kernel", {
  dat <- ato_data(scenario = "moderate")
  range <- stats::quantile(dat$a, c(0.01, 0.99), type = 7, names = FALSE)
  outside <- dat$a < range[1] | dat$a > range[2]
  families <- list(
    normal = dens_normal(),
    t = dens_t(5),
    laplace = dens_laplace(),
    fn = dens_fn(function(z) stats::dt(z, df = 5))
  )

  for (family in names(families)) {
    w <- as.numeric(
      wt_ato(
        dat$mu,
        dat$a,
        .density = families[[family]],
        numerator = "integrated"
      )
    )
    expect_true(all(is.finite(w)), label = family)
    expect_identical(w[outside], rep(0, sum(outside)), label = family)
    expect_true(all(w[!outside] > 0), label = family)
  }

  # The t family and a density function equal to it give the same weights
  # when both are spread by the root mean square.
  expect_equal(
    as.numeric(
      wt_ato(
        dat$mu,
        dat$a,
        .density = dens_t(5, sigma_method = "rms"),
        numerator = "integrated"
      )
    ),
    as.numeric(
      wt_ato(dat$mu, dat$a, .density = families$fn, numerator = "integrated")
    ),
    tolerance = 1e-8
  )

  expect_error(
    wt_ato(dat$mu, dat$a, .density = "kernel", numerator = "integrated"),
    class = "propensity_tilt_kernel_error"
  )
})

test_that("wt_ato() under the integrated numerator gives the same weights from every route", {
  dat <- ato_data()
  fit <- lm(a ~ x1 + x2 + x3, data = dat)

  from_model <- wt_ato(fit, numerator = "integrated")
  expect_identical(
    as.numeric(wt_ato(dat$mu, dat$a, numerator = "integrated")),
    as.numeric(from_model)
  )
  expect_identical(
    as.numeric(
      wt_ato(data.frame(mu = dat$mu), dat$a, numerator = "integrated")
    ),
    as.numeric(from_model)
  )
})

test_that("a unit with no fitted mean is in no part of the integrated average", {
  dat <- ato_data()
  mu <- dat$mu
  mu[c(3, 50, 200)] <- NA
  kept <- !is.na(mu)

  w <- as.numeric(wt_ato(mu, dat$a, numerator = "integrated"))
  complete <- as.numeric(
    wt_ato(mu[kept], dat$a[kept], numerator = "integrated")
  )

  expect_true(all(is.na(w[!kept])))
  expect_identical(w[kept], complete)
})

test_that("an intercept-only dose model gives the in-range units one weight", {
  # With nothing to condition on, the average of the conditional densities is
  # the conditional density itself, so the ratio is 1 and so is every tilt.
  dat <- ato_data()
  fit <- lm(a ~ 1, data = dat)
  w <- as.numeric(wt_ato(fit, numerator = "integrated"))

  # The fitted values of an intercept-only model are constant only to within
  # the arithmetic that produced them, so the tilts agree to rounding.
  inside <- w > 0
  expect_equal(w[inside], rep(1, sum(inside)), tolerance = 1e-12)
})

test_that("an intercept-only dose model far from zero gives the in-range units their tilt alone", {
  # The model's mean is one number, so the ratio is one exactly. Its fitted
  # values span about 2e-7 of the residual scale at these offsets. Read through
  # the grid and spline instead, across the sharp peak the Laplace density has
  # at that mean, the largest weight was off by 0.033.
  for (case in offset_intercept_cases) {
    dat <- offset_intercept_data(case$offset, case$spread)
    label <- paste("offset", case$offset)
    w <- as.numeric(
      wt_ato(
        dat$fit,
        numerator = "integrated",
        alpha = 0.1,
        .density = "laplace"
      )
    )
    tilt <- as.numeric(
      ps_tilt(
        dat$fit,
        "ato",
        numerator = "integrated",
        alpha = 0.1,
        .density = "laplace"
      )
    )
    inside <- w > 0
    tilt <- tilt / max(tilt[inside])

    expect_equal(w[inside], tilt[inside], tolerance = 1e-12, label = label)
    # Against the conditional densities averaged directly, with no grid, whose
    # ratio carries the rounding of the fitted values. Measured before the
    # grid was reached here: 1.8e-7.
    expect_lt(
      max(abs(w - tilt * dat$ratio * inside)),
      1e-6,
      label = label
    )
  }
})

test_that("a named or vector integrated numerator gives a dose model the weights of the string", {
  dat <- offset_intercept_data(1.7e9, 100)
  weigh <- function(numerator) {
    wt_ato(
      dat$fit,
      numerator = numerator,
      alpha = 0.1,
      .density = "laplace"
    )
  }
  plain <- weigh("integrated")

  expect_identical(weigh(c(method = "integrated")), plain)
  expect_identical(weigh(c("integrated", "marginal")), plain)
})

test_that("fitted means that vary are not read as constant at a large dose offset", {
  # At an offset of 2^40 the fitted means span less than 1e-12 of their mean,
  # but more than twice the residual scale. Read as constant, every ratio would
  # be 1 and the largest weight would be off by 1.33.
  for (shift in c(0, 2^40)) {
    dat <- shifted_laplace_data(shift)
    w <- as.numeric(
      wt_ato(
        dat$mu,
        dat$a,
        numerator = "integrated",
        alpha = 0.1,
        .density = "laplace"
      )
    )
    tilt <- as.numeric(
      ps_tilt(
        dat$mu,
        "ato",
        .exposure = dat$a,
        numerator = "integrated",
        alpha = 0.1,
        .density = "laplace"
      )
    )
    inside <- w > 0
    expected <- tilt / max(tilt[inside]) * dat$ratio * inside

    expect_lt(
      max(abs(w - expected)),
      1e-10,
      label = paste("largest error at a shift of", shift)
    )
    if (shift == 0) {
      unshifted <- w
    }
  }

  # The grid points are rounded to the spacing of doubles near 2^40, about
  # 2.4e-4, so the two offsets read slightly different splines. Measured: the
  # largest difference between them is 1.1e-4.
  expect_lt(max(abs(w - unshifted)), 1e-3)
})
