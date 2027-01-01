# Bounded overlap weights for a continuous exposure, from `wt_dose_overlap()`:
#
#   w_i = f(A_i) / (f(A_i | x_i) + f(A_i)) = 1 / (1 + r_i),
#
# with r_i = f(A_i | x_i) / f(A_i). The weights are checked against the same
# formula written out on the log scale with `stats::dnorm()`, `stats::dt()`, and
# the Laplace density, against `1 / (1 + r)` computed directly, and against the
# stabilized `wt_ate()` weights `s = f(A) / f(A | x)`, of which they are
# `s / (1 + s)`.

dose_overlap_data <- function(n = 500, seed = 303, scenario = "good") {
  dat <- paper_scenario(scenario, n, seed)
  dat$mu <- unname(fitted(lm(a ~ x1 + x2 + x3, data = dat)))
  dat
}

# A dose model whose residual scale is 0.05, against a marginal scale near 0.7,
# so that each unit's conditional density is far narrower than the marginal
# one.
narrow_dose_data <- function(n = 500, seed = 304) {
  withr::with_seed(seed, {
    dat <- data.frame(x1 = stats::rnorm(n), x2 = stats::rnorm(n))
    dat$a <- 0.5 * dat$x1 + 0.5 * dat$x2 + 0.05 * stats::rnorm(n)
  })
  dat$mu <- unname(fitted(lm(a ~ x1 + x2, data = dat)))
  dat
}

# The weights from the formula, on the log scale, for a family whose log density
# is written out here: `log_g` is the log of the standardized density, and both
# scales are the root mean squares the package estimates under
# `sigma_method = "rms"` and for the normal family.
hand_dose_overlap <- function(a, mu, log_g) {
  kept <- !is.na(a) & !is.na(mu)
  sigma <- sqrt(mean((a - mu)[kept]^2))
  mu_a <- mean(a[kept])
  sigma_a <- sqrt(mean((a[kept] - mu_a)^2))

  log_cond <- log_g((a - mu) / sigma) - log(sigma)
  log_marginal <- log_g((a - mu_a) / sigma_a) - log(sigma_a)

  list(
    weights = stats::plogis(log_marginal - log_cond),
    log_r = log_cond - log_marginal,
    sigma = sigma,
    mu_a = mu_a,
    sigma_a = sigma_a
  )
}

hand_log_densities <- list(
  normal = function(z) stats::dnorm(z, log = TRUE),
  t = function(z) stats::dt(z, df = 4, log = TRUE),
  laplace = function(z) -abs(z) - log(2)
)

hand_specs <- list(
  normal = dens_normal(),
  t = dens_t(4, sigma_method = "rms"),
  laplace = dens_laplace(sigma_method = "rms")
)

five_families <- function() {
  list(
    normal = dens_normal(),
    t = dens_t(4),
    laplace = dens_laplace(),
    kernel = dens_kernel(),
    `function` = dens_fn(function(z) stats::dt(z, 4))
  )
}

# ---- 10.3.7: the weights are bounded and are the formula ----------------------

test_that("every weight is in (0, 1] for each family, numerator, and scenario", {
  skip_on_cran()
  scenarios <- list(
    good = dose_overlap_data(scenario = "good"),
    moderate = dose_overlap_data(scenario = "moderate"),
    poor = dose_overlap_data(scenario = "poor"),
    mis = dose_overlap_data(scenario = "mis"),
    narrow = narrow_dose_data()
  )

  for (scenario in names(scenarios)) {
    dat <- scenarios[[scenario]]
    for (family in names(five_families())) {
      for (numerator in c("marginal", "integrated")) {
        label <- paste(scenario, family, numerator)
        w <- as.numeric(wt_dose_overlap(
          dat$mu,
          dat$a,
          exposure_type = "continuous",
          .density = five_families()[[family]],
          numerator = numerator
        ))

        expect_true(all(is.finite(w)), label = label)
        expect_true(all(w > 0), label = label)
        expect_true(all(w <= 1), label = label)
      }
    }
  }
})

test_that("wt_dose_overlap() is plogis of the log density ratio", {
  for (scenario in c("good", "moderate", "poor")) {
    dat <- dose_overlap_data(scenario = scenario)
    for (family in names(hand_specs)) {
      label <- paste(scenario, family)
      w <- as.numeric(wt_dose_overlap(
        dat$mu,
        dat$a,
        .density = hand_specs[[family]]
      ))
      hand <- hand_dose_overlap(dat$a, dat$mu, hand_log_densities[[family]])

      # Both sides are the same arithmetic, so what is left is rounding.
      expect_equal(w, hand$weights, tolerance = 1e-12, label = label)
    }
  }
})

test_that("wt_dose_overlap() equals 1 / (1 + r) computed directly", {
  # In the good scenario both densities are far from underflow at every unit,
  # so the ratio can be formed on the natural scale.
  dat <- dose_overlap_data(scenario = "good")
  hand <- hand_dose_overlap(dat$a, dat$mu, hand_log_densities$normal)
  r <- stats::dnorm(dat$a, dat$mu, hand$sigma) /
    stats::dnorm(dat$a, hand$mu_a, hand$sigma_a)

  w <- as.numeric(wt_dose_overlap(dat$mu, dat$a))
  expect_equal(w, 1 / (1 + r), tolerance = 1e-12)
})

test_that("wt_dose_overlap() is decreasing in the density ratio", {
  for (scenario in c("good", "poor")) {
    dat <- dose_overlap_data(scenario = scenario)
    for (family in names(hand_specs)) {
      w <- as.numeric(wt_dose_overlap(
        dat$mu,
        dat$a,
        .density = hand_specs[[family]]
      ))
      hand <- hand_dose_overlap(dat$a, dat$mu, hand_log_densities[[family]])

      ordered <- w[order(hand$log_r)]
      expect_true(all(diff(ordered) <= 0), label = paste(scenario, family))
    }
  }
})

test_that("wt_dose_overlap() is s / (1 + s) for the stabilized ATE weights s", {
  dat <- dose_overlap_data(scenario = "good")

  for (family in names(five_families())) {
    for (numerator in c("marginal", "integrated")) {
      label <- paste(family, numerator)
      spec <- five_families()[[family]]
      s <- as.numeric(muffle_variance_warning(wt_ate(
        dat$mu,
        dat$a,
        exposure_type = "continuous",
        stabilize = TRUE,
        .density = spec,
        numerator = numerator
      )))
      w <- as.numeric(wt_dose_overlap(
        dat$mu,
        dat$a,
        exposure_type = "continuous",
        .density = spec,
        numerator = numerator
      ))

      expect_equal(w, s / (1 + s), tolerance = 1e-12, label = label)
    }
  }
})

test_that("a stress case with a conditional scale of 0.05 is read on the log scale", {
  dat <- narrow_dose_data()
  w <- as.numeric(wt_dose_overlap(dat$mu, dat$a))
  hand <- hand_dose_overlap(dat$a, dat$mu, hand_log_densities$normal)

  expect_equal(w, hand$weights, tolerance = 1e-12)
  expect_true(all(w > 0 & w <= 1))
})

test_that("a residual far in the tail gives a weight of 1 rather than a refusal", {
  # With the scale fixed at 1.5, a residual of 100 is 67 scales out, where
  # `stats::dnorm()` underflows to zero. The stabilized ATE weight divides by
  # that zero and is refused; on the log scale the bounded weight is 1.
  dat <- dose_overlap_data(n = 400, scenario = "good")
  a <- dat$a
  a[2] <- dat$mu[2] + 100

  expect_identical(stats::dnorm(100 / 1.5), 0)
  expect_error(
    muffle_variance_warning(
      wt_ate(dat$mu, a, .sigma = 1.5, stabilize = TRUE)
    ),
    class = "propensity_density_error"
  )

  w <- as.numeric(wt_dose_overlap(dat$mu, a, .sigma = 1.5))
  expect_true(all(is.finite(w)))
  expect_identical(w[2], 1)
  expect_true(all(w[-2] > 0 & w[-2] < 1))
})

# ---- every route gives the same weights ---------------------------------------

test_that("wt_dose_overlap() gives the same weights from a model, fitted means, and a data frame", {
  dat <- dose_overlap_data()
  fit <- lm(a ~ x1 + x2 + x3, data = dat)

  from_model <- wt_dose_overlap(fit)
  from_means <- wt_dose_overlap(dat$mu, dat$a)
  from_frame <- wt_dose_overlap(data.frame(mu = dat$mu), dat$a)
  from_glm <- wt_dose_overlap(
    glm(a ~ x1 + x2 + x3, data = dat, family = gaussian())
  )

  expect_s3_class(from_model, "psw")
  expect_identical(as.numeric(from_means), as.numeric(from_model))
  expect_identical(as.numeric(from_frame), as.numeric(from_model))
  expect_equal(as.numeric(from_glm), as.numeric(from_model), tolerance = 1e-12)
  expect_identical(
    as.numeric(wt_dose_overlap(dat$mu, dat$a, exposure_type = "continuous")),
    as.numeric(from_model)
  )
  expect_identical(
    as.numeric(wt_dose_overlap(
      data.frame(other = 0, mu = dat$mu),
      dat$a,
      .propensity_col = "mu"
    )),
    as.numeric(from_model)
  )
})

test_that("wt_dose_overlap() reads a robust linear model and a gam as it reads lm()", {
  dat <- dose_overlap_data()

  skip_if_not_installed("MASS")
  fit_rlm <- MASS::rlm(a ~ x1 + x2 + x3, data = dat)
  expect_identical(
    as.numeric(wt_dose_overlap(fit_rlm)),
    as.numeric(wt_dose_overlap(unname(fitted(fit_rlm)), dat$a))
  )

  skip_if_not_installed("mgcv")
  fit_gam <- mgcv::gam(a ~ s(x1) + x2 + x3, data = dat)
  expect_equal(
    as.numeric(wt_dose_overlap(fit_gam)),
    as.numeric(wt_dose_overlap(as.vector(fitted(fit_gam)), dat$a)),
    tolerance = 1e-12
  )
})

# ---- the record ---------------------------------------------------------------

test_that("bounded overlap weights record their estimand and densities", {
  dat <- dose_overlap_data()
  w <- wt_dose_overlap(dat$mu, dat$a)
  meta <- density_meta(w)

  expect_identical(estimand(w), "dose_overlap")
  expect_identical(exposure_type(w), "continuous")
  expect_false(is_stabilized(w))

  # The record has the fields of an ATE record and none of the four that
  # overlap weights with a dose range add.
  expect_s3_class(meta, "propensity_density_meta")
  expect_identical(
    names(meta),
    c("density", "numerator", "sigma", "sigma_value", "numerator_model")
  )
  expect_identical(meta$density$family, "normal")
  expect_identical(meta$numerator, "marginal")
  expect_identical(meta$sigma, "pooled")
  expect_null(meta$sigma_value)
  expect_null(meta$numerator_model)

  expect_identical(
    vctrs::vec_ptype_full(w),
    "psw{estimand = dose_overlap}"
  )
  expect_identical(vctrs::vec_ptype_abbr(w), "psw{dose_overlap}")

  integrated <- density_meta(
    wt_dose_overlap(dat$mu, dat$a, numerator = "integrated")
  )
  expect_identical(integrated$numerator, "integrated")

  fixed <- density_meta(wt_dose_overlap(dat$mu, dat$a, .sigma = 1.5))
  expect_identical(fixed$sigma, "supplied")
  expect_identical(fixed$sigma_value, 1.5)

  expect_snapshot(print(meta))
})

test_that("arithmetic and subsetting keep the record of bounded overlap weights", {
  dat <- dose_overlap_data()
  w <- wt_dose_overlap(dat$mu, dat$a)
  again <- wt_dose_overlap(dat$mu, dat$a)

  # The marginal density is part of the weight rather than a numerator divided
  # in, so arithmetic leaves the numerator in the record.
  expect_identical(density_meta(w * again), density_meta(w))
  expect_identical(density_meta(w * 2), density_meta(w))
  expect_identical(density_meta(w[1:10]), density_meta(w))
  expect_identical(estimand(w * again), "dose_overlap")
})

test_that("a per-unit scale is accepted and recorded as supplied", {
  dat <- dose_overlap_data()
  sigma_i <- withr::with_seed(14, stats::runif(nrow(dat), 1.2, 1.8))

  w <- wt_dose_overlap(dat$mu, dat$a, .sigma = sigma_i)
  z <- (dat$a - dat$mu) / sigma_i
  log_cond <- stats::dnorm(z, log = TRUE) - log(sigma_i)
  mu_a <- mean(dat$a)
  sigma_a <- sqrt(mean((dat$a - mu_a)^2))
  log_marginal <- stats::dnorm(dat$a, mu_a, sigma_a, log = TRUE)

  expect_equal(
    as.numeric(w),
    stats::plogis(log_marginal - log_cond),
    tolerance = 1e-12
  )
  expect_identical(density_meta(w)$sigma, "supplied")
  expect_null(density_meta(w)$sigma_value)
})

# ---- 10.3.10: missing values --------------------------------------------------

test_that("a unit with no exposure or fitted mean has a missing weight and is not counted", {
  dat <- dose_overlap_data()
  a <- dat$a
  mu <- dat$mu
  a[3] <- NA
  mu[c(7, 11)] <- NA
  kept <- !is.na(a) & !is.na(mu)

  for (family in c("normal", "kernel")) {
    spec <- five_families()[[family]]
    w <- wt_dose_overlap(mu, a, exposure_type = "continuous", .density = spec)
    complete <- wt_dose_overlap(
      mu[kept],
      a[kept],
      exposure_type = "continuous",
      .density = spec
    )

    expect_identical(which(is.na(as.numeric(w))), c(3L, 7L, 11L))
    expect_identical(as.numeric(w)[kept], as.numeric(complete), label = family)
  }

  w_int <- wt_dose_overlap(mu, a, numerator = "integrated")
  complete_int <- wt_dose_overlap(mu[kept], a[kept], numerator = "integrated")
  expect_identical(which(is.na(as.numeric(w_int))), c(3L, 7L, 11L))
  expect_equal(
    as.numeric(w_int)[kept],
    as.numeric(complete_int),
    tolerance = 1e-12
  )
})

test_that("a unit alone in its cluster has a missing weight and is not in the moments", {
  dat <- sim_within_dose_far()
  alone <- within_dose_alone(dat)
  models <- within_dose_models(dat)
  rest <- within_dose_models(droplevels(dat[!alone, ]))$lm

  # The dose model fits such a unit exactly whatever its dose, so it has no
  # score, and the weights of the other units are those from the data without
  # it.
  for (numerator in c("marginal", "integrated")) {
    reference <- wt_dose_overlap(rest, numerator = numerator)
    for (model in names(models)) {
      label <- paste(numerator, model)
      w <- wt_dose_overlap(models[[model]], numerator = numerator)
      expect_identical(is.na(as.double(w)), alone, label = label)
      expect_equal(
        as.double(w)[!alone],
        as.double(reference),
        tolerance = 1e-10,
        label = label
      )
    }
  }

  # By hand, from the fitted means of the units that have a score.
  a <- dat$a[!alone]
  mu <- unname(stats::fitted(models$lm))[!alone]
  f_cond <- stats::dnorm(a, mu, sqrt(mean((a - mu)^2)))
  f_a <- stats::dnorm(a, mean(a), sqrt(mean((a - mean(a))^2)))
  expect_equal(
    as.double(wt_dose_overlap(models$lm))[!alone],
    f_a / (f_cond + f_a),
    tolerance = 1e-10
  )

  withr::local_options(propensity.quiet = FALSE)
  expect_message(
    wt_dose_overlap(models$lm, .exposure = dat$a),
    "3 units are fit exactly",
    class = "propensity_wt_within_dropped_message"
  ) |>
    suppressMessages()
})

test_that("an intercept-only dose model far from zero gives every unit a weight of one half", {
  # The model's mean is one number, so the ratio is one exactly. Its fitted
  # values span about 2e-7 of the residual scale at these offsets. Read through
  # the grid and spline instead, across the sharp peak the Laplace density has
  # at that mean, the weights ranged from 0.4917 to 0.5058.
  for (case in offset_intercept_cases) {
    dat <- offset_intercept_data(case$offset, case$spread)
    label <- paste("offset", case$offset)
    w <- as.numeric(
      wt_dose_overlap(dat$fit, numerator = "integrated", .density = "laplace")
    )

    expect_identical(w, rep(0.5, length(w)), label = label)
    # Against the conditional densities averaged directly, with no grid, whose
    # ratio carries the rounding of the fitted values. Measured before the
    # grid was reached here: 5.9e-8.
    expect_lt(
      max(abs(w - dat$ratio / (1 + dat$ratio))),
      1e-6,
      label = label
    )
  }
})

test_that("a named or vector integrated numerator gives a dose model the weights of the string", {
  dat <- offset_intercept_data(1.7e9, 100)
  weigh <- function(numerator) {
    wt_dose_overlap(dat$fit, numerator = numerator, .density = "laplace")
  }
  plain <- weigh("integrated")

  expect_identical(weigh(c(method = "integrated")), plain)
  expect_identical(weigh(c("integrated", "marginal")), plain)
})

test_that("fitted means that vary are not read as constant at a large dose offset", {
  # At an offset of 2^40 the fitted means span less than 1e-12 of their mean,
  # but more than twice the residual scale. Read as constant, every ratio would
  # be 1 and every weight 0.5.
  for (shift in c(0, 2^40)) {
    dat <- shifted_laplace_data(shift)
    w <- as.numeric(
      wt_dose_overlap(
        dat$mu,
        dat$a,
        numerator = "integrated",
        .density = "laplace"
      )
    )

    expect_lt(
      max(abs(w - dat$ratio / (1 + dat$ratio))),
      1e-10,
      label = paste("largest error at a shift of", shift)
    )
    if (shift == 0) {
      unshifted <- w
    }
  }

  # The grid points are rounded to the spacing of doubles near 2^40, so the two
  # offsets read slightly different splines.
  expect_lt(max(abs(w - unshifted)), 1e-3)
})

# ---- 10.2.5: a kernel density -------------------------------------------------

test_that("wt_dose_overlap() accepts the kernel density that wt_ato() refuses", {
  dat <- dose_overlap_data()

  cnd <- rlang::catch_cnd(wt_ato(dat$mu, dat$a, .density = "kernel"))
  expect_s3_class(cnd, "propensity_tilt_kernel_error")
  expect_match(conditionMessage(cnd), "wt_dose_overlap()", fixed = TRUE)

  # The remedy the refusal names works, from fitted means and from a model.
  w <- wt_dose_overlap(dat$mu, dat$a, .density = "kernel")
  expect_s3_class(w, "psw")
  expect_true(all(as.numeric(w) > 0 & as.numeric(w) <= 1))
  expect_identical(density_meta(w)$density$family, "kernel")

  fit <- lm(a ~ x1 + x2 + x3, data = dat)
  expect_identical(
    as.numeric(wt_dose_overlap(fit, .density = dens_kernel())),
    as.numeric(w)
  )
})

# ---- refusals -----------------------------------------------------------------

test_that("a binary or categorical exposure is refused, named or detected", {
  dat <- dose_overlap_data()
  z <- withr::with_seed(9, stats::rbinom(nrow(dat), 1, plogis(0.5 * dat$x1)))
  k <- factor(withr::with_seed(11, sample(c("a", "b", "c"), nrow(dat), TRUE)))
  ps <- unname(fitted(glm(z ~ x1, data = dat, family = binomial())))

  expect_error(
    wt_dose_overlap(ps, z),
    class = "causalgenerics_unsupported_exposure_type"
  )
  expect_error(
    wt_dose_overlap(dat$mu, dat$a, exposure_type = "binary"),
    class = "causalgenerics_unsupported_exposure_type"
  )
  expect_error(
    wt_dose_overlap(ps, k),
    class = "causalgenerics_unsupported_exposure_type"
  )
  expect_error(
    wt_dose_overlap(data.frame(p = ps), z),
    class = "causalgenerics_unsupported_exposure_type"
  )
  expect_error(
    wt_dose_overlap(lm(z ~ x1, data = cbind(dat, z = z))),
    class = "causalgenerics_unsupported_exposure_type"
  )

  expect_propensity_error(wt_dose_overlap(ps, z))
})

test_that("a model of a binary exposure is refused before its exposure is read", {
  withr::local_options(propensity.quiet = FALSE)
  dat <- dose_overlap_data()
  dat$z <- withr::with_seed(9, stats::rbinom(nrow(dat), 1, plogis(dat$x1)))
  fit <- glm(z ~ x1, data = dat, family = binomial())
  fit_quasi <- glm(z ~ x1, data = dat, family = quasibinomial())

  expect_error(
    expect_no_message(wt_dose_overlap(fit)),
    class = "propensity_method_error"
  )
  expect_error(
    expect_no_message(wt_dose_overlap(fit_quasi)),
    class = "propensity_method_error"
  )
  expect_propensity_error(wt_dose_overlap(fit))

  skip_if_not_installed("nnet")
  dat$k <- factor(withr::with_seed(
    11,
    sample(c("a", "b", "c"), nrow(dat), TRUE)
  ))
  fit_multinom <- nnet::multinom(k ~ x1, data = dat, trace = FALSE)
  expect_error(
    expect_no_message(wt_dose_overlap(fit_multinom)),
    class = "propensity_method_error"
  )
})

test_that("random-effects and within-cluster models of a binary exposure have no method", {
  withr::local_seed(10)
  n_cl <- 25
  clustered <- data.frame(cl = rep(seq_len(n_cl), each = 8))
  u <- stats::rnorm(n_cl)[clustered$cl]
  clustered$x <- stats::rnorm(nrow(clustered)) + 0.5 * u
  clustered$z <- stats::rbinom(
    nrow(clustered),
    1,
    plogis(0.5 * clustered$x + u)
  )

  fit_within <- within_logit(z ~ x, cluster = cl, data = clustered)
  expect_error(wt_dose_overlap(fit_within), class = "propensity_method_error")

  skip_if_not_installed("lme4")
  fit_glmer <- lme4::glmer(
    z ~ x + (1 | cl),
    data = clustered,
    family = binomial()
  )
  expect_error(wt_dose_overlap(fit_glmer), class = "propensity_method_error")
})

test_that("a density-trimmed dose model is refused, refit or not", {
  dat <- dose_overlap_data()
  fit <- lm(a ~ x1 + x2 + x3, data = dat)
  trimmed <- ps_trim(fit, method = "density", lower = 0.05)
  refit <- ps_refit(trimmed, fit)
  resid <- ps_trim(fit, method = "resid", upper = 2)

  expect_error(
    wt_dose_overlap(trimmed, dat$a),
    class = "propensity_tilt_modified_error"
  )
  expect_error(
    wt_dose_overlap(refit, dat$a),
    class = "propensity_tilt_modified_error"
  )
  expect_error(
    wt_dose_overlap(resid, dat$a),
    class = "propensity_tilt_modified_error"
  )
  expect_error(
    wt_dose_overlap(data.frame(ps = refit), dat$a),
    class = "propensity_tilt_modified_error"
  )

  # The reason is the one for these weights, not the tilt integral's.
  cnd <- rlang::catch_cnd(wt_dose_overlap(refit, dat$a))
  expect_no_match(conditionMessage(cnd), "integrates", fixed = TRUE)

  expect_propensity_error(wt_dose_overlap(refit, dat$a))
})

test_that("truncated, calibrated, and score-trimmed inputs are refused for a dose", {
  dat <- dose_overlap_data()
  scores <- plogis(dat$mu)
  events <- withr::with_seed(16, stats::rbinom(nrow(dat), 1, scores))
  truncated <- ps_trunc(scores, method = "ps", lower = 0.2, upper = 0.8)
  trimmed <- ps_trim(scores, method = "ps", lower = 0.2, upper = 0.8)
  calibrated <- ps_calibrate(scores, events)

  # A trimmed dose model is refused too, so the remedy is not to trim one.
  for (modified in list(truncated, trimmed, calibrated)) {
    cnd <- rlang::catch_cnd(wt_dose_overlap(modified, dat$a))
    expect_s3_class(cnd, "propensity_modified_continuous_error")
    expect_match(conditionMessage(cnd), "wt_dose_overlap()", fixed = TRUE)
    expect_match(conditionMessage(cnd), "untrimmed\\s+dose\\s+model")
    expect_no_match(conditionMessage(cnd), "ps_trim(method", fixed = TRUE)
  }

  expect_propensity_error(wt_dose_overlap(truncated, dat$a))
  expect_propensity_error(wt_dose_overlap(trimmed, dat$a))
  expect_propensity_error(wt_dose_overlap(calibrated, dat$a))
})

test_that("an exposure and fitted means that no unit has together are refused", {
  dat <- dose_overlap_data()
  n <- nrow(dat)
  first <- seq_len(n) <= 150
  none <- rep(NA_real_, n)

  expect_error(
    wt_dose_overlap(none, dat$a, exposure_type = "continuous"),
    class = "propensity_tilt_exposure_error"
  )
  expect_error(
    wt_dose_overlap(dat$mu, none, exposure_type = "continuous"),
    class = "propensity_tilt_exposure_error"
  )
  expect_error(
    wt_dose_overlap(
      ifelse(first, dat$mu, NA),
      ifelse(first, NA, dat$a),
      exposure_type = "continuous"
    ),
    class = "propensity_tilt_exposure_error"
  )

  expect_propensity_error(
    wt_dose_overlap(none, dat$a, exposure_type = "continuous")
  )
  expect_propensity_error(
    wt_dose_overlap(dat$mu, none, exposure_type = "continuous")
  )
})

test_that("an exposure that does not vary is refused under the marginal numerator", {
  dat <- dose_overlap_data()
  constant <- rep(2, nrow(dat))
  model <- lm(a ~ x1 + x2 + x3, data = transform(dat, a = 2))

  for (spec in list(dens_normal(), dens_t(4))) {
    expect_error(
      wt_dose_overlap(
        dat$mu,
        constant,
        exposure_type = "continuous",
        .density = spec
      ),
      class = "propensity_density_error"
    )
    expect_error(
      wt_dose_overlap(model, exposure_type = "continuous", .density = spec),
      class = "propensity_density_error"
    )
  }

  expect_propensity_error(
    wt_dose_overlap(dat$mu, constant, exposure_type = "continuous")
  )
  expect_propensity_error(
    wt_dose_overlap(
      dat$mu,
      constant,
      exposure_type = "continuous",
      .density = dens_t(4)
    )
  )
  expect_propensity_error(
    wt_dose_overlap(model, exposure_type = "continuous")
  )
  expect_propensity_error(
    wt_dose_overlap(model, exposure_type = "continuous", .density = dens_t(4))
  )
})

test_that("one unit with an exposure and a fitted mean is refused for its missing fitted means", {
  dat <- dose_overlap_data()
  mu <- rep(NA_real_, nrow(dat))
  mu[3] <- dat$mu[3]

  cnd <- rlang::catch_cnd(
    wt_dose_overlap(mu, dat$a, exposure_type = "continuous")
  )
  expect_s3_class(cnd, "propensity_tilt_exposure_error")
  expect_match(conditionMessage(cnd), "Only unit 3 has both")

  expect_propensity_error(
    wt_dose_overlap(mu, dat$a, exposure_type = "continuous")
  )
})

test_that("a score modified for a binary exposure is refused for its exposure type", {
  ps <- c(0.2, 0.4, 0.6, 0.8)
  z <- c(0, 1, 0, 1)

  expect_error(
    wt_dose_overlap(ps_trunc(ps), z),
    class = "causalgenerics_unsupported_exposure_type"
  )
})

test_that("the existing refusals of a continuous exposure reach wt_dose_overlap()", {
  dat <- dose_overlap_data()
  a <- dat$a

  expect_error(
    wt_dose_overlap(dat$mu, a, numerator = "integrated", .sigma = 1),
    class = "propensity_numerator_error"
  )
  expect_error(
    wt_dose_overlap(dat$mu, a, .sigma = 1, .density = dens_t(4)),
    class = "propensity_density_error"
  )
  expect_error(
    wt_dose_overlap(dat$mu, a, .sigma = -1),
    class = "propensity_sigma_error"
  )
  expect_error(
    wt_dose_overlap(cbind(dat$mu, dat$mu), a),
    class = "propensity_error"
  )
  expect_error(
    wt_dose_overlap(dat$mu[-1], a),
    class = "propensity_length_error"
  )

  a[4] <- Inf
  expect_error(wt_dose_overlap(dat$mu, a), class = "propensity_density_error")

  # A bounded density covers a unit's own dose only within 1.7 scales of its
  # fitted mean, so a unit with a larger residual has a conditional density of
  # zero at its own dose.
  uniform <- dens_fn(function(z) stats::dunif(z, -sqrt(3), sqrt(3)))
  expect_error(
    wt_dose_overlap(dat$mu, dat$a, .density = uniform),
    class = "propensity_density_error"
  )
  expect_propensity_error(wt_dose_overlap(dat$mu, dat$a, .density = uniform))

  expect_error(
    wt_dose_overlap(dat$mu, dat$a, stabilize = TRUE),
    class = "rlib_error_dots_nonempty"
  )
})

test_that("wt_dose_overlap() has no method for other objects", {
  expect_error(
    wt_dose_overlap(list(1, 2), c(1, 2)),
    class = "propensity_method_error"
  )
})

# ---- joint weights, truncation, and censoring ---------------------------------

test_that("wt_joint() refuses a bounded overlap component", {
  dat <- dose_overlap_data()
  withr::local_seed(13)
  z <- stats::rbinom(nrow(dat), 1, plogis(0.3 * dat$x1))
  dat$d <- 0.4 * dat$x1 - 0.5 * z + stats::rnorm(nrow(dat))

  w_z <- wt_ate(glm(z ~ x1, data = dat, family = binomial()))
  w_d <- wt_dose_overlap(lm(d ~ z * x1, data = dat))

  expect_error(
    wt_joint(w_z, w_d, exposure_type = c("binary", "continuous")),
    class = "propensity_wt_joint_estimand_error"
  )
})

test_that("wt_trunc() bounds bounded overlap weights like any other", {
  dat <- dose_overlap_data()
  w <- wt_dose_overlap(dat$mu, dat$a)
  x <- as.numeric(w)

  truncated <- wt_trunc(w, method = "pctl", lower = 0.05, upper = 0.95)
  bounds <- stats::quantile(x, c(0.05, 0.95), names = FALSE)

  expect_equal(as.numeric(truncated), pmin(pmax(x, bounds[1]), bounds[2]))
  expect_true(is_wt_truncated(truncated))
})

test_that("a product with censoring weights targets the uncensored bounded population", {
  dat <- dose_overlap_data()
  withr::local_seed(15)
  censored <- stats::rbinom(nrow(dat), 1, plogis(-1.5 + 0.3 * dat$x2))
  w_c <- wt_cens(glm(censored ~ x2, data = dat, family = binomial()))
  w <- wt_dose_overlap(dat$mu, dat$a)

  expect_warning(
    product <- w * w_c,
    class = "propensity_metadata_conflict_warning"
  )
  expect_identical(estimand(product), "dose_overlap, uncensored")
})
