# Calibrating scores trimmed with sampling weights.
#
# `ps_calibrate()` takes no sampling weights, and its curve is fit in the
# sample. A trim read with sampling weights set its cutoffs in the population
# they describe, so calibrating the trimmed scores keeps the trim's record that
# it used them, and the weight functions still require sampling weights for the
# result, as they do for the trim itself and for a truncation of it.

calib_sw_data <- local({
  withr::local_seed(20261228)
  n <- 400
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  z <- rbinom(n, 1, plogis(-0.2 + 1.4 * x1 - 0.6 * x2))
  s <- exp(0.7 * x1 + rnorm(n, sd = 0.5))
  s <- s / mean(s) * 2
  data.frame(x1, x2, z, s)
})

calib_sw_glm <- function(data = calib_sw_data, weights = data$s) {
  data$w_fit <- weights
  stats::glm(
    z ~ x1 + x2,
    data = data,
    weights = w_fit,
    family = stats::quasibinomial()
  )
}

test_that("calibrating a trim read with sampling weights keeps their flag", {
  fit <- calib_sw_glm()
  s <- calib_sw_data$s
  z <- calib_sw_data$z
  trimmed <- ps_trim(fit, method = "adaptive", .sampling_weights = s)
  calibrated <- ps_calibrate(trimmed, z, smooth = FALSE)

  meta <- ps_calib_meta(calibrated)
  expect_identical(meta$trim_method, "adaptive")
  expect_true(meta$trim_sampling_weighted)
  # A calibration keeps no record of units, so the sampling weights the trim
  # used are not kept, only that it used them.
  expect_null(meta$trim_sampling_weights)

  # The calibration itself is the one the trimmed values give.
  expect_identical(
    as.numeric(calibrated),
    as.numeric(ps_calibrate(as.numeric(trimmed), z, smooth = FALSE))
  )

  expect_error(
    wt_ate(calibrated, .exposure = z),
    class = "propensity_sampling_weights_trim_error"
  )
  expect_error(
    wt_ato(calibrated, .exposure = z),
    class = "propensity_sampling_weights_error"
  )
  expect_identical(
    condition_call_name(wt_att(calibrated, .exposure = z)),
    "wt_att"
  )
  expect_s3_class(
    wt_ate(calibrated, .exposure = z, .sampling_weights = s),
    "psw"
  )
  # With the flag alone the sampling weights are checked for presence but not
  # compared.
  expect_s3_class(
    wt_ate(calibrated, .exposure = z, .sampling_weights = rev(s)),
    "psw"
  )

  # A subset keeps the flag.
  sub <- calibrated[1:20]
  expect_true(ps_calib_meta(sub)$trim_sampling_weighted)
  expect_error(
    wt_ate(sub, .exposure = z[1:20]),
    class = "propensity_sampling_weights_trim_error"
  )
})

test_that("calibrating a trim read without sampling weights is unchanged", {
  fit <- calib_sw_glm()
  s <- calib_sw_data$s
  z <- calib_sw_data$z

  # A trim that read no sampling weights, or read them but estimated nothing,
  # leaves no record on the calibration.
  for (trimmed in list(
    ps_trim(fit, method = "adaptive"),
    ps_trim(fit, method = "ps", .sampling_weights = s)
  )) {
    calibrated <- ps_calibrate(trimmed, z, smooth = FALSE)
    expect_identical(
      ps_calib_meta(calibrated),
      ps_calib_meta(ps_calibrate(as.numeric(trimmed), z, smooth = FALSE))
    )
    expect_s3_class(wt_ate(calibrated, .exposure = z), "psw")
    expect_s3_class(
      wt_ate(calibrated, .exposure = z, .sampling_weights = s),
      "psw"
    )
  }
})

test_that("calibrations of trims read in different populations do not combine", {
  fit <- calib_sw_glm()
  s <- calib_sw_data$s
  z <- calib_sw_data$z
  weighted <- ps_calibrate(
    ps_trim(fit, method = "adaptive", .sampling_weights = s),
    z,
    smooth = FALSE
  )
  unweighted <- ps_calibrate(
    ps_trim(fit, method = "adaptive"),
    z,
    smooth = FALSE
  )

  combined <- c(weighted[1:5], weighted[6:10])
  expect_s3_class(combined, "ps_calib")
  expect_true(ps_calib_meta(combined)$trim_sampling_weighted)

  expect_warning(
    mixed <- c(weighted[1:5], unweighted[6:10]),
    class = "propensity_coercion_warning"
  )
  expect_false(inherits(mixed, "ps_calib"))
})

test_that("truncation and calibration pass the trim's flag to each other", {
  fit <- calib_sw_glm()
  s <- calib_sw_data$s
  z <- calib_sw_data$z
  trimmed <- ps_trim(fit, method = "adaptive", .sampling_weights = s)

  # Truncating a calibrated trim keeps the flag the calibration kept.
  truncated <- ps_trunc(ps_calibrate(trimmed, z, smooth = FALSE), method = "ps")
  expect_true(ps_trunc_meta(truncated)$trim_sampling_weighted)
  expect_identical(ps_trunc_meta(truncated)$trim_method, "adaptive")
  expect_error(
    wt_ate(truncated, .exposure = z),
    class = "propensity_sampling_weights_trim_error"
  )
  expect_s3_class(
    wt_ate(truncated, .exposure = z, .sampling_weights = s),
    "psw"
  )

  # Calibrating a truncated trim keeps the flag the truncation kept.
  calibrated <- ps_calibrate(
    ps_trunc(trimmed, method = "ps"),
    z,
    smooth = FALSE
  )
  expect_true(ps_calib_meta(calibrated)$trim_sampling_weighted)
  expect_null(ps_calib_meta(calibrated)$trim_sampling_weights)
  expect_error(
    wt_ate(calibrated, .exposure = z),
    class = "propensity_sampling_weights_trim_error"
  )
  expect_s3_class(
    wt_ate(calibrated, .exposure = z, .sampling_weights = s),
    "psw"
  )
})

# ---- sampling weights as an argument ----------------------------------------

test_that("ps_calibrate() refuses sampling weights on every route", {
  skip_if_not_installed("nnet")
  fit <- calib_sw_glm()
  s <- calib_sw_data$s
  z <- calib_sw_data$z
  e <- unname(fitted(fit))
  frame <- data.frame(.pred_0 = 1 - e, .pred_1 = e)
  two_level <- nnet::multinom(
    factor(z) ~ x1 + x2,
    data = calib_sw_data,
    weights = s,
    trace = FALSE
  )

  routes <- list(
    default = function(...) ps_calibrate(e, z, ...),
    data.frame = function(...) ps_calibrate(frame, z, ...),
    glm = function(...) ps_calibrate(fit, ...),
    multinom = function(...) ps_calibrate(two_level, ...)
  )

  for (method in c("logistic", "isoreg")) {
    for (route in names(routes)) {
      calibrate <- routes[[route]]
      expect_error(
        calibrate(method = method, .sampling_weights = s),
        class = "propensity_sampling_weights_unsupported_error"
      )
      expect_error(
        calibrate(method = method, .sampling_weights = s),
        class = "propensity_sampling_weights_error"
      )
      expect_identical(
        condition_call_name(calibrate(method = method, .sampling_weights = s)),
        "ps_calibrate"
      )

      # Any other argument the methods do not take is refused too.
      expect_error(
        calibrate(method = method, foo = 1),
        class = "rlib_error_dots_nonempty"
      )

      # A wrapper forwarding an optional argument it was not given passes
      # NULL, which asks for no sampling weights and is accepted.
      expect_identical(
        calibrate(method = method, .sampling_weights = NULL),
        calibrate(method = method)
      )
    }
  }

  expect_propensity_error(ps_calibrate(e, z, .sampling_weights = s))
  expect_propensity_error(ps_calibrate(e, z, foo = 1))
})
