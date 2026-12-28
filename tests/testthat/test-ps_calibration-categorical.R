# Calibrating a matrix of propensity scores ----------------------------------

# A categorical exposure is described by one column of scores per level, and
# calibrating it returns a matrix of the same shape whose rows are still
# probability vectors. The tests below pin the class that comes back and what it
# records, the temperature scaling it is computed by, the rows it leaves
# missing, and the routes that lead to it from a data frame or send a matrix of
# a binary exposure to the binary path instead.

calib_softmax <- function(z) {
  e <- exp(z - apply(z, 1, max))
  e / rowSums(e)
}

# Scores for a three-level exposure drawn from softmax(eta), reported as
# softmax(eta * scale). A scale above 1 makes the scores overconfident and one
# below 1 makes them too timid; the temperature that undoes it is the scale
# itself, since softmax(log(softmax(eta * scale)) / scale) is softmax(eta).
calib_matrix_data <- function(n = 300, scale = 1, seed = 20251226) {
  withr::local_seed(seed)
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  eta <- cbind(0, 0.8 * x1 - 0.4 * x2, -0.6 * x1 + 0.7 * x2)
  truth <- calib_softmax(eta)
  cumulative <- t(apply(truth, 1, cumsum))
  u <- stats::runif(n)
  exposure <- factor(
    c("a", "b", "c")[1 + rowSums(u > cumulative[, 1:2])],
    levels = c("a", "b", "c")
  )

  scores <- calib_softmax(eta * scale)
  colnames(scores) <- levels(exposure)

  list(scores = scores, exposure = exposure, truth = truth)
}

# An independent maximum likelihood fit of the temperature. A multinomial logit
# with one coefficient on a covariate that varies by level is a Poisson model of
# the level indicators with a fixed effect for each unit, so `glm()` fits the
# inverse temperature without any of the code under test.
calib_temperature_oracle <- function(scores, exposure) {
  n <- nrow(scores)
  k <- ncol(scores)
  long <- data.frame(
    unit = factor(rep(seq_len(n), times = k)),
    log_score = as.vector(log(pmax(scores, 1e-12))),
    chosen = as.vector(outer(as.integer(exposure), seq_len(k), `==`)) * 1
  )
  fit <- stats::glm(
    chosen ~ 0 + unit + log_score,
    family = stats::poisson(),
    data = long,
    control = stats::glm.control(epsilon = 1e-12, maxit = 100)
  )

  1 / unname(stats::coef(fit)[["log_score"]])
}

calib_values <- function(x) {
  out <- unclass(x)
  attr(out, "ps_calib_meta") <- NULL
  out
}

test_that("ps_calibrate() returns a ps_calib_matrix for a categorical exposure", {
  fx <- calib_matrix_data()

  calibrated <- ps_calibrate(fx$scores, fx$exposure, method = "temperature")

  expect_s3_class(
    calibrated,
    c("ps_calib_matrix", "ps_calib", "matrix"),
    exact = TRUE
  )
  expect_identical(dim(calibrated), dim(fx$scores))
  expect_identical(colnames(calibrated), levels(fx$exposure))

  meta <- ps_calib_meta(calibrated)
  expect_identical(meta$method, "temperature")
  expect_true(is.numeric(meta$temperature) && length(meta$temperature) == 1)
  expect_true(meta$is_matrix)
  expect_identical(meta$n_obs, nrow(fx$scores))
  expect_true(is_ps_calibrated(calibrated))
})

test_that("temperature scaling is the default for a matrix of scores", {
  fx <- calib_matrix_data()

  expect_identical(
    ps_calibrate(fx$scores, fx$exposure),
    ps_calibrate(fx$scores, fx$exposure, method = "temperature")
  )
})

test_that("temperature scaling divides the log scores by the fitted temperature", {
  fx <- calib_matrix_data(scale = 1.5)

  calibrated <- ps_calibrate(fx$scores, fx$exposure)
  temperature <- ps_calib_meta(calibrated)$temperature

  expected <- calib_softmax(log(fx$scores) / temperature)
  expect_equal(calib_values(calibrated), expected, tolerance = 1e-12)
})

test_that("the temperature is the maximum likelihood fit", {
  fx <- calib_matrix_data(n = 200, scale = 1.7)

  calibrated <- ps_calibrate(fx$scores, fx$exposure)

  expect_equal(
    ps_calib_meta(calibrated)$temperature,
    calib_temperature_oracle(fx$scores, fx$exposure),
    tolerance = 1e-6
  )
})

# Scores made as softmax(eta * 2) are twice as confident as the truth, and a
# temperature of 2 undoes that; scores made as softmax(eta / 2) are half as
# confident, and a temperature of 1/2 undoes it. Over 2000 units the fitted
# temperature has a standard deviation of about 4 percent of its value, so a
# 15 percent tolerance is more than three standard deviations wide.
test_that("temperature scaling recovers the temperature that miscalibrated the scores", {
  overconfident <- calib_matrix_data(n = 2000, scale = 2)
  timid <- calib_matrix_data(n = 2000, scale = 0.5)
  true_scores <- calib_matrix_data(n = 2000, scale = 1)

  temperature_of <- function(fx) {
    ps_calib_meta(ps_calibrate(fx$scores, fx$exposure))$temperature
  }

  expect_equal(temperature_of(overconfident), 2, tolerance = 0.15)
  expect_equal(temperature_of(timid), 0.5, tolerance = 0.15)
  expect_equal(temperature_of(true_scores), 1, tolerance = 0.15)
})

test_that("calibrated rows sum to one and every cell lies inside the unit interval", {
  fx <- calib_matrix_data(scale = 2)

  calibrated <- ps_calibrate(fx$scores, fx$exposure)
  values <- calib_values(calibrated)

  expect_true(all(abs(rowSums(values) - 1) < 1e-6))
  expect_true(all(values > 0 & values < 1))
})

# A separated multinomial fit reports cells of exactly 0 and 1. Calibration
# reads them, as the binary path does, and returns scores strictly inside the
# interval, including for units whose observed level was given a score of 0.
test_that("calibration reads scores of exactly 0 and 1 and returns interior scores", {
  fx <- calib_matrix_data()
  scores <- fx$scores
  scores[1:5, ] <- rep(c(1, 0, 0), each = 5)
  scores[6:8, ] <- rep(c(0, 0, 1), each = 3)

  calibrated <- ps_calibrate(scores, fx$exposure)
  values <- calib_values(calibrated)

  expect_true(all(abs(rowSums(values) - 1) < 1e-6))
  expect_true(all(values > 0 & values < 1))
})

test_that("columns are matched to the exposure levels by name", {
  fx <- calib_matrix_data(scale = 1.5)
  shuffled <- fx$scores[, c("c", "a", "b")]

  from_shuffled <- ps_calibrate(shuffled, fx$exposure)
  from_ordered <- ps_calibrate(fx$scores, fx$exposure)

  expect_identical(colnames(from_shuffled), levels(fx$exposure))
  expect_equal(
    calib_values(from_shuffled),
    calib_values(from_ordered),
    tolerance = 1e-12
  )
  expect_equal(
    ps_calib_meta(from_shuffled),
    ps_calib_meta(from_ordered),
    tolerance = 1e-12
  )
})

test_that("predicted probability columns named .pred_<level> are matched", {
  fx <- calib_matrix_data()
  predicted <- fx$scores
  colnames(predicted) <- paste0(".pred_", colnames(predicted))

  expect_equal(
    unname(calib_values(ps_calibrate(predicted, fx$exposure))),
    unname(calib_values(ps_calibrate(fx$scores, fx$exposure))),
    tolerance = 1e-12
  )
})

# A row with a missing cell has no probability vector to rescale, so it comes
# back missing and takes no part in the fit. A unit with a missing exposure but
# a complete row tells the fit nothing, so it is left out of the fit, and is
# still rescaled by the temperature the other units chose, as the logistic
# binary path reads such a unit off its curve.
test_that("incomplete rows come back missing and take no part in the fit", {
  fx <- calib_matrix_data(scale = 1.5)
  scores <- fx$scores
  scores[3, 2] <- NA
  scores[7, ] <- NA

  calibrated <- ps_calibrate(scores, fx$exposure)
  values <- calib_values(calibrated)

  expect_true(all(is.na(values[c(3, 7), ])))
  expect_false(anyNA(values[-c(3, 7), ]))

  without <- ps_calibrate(fx$scores[-c(3, 7), ], fx$exposure[-c(3, 7)])
  expect_equal(
    ps_calib_meta(calibrated)$temperature,
    ps_calib_meta(without)$temperature,
    tolerance = 1e-10
  )
  expect_equal(
    values[-c(3, 7), ],
    calib_values(without),
    tolerance = 1e-10
  )
})

test_that("a unit with a missing exposure is rescaled but not fit", {
  fx <- calib_matrix_data(scale = 1.5)
  exposure <- fx$exposure
  exposure[c(2, 9)] <- NA

  calibrated <- ps_calibrate(fx$scores, exposure)
  without <- ps_calibrate(fx$scores[-c(2, 9), ], fx$exposure[-c(2, 9)])
  temperature <- ps_calib_meta(calibrated)$temperature

  expect_equal(
    temperature,
    ps_calib_meta(without)$temperature,
    tolerance = 1e-10
  )
  expect_false(anyNA(calib_values(calibrated)))
  expect_equal(
    calib_values(calibrated)[c(2, 9), ],
    calib_softmax(log(fx$scores[c(2, 9), ]) / temperature),
    tolerance = 1e-12
  )
})

test_that("a data frame of scores for a categorical exposure is read as a matrix", {
  fx <- calib_matrix_data(scale = 1.5)

  expect_identical(
    ps_calibrate(as.data.frame(fx$scores), fx$exposure),
    ps_calibrate(fx$scores, fx$exposure)
  )
})

# A matrix of scores for a binary exposure is read on the binary path, the way
# a data frame of the same scores is: the second column of two, or the only
# column of one, under the binary defaults.
test_that("a matrix of scores for a binary exposure is read on the binary path", {
  ps <- c(0.2, 0.4, 0.6, 0.8, 0.3, 0.7)
  exposure <- c(0, 1, 0, 1, 1, 0)
  two_columns <- cbind(control = 1 - ps, treated = ps)
  one_column <- matrix(ps, ncol = 1)

  expect_identical(
    ps_calibrate(two_columns, exposure, smooth = FALSE),
    ps_calibrate(ps, exposure, smooth = FALSE)
  )
  expect_identical(
    ps_calibrate(one_column, exposure, smooth = FALSE),
    ps_calibrate(ps, exposure, smooth = FALSE)
  )
  expect_identical(
    ps_calibrate(two_columns, exposure, method = "isoreg"),
    ps_calibrate(ps, exposure, method = "isoreg")
  )
})

test_that("a truncated score matrix is calibrated from the scores it holds", {
  fx <- calib_matrix_data(scale = 1.5)
  truncated <- ps_trunc(fx$scores, lower = 0.05, .exposure = fx$exposure)

  calibrated <- ps_calibrate(truncated, fx$exposure)
  plain <- unclass(truncated)
  attr(plain, "ps_trunc_meta") <- NULL

  expect_identical(calibrated, ps_calibrate(plain, fx$exposure))
})

# Refusals on the matrix path ------------------------------------------------

test_that("the matrix path refuses what it cannot read", {
  fx <- calib_matrix_data()

  expect_error(
    ps_calibrate(fx$scores, fx$exposure, method = "logistic"),
    class = "propensity_method_error"
  )
  expect_error(
    ps_calibrate(fx$scores, fx$exposure, smooth = FALSE),
    class = "propensity_unsupported_arg_error"
  )
  expect_error(
    ps_calibrate(fx$scores, fx$exposure, .focal_level = "a"),
    class = "propensity_unsupported_arg_error"
  )
  expect_error(
    ps_calibrate(fx$scores),
    class = "propensity_missing_arg_error"
  )
  expect_error(
    ps_calibrate(fx$scores[, 1, drop = FALSE], fx$exposure),
    class = "propensity_matrix_dims_error"
  )
  expect_error(
    ps_calibrate(fx$scores * 2, fx$exposure),
    class = "propensity_matrix_sum_error"
  )
  expect_error(
    ps_calibrate(fx$scores, fx$exposure, method = "platt"),
    class = "rlang_error"
  )
})

test_that("a calibrated score matrix is not calibrated again", {
  fx <- calib_matrix_data()
  calibrated <- ps_calibrate(fx$scores, fx$exposure)

  expect_error(
    ps_calibrate(calibrated, fx$exposure),
    class = "propensity_already_calibrated_error"
  )
})

# The refusal is caught by class as well as by the call it names, so a refusal
# raised elsewhere, under another class, does not pass for it.
calib_refusal <- function(expr) {
  cnd <- rlang::catch_cnd(expr, classes = "error")
  list(
    class = if (is.null(cnd)) NA_character_ else class(cnd)[[1]],
    call = if (is.null(cnd) || is.null(conditionCall(cnd))) {
      NA_character_
    } else {
      paste(deparse(conditionCall(cnd)[[1]]), collapse = " ")
    }
  )
}

test_that("refusals on the matrix path name ps_calibrate()", {
  fx <- calib_matrix_data()

  expect_identical(
    calib_refusal(ps_calibrate(fx$scores, fx$exposure, method = "logistic")),
    list(class = "propensity_method_error", call = "ps_calibrate")
  )
  expect_identical(
    calib_refusal(
      ps_calibrate(as.data.frame(fx$scores), fx$exposure, smooth = TRUE)
    ),
    list(class = "propensity_unsupported_arg_error", call = "ps_calibrate")
  )
  expect_identical(
    calib_refusal(ps_calibrate(fx$scores[, 1:2], fx$exposure)),
    list(class = "propensity_matrix_dims_error", call = "ps_calibrate")
  )
})

test_that("the matrix path reports its refusals informatively", {
  fx <- calib_matrix_data()

  expect_propensity_error(
    ps_calibrate(fx$scores, fx$exposure, method = "logistic")
  )
  expect_propensity_error(ps_calibrate(fx$scores, fx$exposure, smooth = FALSE))
})

# The ps_calib_matrix class ---------------------------------------------------

calib_small_matrix <- function() {
  exposure <- factor(c("a", "b", "c", "a", "b", "c", "a", "c"))
  scores <- rbind(
    c(0.60, 0.25, 0.15),
    c(0.20, 0.50, 0.30),
    c(0.10, 0.30, 0.60),
    c(0.30, 0.40, 0.30),
    c(0.45, 0.35, 0.20),
    c(0.25, 0.25, 0.50),
    c(0.50, 0.30, 0.20),
    c(0.20, 0.20, 0.60)
  )
  colnames(scores) <- levels(exposure)

  list(scores = scores, exposure = exposure)
}

test_that("a ps_calib_matrix prints its method and temperature", {
  fx <- calib_small_matrix()
  calibrated <- ps_calibrate(fx$scores, fx$exposure)

  expect_snapshot(print(calibrated))
  expect_snapshot(print(calibrated, n = 3))
})

test_that("subsetting rows keeps the class and the calibration record", {
  fx <- calib_small_matrix()
  calibrated <- ps_calibrate(fx$scores, fx$exposure)

  rows <- calibrated[2:5, ]
  expect_s3_class(
    rows,
    c("ps_calib_matrix", "ps_calib", "matrix"),
    exact = TRUE
  )
  expect_equal(calib_values(rows), calib_values(calibrated)[2:5, ])
  expect_identical(
    ps_calib_meta(rows)$temperature,
    ps_calib_meta(calibrated)$temperature
  )
  expect_identical(ps_calib_meta(rows)$n_obs, 4L)

  all_columns <- calibrated[2:5, c("a", "b", "c")]
  expect_s3_class(all_columns, "ps_calib_matrix")
  expect_identical(calib_values(all_columns), calib_values(rows))
})

# The columns of a calibrated score matrix are the exposure levels in order, so
# a subset that moves or repeats them is no longer that matrix, even when it
# has as many columns.
test_that("subsets that move or repeat columns are plain values", {
  fx <- calib_small_matrix()
  calibrated <- ps_calibrate(fx$scores, fx$exposure)
  values <- calib_values(calibrated)

  expect_identical(calibrated[, c("c", "a", "b")], values[, c("c", "a", "b")])
  expect_identical(calibrated[, c(1, 1, 2)], values[, c(1, 1, 2)])
  expect_identical(calibrated[1:3, c(3, 2, 1)], values[1:3, c(3, 2, 1)])
})

test_that("subsets that are no longer score matrices are plain values", {
  fx <- calib_small_matrix()
  calibrated <- ps_calibrate(fx$scores, fx$exposure)
  values <- calib_values(calibrated)

  expect_identical(calibrated[2, 3], values[2, 3])
  expect_identical(calibrated[, 1], values[, 1])
  expect_identical(calibrated[2, ], values[2, ])
  expect_identical(calibrated[, 1:2], values[, 1:2])
  expect_identical(calibrated[5], values[5])
  expect_identical(
    calibrated[cbind(1:3, c(1, 2, 3))],
    values[cbind(1:3, c(1, 2, 3))]
  )
})

# Transformed scores are no longer propensity scores, as on the vector class.
test_that("arithmetic and math on a ps_calib_matrix return plain matrices", {
  fx <- calib_small_matrix()
  calibrated <- ps_calibrate(fx$scores, fx$exposure)
  values <- calib_values(calibrated)

  expect_identical(1 / calibrated, 1 / values)
  expect_identical(calibrated * 2, values * 2)
  expect_identical(calibrated > 0.3, values > 0.3)
  expect_identical(log(calibrated), log(values))
  expect_identical(as.numeric(calibrated), as.numeric(values))
  expect_identical(rowSums(calibrated), rowSums(values))
})

test_that("as.data.frame() and as_tibble() keep the calibration record", {
  fx <- calib_small_matrix()
  calibrated <- ps_calibrate(fx$scores, fx$exposure)

  frame <- as.data.frame(calibrated)
  expect_identical(names(frame), colnames(calibrated))
  for (column in names(frame)) {
    expect_s3_class(frame[[column]], "ps_calib")
    expect_identical(ps_calib_meta(frame[[column]]), ps_calib_meta(calibrated))
    expect_identical(
      vctrs::vec_data(frame[[column]]),
      unname(calib_values(calibrated)[, column])
    )
  }

  tbl <- tibble::as_tibble(calibrated)
  expect_s3_class(tbl, "tbl_df")
  expect_s3_class(tbl$b, "ps_calib")
})

# Weights from a calibrated score matrix --------------------------------------

calib_weight_oracle <- function(fn, calibrated, exposure, ...) {
  fn(calib_values(calibrated), .exposure = exposure, ...)
}

test_that("the weight functions read a ps_calib_matrix as calibrated scores", {
  fx <- calib_matrix_data(scale = 1.5)
  calibrated <- ps_calibrate(fx$scores, fx$exposure)

  cases <- list(
    ate = list(fn = wt_ate, args = list()),
    att = list(fn = wt_att, args = list(.focal_level = "b")),
    atu = list(fn = wt_atu, args = list(.focal_level = "b")),
    ato = list(fn = wt_ato, args = list()),
    atm = list(fn = wt_atm, args = list()),
    entropy = list(fn = wt_entropy, args = list())
  )

  for (label in names(cases)) {
    case <- cases[[label]]
    weights <- do.call(
      case$fn,
      c(list(calibrated, .exposure = fx$exposure), case$args)
    )
    oracle <- do.call(
      calib_weight_oracle,
      c(list(case$fn, calibrated, fx$exposure), case$args)
    )

    expect_s3_class(weights, "psw")
    expect_identical(
      estimand(weights),
      paste0(estimand(oracle), "; calibrated")
    )
    expect_true(isTRUE(attr(weights, "calibrated")), info = label)
    expect_true(is_ps_calibrated(weights), info = label)
    expect_identical(
      attr(weights, "ps_calib_meta"),
      ps_calib_meta(calibrated),
      info = label
    )
    expect_equal(
      as.numeric(weights),
      as.numeric(oracle),
      tolerance = 1e-12,
      info = label
    )
  }
})

test_that("weights from the data frame of a ps_calib_matrix match the matrix's", {
  fx <- calib_matrix_data(scale = 1.5)
  calibrated <- ps_calibrate(fx$scores, fx$exposure)

  expect_identical(
    wt_ate(as.data.frame(calibrated), .exposure = fx$exposure),
    wt_ate(calibrated, .exposure = fx$exposure)
  )
})

test_that("ipw() refuses weights built from a calibrated score matrix", {
  skip_if_not_installed("nnet")
  fx <- calib_matrix_data(scale = 1.5)
  dat <- data.frame(
    z = fx$exposure,
    x = log(fx$scores[, "b"] / fx$scores[, "a"]),
    w = log(fx$scores[, "c"] / fx$scores[, "a"])
  )
  dat$y <- stats::rnorm(nrow(dat)) + as.integer(dat$z)
  fit <- nnet::multinom(z ~ x + w, data = dat, trace = FALSE)
  calibrated <- ps_calibrate(stats::fitted(fit), dat$z)
  dat$wts <- wt_ate(calibrated, .exposure = dat$z)

  expect_error(
    ipw(fit, lm(y ~ z, data = dat, weights = wts)),
    class = "propensity_ipw_calibrated_error"
  )
})

# Trimming and truncating a calibrated score matrix ---------------------------

test_that("ps_trunc() bounds a calibrated score matrix and records the calibration", {
  fx <- calib_matrix_data(scale = 2)
  calibrated <- ps_calibrate(fx$scores, fx$exposure)

  truncated <- ps_trunc(calibrated, lower = 0.05, .exposure = fx$exposure)
  oracle <- ps_trunc(
    calib_values(calibrated),
    lower = 0.05,
    .exposure = fx$exposure
  )

  expect_s3_class(
    truncated,
    c("ps_trunc_matrix", "ps_trunc", "matrix"),
    exact = TRUE
  )
  expect_true(ps_trunc_meta(truncated)$calibrated)
  expect_true(is_ps_calibrated(truncated))
  expect_equal(
    unclass(truncated)[,],
    unclass(oracle)[,],
    tolerance = 1e-12
  )

  weights <- wt_ate(truncated, .exposure = fx$exposure)
  expect_identical(estimand(weights), "ate; truncated; calibrated")
  expect_true(is_ps_calibrated(weights))
})

test_that("ps_trim() trims a calibrated score matrix and records the calibration", {
  fx <- calib_matrix_data(scale = 2)
  calibrated <- ps_calibrate(fx$scores, fx$exposure)

  trimmed <- ps_trim(calibrated, lower = 0.05, .exposure = fx$exposure)
  oracle <- ps_trim(
    calib_values(calibrated),
    lower = 0.05,
    .exposure = fx$exposure
  )

  expect_s3_class(
    trimmed,
    c("ps_trim_matrix", "ps_trim", "matrix"),
    exact = TRUE
  )
  expect_true(ps_trim_meta(trimmed)$calibrated)
  expect_true(is_ps_calibrated(trimmed))
  expect_identical(
    ps_trim_meta(trimmed)$trimmed_idx,
    ps_trim_meta(oracle)$trimmed_idx
  )
  expect_equal(unclass(trimmed)[,], unclass(oracle)[,], tolerance = 1e-12)
})

test_that("ps_trunc() and ps_trim() keep the calibration of a data frame of calibrated scores", {
  fx <- calib_matrix_data(scale = 2)
  calibrated <- ps_calibrate(fx$scores, fx$exposure)
  frame <- as.data.frame(calibrated)

  truncated <- ps_trunc(frame, lower = 0.05, .exposure = fx$exposure)
  expect_true(is_ps_calibrated(truncated))
  expect_identical(
    truncated,
    ps_trunc(calibrated, lower = 0.05, .exposure = fx$exposure)
  )

  trimmed <- ps_trim(frame, lower = 0.05, .exposure = fx$exposure)
  expect_true(is_ps_calibrated(trimmed))
  expect_identical(
    trimmed,
    ps_trim(calibrated, lower = 0.05, .exposure = fx$exposure)
  )
})

# More refusals and reports on the matrix path ------------------------------

test_that("a data frame of calibrated scores is not calibrated again", {
  fx <- calib_matrix_data()
  calibrated <- ps_calibrate(fx$scores, fx$exposure)

  expect_error(
    ps_calibrate(as.data.frame(calibrated), fx$exposure),
    class = "propensity_already_calibrated_error"
  )
})

test_that("a misspelled argument on the matrix path is refused", {
  fx <- calib_matrix_data()

  expect_error(
    ps_calibrate(fx$scores, fx$exposure, mehtod = "isoreg"),
    class = "rlib_error_dots_nonempty"
  )
})

# A factor that declares three levels but takes two is a binary exposure, and
# a third column of scores belongs to a level it never takes.
test_that("three or more columns of scores for a binary exposure are refused", {
  fx <- calib_matrix_data()
  binary <- factor(
    ifelse(fx$exposure == "a", "a", "b"),
    levels = c("a", "b", "c")
  )

  expect_error(
    ps_calibrate(fx$scores, binary),
    class = "propensity_matrix_dims_error"
  )
  expect_error(
    ps_calibrate(as.data.frame(fx$scores), binary),
    class = "propensity_matrix_dims_error"
  )
  expect_propensity_error(ps_calibrate(fx$scores, binary))

  # The column count is the first thing wrong, so it is reported ahead of a
  # method that does not apply to a binary exposure.
  for (method in c("temperature", "multinomial")) {
    expect_error(
      ps_calibrate(fx$scores, binary, method = method),
      class = "propensity_matrix_dims_error"
    )
    expect_error(
      ps_calibrate(as.data.frame(fx$scores), binary, method = method),
      class = "propensity_matrix_dims_error"
    )
  }
})

# Scores that rank the observed level highest for every unit want a temperature
# near 0, and scores that rank it lowest for every unit want one without bound.
calib_ranked_scores <- function(observed_score = 0.9) {
  exposure <- factor(rep(c("a", "b", "c"), 20))
  scores <- matrix(
    (1 - observed_score) / 2,
    nrow = 60,
    ncol = 3,
    dimnames = list(NULL, c("a", "b", "c"))
  )
  scores[cbind(1:60, as.integer(exposure))] <- observed_score

  list(scores = scores, exposure = exposure)
}

test_that("a temperature at the edge of its search interval is reported", {
  fx <- calib_ranked_scores()
  misranked <- fx$scores[, c(2, 3, 1)]
  colnames(misranked) <- c("a", "b", "c")

  expect_warning(
    ps_calibrate(misranked, fx$exposure),
    class = "propensity_convergence_warning"
  )
  calibrated <- expect_propensity_warning(ps_calibrate(misranked, fx$exposure))
  expect_equal(ps_calib_meta(calibrated)$temperature, 50, tolerance = 1e-3)
})

test_that("a calibration that rounds scores to 0 or 1 is refused", {
  fx <- calib_ranked_scores(observed_score = 1)

  expect_error(
    ps_calibrate(fx$scores, fx$exposure),
    class = "propensity_range_error"
  )
  expect_propensity_error(ps_calibrate(fx$scores, fx$exposure))
})

test_that("a matrix with no complete row to fit is refused", {
  fx <- calib_matrix_data()

  expect_error(
    ps_calibrate(fx$scores * NA, fx$exposure),
    class = "propensity_no_data_error"
  )
  expect_propensity_error(ps_calibrate(fx$scores * NA, fx$exposure))
})

# A calibrated score matrix that was then trimmed or truncated records the
# calibration in its own metadata, and a data frame of its columns carries that
# record, so it is refused as already calibrated as the matrix itself is.
test_that("a data frame of trimmed or truncated calibrated scores is not calibrated again", {
  fx <- calib_matrix_data(scale = 2)
  calibrated <- ps_calibrate(fx$scores, fx$exposure)
  truncated <- ps_trunc(calibrated, lower = 0.05, .exposure = fx$exposure)
  trimmed <- ps_trim(calibrated, lower = 0.05, .exposure = fx$exposure)

  expect_error(
    ps_calibrate(as.data.frame(truncated), fx$exposure),
    class = "propensity_already_calibrated_error"
  )
  expect_error(
    ps_calibrate(as.data.frame(trimmed), fx$exposure),
    class = "propensity_already_calibrated_error"
  )
  expect_true(is_ps_calibrated(
    ps_trunc(as.data.frame(truncated), lower = 0.05, .exposure = fx$exposure)
  ))
})

# The calibration is recorded whenever the scores modified were calibrated,
# not only when they still carry the calibrated class, so it survives a
# truncation followed by a trim and the other way round.
test_that("trimming and truncating a calibrated score matrix twice keeps the calibration", {
  skip_if_not_installed("nnet")
  fx <- calib_matrix_data(scale = 2)
  calibrated <- ps_calibrate(fx$scores, fx$exposure)

  trim_of_trunc <- ps_trim(
    ps_trunc(calibrated, lower = 0.05, .exposure = fx$exposure),
    lower = 0.05,
    .exposure = fx$exposure
  )
  trunc_of_trim <- ps_trunc(
    ps_trim(calibrated, lower = 0.05, .exposure = fx$exposure),
    lower = 0.05,
    .exposure = fx$exposure
  )
  expect_true(ps_trim_meta(trim_of_trunc)$calibrated)
  expect_true(ps_trunc_meta(trunc_of_trim)$calibrated)

  dat <- data.frame(
    z = fx$exposure,
    x = log(fx$scores[, "b"] / fx$scores[, "a"]),
    w = log(fx$scores[, "c"] / fx$scores[, "a"])
  )
  dat$y <- stats::rnorm(nrow(dat)) + as.integer(dat$z)
  fit <- nnet::multinom(z ~ x + w, data = dat, trace = FALSE)

  # `ipw()` reads the trim or truncation record before the calibration, so the
  # weights are refused for whichever modification came last.
  cases <- list(
    list(scores = trim_of_trunc, class = "propensity_ipw_trimmed_error"),
    list(scores = trunc_of_trim, class = "propensity_ipw_truncated_error")
  )
  for (case in cases) {
    scores <- case$scores
    dat$wts <- suppressWarnings(
      wt_ate(scores, .exposure = dat$z),
      classes = "propensity_no_refit_warning"
    )
    expect_true(is_ps_calibrated(dat$wts))
    expect_match(estimand(dat$wts), "; calibrated$")
    expect_error(
      ipw(fit, lm(y ~ z, data = dat, weights = wts)),
      class = case$class
    )
  }
})

# The column count is checked against a binary exposure only. An exposure the
# binary path cannot read at all is refused there, as it always was.
test_that("three columns of scores with a continuous exposure keep the binary refusal", {
  fx <- calib_matrix_data()
  dose <- stats::rnorm(nrow(fx$scores))

  expect_error(
    ps_calibrate(fx$scores, dose),
    class = "propensity_binary_transform_error"
  )
  expect_error(
    ps_calibrate(as.data.frame(fx$scores), dose),
    class = "propensity_binary_transform_error"
  )
})

test_that("a matrix or data frame with no columns of scores is refused", {
  exposure <- c(0, 1, 0, 1)
  empty <- matrix(numeric(0), nrow = 4, ncol = 0)

  expect_error(
    ps_calibrate(empty, exposure),
    class = "propensity_matrix_dims_error"
  )
  expect_error(
    ps_calibrate(as.data.frame(empty), exposure),
    class = "propensity_matrix_dims_error"
  )
  expect_propensity_error(ps_calibrate(empty, exposure))
})

# Weights answer `is_ps_calibrated()` too, but a frame of them holds no scores,
# so it is refused as the matrix route refuses any frame it cannot read rather
# than read for a calibration record.
test_that("a data frame of calibrated weights is not read as calibrated scores", {
  fx <- calib_matrix_data()
  calibrated <- ps_calibrate(fx$scores, fx$exposure)
  weights <- wt_ate(calibrated, .exposure = fx$exposure)
  frame <- data.frame(a = weights, b = weights, c = weights)

  expect_identical(
    frame_as_score_matrix(frame),
    as.matrix(frame)
  )
  expect_error(
    ps_trim(frame, .exposure = fx$exposure),
    class = "propensity_matrix_sum_error"
  )
  expect_error(
    ps_trunc(frame, .exposure = fx$exposure),
    class = "propensity_matrix_sum_error"
  )
  expect_error(
    ps_calibrate(frame, fx$exposure),
    class = "propensity_matrix_sum_error"
  )
})

# Multinomial calibration -----------------------------------------------------

# Multinomial calibration fits a multinomial logit of the exposure on the log
# ratios of every level's score to the first level's, and returns its fitted
# probabilities. The oracle fits the same model with `nnet::multinom()`
# directly, from the formula written out by hand, under the iteration limit and
# tolerance the calibration documents.
calib_multinomial_oracle <- function(scores, exposure, fit_rows = NULL) {
  logs <- log(pmax(scores, 1e-12))
  ratios <- as.data.frame(logs[, -1, drop = FALSE] - logs[, 1])
  names(ratios) <- paste0("ratio", seq_len(ncol(ratios)))
  if (is.null(fit_rows)) {
    fit_rows <- !is.na(exposure)
  }
  fit_data <- ratios[fit_rows, , drop = FALSE]
  fit_data$exposure <- exposure[fit_rows]
  fit <- nnet::multinom(
    stats::reformulate(names(ratios), response = "exposure"),
    data = fit_data,
    trace = FALSE,
    maxit = 1000,
    reltol = 1e-10,
    MaxNWts = 100000
  )

  list(
    scores = stats::predict(fit, newdata = ratios, type = "probs"),
    coefficients = stats::coef(fit)
  )
}

test_that("multinomial calibration returns a ps_calib_matrix with its coefficients", {
  skip_if_not_installed("nnet")
  fx <- calib_matrix_data(scale = 1.5)

  calibrated <- ps_calibrate(fx$scores, fx$exposure, method = "multinomial")

  expect_s3_class(
    calibrated,
    c("ps_calib_matrix", "ps_calib", "matrix"),
    exact = TRUE
  )
  expect_identical(colnames(calibrated), levels(fx$exposure))
  meta <- ps_calib_meta(calibrated)
  expect_identical(meta$method, "multinomial")
  expect_identical(
    dimnames(meta$coefficients),
    list(c("b", "c"), c("(Intercept)", "b", "c"))
  )
  expect_true(meta$is_matrix)
  expect_identical(meta$n_obs, nrow(fx$scores))
  expect_true(is_ps_calibrated(calibrated))
})

test_that("multinomial calibration matches an independent multinom() fit", {
  skip_if_not_installed("nnet")
  fx <- calib_matrix_data(scale = 1.5)

  calibrated <- ps_calibrate(fx$scores, fx$exposure, method = "multinomial")
  oracle <- calib_multinomial_oracle(fx$scores, fx$exposure)

  expect_equal(
    unname(calib_values(calibrated)),
    unname(oracle$scores),
    tolerance = 1e-8
  )
  expect_equal(
    unname(ps_calib_meta(calibrated)$coefficients),
    unname(oracle$coefficients),
    tolerance = 1e-8
  )
})

# Scores for a `k`-level exposure, built as `calib_matrix_data()` builds
# them, with the slopes of each level after the first drawn at random.
calib_matrix_data_k <- function(n = 400, k = 4, scale = 1, seed = 20251228) {
  withr::local_seed(seed)
  x <- matrix(stats::rnorm(n * 2), n)
  eta <- cbind(0, x %*% matrix(stats::rnorm(2 * (k - 1), sd = 0.8), 2))
  truth <- calib_softmax(eta)
  cumulative <- t(apply(truth, 1, cumsum))
  level_names <- letters[seq_len(k)]
  exposure <- factor(
    level_names[
      1 + rowSums(stats::runif(n) > cumulative[, -k, drop = FALSE])
    ],
    levels = level_names
  )

  scores <- calib_softmax(eta * scale)
  colnames(scores) <- level_names

  list(scores = scores, exposure = exposure)
}

# Named columns are put in level order before anything is fit, so a matrix
# whose columns arrive in another order is calibrated as the ordered one is.
test_that("multinomial calibration matches columns to levels by name before the fit", {
  skip_if_not_installed("nnet")
  fx <- calib_matrix_data(scale = 1.5)

  expect_identical(
    ps_calibrate(
      fx$scores[, c("c", "a", "b")],
      fx$exposure,
      method = "multinomial"
    ),
    ps_calibrate(fx$scores, fx$exposure, method = "multinomial")
  )
})

# The log ratios are taken to the first level, but the span of an intercept and
# the log ratios to any one level is the same, so the fitted probabilities do
# not depend on which level comes first. The model itself is fit here with
# each level in turn first, among the columns and in the exposure, so the log
# ratios are taken to a different level each time, and the fitted
# probabilities agree up to the tolerance of the fit.
test_that("the multinomial calibration model does not depend on which level is first", {
  skip_if_not_installed("nnet")
  fx <- calib_matrix_data_k(k = 4, scale = 1.5)
  all_rows <- rep(TRUE, nrow(fx$scores))
  level_names <- levels(fx$exposure)
  fit_with_first <- function(first) {
    order_levels <- c(first, setdiff(level_names, first))
    fitted <- calibrate_matrix_multinomial(
      fx$scores[, order_levels],
      factor(fx$exposure, levels = order_levels),
      complete = all_rows,
      fit_rows = all_rows
    )
    fitted$scores[, level_names]
  }

  reference <- fit_with_first("a")
  for (first in c("b", "c", "d")) {
    expect_lt(max(abs(fit_with_first(first) - reference)), 1e-4)
  }
})

test_that("multinomial calibration does not depend on the first level of the exposure", {
  skip_if_not_installed("nnet")
  fx <- calib_matrix_data(scale = 1.5)
  calibrated <- ps_calibrate(fx$scores, fx$exposure, method = "multinomial")

  releveled <- factor(fx$exposure, levels = c("c", "a", "b"))
  from_c <- ps_calibrate(
    fx$scores[, c("c", "a", "b")],
    releveled,
    method = "multinomial"
  )
  expect_identical(colnames(from_c), c("c", "a", "b"))
  expect_equal(
    calib_values(from_c)[, c("a", "b", "c")],
    calib_values(calibrated),
    tolerance = 1e-4
  )
})

test_that("multinomial calibration returns rows that sum to one inside the unit interval", {
  skip_if_not_installed("nnet")
  fx <- calib_matrix_data(scale = 2)
  scores <- fx$scores
  scores[1:5, ] <- rep(c(1, 0, 0), each = 5)
  scores[6:8, ] <- rep(c(0, 0, 1), each = 3)

  values <- calib_values(
    ps_calibrate(scores, fx$exposure, method = "multinomial")
  )

  expect_true(all(abs(rowSums(values) - 1) < 1e-6))
  expect_true(all(values > 0 & values < 1))
})

# Scores that are the in-sample fit of a multinomial logit linear in two
# covariates have log ratios that are an invertible linear map of those
# covariates, so the recalibration model spans the same model and its maximum
# likelihood fit is the fit it was given.
test_that("multinomial calibration of a multinom() fit's own scores returns them", {
  skip_if_not_installed("nnet")
  withr::local_seed(20251227)
  n <- 400
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  truth <- calib_softmax(cbind(0, 0.8 * x1 - 0.4 * x2, -0.6 * x1 + 0.7 * x2))
  u <- stats::runif(n)
  exposure <- factor(
    c("a", "b", "c")[1 + rowSums(u > t(apply(truth, 1, cumsum))[, 1:2])],
    levels = c("a", "b", "c")
  )
  source_fit <- nnet::multinom(
    exposure ~ x1 + x2,
    trace = FALSE,
    maxit = 1000,
    reltol = 1e-12
  )
  scores <- stats::fitted(source_fit)

  calibrated <- ps_calibrate(scores, exposure, method = "multinomial")

  expect_lt(max(abs(calib_values(calibrated) - scores)), 1e-4)
})

test_that("multinomial calibration fits on complete rows with an observed exposure and maps every complete row", {
  skip_if_not_installed("nnet")
  fx <- calib_matrix_data(scale = 1.5)
  scores <- fx$scores
  scores[3, 2] <- NA
  scores[7, ] <- NA
  exposure <- fx$exposure
  exposure[c(2, 9)] <- NA

  calibrated <- ps_calibrate(scores, exposure, method = "multinomial")
  values <- calib_values(calibrated)

  expect_true(all(is.na(values[c(3, 7), ])))
  expect_false(anyNA(values[-c(3, 7), ]))

  fit_rows <- !seq_len(nrow(scores)) %in% c(2, 3, 7, 9)
  oracle <- calib_multinomial_oracle(fx$scores, fx$exposure, fit_rows)
  expect_equal(
    unname(values[-c(3, 7), ]),
    unname(oracle$scores[-c(3, 7), ]),
    tolerance = 1e-8
  )
})

test_that("a data frame of scores is calibrated by the multinomial model as its matrix is", {
  skip_if_not_installed("nnet")
  fx <- calib_matrix_data(scale = 1.5)

  expect_identical(
    ps_calibrate(as.data.frame(fx$scores), fx$exposure, method = "multinomial"),
    ps_calibrate(fx$scores, fx$exposure, method = "multinomial")
  )
})

test_that("weights from a multinomial calibration are calibrated weights", {
  skip_if_not_installed("nnet")
  fx <- calib_matrix_data(scale = 1.5)
  calibrated <- ps_calibrate(fx$scores, fx$exposure, method = "multinomial")

  weights <- wt_ate(calibrated, .exposure = fx$exposure)

  expect_true(is_ps_calibrated(weights))
  expect_identical(estimand(weights), "ate; calibrated")
  expect_equal(
    as.numeric(weights),
    as.numeric(wt_ate(calib_values(calibrated), .exposure = fx$exposure)),
    tolerance = 1e-12
  )
})

test_that("a ps_calib_matrix prints its multinomial coefficients", {
  skip_if_not_installed("nnet")
  fx <- calib_matrix_data(scale = 1.5)
  calibrated <- ps_calibrate(fx$scores, fx$exposure, method = "multinomial")

  expect_snapshot(print(calibrated, n = 2))
})

# The iteration limit is the one setting a caller cannot reach, so the warning
# is pinned by lowering it until the fit stops short.
test_that("a multinomial calibration that does not converge is reported", {
  skip_if_not_installed("nnet")
  fx <- calib_matrix_data(scale = 1.5)
  local_mocked_bindings(
    calibration_multinom_control = function() list(maxit = 1L, reltol = 1e-10)
  )

  expect_warning(
    ps_calibrate(fx$scores, fx$exposure, method = "multinomial"),
    class = "propensity_convergence_warning"
  )
  expect_propensity_warning(
    ps_calibrate(fx$scores, fx$exposure, method = "multinomial")
  )
})

# A level no unit with a complete row of scores was observed in has no data to
# fit its part of the model, so it is refused before the fit rather than left to
# a coefficient without bound.
test_that("multinomial calibration refuses an exposure level no fitted unit takes", {
  skip_if_not_installed("nnet")
  fx <- calib_matrix_data(scale = 1.5)
  exposure <- factor(as.character(fx$exposure), levels = c("a", "b", "c", "d"))
  scores <- cbind(fx$scores * 0.9, d = 0.1)
  scores[exposure == "c", ] <- NA

  expect_error(
    ps_calibrate(scores, exposure, method = "multinomial"),
    class = "propensity_categorical_levels_error"
  )
  expect_propensity_error(ps_calibrate(
    scores,
    exposure,
    method = "multinomial"
  ))
})

# Isotonic calibration --------------------------------------------------------

# The reference implementation of the validation study that chose the matrix
# methods, written with `stats::isoreg()` rather than the package's own
# pool-adjacent-violators code. Each column is fit by isotonic regression of
# the indicator of its level on its scores, and read as a step function that
# takes the value of the block whose left end is the largest fitted score at or
# below the score read, clamped at both ends. Each column is then floored at
# the smallest value it takes among units of its level, and the rows are
# renormalized. `fit_rows` selects the units the fit reads; every row is read.
calib_isoreg_oracle <- function(scores, exposure, fit_rows = NULL) {
  if (is.null(fit_rows)) {
    fit_rows <- !is.na(exposure)
  }
  k <- ncol(scores)
  arm <- as.integer(exposure)
  pav_fit <- function(x, y) {
    o <- order(x)
    fit <- stats::isoreg(x[o], y[o])
    list(x = x[o], yf = fit$yf)
  }
  pav_predict <- function(fit, xn) {
    i <- findInterval(xn, fit$x, left.open = FALSE)
    i[i < 1] <- 1
    fit$yf[i]
  }
  fits <- lapply(seq_len(k), function(j) {
    pav_fit(scores[fit_rows, j], as.numeric(arm[fit_rows] == j))
  })
  unfloored <- sapply(seq_len(k), function(j) {
    pav_predict(fits[[j]], scores[, j])
  })
  floors <- vapply(
    seq_len(k),
    function(j) min(unfloored[fit_rows & arm == j, j]),
    numeric(1)
  )
  floored <- sweep(unfloored, 2, floors, pmax)

  list(
    scores = floored / rowSums(floored),
    unfloored = unfloored,
    floors = floors
  )
}

test_that("isotonic calibration returns a ps_calib_matrix with its floors", {
  fx <- calib_matrix_data(scale = 1.5)

  calibrated <- ps_calibrate(fx$scores, fx$exposure, method = "isoreg")

  expect_s3_class(
    calibrated,
    c("ps_calib_matrix", "ps_calib", "matrix"),
    exact = TRUE
  )
  expect_identical(colnames(calibrated), levels(fx$exposure))
  meta <- ps_calib_meta(calibrated)
  expect_identical(meta$method, "isoreg")
  expect_identical(names(meta$floors), levels(fx$exposure))
  expect_true(all(meta$floors > 0))
  expect_true(meta$is_matrix)
  expect_identical(meta$n_obs, nrow(fx$scores))
  expect_true(is_ps_calibrated(calibrated))
})

test_that("isotonic calibration matches the reference implementation", {
  fx <- calib_matrix_data(n = 500, scale = 1.5, seed = 20251227)

  calibrated <- ps_calibrate(fx$scores, fx$exposure, method = "isoreg")
  oracle <- calib_isoreg_oracle(fx$scores, fx$exposure)

  expect_equal(
    unname(calib_values(calibrated)),
    unname(oracle$scores),
    tolerance = 1e-12
  )
  expect_equal(
    unname(ps_calib_meta(calibrated)$floors),
    oracle$floors,
    tolerance = 1e-12
  )
})

# The lowest block of a column's step function holds no unit of that column's
# level whenever the lowest scores of the column belong to other levels, and
# its value is then 0. The floor lifts it to a positive score.
test_that("isotonic calibration floors each column before renormalizing the rows", {
  fx <- calib_matrix_data(scale = 2)

  calibrated <- ps_calibrate(fx$scores, fx$exposure, method = "isoreg")
  oracle <- calib_isoreg_oracle(fx$scores, fx$exposure)
  values <- calib_values(calibrated)

  expect_true(any(oracle$unfloored == 0))
  expect_true(all(ps_calib_meta(calibrated)$floors > 0))
  expect_true(all(values > 0 & values < 1))
  expect_true(all(abs(rowSums(values) - 1) < 1e-6))

  floors <- ps_calib_meta(calibrated)$floors
  lifted <- which(oracle$unfloored == 0, arr.ind = TRUE)
  floored <- sweep(oracle$unfloored, 2, floors, pmax)
  expect_equal(
    values[lifted],
    unname(floors[lifted[, "col"]] / rowSums(floored)[lifted[, "row"]]),
    tolerance = 1e-12
  )
})

# Tied scores fall in the same block of the step function, so units with the
# same row of scores come back with the same calibrated row.
test_that("isotonic calibration reads tied scores as one value", {
  fx <- calib_matrix_data(n = 400, scale = 1.5)
  scores <- round(fx$scores, 1)
  scores[, "c"] <- 1 - scores[, "a"] - scores[, "b"]
  keep <- scores[, "c"] >= 0
  scores <- scores[keep, ]
  exposure <- fx$exposure[keep]

  calibrated <- ps_calibrate(scores, exposure, method = "isoreg")
  values <- calib_values(calibrated)

  expect_equal(
    unname(values),
    unname(calib_isoreg_oracle(scores, exposure)$scores),
    tolerance = 1e-12
  )
  row_key <- apply(scores, 1, paste, collapse = "/")
  expect_lt(length(unique(row_key)), length(row_key))
  for (key in unique(row_key[duplicated(row_key)])) {
    same <- values[row_key == key, , drop = FALSE]
    expect_equal(
      same,
      same[rep(1, nrow(same)), , drop = FALSE],
      tolerance = 1e-12,
      ignore_attr = TRUE
    )
  }
  expect_true(all(abs(rowSums(values) - 1) < 1e-6))
  expect_true(all(values > 0 & values < 1))
})

# Unlike binary isotonic calibration, which reads each unit from the fit for
# the group it belongs to, the matrix method reads every column for every unit,
# so a complete row whose exposure is missing is read off the step functions
# and returned as a full row.
test_that("isotonic calibration fits on complete rows with an observed exposure and maps every complete row", {
  fx <- calib_matrix_data(scale = 1.5)
  scores <- fx$scores
  scores[3, 2] <- NA
  scores[7, ] <- NA
  exposure <- fx$exposure
  exposure[c(2, 9)] <- NA

  calibrated <- ps_calibrate(scores, exposure, method = "isoreg")
  values <- calib_values(calibrated)

  expect_true(all(is.na(values[c(3, 7), ])))
  expect_false(anyNA(values[-c(3, 7), ]))

  fit_rows <- !seq_len(nrow(scores)) %in% c(2, 3, 7, 9)
  oracle <- calib_isoreg_oracle(fx$scores, fx$exposure, fit_rows)
  expect_equal(
    unname(values[-c(3, 7), ]),
    unname(oracle$scores[-c(3, 7), ]),
    tolerance = 1e-12
  )
})

test_that("a data frame of scores is calibrated by isotonic regression as its matrix is", {
  fx <- calib_matrix_data(scale = 1.5)

  expect_identical(
    ps_calibrate(as.data.frame(fx$scores), fx$exposure, method = "isoreg"),
    ps_calibrate(fx$scores, fx$exposure, method = "isoreg")
  )
})

test_that("weights from an isotonic calibration are calibrated weights", {
  fx <- calib_matrix_data(scale = 1.5)
  calibrated <- ps_calibrate(fx$scores, fx$exposure, method = "isoreg")

  weights <- wt_ate(calibrated, .exposure = fx$exposure)

  expect_true(is_ps_calibrated(weights))
  expect_identical(estimand(weights), "ate; calibrated")
  expect_equal(
    as.numeric(weights),
    as.numeric(wt_ate(calib_values(calibrated), .exposure = fx$exposure)),
    tolerance = 1e-12
  )
})

test_that("a ps_calib_matrix prints its isotonic floors", {
  fx <- calib_matrix_data(scale = 1.5)
  calibrated <- ps_calibrate(fx$scores, fx$exposure, method = "isoreg")

  expect_snapshot(print(calibrated, n = 2))
})

# A level no unit in the fit takes has an indicator that is never 1, so its
# column has no fit and no floor.
test_that("isotonic calibration refuses an exposure level no fitted unit takes", {
  fx <- calib_matrix_data(scale = 1.5)
  exposure <- factor(as.character(fx$exposure), levels = c("a", "b", "c", "d"))
  scores <- cbind(fx$scores * 0.9, d = 0.1)

  expect_error(
    ps_calibrate(scores, exposure, method = "isoreg"),
    class = "propensity_categorical_levels_error"
  )
  expect_propensity_error(ps_calibrate(scores, exposure, method = "isoreg"))

  # A level taken only by units whose row of scores is incomplete is in the
  # exposure but not in the fit.
  exposure[1:5] <- "d"
  scores[1:5, ] <- NA
  expect_true(all(levels(exposure) %in% exposure))
  expect_error(
    ps_calibrate(scores, exposure, method = "isoreg"),
    class = "propensity_categorical_levels_error"
  )
})

# Four levels and more ---------------------------------------------------------

test_that("multinomial calibration of four levels matches an independent multinom() fit", {
  skip_if_not_installed("nnet")
  fx <- calib_matrix_data_k(k = 4, scale = 1.5)

  calibrated <- ps_calibrate(fx$scores, fx$exposure, method = "multinomial")
  oracle <- calib_multinomial_oracle(fx$scores, fx$exposure)

  expect_equal(
    unname(calib_values(calibrated)),
    unname(oracle$scores),
    tolerance = 1e-8
  )
  expect_identical(
    dimnames(ps_calib_meta(calibrated)$coefficients),
    list(c("b", "c", "d"), c("(Intercept)", "b", "c", "d"))
  )
  expect_true(all(abs(rowSums(calib_values(calibrated)) - 1) < 1e-6))
})

test_that("isotonic calibration of four levels matches the reference implementation", {
  fx <- calib_matrix_data_k(k = 4, scale = 1.5)

  calibrated <- ps_calibrate(fx$scores, fx$exposure, method = "isoreg")
  oracle <- calib_isoreg_oracle(fx$scores, fx$exposure)

  expect_equal(
    unname(calib_values(calibrated)),
    unname(oracle$scores),
    tolerance = 1e-12
  )
  expect_identical(names(ps_calib_meta(calibrated)$floors), letters[1:4])
  expect_true(all(abs(rowSums(calib_values(calibrated)) - 1) < 1e-6))
})

# The header shows the coefficients of a three-level fit and only their
# dimensions beyond that, where there are too many to read on one line.
test_that("a ps_calib_matrix of four levels prints the size of its coefficients", {
  skip_if_not_installed("nnet")
  fx <- calib_matrix_data_k(k = 4, scale = 1.5)
  calibrated <- ps_calibrate(fx$scores, fx$exposure, method = "multinomial")

  expect_snapshot(print(calibrated, n = 2))
})

# `nnet::multinom()` refuses more than 1000 weights by default, which a model
# of the log ratios reaches at 32 levels.
test_that("multinomial calibration fits an exposure of many levels", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  withr::local_seed(20251229)
  k <- 32
  n <- 3000
  eta <- cbind(0, matrix(stats::rnorm(n * (k - 1)), n))
  truth <- calib_softmax(eta)
  level_names <- sprintf("L%02d", seq_len(k))
  exposure <- factor(
    level_names[
      1 + rowSums(stats::runif(n) > t(apply(truth, 1, cumsum))[, -k])
    ],
    levels = level_names
  )
  scores <- calib_softmax(eta * 1.2)
  colnames(scores) <- level_names

  calibrated <- ps_calibrate(scores, exposure, method = "multinomial")

  expect_identical(dim(ps_calib_meta(calibrated)$coefficients), c(31L, 32L))
  expect_true(all(abs(rowSums(calib_values(calibrated)) - 1) < 1e-6))
})

# The binary path calibrates one score per observation, and the methods that
# calibrate a row of scores across three or more levels do not apply to it.
test_that("the categorical methods are refused for scores of a binary exposure", {
  ps <- c(0.2, 0.4, 0.6, 0.8, 0.3, 0.7)
  exposure <- c(0, 1, 0, 1, 1, 0)
  two_columns <- cbind(control = 1 - ps, treated = ps)
  inputs <- list(
    ps,
    two_columns,
    matrix(ps, ncol = 1),
    as.data.frame(two_columns)
  )

  for (method in c("temperature", "multinomial")) {
    for (input in inputs) {
      expect_identical(
        calib_refusal(ps_calibrate(input, exposure, method = method)),
        list(class = "propensity_method_error", call = "ps_calibrate")
      )
    }
  }
  expect_propensity_error(
    ps_calibrate(two_columns, exposure, method = "temperature")
  )
})

# Scores that rank each unit's observed level highest, by a margin `bump` on the
# log scale, separate the levels, and the multinomial fit runs its coefficients
# toward infinity until nnet's absolute tolerance stops it.
calib_separated_scores <- function(bump, seed = 2, n = 100, noise = 0.1) {
  withr::local_seed(seed)
  level_names <- c("a", "b", "c")
  exposure <- factor(
    sample(level_names, n, replace = TRUE),
    levels = level_names
  )
  eta <- matrix(stats::runif(n * 3, -noise, noise), n)
  observed <- cbind(seq_len(n), as.integer(exposure))
  eta[observed] <- eta[observed] + bump
  scores <- calib_softmax(eta)
  colnames(scores) <- level_names

  list(scores = scores, exposure = exposure)
}

test_that("a multinomial calibration of nearly separated scores is reported", {
  skip_if_not_installed("nnet")
  fx <- calib_separated_scores(bump = 0.5)

  expect_warning(
    ps_calibrate(fx$scores, fx$exposure, method = "multinomial"),
    class = "propensity_convergence_warning"
  )
  calibrated <- suppressWarnings(
    ps_calibrate(fx$scores, fx$exposure, method = "multinomial"),
    classes = "propensity_convergence_warning"
  )
  expect_s3_class(calibrated, "ps_calib_matrix")
  values <- calib_values(calibrated)
  expect_true(any(values < 1e-8 | values > 1 - 1e-8))
  expect_propensity_warning(
    ps_calibrate(fx$scores, fx$exposure, method = "multinomial")
  )
})

test_that("a multinomial calibration that rounds separated scores to 0 or 1 is refused", {
  skip_if_not_installed("nnet")
  fx <- calib_separated_scores(bump = 2)

  # The refusal says what is wrong, and no warning comes ahead of it.
  expect_no_warning(
    expect_error(
      ps_calibrate(fx$scores, fx$exposure, method = "multinomial"),
      class = "propensity_range_error"
    )
  )

  # The refusal describes what any of the matrix methods can do, not the
  # sharpening only a small temperature performs.
  refusal <- rlang::catch_cnd(
    ps_calibrate(fx$scores, fx$exposure, method = "multinomial"),
    classes = "propensity_range_error"
  )
  expect_no_match(conditionMessage(refusal), "sharpened")
  expect_propensity_error(
    ps_calibrate(fx$scores, fx$exposure, method = "multinomial")
  )
})

# The message of the convergence warning an expression raises, or `NA` when it
# raises none, so a test can say which of the warnings fired.
calib_convergence_message <- function(expr) {
  cnd <- rlang::catch_cnd(expr, classes = "propensity_convergence_warning")
  if (is.null(cnd)) NA_character_ else conditionMessage(cnd)
}

# Six units separated by a margin of 1 drive the fit's negative log-likelihood
# below nnet's absolute tolerance while every calibrated score stays more than
# 1e-8 from 0 and 1, so the separation is read from the fit alone.
test_that("a multinomial fit stopped by separation is reported as separation", {
  skip_if_not_installed("nnet")
  fx <- calib_separated_scores(bump = 1, seed = 1, n = 6, noise = 0.01)

  calibrated <- suppressWarnings(
    ps_calibrate(fx$scores, fx$exposure, method = "multinomial"),
    classes = "propensity_convergence_warning"
  )
  values <- calib_values(calibrated)
  expect_true(all(values > 1e-8 & values < 1 - 1e-8))
  expect_match(
    calib_convergence_message(
      ps_calibrate(fx$scores, fx$exposure, method = "multinomial")
    ),
    "indicates separation between exposure levels"
  )
  expect_propensity_warning(
    ps_calibrate(fx$scores, fx$exposure, method = "multinomial")
  )
})

# Scores that are the true probabilities of a multinomial logit overlap and fit
# with a large negative log-likelihood. Ten units sit far out along the
# covariate, where one level is all but impossible, and their calibrated scores
# for it lie many orders of magnitude below 1e-8, while every other unit's lie
# far above it, so the ten rows reported do not depend on rounding. That is
# reported as what it is, not as separation.
calib_near_endpoint_scores <- function() {
  withr::local_seed(4)
  x <- c(stats::rnorm(290), stats::rnorm(10, -15, 0.2))
  scores <- calib_softmax(cbind(0, 0.8 * x, -2 + 2 * x))
  level_names <- c("a", "b", "c")
  colnames(scores) <- level_names
  exposure <- factor(
    level_names[apply(scores, 1, function(p) sample(3, 1, prob = p))],
    levels = level_names
  )

  list(scores = scores, exposure = exposure)
}

test_that("a calibrated score near 0 or 1 without separation is reported as such", {
  skip_if_not_installed("nnet")
  fx <- calib_near_endpoint_scores()
  scores <- fx$scores
  exposure <- fx$exposure

  calibrated <- suppressWarnings(
    ps_calibrate(scores, exposure, method = "multinomial"),
    classes = "propensity_convergence_warning"
  )
  values <- calib_values(calibrated)
  row_distance <- apply(pmin(values, 1 - values), 1, min)
  expect_identical(sum(row_distance < 1e-8), 10L)
  expect_true(all(row_distance < 1e-12 | row_distance > 1e-5))
  message <- calib_convergence_message(
    ps_calibrate(scores, exposure, method = "multinomial")
  )
  expect_match(message, "within 1e-8 of 0 or 1", fixed = TRUE)
  expect_no_match(message, "separat")
  expect_propensity_warning(ps_calibrate(
    scores,
    exposure,
    method = "multinomial"
  ))
})

test_that("a fitted binary model refuses the categorical methods", {
  withr::local_seed(20251230)
  x <- stats::rnorm(100)
  z <- stats::rbinom(100, 1, stats::plogis(x))
  fit <- stats::glm(z ~ x, family = stats::binomial())

  expect_identical(
    calib_refusal(ps_calibrate(fit, method = "temperature")),
    list(class = "propensity_method_error", call = "ps_calibrate")
  )
  expect_identical(
    calib_refusal(ps_calibrate(fit, method = "multinomial")),
    list(class = "propensity_method_error", call = "ps_calibrate")
  )

  # A fit the binary route cannot read at all is reported as such first.
  gaussian_fit <- stats::glm(x ~ z)
  expect_identical(
    calib_refusal(ps_calibrate(gaussian_fit, method = "temperature")),
    list(class = "propensity_model_family_error", call = "ps_calibrate")
  )
})

# A refused call has nothing to announce, so the column or the exposure a route
# would have read is not announced before the refusal.
test_that("a categorical method refused for binary scores announces nothing first", {
  withr::local_options(propensity.quiet = FALSE)
  withr::local_seed(20251231)
  x <- stats::rnorm(60)
  z <- stats::rbinom(60, 1, stats::plogis(x))
  ps <- stats::plogis(x)
  fit <- stats::glm(z ~ x, family = stats::binomial())
  expect_refused_silently <- function(expr) {
    expect_no_message(
      expect_error(expr, class = "propensity_method_error")
    )
  }

  two_columns <- cbind(control = 1 - ps, treated = ps)
  expect_refused_silently(
    ps_calibrate(two_columns, z, method = "temperature")
  )
  expect_refused_silently(
    ps_calibrate(as.data.frame(two_columns), z, method = "multinomial")
  )
  expect_refused_silently(ps_calibrate(fit, method = "temperature"))
})

test_that("a ps_calib_matrix of six levels prints the range of its isotonic floors", {
  fx <- calib_matrix_data_k(n = 600, k = 6, scale = 1.5)
  calibrated <- ps_calibrate(fx$scores, fx$exposure, method = "isoreg")

  expect_snapshot(print(calibrated, n = 2))
})

# A fit cut off at ten iterations, well short of where this fixture converges,
# already holds the ten rows whose scores lie far below 1e-8. One warning
# reports both: the scores near the ends of the interval, and that the fit
# stopped before its tolerance was met.
test_that("a multinomial fit stopped at the iteration limit says so in the warning it raises", {
  skip_if_not_installed("nnet")
  fx <- calib_near_endpoint_scores()
  local_mocked_bindings(
    calibration_multinom_control = function() list(maxit = 10L, reltol = 1e-10)
  )

  message <- calib_convergence_message(
    ps_calibrate(fx$scores, fx$exposure, method = "multinomial")
  )
  expect_match(message, "within 1e-8 of 0 or 1", fixed = TRUE)
  expect_match(message, "limit of 10 iterations", fixed = TRUE)
  expect_length(
    testthat::capture_warnings(
      ps_calibrate(fx$scores, fx$exposure, method = "multinomial")
    ),
    1
  )
  expect_propensity_warning(
    ps_calibrate(fx$scores, fx$exposure, method = "multinomial")
  )
})

# A fit that separates the levels and also reached the iteration limit reports
# both in the one separation warning. The checker is called directly with a
# stand-in for the fit, since a real fit that does both is not reproducible.
test_that("a separated multinomial fit stopped at the iteration limit says so in the separation warning", {
  fit <- list(value = 1e-5, convergence = 1L)
  calibrated <- matrix(c(0.2, 0.3, 0.5, 0.6, 0.3, 0.1), 2, byrow = TRUE)

  expect_warning(
    check_multinomial_calibration_fit(fit, calibrated, maxit = 1000L),
    class = "propensity_convergence_warning"
  )
  message <- calib_convergence_message(
    check_multinomial_calibration_fit(fit, calibrated, maxit = 1000L)
  )
  expect_match(
    message,
    "indicates separation between exposure levels",
    fixed = TRUE
  )
  expect_match(message, "limit of 1000 iterations", fixed = TRUE)
  expect_length(
    testthat::capture_warnings(
      check_multinomial_calibration_fit(fit, calibrated, maxit = 1000L)
    ),
    1
  )
})

# Fitted multinomial models of three or more levels ---------------------------

# A `nnet::multinom()` fit of three or more levels reports one column of fitted
# probabilities per level, and is calibrated on the matrix path with the
# exposure read off the fit. The tests pin that the result is the calibration
# of the fitted matrix against that exposure, under the matrix defaults and
# refusals, and that recalibrating the fit's own in-sample probabilities with
# temperature scaling or the multinomial model is announced. Those methods
# change little the probabilities of an unweighted, unpenalized maximum
# likelihood fit, and the notice states that as a property of such fits, not
# as a claim about the result at hand.
calib_multinom_data <- function(n = 300, k = 3, seed = 20251226) {
  withr::local_seed(seed)
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  slopes <- rbind(
    c(0.9, -0.7, 0.4)[seq_len(k - 1)],
    c(-0.5, 0.8, -0.6)[seq_len(k - 1)]
  )
  truth <- calib_softmax(cbind(0, cbind(x1, x2) %*% slopes))
  level_names <- letters[seq_len(k)]
  cumulative <- t(apply(truth, 1, cumsum))
  data.frame(
    x1 = x1,
    x2 = x2,
    trt = factor(
      level_names[
        1 + rowSums(stats::runif(n) > cumulative[, -k, drop = FALSE])
      ],
      levels = level_names
    )
  )
}

calib_multinom_fit <- function(dat) {
  nnet::multinom(trt ~ x1 + x2, data = dat, trace = FALSE)
}

test_that("a multinomial fit of three or more levels is calibrated as the matrix it fits", {
  skip_if_not_installed("nnet")
  for (k in c(3, 4)) {
    dat <- calib_multinom_data(k = k)
    fit <- calib_multinom_fit(dat)
    scores <- stats::fitted(fit)

    for (method in c("temperature", "multinomial", "isoreg")) {
      from_model <- ps_calibrate(fit, method = method)
      expect_s3_class(
        from_model,
        c("ps_calib_matrix", "ps_calib", "matrix"),
        exact = TRUE
      )
      expect_identical(
        from_model,
        ps_calibrate(scores, dat$trt, method = method)
      )
    }
    expect_identical(
      ps_calibrate(fit),
      ps_calibrate(fit, method = "temperature")
    )
    expect_identical(
      ps_calibrate(fit, .exposure = dat$trt, method = "isoreg"),
      ps_calibrate(scores, dat$trt, method = "isoreg")
    )
  }
})

test_that("weights from a calibrated multinomial fit are calibrated weights", {
  skip_if_not_installed("nnet")
  dat <- calib_multinom_data()
  calibrated <- ps_calibrate(calib_multinom_fit(dat), method = "isoreg")

  weights <- wt_ate(calibrated, .exposure = dat$trt)

  expect_true(is_ps_calibrated(weights))
  expect_identical(estimand(weights), "ate; calibrated")
})

# The unweighted, unpenalized, converged fit of a multinomial logit with an
# intercept satisfies the score equations that put the fitted temperature at 1,
# and its log ratios lie inside the family the multinomial calibration fits, so
# calibrating it against its own response returns it up to the tolerance at
# which the two fits stop.
test_that("recalibrating a multinomial fit's own probabilities returns them nearly unchanged", {
  skip_if_not_installed("nnet")
  for (k in c(3, 4)) {
    dat <- calib_multinom_data(k = k)
    fit <- calib_multinom_fit(dat)
    scores <- stats::fitted(fit)

    temperature <- ps_calibrate(fit, method = "temperature")
    expect_lt(abs(ps_calib_meta(temperature)$temperature - 1), 1e-3)
    expect_lt(max(abs(calib_values(temperature) - scores)), 1e-3)

    multinomial <- ps_calibrate(fit, method = "multinomial")
    expect_lt(max(abs(calib_values(multinomial) - scores)), 1e-3)
  }
})

test_that("recalibrating a multinomial fit's own probabilities is announced", {
  skip_if_not_installed("nnet")
  withr::local_options(propensity.quiet = FALSE)
  dat <- calib_multinom_data()
  fit <- calib_multinom_fit(dat)
  notices <- function(method) {
    messages <- testthat::capture_messages(
      ps_calibrate(fit, .exposure = dat$trt, method = method)
    )
    grep("in-sample", messages, value = TRUE)
  }

  expect_length(notices("temperature"), 1)
  expect_length(notices("multinomial"), 1)
  expect_length(notices("isoreg"), 0)
  expect_match(notices("temperature"), "unweighted, unpenalized")
  expect_match(notices("multinomial"), "with an intercept")
  expect_no_match(notices("temperature"), "close to 1")
  expect_silent(
    suppressMessages(ps_calibrate(fit, .exposure = dat$trt))
  )
  expect_snapshot(out <- ps_calibrate(fit, .exposure = dat$trt))
  expect_snapshot(
    out <- ps_calibrate(fit, .exposure = dat$trt, method = "multinomial")
  )
})

# A penalized fit does not satisfy the unpenalized score equations the
# calibration solves, so recalibrating it moves its probabilities. The notice
# still appears, because it describes when these methods change little rather
# than asserting that this result is unchanged.
test_that("recalibrating a penalized multinomial fit moves it and is still announced", {
  skip_if_not_installed("nnet")
  withr::local_options(propensity.quiet = FALSE)
  dat <- calib_multinom_data()
  fit <- nnet::multinom(trt ~ x1 + x2, data = dat, decay = 5, trace = FALSE)

  scores <- stats::fitted(fit)
  for (method in c("temperature", "multinomial")) {
    messages <- testthat::capture_messages(ps_calibrate(fit, method = method))
    calibrated <- suppressMessages(ps_calibrate(fit, method = method))
    expect_length(grep("unweighted, unpenalized", messages), 1)
    expect_gt(max(abs(calib_values(calibrated) - scores)), 0.01)
  }
})

# Calibration counts every unit once, so the scores of a fit made under case
# weights are refused, by every method, rather than calibrated as though the
# weights were not there. The refusal comes before anything is announced.
# Weights of 1 are no weights at all and pass.
test_that("a multinomial fit made with case weights is refused", {
  skip_if_not_installed("nnet")
  withr::local_options(propensity.quiet = FALSE)
  dat <- calib_multinom_data()
  dat$w <- exp(dat$x1)
  weighted <- nnet::multinom(
    trt ~ x1 + x2,
    data = dat,
    weights = w,
    trace = FALSE
  )

  for (method in c("temperature", "multinomial", "isoreg")) {
    expect_error(
      expect_no_message(ps_calibrate(weighted, method = method)),
      class = "propensity_model_weights_error"
    )
    expect_error(
      ps_calibrate(weighted, .exposure = dat$trt, method = method),
      class = "propensity_model_weights_error"
    )
  }
  expect_propensity_error(ps_calibrate(weighted))

  # Calibrating the fitted values instead is the unweighted calibration the
  # refusal points to.
  expect_s3_class(
    suppressMessages(ps_calibrate(stats::fitted(weighted), dat$trt)),
    "ps_calib_matrix"
  )
})

test_that("a multinomial fit made with unit case weights is calibrated", {
  skip_if_not_installed("nnet")
  dat <- calib_multinom_data()
  dat$one <- rep(1, nrow(dat))
  unit <- nnet::multinom(
    trt ~ x1 + x2,
    data = dat,
    weights = one,
    trace = FALSE
  )

  for (method in c("temperature", "multinomial", "isoreg")) {
    expect_identical(
      suppressMessages(ps_calibrate(unit, method = method)),
      ps_calibrate(stats::fitted(unit), dat$trt, method = method)
    )
  }
})

# With a nonzero `summ`, `nnet::multinom()` sorts the rows and merges duplicate
# ones before fitting, so its fitted values are no longer one per unit, in the
# order of the data. The fit records `summ` only in its call, so the value is
# read where the formula was written: 0, 0L, FALSE, or no `summ` at all pass,
# and anything else is refused, including a value that can no longer be found.
# A summarized fit prints the dimensions of its merged design, which is kept out
# of the test output.
calib_multinom_summ_data <- function() {
  dat <- calib_multinom_data()
  dat$hi1 <- dat$x1 > 0
  dat$hi2 <- dat$x2 > 0
  dat
}

# The value of `summ` is written into the fitting call, since a fit made
# through a forwarded argument records only the name it was forwarded under.
calib_quiet_multinom <- function(formula, data, summ) {
  withr::with_output_sink(
    nullfile(),
    rlang::inject(
      nnet::multinom(formula, data = data, summ = !!summ, trace = FALSE)
    )
  )
}

test_that("a multinomial fit made with a nonzero summ is refused", {
  skip_if_not_installed("nnet")
  dat <- calib_multinom_summ_data()

  for (summ in list(1, 2L, 3, TRUE)) {
    fit <- calib_quiet_multinom(trt ~ hi1 + hi2, data = dat, summ = summ)
    for (method in c("temperature", "multinomial", "isoreg")) {
      expect_error(
        ps_calibrate(fit, method = method),
        class = "propensity_multinom_summ_error"
      )
    }
  }

  summarized <- calib_quiet_multinom(trt ~ hi1 + hi2, data = dat, summ = 2)
  expect_lt(nrow(stats::fitted(summarized)), nrow(dat))
  expect_propensity_error(ps_calibrate(summarized))
})

test_that("a multinomial fit made with summ of zero is calibrated", {
  skip_if_not_installed("nnet")
  withr::local_options(propensity.quiet = TRUE)
  dat <- calib_multinom_summ_data()
  plain <- nnet::multinom(trt ~ hi1 + hi2, data = dat, trace = FALSE)
  expected <- ps_calibrate(plain, method = "isoreg")

  for (summ in list(0, 0L, FALSE)) {
    fit <- calib_quiet_multinom(trt ~ hi1 + hi2, data = dat, summ = summ)
    expect_identical(ps_calibrate(fit, method = "isoreg"), expected)
  }
})

test_that("summ is read where the model formula was written", {
  skip_if_not_installed("nnet")
  withr::local_options(propensity.quiet = TRUE)
  dat <- calib_multinom_summ_data()
  fit_with <- function(value) {
    level <- value
    withr::with_output_sink(
      nullfile(),
      nnet::multinom(trt ~ hi1 + hi2, data = dat, summ = level, trace = FALSE)
    )
  }

  expect_s3_class(
    ps_calibrate(fit_with(0), method = "isoreg"),
    "ps_calib_matrix"
  )
  expect_error(
    ps_calibrate(fit_with(2), method = "isoreg"),
    class = "propensity_multinom_summ_error"
  )

  # A `summ` that can no longer be evaluated cannot be shown to be zero.
  unfindable <- fit_with(0)
  unfindable$call$summ <- quote(no_such_summ_value)
  expect_error(
    ps_calibrate(unfindable, method = "isoreg"),
    class = "propensity_multinom_summ_error"
  )
})

test_that("`propensity.quiet` silences the in-sample notice", {
  skip_if_not_installed("nnet")
  withr::local_options(propensity.quiet = TRUE)
  dat <- calib_multinom_data()
  fit <- calib_multinom_fit(dat)

  for (method in c("temperature", "multinomial")) {
    expect_no_message(ps_calibrate(fit, .exposure = dat$trt, method = method))
  }
})

# The dots exist to match the generic. A misspelled argument absorbed there
# would otherwise calibrate with the default method as though nothing had been
# asked for.
test_that("a multinomial fit of three or more levels refuses unused arguments", {
  skip_if_not_installed("nnet")
  fit <- calib_multinom_fit(calib_multinom_data())

  expect_identical(
    calib_refusal(ps_calibrate(fit, mehtod = "isoreg")),
    list(class = "rlib_error_dots_nonempty", call = "ps_calibrate")
  )
  expect_identical(
    calib_refusal(ps_calibrate(fit, smoth = FALSE)),
    list(class = "rlib_error_dots_nonempty", call = "ps_calibrate")
  )
})

test_that("a multinomial fit of three or more levels refuses what the matrix path refuses", {
  skip_if_not_installed("nnet")
  fit <- calib_multinom_fit(calib_multinom_data())

  expect_identical(
    calib_refusal(ps_calibrate(fit, method = "logistic")),
    list(class = "propensity_method_error", call = "ps_calibrate")
  )
  expect_identical(
    calib_refusal(ps_calibrate(fit, smooth = FALSE)),
    list(class = "propensity_unsupported_arg_error", call = "ps_calibrate")
  )
  expect_identical(
    calib_refusal(ps_calibrate(fit, .focal_level = "a")),
    list(class = "propensity_unsupported_arg_error", call = "ps_calibrate")
  )
  expect_propensity_error(ps_calibrate(fit, method = "logistic"))
})

# A refused call has nothing to announce, so the exposure the fit would have
# been read for is not announced before the refusal.
test_that("a refused multinomial fit of three or more levels announces nothing first", {
  skip_if_not_installed("nnet")
  withr::local_options(propensity.quiet = FALSE)
  fit <- calib_multinom_fit(calib_multinom_data())

  expect_no_message(
    expect_error(
      ps_calibrate(fit, method = "logistic"),
      class = "propensity_method_error"
    )
  )
  expect_no_message(
    expect_error(
      ps_calibrate(fit, smooth = TRUE),
      class = "propensity_unsupported_arg_error"
    )
  )
})

# Combining calibrated scores --------------------------------------------------

# A calibration record describes the fit the scores were calibrated with: its
# method and, on the matrix path, the temperature, the coefficients, or the
# floors it fitted. Columns of two different fits describe two calibrations
# even when they share a method, so a combine compares the fitted parameters as
# well, with a numerical tolerance, and keeps the record only when they agree.
# The count of rows is not part of the description, so row subsets of one fit
# still combine with nothing to say.
calib_combine_fits <- function(method = "temperature") {
  first <- calib_matrix_data(scale = 1)
  second <- calib_matrix_data(scale = 2, seed = 20251227)
  list(
    first = ps_calibrate(first$scores, first$exposure, method = method),
    second = ps_calibrate(second$scores, second$exposure, method = method),
    exposure = first$exposure
  )
}

test_that("columns of one calibrated score matrix combine and keep its record", {
  fits <- calib_combine_fits()
  calibrated <- fits$first
  head_rows <- as.data.frame(calibrated[1:100, ])
  tail_rows <- as.data.frame(calibrated[101:300, ])

  expect_no_warning(
    combined <- vctrs::vec_c(head_rows$a, tail_rows$a)
  )
  expect_s3_class(combined, "ps_calib")
  expect_identical(
    ps_calib_meta(combined)$temperature,
    ps_calib_meta(calibrated)$temperature
  )
  expect_identical(
    vctrs::vec_data(combined),
    unname(calib_values(calibrated)[, "a"])
  )

  expect_no_warning(rows <- vctrs::vec_rbind(head_rows, tail_rows))
  expect_s3_class(rows$b, "ps_calib")
})

# A calibration record of a score matrix counts the rows the scores hold
# (`n_obs`), as a subset of the matrix shows. Combining pieces of one fit gives
# scores holding the rows of every piece, so the count is the number of rows
# the result holds. That is so even when the pieces overlap: a row taken twice
# is held twice, as a subset that repeats a row holds it twice.
test_that("combining calibrated columns counts the rows the result holds", {
  fits <- calib_combine_fits()
  calibrated <- fits$first
  head_rows <- as.data.frame(calibrated[1:100, ])
  odd_rows <- as.data.frame(calibrated[c(TRUE, FALSE), ])
  expect_identical(ps_calib_meta(calibrated[c(1, 1, 2), ])$n_obs, 3L)

  n_obs <- function(column) ps_calib_meta(column)$n_obs

  expect_identical(n_obs(head_rows$a[1:10]), 10L)
  expect_identical(n_obs(vctrs::vec_c(head_rows$a, odd_rows$a)), 250L)
  expect_identical(n_obs(vctrs::vec_rbind(head_rows, odd_rows)$b), 250L)
  expect_identical(n_obs(rbind(head_rows, odd_rows)$c), 250L)

  overlapping <- as.data.frame(calibrated[51:150, ])
  expect_identical(n_obs(vctrs::vec_rbind(head_rows, overlapping)$a), 200L)

  skip_if_not_installed("dplyr")
  expect_identical(n_obs(dplyr::bind_rows(head_rows, odd_rows)$a), 250L)
})

# Weights carry the calibration record of a score matrix, count included, and
# the count follows the weights the way it follows the scores.
test_that("weights from a calibrated score matrix count the weights they hold", {
  fits <- calib_combine_fits()
  weights <- wt_ate(fits$first, .exposure = fits$exposure)
  n_obs <- function(w) attr(w, "ps_calib_meta")$n_obs

  expect_identical(n_obs(weights), 300L)
  expect_identical(n_obs(weights[1:10]), 10L)
  expect_identical(n_obs(c(weights[1:10], weights[101:140])), 50L)
  expect_identical(n_obs(vctrs::vec_c(weights[1:10], weights[1:5])), 15L)
})

# Base `rbind()` of data frames grows the first frame's columns by assigning
# the later rows past their end, and base `[<-` keeps the target's attributes,
# so weights that grow by assignment have their count set again from the
# weights the assignment leaves.
test_that("weights grown by assignment count the weights they hold", {
  for (method in c("temperature", "multinomial", "isoreg")) {
    fits <- calib_combine_fits(method)
    weights <- wt_ato(fits$first, .exposure = fits$exposure)
    n_obs <- function(w) attr(w, "ps_calib_meta")$n_obs
    frame <- data.frame(id = seq_along(weights))
    frame$w <- weights

    expect_identical(n_obs(rbind(frame[1:10, ], frame[21:40, ])$w), 30L)
    expect_identical(n_obs(rbind(frame, frame)$w), 600L)
    rows <- tibble::as_tibble(frame)
    expect_identical(n_obs(rbind(rows[1:10, ], rows[21:40, ])$w), 30L)

    grown <- weights[1:5]
    grown[6:8] <- weights[6:8]
    expect_identical(n_obs(grown), 8L)
    expect_identical(vctrs::vec_data(grown), vctrs::vec_data(weights[1:8]))

    one_more <- weights[1:5]
    one_more[[6]] <- weights[[6]]
    expect_identical(n_obs(one_more), 6L)

    in_place <- weights
    in_place[1:3] <- weights[4:6]
    expect_identical(n_obs(in_place), 300L)
    expect_identical(
      attr(in_place, "ps_calib_meta"),
      attr(weights, "ps_calib_meta")
    )
  }
})

# Every other route that changes the number of weights already sets the count
# from the weights it returns.
test_that("weights keep their count through slices, combines, and reorders", {
  fits <- calib_combine_fits("isoreg")
  weights <- wt_ato(fits$first, .exposure = fits$exposure)
  n_obs <- function(w) attr(w, "ps_calib_meta")$n_obs
  frame <- data.frame(id = seq_along(weights))
  frame$w <- weights

  expect_identical(n_obs(rep(weights[1:4], 3)), 12L)
  expect_identical(n_obs(rev(weights[1:9])), 9L)
  expect_identical(n_obs(sort(weights[1:9])), 9L)
  expect_identical(n_obs(unique(weights[c(1, 1, 2)])), 2L)
  expect_identical(n_obs(utils::head(weights, 12)), 12L)
  shortened <- weights
  length(shortened) <- 5
  expect_identical(n_obs(shortened), 5L)
  expect_identical(
    n_obs(vctrs::vec_rbind(frame[1:10, ], frame[21:40, ])$w),
    30L
  )
  merged <- merge(frame[1:10, ], data.frame(id = 1:5))
  expect_identical(n_obs(merged$w), 5L)
  pieces <- split(weights[1:10], rep(1:2, 5))
  expect_identical(
    vapply(pieces, n_obs, integer(1), USE.NAMES = FALSE),
    c(5L, 5L)
  )

  skip_if_not_installed("dplyr")
  expect_identical(
    n_obs(dplyr::bind_rows(frame[1:10, ], frame[21:40, ])$w),
    30L
  )
})

test_that("columns of differently fitted calibrations combine only as numbers", {
  for (method in c("temperature", "multinomial", "isoreg")) {
    fits <- calib_combine_fits(method)
    first <- as.data.frame(fits$first)
    second <- as.data.frame(fits$second)

    expect_warning(
      vctrs::vec_c(first$a, second$a),
      "different calibration parameters",
      class = "propensity_coercion_warning"
    )
    combined <- suppressWarnings(
      vctrs::vec_c(first$a, second$a),
      classes = "propensity_coercion_warning"
    )
    expect_false(inherits(combined, "ps_calib"))
    expect_identical(
      combined,
      c(vctrs::vec_data(first$a), vctrs::vec_data(second$a))
    )

    # Each column of the frames meets its counterpart and warns for itself.
    rows <- suppressWarnings(
      vctrs::vec_rbind(first, second),
      classes = "propensity_coercion_warning"
    )
    expect_false(any(vapply(rows, inherits, logical(1), "ps_calib")))
    expect_identical(
      rows$c,
      c(vctrs::vec_data(first$c), vctrs::vec_data(second$c))
    )
  }
})

test_that("columns calibrated with different methods combine only as numbers", {
  data <- calib_matrix_data()
  temperature <- as.data.frame(ps_calibrate(data$scores, data$exposure))
  multinomial <- as.data.frame(
    ps_calibrate(data$scores, data$exposure, method = "multinomial")
  )

  expect_warning(
    combined <- vctrs::vec_c(temperature$a, multinomial$a),
    class = "propensity_coercion_warning"
  )
  expect_false(inherits(combined, "ps_calib"))
})

test_that("fitted parameters that agree to numerical tolerance combine", {
  fits <- calib_combine_fits()
  column <- as.data.frame(fits$first)$a
  nudged <- column
  meta <- ps_calib_meta(nudged)
  meta$temperature <- meta$temperature * (1 + 1e-12)
  attr(nudged, "ps_calib_meta") <- meta

  expect_no_warning(combined <- vctrs::vec_c(column, nudged))
  expect_s3_class(combined, "ps_calib")
})

test_that("a differently fitted calibration cannot be cast or assigned into another", {
  for (method in c("temperature", "multinomial", "isoreg")) {
    fits <- calib_combine_fits(method)
    first <- as.data.frame(fits$first)$a
    second <- as.data.frame(fits$second)$a

    expect_error(
      vctrs::vec_cast(second, to = first),
      "different calibration parameters",
      class = "vctrs_error_incompatible_type"
    )
    expect_error(
      first[1:3] <- second[1:3],
      "different calibration parameters",
      class = "vctrs_error_incompatible_type"
    )
  }
})

test_that("the warning for differently fitted calibrations names the disagreement", {
  fits <- calib_combine_fits()
  expect_propensity_warning(
    vctrs::vec_c(as.data.frame(fits$first)$a, as.data.frame(fits$second)$a)
  )
})

test_that("weights from a differently fitted calibration cannot be cast or assigned into another", {
  second_data <- calib_matrix_data(scale = 2, seed = 20251227)
  for (method in c("temperature", "multinomial", "isoreg")) {
    fits <- calib_combine_fits(method)
    first <- wt_ate(fits$first, .exposure = fits$exposure)
    second <- wt_ate(fits$second, .exposure = second_data$exposure)

    expect_error(
      vctrs::vec_cast(second, to = first),
      "different calibration parameters",
      class = "vctrs_error_incompatible_type"
    )
    assigned <- first
    expect_error(
      assigned[1:3] <- second[1:3],
      "different calibration parameters",
      class = "vctrs_error_incompatible_type"
    )
    expect_identical(assigned, first)

    assigned[1:3] <- first[4:6]
    expect_identical(
      attr(assigned, "ps_calib_meta"),
      attr(first, "ps_calib_meta")
    )
  }
})

# Base `rbind()` of data frames assigns the rows of each later frame into the
# columns of the first, so differently fitted columns meet in an assignment
# rather than a combine, and are refused as an assignment refuses them.
test_that("base rbind() of frames of differently fitted calibrations is refused", {
  fits <- calib_combine_fits()
  first <- as.data.frame(fits$first)
  second <- as.data.frame(fits$second)

  expect_error(
    rbind(first, second),
    "different calibration parameters",
    class = "vctrs_error_incompatible_type"
  )
  expect_propensity_error(rbind(first, second))

  same <- rbind(first[1:100, ], first[101:300, ])
  expect_s3_class(same$a, "ps_calib")
})

# Assigning into a calibrated score matrix replaces some of the scores of one
# fit, so the scores assigned must come from that fit or carry no record at all.
# Scores of another calibration would leave the matrix describing a fit some of
# its rows were never calibrated by, and are refused as the vector class
# refuses them.
test_that("assigning scores of the same fit into a ps_calib_matrix keeps its record", {
  calibrated <- calib_combine_fits()$first
  assigned <- calibrated
  assigned[1:5, ] <- calibrated[6:10, ]

  expect_s3_class(
    assigned,
    c("ps_calib_matrix", "ps_calib", "matrix"),
    exact = TRUE
  )
  expect_identical(ps_calib_meta(assigned), ps_calib_meta(calibrated))
  expect_identical(
    calib_values(assigned)[1:5, ],
    calib_values(calibrated)[6:10, ]
  )

  plain <- calibrated
  plain[1, ] <- c(0.2, 0.3, 0.5)
  expect_identical(ps_calib_meta(plain), ps_calib_meta(calibrated))
  expect_identical(unname(calib_values(plain)[1, ]), c(0.2, 0.3, 0.5))
})

test_that("assigning scores of another fit into a ps_calib_matrix is refused", {
  for (method in c("temperature", "multinomial", "isoreg")) {
    fits <- calib_combine_fits(method)
    assigned <- fits$first

    expect_error(
      assigned[1:5, ] <- fits$second[1:5, ],
      "different calibration parameters",
      class = "vctrs_error_incompatible_type"
    )
    expect_error(
      assigned[, 1] <- as.data.frame(fits$second)$a,
      "different calibration parameters",
      class = "vctrs_error_incompatible_type"
    )
    expect_identical(assigned, fits$first)
  }

  fits <- calib_combine_fits()
  assign_rows <- function(scores, value) {
    scores[1:5, ] <- value
    scores
  }
  expect_propensity_error(assign_rows(fits$first, fits$second[1:5, ]))
})

test_that("assigning one score of another fit into a ps_calib_matrix is refused", {
  for (method in c("temperature", "multinomial", "isoreg")) {
    fits <- calib_combine_fits(method)
    assigned <- fits$first

    expect_error(
      assigned[[1, 2]] <- as.data.frame(fits$second)$b[1],
      "different calibration parameters",
      class = "vctrs_error_incompatible_type"
    )
    expect_identical(assigned, fits$first)
  }

  fits <- calib_combine_fits()
  assigned <- fits$first
  assigned[[1, 2]] <- as.data.frame(fits$first)$b[2]
  assigned[[2, 3]] <- 0.25
  expect_s3_class(
    assigned,
    c("ps_calib_matrix", "ps_calib", "matrix"),
    exact = TRUE
  )
  expect_identical(ps_calib_meta(assigned), ps_calib_meta(fits$first))
  expect_identical(
    calib_values(assigned)[[1, 2]],
    calib_values(fits$first)[[2, 2]]
  )
  expect_identical(calib_values(assigned)[[2, 3]], 0.25)
})

# Base `rbind()` and `cbind()` build a new matrix from the values of their
# inputs and keep none of their attributes, so no record survives to describe
# the result wrongly.
test_that("rbind(), cbind(), and c() of calibrated score matrices return plain values", {
  fits <- calib_combine_fits()

  expect_no_warning(values <- c(fits$first, fits$second))
  expect_identical(
    values,
    c(calib_values(fits$first), calib_values(fits$second))
  )

  rows <- rbind(fits$first, fits$second)
  expect_identical(
    rows,
    rbind(calib_values(fits$first), calib_values(fits$second))
  )
  expect_null(attr(rows, "ps_calib_meta"))

  columns <- cbind(fits$first, fits$second)
  expect_identical(
    columns,
    cbind(calib_values(fits$first), calib_values(fits$second))
  )
  expect_null(attr(columns, "ps_calib_meta"))
})

# Weights carry the calibration record of the scores they were built from, and
# a combine of weights compares it the way a combine of scores does.
test_that("weights from differently fitted calibrations drop the calibration record", {
  fits <- calib_combine_fits()
  second_data <- calib_matrix_data(scale = 2, seed = 20251227)
  first <- wt_ate(fits$first, .exposure = fits$exposure)
  second <- wt_ate(fits$second, .exposure = second_data$exposure)

  expect_warning(
    combined <- c(first, second),
    class = "propensity_metadata_conflict_warning"
  )
  expect_null(attr(combined, "ps_calib_meta"))

  expect_no_warning(same <- c(first[1:100], first[101:300]))
  expect_identical(
    attr(same, "ps_calib_meta"),
    attr(first, "ps_calib_meta")
  )
})
