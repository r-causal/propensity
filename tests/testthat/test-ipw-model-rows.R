# The rows the models were fit to -------------------------------------------

# `ipw()` reads the propensity score model, the outcome model, and `.data` as
# descriptions of the same units. A fit to the same rows in another order, or to
# fewer rows than the propensity score model read, describes other units, and
# reading it anyway estimates something no model was fit to.

model_rows_data <- function(n = 400) {
  withr::local_seed(2026)
  x1 <- rnorm(n)
  z <- rbinom(n, 1, plogis(-0.3 + 0.7 * x1))
  a <- 0.5 * x1 + rnorm(n)
  k <- factor(sample(c("p", "q", "r"), n, replace = TRUE))
  y <- 1 + 2 * z + 0.8 * x1 + 0.5 * a + rnorm(n)
  data.frame(x1, z, a, k, y)
}

model_rows_ps <- function(dat, type) {
  switch(
    type,
    binary = glm(z ~ x1, family = binomial(), data = dat),
    continuous = lm(a ~ x1, data = dat),
    categorical = nnet::multinom(k ~ x1, data = dat, trace = FALSE)
  )
}

# The formula is made in the caller's frame, which holds the weights the outcome
# model is fit with.
model_rows_formula <- function(type, adjusted = TRUE) {
  exposure <- switch(type, binary = "z", continuous = "a", categorical = "k")
  stats::as.formula(
    paste("y ~", exposure, if (adjusted) "+ x1"),
    env = parent.frame()
  )
}

model_rows_weights <- function(ps_mod, type) {
  wt_ate(ps_mod, stabilize = identical(type, "continuous"))
}

# The pairs of exposure type and standard error method `ipw()` has. The
# linearization and robust routes take an outcome model of the exposure alone.
model_rows_cases <- data.frame(
  type = c("binary", "binary", "binary", "continuous", "categorical"),
  se_method = c(
    "mestimation",
    "linearization",
    "robust",
    "mestimation",
    "mestimation"
  )
)

shuffled_rows <- function(dat) {
  out <- dat[withr::with_seed(1, sample(nrow(dat))), ]
  rownames(out) <- NULL
  out
}

test_that("ipw() refuses an outcome model fit to the rows in another order", {
  skip_if_not_installed("nnet")
  dat <- model_rows_data()
  shuffled <- shuffled_rows(dat)

  for (i in seq_len(nrow(model_rows_cases))) {
    type <- model_rows_cases$type[[i]]
    se_method <- model_rows_cases$se_method[[i]]
    ps_mod <- model_rows_ps(dat, type)
    w <- model_rows_weights(ps_mod, type)
    formula <- model_rows_formula(type, identical(se_method, "mestimation"))
    outcome_mod <- lm(formula, data = shuffled, weights = w)
    label <- paste(type, se_method)

    # The weights are a vector in the propensity score model's order, so they
    # agree with the scores that model fitted, and only the rows of the outcome
    # model say that the two were fit to the units in different orders.
    expect_error(
      ipw(ps_mod, outcome_mod, se_method = se_method),
      class = "propensity_ipw_rows_mismatch_error",
      label = label
    )
    expect_identical(
      condition_call_name(ipw(ps_mod, outcome_mod, se_method = se_method)),
      "ipw",
      label = label
    )

    # `.data` in the propensity score model's order holds the outcome in an
    # order the outcome model was not fit to.
    expect_error(
      ipw(ps_mod, outcome_mod, .data = dat, se_method = se_method),
      class = "propensity_ipw_data_mismatch_error",
      label = label
    )
  }
})

test_that("ipw() refuses a .data whose covariates the outcome model was not fit to", {
  dat <- model_rows_data()
  dat$v <- withr::with_seed(5, rnorm(nrow(dat)))
  ps_mod <- model_rows_ps(dat, "binary")
  w <- model_rows_weights(ps_mod, "binary")
  outcome_mod <- lm(y ~ z + v, data = dat, weights = w)

  # The outcome matches row by row, but a covariate only the outcome model reads
  # does not, so the weights rebuilt from `.data` agree with the fit's and the
  # predictions rebuilt from it are not the fitted ones. A covariate the
  # propensity score model reads as well moves the rebuilt weights, and is
  # reported as the weight problem it then is.
  moved <- dat
  moved$v <- withr::with_seed(3, sample(moved$v))
  expect_error(
    ipw(ps_mod, outcome_mod, .data = moved),
    class = "propensity_ipw_data_mismatch_error"
  )
})

test_that("ipw() reads values that differ only in their last digits as the same rows", {
  skip_if_not_installed("nnet")
  dat <- model_rows_data()

  # A round trip through text, such as a CSV file, can move a value by a few
  # units in its last place, which is not a different unit.
  nudged <- dat
  nudged$x1 <- nudged$x1 * (1 + 5e-15)
  nudged$y <- nudged$y * (1 - 5e-15)

  for (i in seq_len(nrow(model_rows_cases))) {
    type <- model_rows_cases$type[[i]]
    se_method <- model_rows_cases$se_method[[i]]
    ps_mod <- model_rows_ps(dat, type)
    w <- model_rows_weights(ps_mod, type)
    formula <- model_rows_formula(type, identical(se_method, "mestimation"))
    outcome_mod <- lm(formula, data = nudged, weights = w)
    reference <- ipw(
      ps_mod,
      lm(formula, data = dat, weights = w),
      se_method = se_method
    )
    label <- paste(type, se_method)

    res <- expect_no_error(ipw(ps_mod, outcome_mod, se_method = se_method))
    expect_equal(
      res$estimates$estimate,
      reference$estimates$estimate,
      tolerance = 1e-10,
      label = label
    )
    expect_no_error(
      ipw(ps_mod, outcome_mod, .data = dat, se_method = se_method)
    )
  }
})

test_that("M-estimation refuses an outcome model fit to fewer rows than the propensity model", {
  skip_if_not_installed("nnet")
  dat <- model_rows_data()
  dat$y[seq(1, nrow(dat), by = 10)] <- NA

  for (type in c("binary", "continuous", "categorical")) {
    ps_mod <- model_rows_ps(dat, type)
    dat$w <- model_rows_weights(ps_mod, type)
    outcome_mod <- lm(model_rows_formula(type), data = dat, weights = w)

    # The stacked system would solve the propensity score equations again over
    # the rows with an outcome, which is not the model the weights came from,
    # and report the estimate of that other model.
    expect_error(
      ipw(ps_mod, outcome_mod, .data = dat),
      class = "propensity_ipw_rows_mismatch_error",
      label = type
    )
    expect_error(
      ipw(ps_mod, outcome_mod, .data = dat[!is.na(dat$y), ]),
      class = "propensity_ipw_rows_mismatch_error",
      label = type
    )
    expect_identical(
      condition_call_name(ipw(ps_mod, outcome_mod, .data = dat)),
      "ipw",
      label = type
    )
  }
})

test_that("the robust route reads an outcome model fit to fewer rows as before", {
  dat <- model_rows_data()
  dat$y[seq(1, nrow(dat), by = 10)] <- NA
  ps_mod <- model_rows_ps(dat, "binary")
  dat$w <- model_rows_weights(ps_mod, "binary")
  outcome_mod <- lm(y ~ z, data = dat, weights = w)

  # The diagnostic reads the outcome model's own sandwich, which the rows only
  # the propensity score model read have no part in.
  res <- ipw(ps_mod, outcome_mod, .data = dat, se_method = "robust")
  diff <- res$estimates$estimate[res$estimates$effect == "diff"]
  expect_equal(diff, unname(coef(outcome_mod)[["z"]]), tolerance = 1e-8)
})

# ---- the tolerance the row checks read values to ----------------------------

# A frame written to CSV and read back, which moves a number by a few units in
# its last printed place. Every column of it still describes the same unit.
csv_round_trip <- function(dat) {
  path <- withr::local_tempfile(fileext = ".csv")
  utils::write.csv(dat, path, row.names = FALSE)
  utils::read.csv(path)
}

model_rows_derived_data <- function(seed, n = 400) {
  withr::local_seed(seed)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  x3 <- rnorm(n)
  z <- rbinom(n, 1, plogis(0.5 * x1 - 0.3 * x2 + 0.2 * x3))
  y <- 1 + z + x1 + 0.5 * x2 + 0.3 * x3 + rnorm(n)
  data.frame(x1, x2, x3, z, y, w = exp(x3 / 4))
}

test_that("the row checks accept derived columns of the same rows after a CSV round trip", {
  # `poly()` and `ns()` columns, and `log(w)` for `w` near 1, hold entries near
  # zero that are computed again from the round-tripped values. A difference
  # read against each entry's own magnitude refuses those rows; one read
  # against the scale of the column does not.
  rhs <- c("poly(x1, 2)", "splines::ns(x2, 3)", "log(w)")
  for (seed in 1:20) {
    dat <- model_rows_derived_data(seed)
    round_tripped <- csv_round_trip(dat)
    ps_mod <- glm(reformulate(rhs, "z"), family = binomial(), data = dat)
    outcome_mod <- lm(reformulate(c("z", rhs), "y"), data = round_tripped)

    expect_no_error(
      check_model_rows(
        ps_mod,
        outcome_mod,
        error_class = "propensity_ipw_rows_mismatch_error",
        exposure_type = "binary"
      ),
      message = paste("seed", seed)
    )
  }

  dat <- model_rows_derived_data(1)
  round_tripped <- csv_round_trip(dat)
  ps_mod <- glm(reformulate(rhs, "z"), family = binomial(), data = dat)
  wts <- wt_ate(ps_mod)
  outcome_mod <- lm(
    reformulate(c("z", rhs), "y"),
    data = round_tripped,
    weights = wts
  )
  expect_s3_class(
    muffle_coverage_warning(ipw(ps_mod, outcome_mod)),
    "ipw"
  )
  expect_s3_class(
    muffle_coverage_warning(ipw(ps_mod, outcome_mod, .data = round_tripped)),
    "ipw"
  )
})

test_that("the row checks refuse other rows of a column whatever its magnitude", {
  withr::local_seed(11)
  n <- 400
  big <- 1e9 + rnorm(n)
  small <- 1e-9 * rnorm(n)
  shuffle <- sample(n)

  # A covariate near 1e9 moves by about 1e-6 through a CSV round trip and by
  # about 1 between units; one near zero moves by its own last places and by
  # its whole size between units. The tolerance sits between the two for both.
  round_tripped <- csv_round_trip(data.frame(big, small))
  expect_false(any(rows_values_differ(big, round_tripped$big)))
  expect_false(any(rows_values_differ(small, round_tripped$small)))
  expect_gt(mean(rows_values_differ(big, big[shuffle])), 0.5)
  expect_gt(mean(rows_values_differ(small, small[shuffle])), 0.5)
})

test_that("the .data row check reads predictions to the scale of their terms", {
  # A covariate near 1e9 enters the linear predictor as a term far larger than
  # the prediction it sums to, so the rounding a CSV round trip leaves in it is
  # large against the prediction and small against the term.
  withr::local_seed(12)
  n <- 400
  x1 <- rnorm(n)
  big <- 1e9 + 1e5 * rnorm(n)
  z <- rbinom(n, 1, plogis(0.5 * x1))
  y <- z + x1 + 3e-6 * (big - 1e9) + rnorm(n)
  dat <- data.frame(x1, big, z, y)
  round_tripped <- csv_round_trip(dat)
  outcome_mod <- lm(y ~ z + x1 + big, data = dat)

  expect_no_error(check_outcome_data_rows(
    outcome_mod,
    round_tripped,
    round_tripped$y,
    error_class = "propensity_ipw_data_mismatch_error"
  ))

  # Rows of another unit still differ by far more than that rounding.
  shuffled <- shuffled_rows(dat)
  shuffled$y <- dat$y
  expect_error(
    check_outcome_data_rows(
      outcome_mod,
      shuffled,
      shuffled$y,
      error_class = "propensity_ipw_data_mismatch_error"
    ),
    class = "propensity_ipw_data_mismatch_error"
  )
})

# Data whose dose in `rows` sits on the line the dose model fits and far from
# every other dose, so that the stabilized weight of each of those units is the
# density of a far tail over the density at its mean: about 1e-16 at a dose of
# 14 and 1e-25 or less at 20. `v` is a covariate the outcome model alone reads.
tiny_weight_data <- function(rows, far) {
  withr::local_seed(3)
  n <- 400
  x1 <- rnorm(n)
  x1[rows] <- far
  a <- 0.5 * x1 + rnorm(n)
  a[rows] <- far
  v <- rnorm(n)
  data.frame(x1, a, v, y = 1 + 0.5 * a + 0.8 * x1 + v + rnorm(n))
}

tiny_weight_fits <- function(dat, ...) {
  ps_mod <- lm(a ~ x1, data = dat)
  w <- suppressMessages(
    wt_ate(ps_mod),
    classes = "propensity_density_variance_message"
  )
  list(
    ps_mod = ps_mod,
    outcome_mod = lm(y ~ a + v, data = dat, weights = w, ...),
    w = as.double(w)
  )
}

test_that("ipw() accepts the .data a model was fit to whatever the size of a weight", {
  # `lm()` works out a residual on the scale of the square root of the weight
  # and divides by it, so the fitted value it stores for a unit with a tiny
  # weight in one of its first rows is off by far more than rounding.
  for (far in c(14, 20)) {
    for (rows in list(1L, 2L, 1:2, 50L)) {
      label <- paste("dose", far, "in row", paste(rows, collapse = " and "))
      dat <- tiny_weight_data(rows, far)
      fits <- tiny_weight_fits(dat)
      expect_true(all(fits$w[rows] < 1e-14), label = label)

      with_data <- ipw(fits$ps_mod, fits$outcome_mod, .data = dat)
      without <- ipw(fits$ps_mod, fits$outcome_mod)
      expect_equal(with_data$estimates, without$estimates, label = label)
    }
  }

  # The premise: the value stored for the first row is not its prediction.
  dat <- tiny_weight_data(1L, 20)
  outcome_mod <- tiny_weight_fits(dat)$outcome_mod
  predicted <- drop(stats::model.matrix(outcome_mod) %*% coef(outcome_mod))
  expect_gt(abs(outcome_mod$fitted.values[[1]] - predicted[[1]]), 1e-7)

  # A fit that keeps no model frame has one built again from the data.
  frameless <- tiny_weight_fits(dat, model = FALSE)
  expect_s3_class(
    ipw(frameless$ps_mod, frameless$outcome_mod, .data = dat),
    "ipw"
  )
})

test_that("ipw() refuses a wrong .data whatever the size of a weight", {
  for (far in c(14, 20)) {
    for (row in c(1L, 2L, 50L)) {
      dat <- tiny_weight_data(row, far)
      fits <- tiny_weight_fits(dat)
      refused <- function(data, class, what) {
        expect_error(
          ipw(fits$ps_mod, fits$outcome_mod, .data = data),
          class = class,
          label = paste(what, "with dose", far, "in row", row)
        )
      }

      # One value of the unit with the tiny weight: a covariate the weights do
      # not read, the dose, and the outcome.
      for (column in c("v", "a", "y")) {
        wrong <- dat
        wrong[[column]][[row]] <- wrong[[column]][[row]] + 0.01
        refused(wrong, "propensity_ipw_data_mismatch_error", column)
      }

      # The same covariate of a unit with an ordinary weight.
      wrong <- dat
      wrong$v[[100]] <- wrong$v[[100]] + 0.01
      refused(wrong, "propensity_ipw_data_mismatch_error", "another row")

      # The rows in another order, which moves the weights as well, and the
      # covariate alone in another order, which does not.
      refused(
        shuffled_rows(dat),
        "propensity_ipw_weights_mismatch_error",
        "shuffled rows"
      )
      wrong <- dat
      wrong$v <- rev(wrong$v)
      refused(wrong, "propensity_ipw_data_mismatch_error", "a reversed column")

      refused(dat[-row, ], "propensity_ipw_data_error", "a row too few")
      refused(dat[c(1:400, row), ], "propensity_ipw_data_error", "a row more")
    }
  }
})

test_that("the .data row check reads the values a fit without a model frame stored", {
  # The frame of such a fit is built again from data that may have changed
  # since, so its predictions are held against the fitted values the fit keeps,
  # as far as the weight of each unit lets them be read.
  dat <- tiny_weight_data(1L, 14)
  original <- dat
  w <- tiny_weight_fits(dat)$w
  outcome_mod <- lm(y ~ a + v, data = dat, weights = w, model = FALSE)
  check <- function() {
    check_outcome_data_rows(
      outcome_mod,
      dat,
      dat$y,
      error_class = "propensity_ipw_data_mismatch_error"
    )
  }
  expect_no_error(check())

  dat$v[[100]] <- dat$v[[100]] + 0.01
  expect_error(check(), class = "propensity_ipw_data_mismatch_error")

  dat <- original
  dat$v <- rev(dat$v)
  expect_error(check(), class = "propensity_ipw_data_mismatch_error")

  # Only the first rows, one for each coefficient, are stored with that
  # rounding, so a tiny weight hides nothing in any other row.
  dat <- tiny_weight_data(50L, 20)
  w <- tiny_weight_fits(dat)$w
  outcome_mod <- lm(y ~ a + v, data = dat, weights = w, model = FALSE)
  expect_no_error(check())
  dat$v[[50]] <- dat$v[[50]] + 0.01
  expect_error(check(), class = "propensity_ipw_data_mismatch_error")

  # An offset is taken out of the response before the fit, so the rounding is
  # on the scale of what is left, which can be far larger than the response.
  dat <- tiny_weight_data(1L, 14)
  dat$off <- 1e6 + dat$v
  w <- c(1e-16, rep(1, nrow(dat) - 1))
  outcome_mod <- lm(
    y ~ a + v + offset(off),
    data = dat,
    weights = w,
    model = FALSE
  )
  expect_no_error(check())
  dat$v[[100]] <- dat$v[[100]] + 0.01
  expect_error(check(), class = "propensity_ipw_data_mismatch_error")
})

# ---- variables coded another way in each fit --------------------------------

model_rows_coding_data <- function(n = 600) {
  withr::local_seed(77)
  x <- rnorm(n)
  v <- rbinom(n, 1, 0.5)
  z <- rbinom(n, 1, plogis(0.4 * x - 0.5 * v))
  y <- rnorm(n, 0.8 * z + 0.6 * x + 0.4 * v)
  data.frame(x, v, z, y)
}

model_rows_exposure_codings <- list(
  "0/1" = function(z) z,
  "1/2" = function(z) z + 1,
  "-1/1" = function(z) 2 * z - 1,
  "reversed 0/1" = function(z) 1 - z,
  "logical" = function(z) z == 1,
  "character a/b" = function(z) c("a", "b")[z + 1],
  "factor a/b" = function(z) factor(c("a", "b")[z + 1]),
  "factor 0/1" = function(z) factor(z)
)

model_rows_coded_fit <- function(dat, ps_coding, outcome_coding) {
  ps_dat <- dat
  ps_dat$z <- model_rows_exposure_codings[[ps_coding]](dat$z)
  if (is.character(ps_dat$z)) {
    ps_dat$z <- factor(ps_dat$z)
  }
  ps_mod <- glm(z ~ x + v, data = ps_dat, family = binomial())
  outcome_dat <- dat
  outcome_dat$z <- model_rows_exposure_codings[[outcome_coding]](dat$z)
  outcome_dat$w <- wt_ate(ps_mod)
  list(
    ps_mod = ps_mod,
    outcome_mod = lm(y ~ z, data = outcome_dat, weights = w)
  )
}

test_that("ipw() reads an exposure coded the way the counterfactual designs set it", {
  dat <- model_rows_coding_data()
  reference <- model_rows_coded_fit(dat, "0/1", "0/1")
  expected <- ipw(reference$ps_mod, reference$outcome_mod)$estimates$estimate

  # The same levels under other labels in the same order, and a labeled
  # exposure against the 0 and 1 that indicate its second level, which is what
  # a binary fit codes it as.
  accepted <- list(
    c("logical", "0/1"),
    c("factor a/b", "0/1"),
    c("character a/b", "0/1"),
    c("factor a/b", "logical"),
    c("character a/b", "factor a/b"),
    c("factor 0/1", "factor a/b"),
    c("factor 0/1", "0/1")
  )
  for (pair in accepted) {
    fx <- model_rows_coded_fit(dat, pair[[1]], pair[[2]])
    res <- ipw(fx$ps_mod, fx$outcome_mod)
    expect_equal(
      res$estimates$estimate,
      expected,
      tolerance = 1e-8,
      label = paste(pair, collapse = " against ")
    )
  }
})

test_that("ipw() refuses an outcome model fit to the exposure coded another way", {
  dat <- model_rows_coding_data()

  # Each of these would be read at the propensity score model's values, which
  # the outcome model never saw: the means would be reported at the wrong
  # exposure values, and under -1/1 the difference would be halved.
  refused <- list(
    c("0/1", "1/2"),
    c("0/1", "-1/1"),
    c("0/1", "reversed 0/1"),
    c("logical", "1/2"),
    c("factor a/b", "1/2"),
    c("factor a/b", "-1/1"),
    c("factor a/b", "reversed 0/1"),
    c("character a/b", "-1/1")
  )
  for (pair in refused) {
    fx <- model_rows_coded_fit(dat, pair[[1]], pair[[2]])
    label <- paste(pair, collapse = " against ")
    for (se_method in c("mestimation", "linearization")) {
      err <- expect_error(
        ipw(fx$ps_mod, fx$outcome_mod, se_method = se_method),
        class = "propensity_ipw_rows_mismatch_error",
        label = paste(label, se_method)
      )
      expect_match(
        gsub("[[:space:]]+", " ", conditionMessage(err)),
        "exposure recoded in one fit",
        fixed = TRUE,
        label = label
      )
    }
  }
})

test_that("ipw() refuses an exposure whose levels are in another order in each fit", {
  skip_if_not_installed("nnet")
  dat <- model_rows_coding_data()
  labels <- c("ctl", "trt")[dat$z + 1]
  ps_dat <- dat
  ps_dat$z <- factor(labels, levels = c("trt", "ctl"))
  ps_mod <- glm(z ~ x + v, data = ps_dat, family = binomial())
  outcome_dat <- dat
  outcome_dat$z <- factor(labels, levels = c("ctl", "trt"))
  outcome_dat$w <- wt_ate(ps_mod)
  outcome_dat$yb <- as.integer(dat$y > 0.5)

  # The same labels in the other order. The counterfactual designs set the
  # exposure to the propensity score model's levels, and the outcome model
  # codes them the other way round, so each mean would be reported under the
  # other arm's label and every contrast with its sign reversed.
  outcome_mods <- list(
    continuous = lm(y ~ z, data = outcome_dat, weights = w),
    binary = glm(
      yb ~ z,
      data = outcome_dat,
      weights = w,
      family = quasibinomial()
    )
  )
  for (outcome in names(outcome_mods)) {
    err <- expect_error(
      ipw(ps_mod, outcome_mods[[outcome]]),
      class = "propensity_ipw_rows_mismatch_error",
      label = outcome
    )
    expect_match(
      gsub("[[:space:]]+", " ", conditionMessage(err)),
      "a factor whose levels are in another order",
      fixed = TRUE,
      label = outcome
    )
  }

  # A character exposure is factored alphabetically, which here is the other
  # order too.
  character_dat <- outcome_dat
  character_dat$z <- labels
  expect_error(
    ipw(ps_mod, lm(y ~ z, data = character_dat, weights = w)),
    class = "propensity_ipw_rows_mismatch_error"
  )

  # The levels in the propensity score model's order are read as before: the
  # difference is the outcome model's coefficient, the mean of "ctl" less that
  # of "trt".
  same_dat <- outcome_dat
  same_dat$z <- ps_dat$z
  same_mod <- lm(y ~ z, data = same_dat, weights = w)
  res <- ipw(ps_mod, same_mod)
  expect_equal(
    res$estimates$estimate[res$estimates$effect == "diff"],
    unname(coef(same_mod)[["zctl"]]),
    tolerance = 1e-8
  )

  # A categorical exposure on the same levels in another order is refused by
  # the check on its levels, which names both orders.
  withr::local_seed(78)
  dat$k <- sample(c("a", "b", "c"), nrow(dat), replace = TRUE)
  ps_dat <- dat
  ps_dat$k <- factor(dat$k, levels = c("a", "b", "c"))
  ps_cat <- nnet::multinom(k ~ x + v, data = ps_dat, trace = FALSE)
  outcome_dat <- dat
  outcome_dat$k <- factor(dat$k, levels = c("c", "b", "a"))
  outcome_dat$w <- wt_ate(ps_cat)
  expect_error(
    ipw(ps_cat, lm(y ~ k, data = outcome_dat, weights = w)),
    class = "propensity_ipw_exposure_error"
  )
})

test_that("linearization and robust refuse an exposure of another type or on other levels", {
  dat <- model_rows_coding_data()
  ps_dat <- dat
  ps_dat$z <- factor(c("a", "b")[dat$z + 1])
  ps_mod <- glm(z ~ x + v, data = ps_dat, family = binomial())
  w <- wt_ate(ps_mod)

  # Both routes predict from the outcome model at the propensity score model's
  # exposure values, which an outcome model fit to the exposure as another type,
  # or on other labels, cannot be predicted at. M-estimation reads each of these
  # codings as the same exposure.
  codings <- list(
    "factor c/d" = factor(c("c", "d")[dat$z + 1]),
    "0/1" = dat$z,
    "logical" = dat$z == 1
  )
  for (coding in names(codings)) {
    outcome_dat <- dat
    outcome_dat$z <- codings[[coding]]
    outcome_dat$w <- w
    outcome_mod <- lm(y ~ z, data = outcome_dat, weights = w)
    for (se_method in c("linearization", "robust")) {
      err <- expect_error(
        ipw(ps_mod, outcome_mod, se_method = se_method),
        class = "propensity_ipw_exposure_error",
        label = paste(coding, se_method)
      )
      expect_match(
        gsub("[[:space:]]+", " ", conditionMessage(err)),
        se_method,
        fixed = TRUE,
        label = paste(coding, se_method)
      )
    }
    expect_no_error(ipw(ps_mod, outcome_mod))
  }
})

# The frame the propensity score model was fit to under a coding, as `.data`.
model_rows_ps_frame <- function(dat, coding) {
  ps_dat <- dat
  ps_dat$z <- model_rows_exposure_codings[[coding]](dat$z)
  if (is.character(ps_dat$z)) {
    ps_dat$z <- factor(ps_dat$z)
  }
  ps_dat
}

test_that("M-estimation with .data refuses an exposure coded another way in the outcome model", {
  dat <- model_rows_coding_data()

  # `.data` holds the exposure as the propensity score model codes it, and the
  # outcome model was fit to it coded another way. The counterfactual designs
  # are rebuilt in the outcome model's coding, so each of these would be read
  # at values that model never saw: the difference reversed, halved, or
  # reported beside means at the wrong exposure values.
  for (ps_coding in c("logical", "factor a/b")) {
    ps_dat <- model_rows_ps_frame(dat, ps_coding)
    for (outcome_coding in c("reversed 0/1", "-1/1", "1/2")) {
      fx <- model_rows_coded_fit(dat, ps_coding, outcome_coding)
      label <- paste(ps_coding, "against", outcome_coding)
      err <- expect_error(
        ipw(fx$ps_mod, fx$outcome_mod, .data = ps_dat),
        class = "propensity_ipw_rows_mismatch_error",
        label = label
      )
      expect_match(
        gsub("[[:space:]]+", " ", conditionMessage(err)),
        "exposure recoded in one fit",
        fixed = TRUE,
        label = label
      )
    }
  }

  # The same holds for a binary outcome.
  ps_dat <- model_rows_ps_frame(dat, "logical")
  fx <- model_rows_coded_fit(dat, "logical", "1/2")
  outcome_dat <- dat
  outcome_dat$z <- dat$z + 1
  outcome_dat$w <- wt_ate(fx$ps_mod)
  outcome_dat$yb <- as.integer(dat$y > 0.5)
  ps_dat$yb <- outcome_dat$yb
  expect_error(
    ipw(
      fx$ps_mod,
      glm(yb ~ z, data = outcome_dat, weights = w, family = quasibinomial()),
      .data = ps_dat
    ),
    class = "propensity_ipw_rows_mismatch_error"
  )

  # The codings M-estimation reads as one exposure are read with `.data` as
  # they are without it.
  reference <- model_rows_coded_fit(dat, "0/1", "0/1")
  expected <- ipw(reference$ps_mod, reference$outcome_mod)$estimates$estimate
  accepted <- list(
    c("logical", "0/1"),
    c("factor a/b", "0/1"),
    c("factor a/b", "logical"),
    c("factor 0/1", "factor a/b")
  )
  for (pair in accepted) {
    fx <- model_rows_coded_fit(dat, pair[[1]], pair[[2]])
    res <- ipw(
      fx$ps_mod,
      fx$outcome_mod,
      .data = model_rows_ps_frame(dat, pair[[1]])
    )
    expect_equal(
      res$estimates$estimate,
      expected,
      tolerance = 1e-8,
      label = paste(pair, collapse = " against ")
    )
  }

  # A factor whose levels are in another order in each fit is read by its
  # labels when `.data` holds the propensity score model's coding, since the
  # designs are rebuilt from it against the outcome model's levels.
  labels <- c("ctl", "trt")[dat$z + 1]
  ps_dat <- dat
  ps_dat$z <- factor(labels, levels = c("trt", "ctl"))
  ps_mod <- glm(z ~ x + v, data = ps_dat, family = binomial())
  outcome_dat <- dat
  outcome_dat$w <- wt_ate(ps_mod)
  outcome_dat$z <- ps_dat$z
  same_order <- ipw(ps_mod, lm(y ~ z, data = outcome_dat, weights = w))
  outcome_dat$z <- factor(labels, levels = c("ctl", "trt"))
  res <- ipw(
    ps_mod,
    lm(y ~ z, data = outcome_dat, weights = w),
    .data = ps_dat
  )
  expect_equal(
    res$estimates$estimate,
    same_order$estimates$estimate,
    tolerance = 1e-8
  )
})

test_that("the counterfactual designs follow the outcome model's coding of the exposure", {
  dat <- model_rows_coding_data()
  reference <- model_rows_coded_fit(dat, "0/1", "0/1")
  expected <- ipw(reference$ps_mod, reference$outcome_mod)$estimates$estimate

  # An ordered factor in the propensity score model against its 0 and 1 in
  # the outcome model. The designs write the outcome model's 0 and 1 rather
  # than the ordered value, whose polynomial coding would scale the
  # difference by the square root of two.
  ps_dat <- dat
  ps_dat$z <- factor(c("a", "b")[dat$z + 1], ordered = TRUE)
  ps_ord <- glm(z ~ x + v, data = ps_dat, family = binomial())
  outcome_dat <- dat
  outcome_dat$w <- wt_ate(ps_ord)
  ord_mod <- lm(y ~ z, data = outcome_dat, weights = w)
  for (supplied in list(NULL, ps_dat)) {
    expect_equal(
      ipw(ps_ord, ord_mod, .data = supplied)$estimates$estimate,
      expected,
      tolerance = 1e-8
    )
  }

  # A 0 and 1 in the propensity score model against a labeled exposure in the
  # outcome model is read in the outcome model's coding too.
  for (outcome_coding in c("logical", "factor a/b")) {
    fx <- model_rows_coded_fit(dat, "0/1", outcome_coding)
    expect_equal(
      ipw(fx$ps_mod, fx$outcome_mod)$estimates$estimate,
      expected,
      tolerance = 1e-8,
      label = outcome_coding
    )
  }

  # The contrasts option in force when `ipw()` is called is not the one the
  # outcome model was fit under, and does not reach the designs.
  numeric_fit <- model_rows_coded_fit(dat, "factor a/b", "0/1")
  factor_fit <- model_rows_coded_fit(dat, "factor a/b", "factor a/b")
  ps_dat <- model_rows_ps_frame(dat, "factor a/b")
  for (contrast in c("contr.sum", "contr.SAS", "contr.helmert")) {
    withr::with_options(list(contrasts = c(contrast, "contr.poly")), {
      for (supplied in list(NULL, ps_dat)) {
        expect_equal(
          ipw(
            numeric_fit$ps_mod,
            numeric_fit$outcome_mod,
            .data = supplied
          )$estimates$estimate,
          expected,
          tolerance = 1e-8,
          label = paste(contrast, "against 0/1")
        )
        expect_equal(
          ipw(
            factor_fit$ps_mod,
            factor_fit$outcome_mod,
            .data = supplied
          )$estimates$estimate,
          expected,
          tolerance = 1e-8,
          label = paste(contrast, "against a factor")
        )
      }
      expect_equal(
        ipw(
          factor_fit$ps_mod,
          factor_fit$outcome_mod,
          se_method = "linearization"
        )$estimates$estimate,
        expected,
        tolerance = 1e-8,
        label = paste(contrast, "linearization")
      )
    })
  }
})

test_that("a character .data exposure against a numeric outcome exposure is read or refused by its coding", {
  dat <- model_rows_coding_data()
  reference <- model_rows_coded_fit(dat, "0/1", "0/1")
  expected <- ipw(reference$ps_mod, reference$outcome_mod)$estimates$estimate
  chr_dat <- dat
  chr_dat$z <- c("a", "b")[dat$z + 1]

  # The rebuild writes the outcome model's own numeric coding, so a character
  # column in `.data` no longer reaches `model.matrix()` as a factor of one
  # level.
  fx <- model_rows_coded_fit(dat, "factor a/b", "0/1")
  res <- expect_no_warning(ipw(fx$ps_mod, fx$outcome_mod, .data = chr_dat))
  expect_equal(res$estimates$estimate, expected, tolerance = 1e-8)

  fx <- model_rows_coded_fit(dat, "factor a/b", "1/2")
  err <- expect_error(
    ipw(fx$ps_mod, fx$outcome_mod, .data = chr_dat),
    class = "propensity_ipw_rows_mismatch_error"
  )
  expect_no_match(
    conditionMessage(err),
    "contrasts can be applied",
    fixed = TRUE
  )
})

test_that("the exposure-coding refusal offers M-estimation only where it reads the pair", {
  dat <- model_rows_coding_data()
  refusal <- function(fx, ...) {
    err <- expect_error(
      ipw(fx$ps_mod, fx$outcome_mod, se_method = "linearization", ...),
      class = "propensity_ipw_exposure_error"
    )
    gsub("[[:space:]]+", " ", conditionMessage(err))
  }

  # Pairs M-estimation reads as one exposure, which it then runs.
  for (pair in list(c("factor a/b", "logical"), c("0/1", "logical"))) {
    fx <- model_rows_coded_fit(dat, pair[[1]], pair[[2]])
    expect_match(
      refusal(fx),
      "se_method = \"mestimation\"",
      fixed = TRUE,
      label = paste(pair, collapse = " against ")
    )
    expect_no_error(ipw(fx$ps_mod, fx$outcome_mod))
  }

  # A pair it refuses as well is not sent there.
  fx <- model_rows_coded_fit(dat, "factor a/b", "1/2")
  message <- refusal(fx, .data = model_rows_ps_frame(dat, "factor a/b"))
  expect_no_match(message, "mestimation", fixed = TRUE)
  expect_error(
    ipw(
      fx$ps_mod,
      fx$outcome_mod,
      .data = model_rows_ps_frame(dat, "factor a/b")
    ),
    class = "propensity_ipw_rows_mismatch_error"
  )
})

test_that("ipw() reads a covariate coded another way in each fit as the same covariate", {
  dat <- model_rows_coding_data()
  ps_mod <- glm(z ~ x + v, data = dat, family = binomial())
  dat$w <- wt_ate(ps_mod)
  expected <- ipw(
    ps_mod,
    lm(y ~ z + x + v, data = dat, weights = w)
  )$estimates$estimate

  # Centered, rescaled, and reversed numbers, and a binary covariate relabeled,
  # describe the same units; a model reads the covariate however it is coded.
  recodings <- list(
    centered = function(d) transform(d, x = x - mean(x)),
    rescaled = function(d) transform(d, x = 10 * x + 3),
    reversed = function(d) transform(d, x = -x),
    "v as 1/2" = function(d) transform(d, v = v + 1),
    "v as a factor" = function(d) {
      transform(d, v = factor(c("no", "yes")[v + 1]))
    }
  )
  for (name in names(recodings)) {
    recoded <- recodings[[name]](dat)
    res <- ipw(ps_mod, lm(y ~ z + x + v, data = recoded, weights = w))
    expect_equal(
      res$estimates$estimate,
      expected,
      tolerance = 1e-8,
      label = name
    )
  }

  # A recoding that is not one to one describes other values, and a shuffle
  # describes other units.
  for (name in c("many to one", "shuffled")) {
    recoded <- dat
    recoded$x <- if (identical(name, "many to one")) {
      pmax(dat$x, 0)
    } else {
      dat$x[withr::with_seed(3, sample(nrow(dat)))]
    }
    err <- expect_error(
      ipw(ps_mod, lm(y ~ z + x + v, data = recoded, weights = w)),
      class = "propensity_ipw_rows_mismatch_error",
      label = name
    )
    expect_match(
      gsub("[[:space:]]+", " ", conditionMessage(err)),
      "variable recoded in one fit",
      fixed = TRUE,
      label = name
    )
  }
})

test_that("a one-to-one pairing counts as a recoding only where values repeat", {
  withr::local_seed(4)
  shuffle <- sample(50)

  # Every pairing of distinct values is one to one, a shuffled identifier among
  # them, so those are read as the values they hold.
  id <- sprintf("u%03d", 1:50)
  expect_true(any(rows_values_differ(id, id[shuffle])))
  expect_false(rows_recoded(id, id[shuffle]))

  dates <- as.Date("2020-01-01") + 1:50
  expect_false(rows_recoded(dates, dates[shuffle]))
  times <- as.POSIXct("2020-01-01", tz = "UTC") + 3600 * (1:50)
  expect_false(rows_recoded(times, times[shuffle]))
  spans <- as.difftime(1:50, units = "days")
  expect_false(rows_recoded(spans, spans[shuffle]))

  # Dates, date-times, and time differences are compared as the numbers they
  # hold, so a shifted date is a monotone recoding and the same date is no
  # difference at all.
  expect_false(any(rows_values_differ(dates, as.Date(as.character(dates)))))
  expect_true(rows_recoded(dates, dates + 10))
  expect_false(any(rows_values_differ(times, times + 0)))

  # Labels that repeat and pair one to one are a relabeling; labels that merge
  # two values are not.
  groups <- sample(c("p", "q", "r"), 50, replace = TRUE)
  relabeled <- c(p = "x", q = "y", r = "z")[groups]
  merged <- c(p = "x", q = "x", r = "z")[groups]
  expect_true(rows_recoded(groups, unname(relabeled)))
  expect_false(rows_recoded(groups, unname(merged)))
  expect_false(rows_recoded(groups, groups[shuffle]))
})

# ---- fits to different numbers of rows --------------------------------------

test_that("M-estimation refuses an outcome model fit to more rows than the propensity model", {
  dat <- model_rows_data(n = 600)
  ps_mod <- glm(z ~ x1, family = binomial(), data = dat[1:400, ])
  dat$w <- wt_ate(
    predict(ps_mod, newdata = dat, type = "response"),
    dat$z,
    exposure_type = "binary"
  )
  outcome_mod <- lm(y ~ z, data = dat, weights = w)

  # Weights predicted for rows the propensity score model never read: the
  # stacked system would solve its equations over all 600 rows and estimate
  # another model than the one the weights came from.
  for (supplied in list(NULL, dat)) {
    err <- expect_error(
      ipw(ps_mod, outcome_mod, .data = supplied),
      class = "propensity_ipw_rows_mismatch_error"
    )
    expect_identical(deparse(conditionCall(err)[[1]]), "ipw")
    message <- gsub("[[:space:]]+", " ", conditionMessage(err))
    expect_match(
      message,
      "`wt_mod` must be fit to every row `outcome_mod` was fit to",
      fixed = TRUE
    )
    expect_no_match(message, "linearization", fixed = TRUE)
  }
})

test_that("linearization refuses an outcome model fit to more rows than the propensity model", {
  dat <- model_rows_data(n = 600)
  ps_mod <- glm(z ~ x1, family = binomial(), data = dat[1:400, ])
  dat$w <- wt_ate(
    predict(ps_mod, newdata = dat, type = "response"),
    dat$z,
    exposure_type = "binary"
  )
  outcome_mod <- lm(y ~ z, data = dat, weights = w)

  # The linearization would read the propensity score equations over all 600
  # rows of `.data`, 200 of which the model was never fit to, and report
  # standard errors that are too small.
  err <- expect_error(
    ipw(ps_mod, outcome_mod, .data = dat, se_method = "linearization"),
    class = "propensity_ipw_rows_mismatch_error"
  )
  expect_identical(deparse(conditionCall(err)[[1]]), "ipw")
  message <- gsub("[[:space:]]+", " ", conditionMessage(err))
  expect_match(
    message,
    "`wt_mod` must be fit to every row `outcome_mod` was fit to for \"linearization\" standard errors",
    fixed = TRUE
  )
  expect_match(message, "`wt_mod` was fit to 400 observations", fixed = TRUE)
  expect_match(message, "too small", fixed = TRUE)
  expect_no_match(message, "estimate another model", fixed = TRUE)

  # The other direction, an outcome model fit to fewer rows because some
  # outcomes are missing, is the one linearization reads, over every row the
  # propensity score model was fit to.
  ps_full <- glm(z ~ x1, family = binomial(), data = dat)
  dat$w_full <- wt_ate(ps_full)
  gapped <- dat
  gapped$y[seq(1, nrow(gapped), by = 10)] <- NA
  gapped_mod <- lm(y ~ z, data = gapped, weights = w_full)
  res <- ipw(ps_full, gapped_mod, .data = gapped, se_method = "linearization")
  expect_equal(
    res$estimates$estimate[res$estimates$effect == "diff"],
    unname(coef(gapped_mod)[["z"]]),
    tolerance = 1e-8
  )
})

test_that("M-estimation refuses missing outcomes without .data on its own terms", {
  skip_if_not_installed("nnet")
  dat <- model_rows_data()
  dat$y[seq(1, nrow(dat), by = 10)] <- NA

  for (type in c("binary", "continuous", "categorical")) {
    ps_mod <- model_rows_ps(dat, type)
    dat$w <- model_rows_weights(ps_mod, type)
    outcome_mod <- lm(model_rows_formula(type), data = dat, weights = w)

    err <- expect_error(
      ipw(ps_mod, outcome_mod),
      class = "propensity_ipw_rows_mismatch_error",
      label = type
    )
    expect_identical(deparse(conditionCall(err)[[1]]), "ipw", label = type)
    expect_match(
      gsub("[[:space:]]+", " ", conditionMessage(err)),
      "A missing outcome is the usual cause",
      fixed = TRUE,
      label = type
    )
  }

  # The routes that read the propensity score model over its own rows need
  # `.data` to say which rows those are, and without it report the lengths
  # that do not match.
  ps_mod <- model_rows_ps(dat, "binary")
  dat$w <- model_rows_weights(ps_mod, "binary")
  outcome_mod <- lm(y ~ z, data = dat, weights = w)
  for (se_method in c("linearization", "robust")) {
    expect_error(
      ipw(ps_mod, outcome_mod, se_method = se_method),
      class = "propensity_length_error",
      label = se_method
    )
  }
})

test_that("the fewer-rows refusal offers linearization only where it takes the call", {
  dat <- model_rows_data()
  dat$y[seq(1, nrow(dat), by = 10)] <- NA
  ps_mod <- model_rows_ps(dat, "binary")
  dat$w <- model_rows_weights(ps_mod, "binary")
  refusal <- function(outcome_mod) {
    err <- expect_error(
      ipw(ps_mod, outcome_mod, .data = dat),
      class = "propensity_ipw_rows_mismatch_error"
    )
    gsub("[[:space:]]+", " ", conditionMessage(err))
  }

  # An outcome model of the exposure alone, under weights no numerator model
  # stabilized, is one linearization reads.
  expect_match(
    refusal(lm(y ~ z, data = dat, weights = w)),
    "se_method = \"linearization\"",
    fixed = TRUE
  )

  # An adjusted outcome model, and weights stabilized on a numerator model, are
  # not.
  expect_no_match(
    refusal(lm(y ~ z + x1, data = dat, weights = w)),
    "linearization",
    fixed = TRUE
  )
  num_mod <- glm(z ~ 1, family = binomial(), data = dat)
  dat$w_num <- wt_ate(ps_mod, stabilize = num_mod)
  expect_no_match(
    refusal(lm(y ~ z, data = dat, weights = w_num)),
    "linearization",
    fixed = TRUE
  )

  # Nor are weights for an estimand linearization has no influence functions
  # for, or weights stabilized on the marginal rate of exposure, which it
  # cannot rebuild over rows with no outcome. Either would fail the call the
  # hint names.
  dat$w_atu <- wt_atu(ps_mod)
  expect_no_match(
    refusal(lm(y ~ z, data = dat, weights = w_atu)),
    "linearization",
    fixed = TRUE
  )
  expect_error(
    ipw(
      ps_mod,
      lm(y ~ z, data = dat, weights = w_atu),
      .data = dat,
      se_method = "linearization"
    ),
    class = "propensity_method_error"
  )

  # Stabilized weights over rows with no outcome are refused before the row
  # check, by the weight comparison, so the hint is read off directly.
  dat$w_stab <- wt_ate(ps_mod, stabilize = TRUE)
  plain_mod <- lm(y ~ z, data = dat, weights = w)
  expect_true(
    ipw_linearization_offered(plain_mod, "z", dat$w, estimand = NULL)
  )
  expect_false(
    ipw_linearization_offered(plain_mod, "z", dat$w_stab, estimand = NULL)
  )
  expect_false(
    ipw_linearization_offered(plain_mod, "z", dat$w, estimand = "atu")
  )
  expect_false(
    ipw_linearization_offered(plain_mod, "z", dat$w_atu, estimand = NULL)
  )
  expect_false(
    ipw_linearization_offered(
      plain_mod,
      "z",
      dat$w,
      estimand = NULL,
      .by = rlang::quo(x1)
    )
  )
})

test_that("the row refusals read as they are written", {
  skip_on_cran()
  dat <- model_rows_data()
  ps_mod <- model_rows_ps(dat, "binary")
  dat$w <- model_rows_weights(ps_mod, "binary")
  shuffled <- shuffled_rows(dat)

  expect_snapshot(
    ipw(ps_mod, lm(y ~ z, data = shuffled, weights = w)),
    error = TRUE
  )
  expect_snapshot(
    ipw(ps_mod, lm(y ~ z, data = transform(dat, z = z + 1), weights = w)),
    error = TRUE
  )
  covariate_shuffled <- dat
  covariate_shuffled$x1 <- shuffled$x1
  expect_snapshot(
    ipw(ps_mod, lm(y ~ z + x1, data = covariate_shuffled, weights = w)),
    error = TRUE
  )

  # A covariate only the outcome model reads, in another order in `.data`.
  outcome_mod <- lm(y ~ z + a, data = dat, weights = w)
  shuffled_data <- dat
  shuffled_data$a <- shuffled$a
  expect_snapshot(
    ipw(ps_mod, outcome_mod, .data = shuffled_data),
    error = TRUE
  )

  gapped <- dat
  gapped$y[seq(1, nrow(gapped), by = 10)] <- NA
  expect_snapshot(
    ipw(ps_mod, lm(y ~ z, data = gapped, weights = w), .data = gapped),
    error = TRUE
  )
  more <- model_rows_data(n = 600)
  ps_part <- glm(z ~ x1, family = binomial(), data = more[1:400, ])
  more$w <- wt_ate(
    predict(ps_part, newdata = more, type = "response"),
    more$z,
    exposure_type = "binary"
  )
  expect_snapshot(
    ipw(ps_part, lm(y ~ z, data = more, weights = w), .data = more),
    error = TRUE
  )
})

# ---- the counterfactual values read from the paired rows --------------------

# A propensity score model of `z` coded by `ps_coding`, an outcome model of `y`
# on `z` coded by `outcome_coding`, both functions of the 0/1 `z`, and the
# weighted means of `y` in the arm `z == 0` and the arm `z == 1`, which is what
# each arm's counterfactual mean is whatever either fit calls it.
model_rows_paired_fit <- function(dat, ps_coding, outcome_coding) {
  ps_dat <- dat
  ps_dat$z <- ps_coding(dat$z)
  ps_mod <- glm(z ~ x + v, data = ps_dat, family = binomial())
  w <- wt_ate(ps_mod)
  outcome_dat <- dat
  outcome_dat$z <- outcome_coding(dat$z)
  outcome_dat$w <- w
  w <- as.double(w)
  list(
    ps_mod = ps_mod,
    ps_dat = ps_dat,
    outcome_mod = lm(y ~ z, data = outcome_dat, weights = w),
    labels = as.character(ps_coding(c(0, 1))),
    truth = c(
      weighted.mean(dat$y[dat$z == 0], w[dat$z == 0]),
      weighted.mean(dat$y[dat$z == 1], w[dat$z == 1])
    )
  )
}

# Each mean reported under the label of the arm it belongs to, and the
# difference between them.
expect_means_by_label <- function(res, fx, label) {
  est <- res$estimates
  means <- est[est$effect == "mean", ]
  expect_setequal(means$contrast, fx$labels)
  expect_equal(
    means$estimate,
    fx$truth[match(means$contrast, fx$labels)],
    tolerance = 1e-6,
    label = label
  )
  diff <- est[est$effect == "diff", ]
  arms <- strsplit(diff$contrast, " vs ", fixed = TRUE)[[1]]
  expect_equal(
    diff$estimate,
    fx$truth[match(arms[[1]], fx$labels)] -
      fx$truth[match(arms[[2]], fx$labels)],
    tolerance = 1e-6,
    label = label
  )
}

test_that("M-estimation writes each arm's value as the outcome model holds it on that arm's rows", {
  dat <- model_rows_coding_data()

  # Pairs whose labels name the arms in ways a label alone would read the
  # other way round. Each arm's value in the outcome model is the one its rows
  # carry there. The last two hold the levels of a factor in the other order
  # from the logical's, which only a `.data` in the propensity score model's
  # coding lets the rows be read by.
  read <- list(
    "factor on levels 1,0 against the indicator of its second level" = list(
      function(z) factor(z, levels = c("1", "0")),
      function(z) 1 - z,
      c("none", "propensity frame")
    ),
    "0/1 against factor(1 - z) on levels 1,0" = list(
      function(z) z,
      function(z) factor(1 - z, levels = c("1", "0")),
      c("none", "propensity frame")
    ),
    "logical against factor(z) on levels 1,0" = list(
      function(z) z == 1,
      function(z) factor(z, levels = c("1", "0")),
      "propensity frame"
    ),
    "factor(z) on levels 1,0 against logical" = list(
      function(z) factor(z, levels = c("1", "0")),
      function(z) z == 1,
      "propensity frame"
    )
  )
  for (label in names(read)) {
    fx <- model_rows_paired_fit(dat, read[[label]][[1]], read[[label]][[2]])
    for (supplied in read[[label]][[3]]) {
      res <- expect_no_warning(ipw(
        fx$ps_mod,
        fx$outcome_mod,
        .data = if (identical(supplied, "propensity frame")) fx$ps_dat
      ))
      expect_means_by_label(res, fx, paste(label, supplied))
    }
  }
})

test_that("an exposure whose labels the two fits give to opposite arms is refused on every route", {
  dat <- model_rows_coding_data()

  # Factor a/b with "b" exposed, against an outcome factor on levels b,a with
  # "b" the unexposed arm. The level codes agree row by row, but the labels
  # name opposite arms, and linearization predicts at the labels.
  fx <- model_rows_paired_fit(
    dat,
    function(z) factor(c("a", "b")[z + 1]),
    function(z) factor(c("b", "a")[z + 1], levels = c("b", "a"))
  )
  for (se_method in c("mestimation", "linearization", "robust")) {
    for (supplied in c("none", "propensity frame")) {
      expect_error(
        ipw(
          fx$ps_mod,
          fx$outcome_mod,
          .data = if (identical(supplied, "propensity frame")) fx$ps_dat,
          se_method = se_method
        ),
        class = "propensity_ipw_rows_mismatch_error",
        label = paste(se_method, supplied)
      )
    }
  }
})

test_that("the exposure-coding refusal offers M-estimation only where it gives the right answer", {
  dat <- model_rows_coding_data()
  refusal <- function(fx, ...) {
    err <- expect_error(
      ipw(fx$ps_mod, fx$outcome_mod, se_method = "linearization", ...),
      class = "propensity_ipw_exposure_error"
    )
    gsub("[[:space:]]+", " ", conditionMessage(err))
  }

  # M-estimation reads this pair from its rows, and gets each arm right.
  fx <- model_rows_paired_fit(
    dat,
    function(z) z,
    function(z) factor(1 - z, levels = c("1", "0"))
  )
  expect_match(refusal(fx), "se_method = \"mestimation\"", fixed = TRUE)
  expect_means_by_label(ipw(fx$ps_mod, fx$outcome_mod), fx, "0/1 against 1 - z")

  # It refuses this one, so the refusal does not send the call there. Without
  # `.data` the row check refuses it on every route before the type is read, so
  # `.data` is what lets linearization reach the type.
  fx <- model_rows_paired_fit(
    dat,
    function(z) z,
    function(z) factor(c("a", "b")[z + 1], levels = c("b", "a"))
  )
  expect_no_match(refusal(fx, .data = fx$ps_dat), "mestimation", fixed = TRUE)
  for (supplied in list(NULL, fx$ps_dat)) {
    expect_error(
      ipw(fx$ps_mod, fx$outcome_mod, .data = supplied),
      class = "propensity_ipw_rows_mismatch_error"
    )
  }
})

# ---- doses and exact keys -----------------------------------------------------

test_that("a dose holding two doubles that print alike is read as the same rows", {
  withr::local_seed(5)
  n <- 400
  d <- data.frame(x = rnorm(n), v = rbinom(n, 1, 0.5))
  d$a <- 0.5 * d$x + rnorm(n)
  d$y <- rnorm(n, 0.4 * d$a + 0.5 * d$x)
  # Two values that agree to 15 significant digits and are different doubles.
  d$a[1] <- 0.3
  d$a[2] <- 0.1 + 0.2
  ps_mod <- lm(a ~ x + v, data = d)
  d$w <- wt_ate(ps_mod)
  outcome_mod <- lm(y ~ a, data = d, weights = w)

  res <- expect_no_error(ipw(ps_mod, outcome_mod))
  expect_equal(
    res$estimates,
    ipw(ps_mod, outcome_mod, .data = d)$estimates,
    tolerance = 1e-10
  )
})

test_that("the exposure pairing keys numbers exactly", {
  x <- rep(c(0, 0.3, 0.1 + 0.2, 1), times = 5)

  same <- rows_exposure_pairing(x, x)
  expect_true(same$accepted)
  expect_identical(unlist(same$values), sort(unique(x)))

  # Twice each value: 0.6 and 0.6000000000000001 are two values of their own,
  # which a key read at 15 significant digits would merge.
  doubled <- rows_exposure_pairing(x, 2 * x)
  expect_identical(unlist(doubled$values), 2 * sort(unique(x)))
})

test_that("a pairing that fails says how in its own words", {
  x <- rep(c(0, 1), times = 10)
  y <- x
  y[c(1, 2)] <- c(1, 0)
  split <- rows_exposure_pairing(x, y)
  expect_false(split$accepted)
  expect_null(split$values)
  expect_identical(split$n_differ, 2L)
  expect_match(split$problem, "more than one value")

  merged <- rows_exposure_pairing(c(0, 1, 2, 0, 1, 2), c(5, 5, 6, 5, 5, 6))
  expect_false(merged$accepted)
  expect_match(merged$problem, "one value .* different values")

  unpaired <- rows_exposure_pairing(matrix(1:4, 2), matrix(1:4, 2))
  expect_false(unpaired$accepted)
  expect_identical(unpaired$n_differ, 0L)
  expect_type(unpaired$problem, "character")
})

test_that("M-estimation never solves on placeholder counterfactual designs", {
  withr::local_seed(77)
  n <- 300
  dat <- data.frame(x = rnorm(n), v = rbinom(n, 1, 0.5))
  z <- rbinom(n, 1, plogis(0.4 * dat$x))
  dat$z <- z
  dat$y <- rnorm(n, z + dat$x)
  # The labels a and b given to opposite arms in each fit leave no pairing the
  # designs can be written from; the row checks refuse such a pair, and with
  # them out of the way the solve refuses to read the designs built meanwhile.
  fx <- model_rows_paired_fit(
    dat,
    function(z) factor(c("a", "b")[z + 1]),
    function(z) factor(c("b", "a")[z + 1], levels = c("b", "a"))
  )
  expect_error(
    ipw(fx$ps_mod, fx$outcome_mod, .data = fx$ps_dat),
    class = "propensity_ipw_rows_mismatch_error"
  )
  local_mocked_bindings(ipw_run_rows_check = function(...) invisible(TRUE))
  expect_error(
    ipw(fx$ps_mod, fx$outcome_mod, .data = fx$ps_dat),
    "placeholder",
    class = "propensity_internal_error"
  )
})

test_that("a dose standardized with scale() is read as its vector", {
  withr::local_seed(5)
  n <- 400
  d <- data.frame(x = rnorm(n), v = rbinom(n, 1, 0.5))
  d$a <- 0.5 * d$x + rnorm(n)
  d$y <- rnorm(n, 0.4 * d$a + 0.5 * d$x)
  d$a <- scale(d$a)
  plain <- d
  plain$a <- as.numeric(d$a)
  ps_plain <- lm(a ~ x + v, data = plain)
  plain$w <- wt_ate(ps_plain)
  reference <- ipw(ps_plain, lm(y ~ a, data = plain, weights = w))$estimates

  ps_mod <- lm(a ~ x + v, data = d)
  d$w <- wt_ate(ps_mod)
  outcome_mod <- lm(y ~ a, data = d, weights = w)
  for (supplied in list(NULL, d)) {
    res <- expect_no_error(ipw(ps_mod, outcome_mod, .data = supplied))
    expect_equal(res$estimates$estimate, reference$estimate, tolerance = 1e-10)
    expect_equal(res$estimates$std.err, reference$std.err, tolerance = 1e-8)
  }
})

test_that("a categorical treatment coded as numbers pairs its levels on every route", {
  skip_if_not_installed("nnet")
  withr::local_seed(11)
  n <- 400
  dg <- data.frame(x = rnorm(n), v = rbinom(n, 1, 0.5))
  g <- sample(0:2, n, TRUE, prob = c(0.4, 0.3, 0.3))
  dg$g <- g
  dg$y <- rnorm(n, 0.5 * g + dg$x)
  ps_mod <- nnet::multinom(g ~ x + v, data = dg, trace = FALSE)
  dg$w <- wt_ate(ps_mod)
  w <- as.numeric(dg$w)
  truth <- vapply(
    0:2,
    function(k) weighted.mean(dg$y[g == k], w[g == k]),
    numeric(1)
  )
  outcome_on <- function(coding) {
    do <- dg
    do$g <- coding
    lm(y ~ g, data = do, weights = w)
  }

  # The same labels on the same arms: each mean is its arm's weighted mean.
  for (supplied in list(NULL, dg)) {
    res <- ipw(ps_mod, outcome_on(factor(g)), .data = supplied)
    means <- res$estimates[res$estimates$effect == "mean", ]
    expect_equal(
      means$estimate,
      truth[match(means$contrast, c("0", "1", "2"))],
      tolerance = 1e-6
    )
  }

  # The labels given to other arms: three values, but no dose, so the levels
  # are paired and the pair refused, with or without `.data`.
  for (supplied in list(NULL, dg)) {
    expect_error(
      ipw(ps_mod, outcome_on(factor((g + 1) %% 3)), .data = supplied),
      class = "propensity_ipw_rows_mismatch_error"
    )
  }
})

test_that("a pairing refusal names the fit and the condition", {
  x <- c(0, 1, 0, 1)
  expect_match(
    rows_exposure_pairing(list(0, 1, 0, 1), x)$problem,
    "wt_mod"
  )
  expect_match(
    rows_exposure_pairing(x, list(0, 1, 0, 1))$problem,
    "outcome_mod"
  )
  expect_match(
    rows_exposure_pairing(x, matrix(c(x, x), ncol = 2))$problem,
    "matrix"
  )
  expect_match(rows_exposure_pairing(x, c(x, 0))$problem, "4 rows .* 5")
  missing_y <- x
  missing_y[1] <- NA
  expect_match(
    rows_exposure_pairing(x, missing_y)$problem,
    "missing in .*outcome_mod"
  )

  # A one-column matrix is its vector.
  expect_true(rows_exposure_pairing(x, matrix(x, ncol = 1))$accepted)
})

test_that("a one-to-one pairing counts repeats among the present values", {
  # Two distinct values over four present rows repeat, whatever the missing
  # rows around them; three over four do not, though they are fewer than half
  # of the eight rows counting the missing ones.
  repeated <- c("a", "b", "a", "b", NA, NA, NA, NA)
  expect_true(rows_one_to_one(repeated, repeated))
  sparse <- c("a", "b", "c", "a", NA, NA, NA, NA)
  expect_false(rows_one_to_one(sparse, sparse))
})

test_that("the exposure refusals read as they are written on each route", {
  skip_on_cran()

  # A dose centered in the outcome fit, on the continuous route.
  withr::local_seed(5)
  n <- 200
  d <- data.frame(x = rnorm(n), v = rbinom(n, 1, 0.5))
  d$a <- round(0.5 * d$x + rnorm(n), 1)
  d$y <- rnorm(n, 0.4 * d$a + 0.5 * d$x)
  ps_mod <- lm(a ~ x + v, data = d)
  d$w <- wt_ate(ps_mod, exposure_type = "continuous")
  expect_snapshot(
    ipw(ps_mod, lm(y ~ a, data = transform(d, a = a - 1), weights = w)),
    error = TRUE
  )

  # A dose supplied in `.data` as a one-column matrix against a fit to the
  # plain vector.
  matrix_data <- d
  matrix_data$a <- scale(d$a, center = FALSE, scale = FALSE)
  expect_snapshot(
    ipw(ps_mod, lm(y ~ a, data = d, weights = w), .data = matrix_data),
    error = TRUE
  )

  # Each way the exposure's rows can fail to pair.
  x <- c(0, 1, 0, 1)
  gapped <- x
  gapped[1] <- NA
  pairings <- list(
    list = rows_exposure_pairing(list(0, 1, 0, 1), x),
    matrix = rows_exposure_pairing(x, cbind(x, x)),
    rows = rows_exposure_pairing(x, c(x, 0)),
    missing_outcome = rows_exposure_pairing(x, gapped),
    missing_wt = rows_exposure_pairing(gapped, x),
    missing_each = rows_exposure_pairing(gapped, rev(gapped)),
    split = rows_exposure_pairing(x, c(1, 0, 0, 1)),
    merged = rows_exposure_pairing(c(0, 1, 2, 0), c(5, 5, 6, 5))
  )
  for (pairing in pairings) {
    expect_snapshot(
      abort_model_rows_differ(
        "z",
        4,
        pairing$n_differ,
        is_exposure = TRUE,
        error_class = "propensity_ipw_rows_mismatch_error",
        problem = pairing$problem
      ),
      error = TRUE
    )
  }
})
