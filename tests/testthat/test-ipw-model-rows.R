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
