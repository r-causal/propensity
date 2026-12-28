# Tests for the broom tidiers on `ipw` results. `tidy()` reports the object's
# `estimates` table under the column names the tidymodels broom developer guide
# specifies, one row per estimate, adding interval bounds only when asked for
# them. The values themselves are the object's own: nothing is re-estimated, and
# the interval is recomputed only when a requested confidence level differs from
# the one the fit stored. Those columns are the ones the result's own coercion
# surface reports, so the marginal reading of the tidier is that surface read as
# a tibble rather than a second assembly of the same table, and the two are
# pinned against each other as such. The covariance of the effects the frame
# attaches is the one thing that does not travel: a tidied table is its columns.
#
# `glance()` describes the fit rather than its estimates: a single row naming the
# estimand and counting the observations and the residual degrees of freedom of
# the system the standard errors came from. That row carries the same columns
# with the same types on every route.
#
# `augment()` works per observation instead of per estimate: the data the fit was
# produced from, carried through in full, with the propensity score, the weights,
# the fitted values, and the residuals added as dot-prefixed columns. It reads the
# two models the result holds, so the columns describe the fit and not the frame
# they are attached to. On the default path the source frame is the outcome
# model's own frame less the `(weights)` column `model.frame()` records, which
# leaves `.weights` as the single weight column; a frame supplied through `data`
# is carried exactly as it arrives, any weight column of its own included.
#
# A result reports its effects in one of two readings, and `tidy()` reports the
# one the result records unless the call names the other through `effects`. The
# marginal reading is the table of causal contrasts above; the conditional
# reading is the outcome model's coefficient surface, one row per coefficient,
# with the standard errors of the block of the joint sandwich that accounts for
# the weights having been estimated from the same data. `glance()` and
# `augment()` describe the fit and its observations rather than its estimates,
# and neither changes with the reading.
#
# Coverage spans every route that builds an `ipw` object: a binary glm exposure
# under both standard error methods, a categorical exposure through
# nnet::multinom, and a continuous exposure through lm.

# ---- data simulators ---------------------------------------------------------

sim_tidy_binary <- function(seed = 2024, n = 600) {
  withr::local_seed(seed)
  x1 <- rnorm(n)
  x2 <- rbinom(n, 1, 0.4)
  z <- rbinom(n, 1, plogis(0.3 * x1 - 0.6 * x2))
  y <- rbinom(n, 1, plogis(-0.4 + 1.1 * z + 0.5 * x1 - 0.3 * x2))
  yc <- 1.5 + 0.8 * z + 0.6 * x1 - 0.4 * x2 + rnorm(n)
  data.frame(x1, x2, z, y, yc)
}

sim_tidy_categorical <- function(seed = 2024, n = 700) {
  withr::local_seed(seed)
  x1 <- rnorm(n)
  x2 <- rbinom(n, 1, 0.5)
  eta_b <- -0.2 + 0.5 * x1 + 0.3 * x2
  eta_c <- 0.1 - 0.4 * x1 + 0.6 * x2
  denom <- 1 + exp(eta_b) + exp(eta_c)
  pa <- 1 / denom
  pb <- exp(eta_b) / denom
  u <- runif(n)
  a <- factor(
    ifelse(u < pa, "a", ifelse(u < pa + pb, "b", "c")),
    levels = c("a", "b", "c")
  )
  y <- rbinom(
    n,
    1,
    plogis(-0.3 + 0.4 * (a == "b") + 0.8 * (a == "c") + 0.5 * x1)
  )
  data.frame(x1, x2, a, y)
}

sim_tidy_continuous <- function(seed = 2024, n = 600) {
  withr::local_seed(seed)
  x1 <- rnorm(n)
  x2 <- rbinom(n, 1, 0.5)
  A <- 0.5 + 0.8 * x1 - 0.4 * x2 + rnorm(n)
  yc <- 1 + 0.6 * A + 0.5 * x1 - 0.3 * x2 + rnorm(n)
  yb <- rbinom(n, 1, plogis(-0.5 + 0.4 * A + 0.3 * x1 - 0.2 * x2))
  data.frame(x1, x2, A, yc, yb)
}

# ---- model fitting -----------------------------------------------------------

# Binary exposure: a logit propensity score model and an exposure-only weighted
# outcome model. The outcome model carries no covariate so the same pair of
# models serves the M-estimation and the linearization paths, the latter being
# restricted to marginal outcome models. `estimand` picks the weighting scheme,
# so a fit reporting something other than the ATE is available here rather than
# through a second fixture. `outcome_link` picks the link of a binary outcome
# model, which is what the conditional reading exponentiates on: a log link puts
# the coefficients on the log risk scale, where the default logit link puts them
# on the log odds scale, and both are scales an exponential undoes.
fit_tidy_binary_models <- function(
  dat,
  outcome_family = "binomial",
  estimand = "ate",
  outcome_link = "logit"
) {
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wt_fun <- if (estimand == "att") wt_att else wt_ate
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_fun(ps_mod)
  )
  outcome_var <- if (outcome_family == "binomial") "y" else "yc"
  fmla <- stats::reformulate("z", response = outcome_var)
  outcome_mod <- if (outcome_family == "binomial") {
    glm(
      fmla,
      data = dat,
      family = quasibinomial(link = outcome_link),
      weights = wts,
      control = glm.control(epsilon = 1e-14, maxit = 200)
    )
  } else {
    lm(fmla, data = dat, weights = wts)
  }
  list(ps_mod = ps_mod, outcome_mod = outcome_mod)
}

# Categorical exposure: a multinomial propensity score model and an
# exposure-only weighted outcome model. The tightened `reltol` matches the
# convention in the other categorical test files, keeping the fitted
# coefficients at the score root the stacked system re-solves.
fit_tidy_categorical_models <- function(dat) {
  ps_mod <- nnet::multinom(
    a ~ x1 + x2,
    data = dat,
    trace = FALSE,
    reltol = 1e-14,
    maxit = 2000
  )
  ps_named <- unname(predict(ps_mod, type = "probs"))
  colnames(ps_named) <- ps_mod$lev
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_named, dat$a, exposure_type = "categorical")
  )
  outcome_mod <- glm(
    y ~ a,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )
  list(ps_mod = ps_mod, outcome_mod = outcome_mod)
}

# Continuous exposure: an lm propensity score model of the exposure, stabilized
# continuous ATE weights, and a weighted marginal structural model with the one
# exposure term the continuous path requires.
fit_tidy_continuous_models <- function(
  dat,
  outcome_family = "gaussian",
  msm_rhs = "A"
) {
  ps_mod <- lm(A ~ x1 + x2, data = dat)
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(
      as.double(fitted(ps_mod)),
      dat$A,
      exposure_type = "continuous",
      stabilize = TRUE
    )
  )
  outcome_var <- if (outcome_family == "binomial") "yb" else "yc"
  fmla <- stats::reformulate(msm_rhs, response = outcome_var)
  outcome_mod <- if (outcome_family == "binomial") {
    glm(
      fmla,
      data = dat,
      family = quasibinomial(),
      weights = wts,
      control = glm.control(epsilon = 1e-14, maxit = 200)
    )
  } else {
    lm(fmla, data = dat, weights = wts)
  }
  list(ps_mod = ps_mod, outcome_mod = outcome_mod)
}

# A propensity score model and an outcome model fit to different rows. Each
# argument names a row to blank out in a covariate one model uses and the other
# does not, so the model using that covariate drops the row and the other keeps
# it: a row blanked for the propensity score model alone leaves the two models
# with different counts, and a different row blanked for each leaves them with
# the same count and different rows. The weights come from a propensity score
# model of the complete data, which gives the outcome model a weight for every
# row it keeps whichever rows those are.
#
# The exposure is made to alternate rather than left as the simulated draw.
# Dropping one row from a frame shifts every row after it up by one, so a
# sequence that alternates disagrees with itself at every shifted position,
# which is what makes two frames of different rows provably different rather
# than different only if the draw happened not to repeat itself across the gap.
fit_tidy_misaligned_models <- function(
  dat,
  ps_row = integer(),
  outcome_row = integer()
) {
  withr::local_seed(825)
  dat$z <- rep(c(0L, 1L), length.out = nrow(dat))
  dat$xp <- rnorm(nrow(dat))
  dat$xo <- rnorm(nrow(dat))
  dat$xp[ps_row] <- NA
  dat$xo[outcome_row] <- NA

  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(glm(z ~ x1 + x2, data = dat, family = binomial()))
  )

  list(
    ps_mod = glm(z ~ x1 + xp, data = dat, family = binomial()),
    outcome_mod = glm(
      y ~ z + xo,
      data = dat,
      family = quasibinomial(),
      weights = wts
    )
  )
}

# A pair of models fit to frames whose rows were renumbered from 1, which is what
# a frame arrives with when the rows missing a value were dropped before either
# model was fit rather than by the models themselves. `drop_row` names the row
# each model's frame is missing, so the two frames carry the same row labels
# whether or not they hold the same observations: equal labels for equal rows
# when the two arguments agree, and equal labels for different rows when they do
# not. The exposure alternates for the reason the fixture above sets it to.
#
# `ps_factor` holds the exposure of the propensity score model's data as a factor
# of the labels `"0"` and `"1"`, leaving the two frames recording one exposure in
# two encodings, as a fit of a factor exposure against an outcome model of the
# numbers behind it does.
fit_tidy_renumbered_models <- function(
  dat,
  ps_drop,
  outcome_drop,
  ps_factor = FALSE
) {
  dat$z <- rep(c(0L, 1L), length.out = nrow(dat))

  renumber <- function(rows) {
    frame <- dat[-rows, ]
    rownames(frame) <- NULL
    frame
  }
  ps_data <- renumber(ps_drop)
  outcome_data <- renumber(outcome_drop)

  if (ps_factor) {
    ps_data$z <- factor(ps_data$z)
  }

  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(glm(z ~ x1 + x2, data = outcome_data, family = binomial()))
  )

  list(
    ps_mod = glm(z ~ x1 + x2, data = ps_data, family = binomial()),
    outcome_mod = glm(
      y ~ z,
      data = outcome_data,
      family = quasibinomial(),
      weights = wts
    )
  )
}

# A pair of models describing the same rows in the same order under different row
# labels. The propensity score model is fit to the frame holding the missing
# values and drops those rows itself, which leaves its frame labeled around the
# gaps; the outcome model is fit to the same rows with their labels renumbered
# from 1, as a frame filtered before fitting arrives. This is the shape of an
# analysis that dropped incomplete rows in the pipeline rather than in the
# models, and there is nothing wrong with it.
fit_tidy_relabeled_models <- function(dat, na_rows) {
  withr::local_seed(825)
  dat$xp <- rnorm(nrow(dat))
  dat$xp[na_rows] <- NA

  complete <- dat[!is.na(dat$xp), ]
  rownames(complete) <- NULL

  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(glm(z ~ x1 + x2, data = complete, family = binomial()))
  )

  list(
    ps_mod = glm(z ~ x1 + xp, data = dat, family = binomial()),
    outcome_mod = glm(
      y ~ z,
      data = complete,
      family = quasibinomial(),
      weights = wts
    )
  )
}

# A result assembled around a pair of models without the checks `ipw()` makes on
# the pair it is given. The estimator refuses two models fit to different rows
# and refuses an outcome model fit without weights, so a result holding either
# reaches a method only through the class's own constructor. `augment()` reads
# the two models and never the estimates table, which is why the table here is
# the shape of one rather than a fit's own.
new_tidy_ipw <- function(ps_mod, outcome_mod) {
  causalgenerics::new_ipw(
    estimand = "ate",
    wt_mod = ps_mod,
    outcome_mod = outcome_mod,
    estimates = data.frame(
      effect = "rd",
      estimate = 0,
      std.err = 0,
      z = 0,
      ci.lower = 0,
      ci.upper = 0,
      conf.level = 0.95,
      p.value = 1
    ),
    se_method = "linearization",
    fit = NULL
  )
}

# ---- expected shape ----------------------------------------------------------

# The broom column contract. `contrast` is the categorical extra column and
# sits immediately after `term`, following the precedent broom sets with the
# `y.level` column of `tidy.multinom`. The interval bounds close the frame.
tidy_names <- function(conf_int = FALSE, contrast = FALSE) {
  nms <- c("term", "estimate", "std.error", "statistic", "p.value")
  if (contrast) {
    nms <- append(nms, "contrast", after = 1L)
  }
  if (conf_int) {
    nms <- c(nms, "conf.low", "conf.high")
  }
  nms
}

# Assert the whole contract against the object the tidier was called on: a
# tibble of the documented columns whose values are the `estimates` columns
# themselves, in the order the object stores them and with nothing dropped.
expect_tidy_contract <- function(
  tidied,
  result,
  conf_int = FALSE,
  contrast = FALSE
) {
  estimates <- result$estimates
  expect_s3_class(tidied, c("tbl_df", "tbl", "data.frame"), exact = TRUE)
  expect_named(tidied, tidy_names(conf_int, contrast))
  expect_identical(nrow(tidied), nrow(estimates))
  expect_identical(tidied$term, estimates$effect)
  expect_identical(tidied$estimate, estimates$estimate)
  expect_identical(tidied$std.error, estimates$std.err)
  expect_identical(tidied$statistic, estimates$z)
  expect_identical(tidied$p.value, estimates$p.value)
  if (contrast) {
    expect_identical(tidied$contrast, estimates$contrast)
  }
  if (conf_int) {
    expect_identical(tidied$conf.low, estimates$ci.lower)
    expect_identical(tidied$conf.high, estimates$ci.upper)
  }
  invisible(tidied)
}

# The marginal reading is the result's own coercion surface read as a tibble:
# the same columns holding the same values, for either setting of the two
# arguments this sweeps, `conf.int` and `exponentiate`. The third argument the
# two surfaces share, `conf.level`, is pinned by value beside the interval it
# governs. What the tibble does not carry is the
# covariance of the effects the frame attaches. That covariance is an attribute
# rather than a column, and a tidied table is its columns, so `tidy()` reports
# none, and the pin says so rather than leaving the absence to be inferred from
# the columns agreeing.
expect_tidy_wraps_frame <- function(
  result,
  conf.int = FALSE,
  exponentiate = FALSE
) {
  expected <- tibble::as_tibble(as.data.frame(
    result,
    conf.int = conf.int,
    exponentiate = exponentiate
  ))
  attr(expected, "ipw_vcov") <- NULL

  tidied <- tidy(result, conf.int = conf.int, exponentiate = exponentiate)
  expect_identical(tidied, expected)
  expect_null(attr(tidied, "ipw_vcov", exact = TRUE))

  invisible(tidied)
}

# The conditional reading of a result, read off the accessors rather than off the
# tidier: the outcome model's coefficients, the standard errors the joint block
# implies, and the normal statistics those two make. Reading them from the
# accessors is what keeps the tidied table and the printed one the same numbers,
# and the p-value is written the way causalgenerics writes it for this reading,
# `2 * pnorm(-abs(z))`, which reads the tail the statistic falls in directly and
# so keeps its significant digits however far out that tail the statistic lands.
conditional_expectations <- function(result, conf_level = 0.95) {
  estimate <- stats::coef(result, effects = "conditional")
  std_error <- sqrt(diag(stats::vcov(result, effects = "conditional")))
  statistic <- estimate / std_error
  limits <- stats::confint(result, level = conf_level, effects = "conditional")

  list(
    term = names(estimate),
    estimate = unname(estimate),
    std.error = unname(std_error),
    statistic = unname(statistic),
    p.value = unname(2 * stats::pnorm(-abs(statistic))),
    conf.low = unname(limits[, 1L]),
    conf.high = unname(limits[, 2L])
  )
}

# Assert the whole contract of the conditional reading against the result it was
# read from: the columns of the marginal reading in the same order, so that the
# two tables stack, holding one row per coefficient of the outcome model.
expect_conditional_tidy_contract <- function(
  tidied,
  result,
  conf_int = FALSE,
  conf_level = 0.95
) {
  expected <- conditional_expectations(result, conf_level)

  expect_s3_class(tidied, c("tbl_df", "tbl", "data.frame"), exact = TRUE)
  expect_named(tidied, tidy_names(conf_int))
  expect_identical(nrow(tidied), length(expected$term))
  expect_identical(tidied$term, expected$term)
  expect_identical(tidied$estimate, expected$estimate)
  expect_identical(tidied$std.error, expected$std.error)
  expect_equal(tidied$statistic, expected$statistic, tolerance = 1e-12)
  expect_equal(tidied$p.value, expected$p.value, tolerance = 1e-12)
  if (conf_int) {
    expect_identical(tidied$conf.low, expected$conf.low)
    expect_identical(tidied$conf.high, expected$conf.high)
  }

  # A column of a tibble is addressed by its position, so the names the
  # accessors label their vectors with belong to `term` and to nothing else.
  for (nm in setdiff(names(tidied), "term")) {
    expect_null(names(tidied[[nm]]))
  }

  invisible(tidied)
}

# The glance column contract, as a named vector of the storage types the columns
# hold. Every route reports these columns, in this order, at these types. They
# are statistics of the fit: what it targets and how much information went into
# it. The propensity model, the outcome model, and the standard error method
# describe how the result was built rather than what it found, and the result
# itself already carries them under those names.
glance_types <- function() {
  c(
    estimand = "character",
    nobs = "integer",
    df.residual = "integer"
  )
}

# Assert the whole contract against the result glanced at: one row of the
# documented columns. The two counts are the caller's expectations because the
# result records neither, both being read off whichever system produced the
# standard errors. Columns are addressed with `[[` so that a column the row does
# not hold is reported by the expectation that wanted it rather than by the
# warning `$` raises on a tibble.
expect_glance_contract <- function(glanced, result, nobs, df_residual) {
  expect_s3_class(glanced, c("tbl_df", "tbl", "data.frame"), exact = TRUE)
  expect_named(glanced, names(glance_types()))
  expect_identical(
    unname(vapply(glanced, typeof, character(1))),
    unname(glance_types())
  )
  expect_identical(nrow(glanced), 1L)

  expect_identical(glanced[["estimand"]], result$estimand)
  expect_identical(glanced[["nobs"]], nobs)
  expect_identical(glanced[["df.residual"]], df_residual)

  invisible(glanced)
}

# The counts the M-estimation routes report, asserted against the deli fit they
# are read from. The stacked estimating equations, not the outcome model alone,
# are what the standard errors of those routes come from, so they are what the
# two columns describe.
expect_glance_matches_fit <- function(glanced, result) {
  expect_identical(glanced[["nobs"]], as.integer(stats::nobs(result$fit)))
  expect_identical(
    glanced[["df.residual"]],
    as.integer(stats::df.residual(result$fit))
  )

  invisible(glanced)
}

# The source frame of the default `augment()` path: the outcome model's own
# model frame less the `(weights)` column `model.frame()` records. The weights
# are already reported as `.weights`, the `psw` vector the outcome model was fit
# with, which carries its estimand and its class; keeping the model frame's plain
# numeric copy beside it would name the same weight twice and leave the frame
# ambiguous about which column is an observation's weight. A frame supplied
# through `data` is the caller's own and is carried as it arrives, so a weight
# column a user keeps in their data stays where they put it.
augment_source_frame <- function(outcome_mod) {
  mf <- stats::model.frame(outcome_mod)
  mf[names(mf) != "(weights)"]
}

# The augment column contract: every column of the source frame, in its own
# order, followed by the dot-prefixed additions. A categorical exposure widens
# `.propensity` into one column per level, so the propensity columns are the
# caller's to name. `.resid` closes the frame and appears only when the source
# holds the outcome the fit modeled.
augment_names <- function(
  source,
  propensity_cols = ".propensity",
  resid = TRUE
) {
  c(names(source), propensity_cols, ".weights", ".fitted", if (resid) ".resid")
}

# Assert the whole contract against the frame the columns were attached to. The
# dot columns are checked against the two models the result holds rather than
# against the source, because that is what they describe: `augment()` reads `x`,
# and the source only says which frame the answers are carried on.
expect_augment_contract <- function(
  augmented,
  source,
  result,
  propensity_cols = ".propensity",
  resid = TRUE
) {
  expect_s3_class(augmented, c("tbl_df", "tbl", "data.frame"), exact = TRUE)
  expect_named(augmented, augment_names(source, propensity_cols, resid))

  # one row per observation the outcome model was fit on, in the source order,
  # with every source column arriving untouched
  expect_identical(nrow(augmented), nrow(source))
  expect_identical(nrow(augmented), as.integer(stats::nobs(result$outcome_mod)))
  for (nm in names(source)) {
    expect_identical(augmented[[nm]], source[[nm]])
  }

  # the weights the outcome model was actually fit with, their class and their
  # metadata intact, rather than a numeric copy of their values
  expect_identical(
    augmented$.weights,
    stats::model.weights(stats::model.frame(result$outcome_mod))
  )

  # the outcome model's own fitted values, on the response scale
  expect_identical(
    augmented$.fitted,
    unname(stats::predict(result$outcome_mod, type = "response"))
  )

  # A column of a tibble is addressed by its position, so the observation names
  # `predict()` carries over from the model frame's row names have no business
  # here.
  added <- c(propensity_cols, ".weights", ".fitted", if (resid) ".resid")
  for (nm in added) {
    expect_null(names(augmented[[nm]]))
  }

  invisible(augmented)
}

# ---- binary exposure, M-estimation ------------------------------------------

test_that("tidy() returns the broom columns for a binary mestimation fit", {
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  tidied <- tidy(res)

  # conf.int defaults to FALSE, so no bounds appear, and the effect labels
  # arrive on the log scale because exponentiate defaults to FALSE
  expect_tidy_contract(tidied, res, contrast = TRUE)
  expect_identical(tidied$term, c("mean", "mean", "rd", "log(rr)", "log(or)"))
  expect_identical(tidied$contrast, c("0", "1", rep("1 vs 0", 3)))
})

test_that("tidy(conf.int = TRUE) returns the stored bounds for a binary fit", {
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  # conf.level defaults to 0.95, the level the fit was built at, so the bounds
  # are the stored ones rather than a recomputation that merely agrees with them
  tidied <- tidy(res, conf.int = TRUE)
  expect_tidy_contract(tidied, res, conf_int = TRUE, contrast = TRUE)
})

test_that("tidy() reports the diff row for a gaussian binary outcome", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat, outcome_family = "gaussian")
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  tidied <- tidy(res, conf.int = TRUE)
  expect_tidy_contract(tidied, res, conf_int = TRUE, contrast = TRUE)
  expect_identical(tidied$term, c("mean", "mean", "diff"))

  # a table with no ratio rows is untouched by exponentiate
  expect_identical(tidy(res, conf.int = TRUE, exponentiate = TRUE), tidied)
})

# ---- binary exposure, linearization ------------------------------------------

test_that("tidy() returns the broom columns for a binary linearization fit", {
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization")

  # The linearization path stores no deli fit, so the tidier has only the
  # estimates table to read. Its contract is the same as the M-estimation one.
  expect_null(res$fit)
  expect_tidy_contract(tidy(res), res, contrast = TRUE)
  expect_tidy_contract(
    tidy(res, conf.int = TRUE),
    res,
    conf_int = TRUE,
    contrast = TRUE
  )
})

# ---- categorical exposure ----------------------------------------------------

test_that("tidy() keeps the contrast column after term for a categorical fit", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- sim_tidy_categorical()
  mods <- fit_tidy_categorical_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod)

  expect_tidy_contract(tidy(res), res, contrast = TRUE)

  tidied <- tidy(res, conf.int = TRUE)
  expect_tidy_contract(tidied, res, conf_int = TRUE, contrast = TRUE)

  # every mean and every effect of every contrast keeps its own row, in the
  # stored order
  expect_identical(
    tidied$term,
    c(rep("mean", 3), rep(c("rd", "log(rr)", "log(or)"), times = 2))
  )
  expect_identical(
    tidied$contrast,
    c(c("a", "b", "c"), rep(c("b vs a", "c vs a"), each = 3))
  )
})

# ---- continuous exposure -----------------------------------------------------

test_that("tidy() returns the single slope row for a continuous exposure fit", {
  dat <- sim_tidy_continuous()
  mods <- fit_tidy_continuous_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod)

  tidied <- tidy(res, conf.int = TRUE)

  # a continuous exposure carries no contrast column
  expect_tidy_contract(tidied, res, conf_int = TRUE)
  expect_identical(tidied$term, "slope")
})

test_that("tidy() returns the log odds ratio row for a continuous logit fit", {
  skip_on_cran()
  dat <- sim_tidy_continuous()
  mods <- fit_tidy_continuous_models(dat, outcome_family = "binomial")
  res <- ipw(mods$ps_mod, mods$outcome_mod)

  tidied <- tidy(res, conf.int = TRUE)
  expect_tidy_contract(tidied, res, conf_int = TRUE)
  expect_identical(tidied$term, "log(or)")
})

# ---- the frame the marginal reading wraps ------------------------------------

# The marginal reading and the result's own coercion surface report the same
# table, so the tidier is that surface read as a tibble rather than a second
# assembly of the same columns that has to be kept in step with it by hand. The
# equivalence is pinned once per exposure type, because each type reaches the
# coercion surface with a table of its own shape: a binary exposure with the
# three effect measures, a categorical one with those measures once per
# contrast and the column naming it, and a continuous one with a single row.
#
# The frame carries the covariance of the effects it reports as an attribute.
# The tibble does not: a tidied table is its columns, and a covariance is not
# one of them.

test_that("tidy() reports the coercion surface of a binary fit as a tibble", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  # The attribute is on the frame to be dropped in the first place, which is
  # what makes its absence from the tibble a fact about the tidier.
  expect_false(is.null(
    attr(as.data.frame(res, conf.int = TRUE), "ipw_vcov", exact = TRUE)
  ))

  expect_tidy_wraps_frame(res)
  expect_tidy_wraps_frame(res, conf.int = TRUE)

  # An exponentiated frame reports estimates the covariance no longer describes
  # and so carries none of its own. The tibble carries none either way.
  expect_null(
    attr(as.data.frame(res, exponentiate = TRUE), "ipw_vcov", exact = TRUE)
  )
  expect_tidy_wraps_frame(res, conf.int = TRUE, exponentiate = TRUE)
})

test_that("tidy() reports the coercion surface of a categorical fit as a tibble", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- sim_tidy_categorical()
  mods <- fit_tidy_categorical_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod)

  expect_false(is.null(
    attr(as.data.frame(res, conf.int = TRUE), "ipw_vcov", exact = TRUE)
  ))

  expect_tidy_wraps_frame(res)
  expect_tidy_wraps_frame(res, conf.int = TRUE)
  expect_tidy_wraps_frame(res, conf.int = TRUE, exponentiate = TRUE)
})

test_that("tidy() reports the coercion surface of a continuous fit as a tibble", {
  skip_on_cran()
  dat <- sim_tidy_continuous()
  mods <- fit_tidy_continuous_models(dat, outcome_family = "binomial")
  res <- ipw(mods$ps_mod, mods$outcome_mod)

  expect_false(is.null(
    attr(as.data.frame(res, conf.int = TRUE), "ipw_vcov", exact = TRUE)
  ))

  expect_tidy_wraps_frame(res)
  expect_tidy_wraps_frame(res, conf.int = TRUE)
  expect_tidy_wraps_frame(res, conf.int = TRUE, exponentiate = TRUE)
})

# ---- confidence level --------------------------------------------------------

test_that("tidy() recomputes the interval at a non-default conf.level", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")
  estimates <- res$estimates

  tidied <- tidy(res, conf.int = TRUE, conf.level = 0.9)
  half <- qnorm(0.95) * estimates$std.err

  expect_equal(tidied$conf.low, estimates$estimate - half, tolerance = 1e-10)
  expect_equal(tidied$conf.high, estimates$estimate + half, tolerance = 1e-10)

  # a 0.9 request is not the stored 0.95 interval read back
  expect_true(all(tidied$conf.low > estimates$ci.lower))
  expect_true(all(tidied$conf.high < estimates$ci.upper))
})

test_that("tidy() recomputes when the fit stores a non-default conf.level", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(
    mods$ps_mod,
    mods$outcome_mod,
    se_method = "mestimation",
    conf_level = 0.9
  )
  estimates <- res$estimates

  # asking for the level the fit stores returns those bounds exactly
  at_stored <- tidy(res, conf.int = TRUE, conf.level = 0.9)
  expect_identical(at_stored$conf.low, estimates$ci.lower)
  expect_identical(at_stored$conf.high, estimates$ci.upper)

  # the 0.95 default is the tidier's, not the fit's, so it is recomputed rather
  # than served from the stored 0.9 columns
  at_default <- tidy(res, conf.int = TRUE)
  half <- qnorm(0.975) * estimates$std.err
  expect_equal(
    at_default$conf.low,
    estimates$estimate - half,
    tolerance = 1e-10
  )
  expect_equal(
    at_default$conf.high,
    estimates$estimate + half,
    tolerance = 1e-10
  )
  expect_true(all(at_default$conf.low < estimates$ci.lower))
})

test_that("tidy() ignores conf.level when conf.int is FALSE", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  # broom's convention: conf.level only governs bounds that were asked for, so
  # supplying it without conf.int must not add columns or change any value
  expect_identical(tidy(res, conf.level = 0.9), tidy(res))
})

test_that("tidy() rejects a conf.level that is not one number inside (0, 1)", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization")

  # The condition is the one the result's own coercion surface raises for the
  # same value, which is where the marginal reading takes the argument.
  # Validating it under a class of this package's own would report one refusal
  # under two names depending on which surface the user reached it through.
  #
  # The endpoints are excluded: a level of 0 or 1 has no normal-approximation
  # interval to report.
  expect_error(
    tidy(res, conf.int = TRUE, conf.level = 1),
    class = "causalgenerics_invalid_argument_conf.level"
  )
  expect_error(
    tidy(res, conf.int = TRUE, conf.level = 0),
    class = "causalgenerics_invalid_argument_conf.level"
  )
  expect_error(
    tidy(res, conf.int = TRUE, conf.level = c(0.9, 0.95)),
    class = "causalgenerics_invalid_argument_conf.level"
  )
  expect_error(
    tidy(res, conf.int = TRUE, conf.level = NA_real_),
    class = "causalgenerics_invalid_argument_conf.level"
  )
  expect_error(
    tidy(res, conf.int = TRUE, conf.level = NULL),
    class = "causalgenerics_invalid_argument_conf.level"
  )

  # The level is validated whether or not bounds were asked for, so a bad value
  # is reported rather than quietly going unused.
  expect_error(
    tidy(res, conf.level = "0.95"),
    class = "causalgenerics_invalid_argument_conf.level"
  )
})

test_that("tidy() reports the refusals of its arguments against tidy()", {
  skip_on_cran()
  # The argument is validated by the result's own coercion surface, which the
  # tidier delegates to. Reported against that delegation the refusal names a
  # function the caller never wrote, so the tidier hands the surface its own
  # call to report against.
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  expect_identical(
    condition_call_name(tidy(res, conf.int = TRUE, conf.level = 2)),
    "tidy"
  )
  expect_identical(
    condition_call_name(tidy(res, conf.level = "0.95")),
    "tidy"
  )
  expect_identical(
    condition_call_name(tidy(res, exponentiate = "yes")),
    "tidy"
  )
})

test_that("tidy() rejects the argument values the coercion surface refuses", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  # The three arguments `tidy()` shares with the result's own coercion surface
  # are refused there under a class naming the argument, and the marginal
  # reading takes them to that surface. The conditional reading answers from
  # the accessors instead, so it validates them itself, and it has to reach the
  # same conditions: one argument of one method cannot be well formed in one
  # reading of a result and not in the other.
  readings <- list(
    marginal = res,
    conditional = as_conditional(res)
  )

  for (reading in readings) {
    expect_error(
      tidy(reading, conf.int = NA),
      class = "causalgenerics_invalid_argument_conf.int"
    )
    expect_error(
      tidy(reading, conf.int = c(TRUE, TRUE)),
      class = "causalgenerics_invalid_argument_conf.int"
    )
    expect_error(
      tidy(reading, exponentiate = NA),
      class = "causalgenerics_invalid_argument_exponentiate"
    )
    expect_error(
      tidy(reading, exponentiate = "yes"),
      class = "causalgenerics_invalid_argument_exponentiate"
    )
    expect_error(
      tidy(reading, conf.level = 95),
      class = "causalgenerics_invalid_argument_conf.level"
    )
    expect_error(
      tidy(reading, conf.int = TRUE, conf.level = 95),
      class = "causalgenerics_invalid_argument_conf.level"
    )
  }

  # Naming the reading at the call site reaches the same refusals as recording
  # it does, the value being refused before either reading is assembled.
  expect_error(
    tidy(res, conf.int = NA, effects = "conditional"),
    class = "causalgenerics_invalid_argument_conf.int"
  )
  expect_error(
    tidy(res, exponentiate = NA, effects = "conditional"),
    class = "causalgenerics_invalid_argument_exponentiate"
  )
  expect_error(
    tidy(res, conf.level = 95, effects = "conditional"),
    class = "causalgenerics_invalid_argument_conf.level"
  )
  expect_error(
    tidy(as_conditional(res), conf.int = NA, effects = "marginal"),
    class = "causalgenerics_invalid_argument_conf.int"
  )
})

test_that("tidy() rejects an argument that lands in the dots", {
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization")

  # The dots exist to match the generic. A misspelled argument absorbed there
  # would otherwise return the default interval as though it had been asked for.
  expect_error(
    tidy(res, conf.int = TRUE, conf_level = 0.9),
    class = "rlib_error_dots_nonempty"
  )
})

# ---- exponentiate ------------------------------------------------------------

test_that("tidy(exponentiate = TRUE) relabels and exponentiates ratio rows", {
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  plain <- tidy(res, conf.int = TRUE)
  expo <- tidy(res, conf.int = TRUE, exponentiate = TRUE)

  expect_named(expo, tidy_names(conf_int = TRUE, contrast = TRUE))
  expect_identical(expo$term, c("mean", "mean", "rd", "rr", "or"))

  # The counterfactual mean rows are risks rather than ratios, and the risk
  # difference row is on its own scale already, so all three are left alone,
  # labels included.
  ratio <- c(FALSE, FALSE, FALSE, TRUE, TRUE)
  expect_identical(expo$contrast, plain$contrast)
  expect_identical(expo$estimate[!ratio], plain$estimate[!ratio])
  expect_identical(expo$conf.low[!ratio], plain$conf.low[!ratio])
  expect_identical(expo$conf.high[!ratio], plain$conf.high[!ratio])

  expect_equal(
    expo$estimate[ratio],
    exp(plain$estimate[ratio]),
    tolerance = 1e-12
  )
  expect_equal(
    expo$conf.low[ratio],
    exp(plain$conf.low[ratio]),
    tolerance = 1e-12
  )
  expect_equal(
    expo$conf.high[ratio],
    exp(plain$conf.high[ratio]),
    tolerance = 1e-12
  )

  # the inference columns describe the log-scale estimate and stay there
  expect_identical(expo$std.error, plain$std.error)
  expect_identical(expo$statistic, plain$statistic)
  expect_identical(expo$p.value, plain$p.value)

  # the relabeling does not depend on bounds being requested
  bare <- tidy(res, exponentiate = TRUE)
  expect_named(bare, tidy_names(contrast = TRUE))
  expect_identical(bare$term, c("mean", "mean", "rd", "rr", "or"))
  expect_identical(bare$estimate, expo$estimate)
})

test_that("tidy(exponentiate = TRUE) matches as.data.frame on a binary fit", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  # `exponentiate` is documented as behaving exactly as it does in
  # `as.data.frame.ipw`, so the two surfaces must agree column for column. The
  # bounds are a column of that frame only when it was asked for them, which is
  # the same rule the tidier follows.
  df <- as.data.frame(res, conf.int = TRUE, exponentiate = TRUE)
  tidied <- tidy(res, conf.int = TRUE, exponentiate = TRUE)

  expect_identical(tidied$term, df$term)
  expect_identical(tidied$estimate, df$estimate)
  expect_identical(tidied$std.error, df$std.error)
  expect_identical(tidied$statistic, df$statistic)
  expect_identical(tidied$p.value, df$p.value)
  expect_identical(tidied$conf.low, df$conf.low)
  expect_identical(tidied$conf.high, df$conf.high)
})

test_that("tidy(exponentiate = TRUE) relabels ratio rows per contrast", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- sim_tidy_categorical()
  mods <- fit_tidy_categorical_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod)

  df <- as.data.frame(res, conf.int = TRUE, exponentiate = TRUE)
  tidied <- tidy(res, conf.int = TRUE, exponentiate = TRUE)

  expect_identical(
    tidied$term,
    c(rep("mean", 3), rep(c("rd", "rr", "or"), times = 2))
  )
  expect_identical(
    tidied$contrast,
    c(c("a", "b", "c"), rep(c("b vs a", "c vs a"), each = 3))
  )
  expect_identical(tidied$term, df$term)
  expect_identical(tidied$contrast, df$contrast)
  expect_identical(tidied$estimate, df$estimate)
  expect_identical(tidied$conf.low, df$conf.low)
  expect_identical(tidied$conf.high, df$conf.high)
})

test_that("tidy(exponentiate = TRUE) relabels the continuous log odds ratio", {
  skip_on_cran()
  dat <- sim_tidy_continuous()
  mods <- fit_tidy_continuous_models(dat, outcome_family = "binomial")
  res <- ipw(mods$ps_mod, mods$outcome_mod)

  plain <- tidy(res, conf.int = TRUE)
  expo <- tidy(res, conf.int = TRUE, exponentiate = TRUE)

  expect_identical(expo$term, "or")
  expect_equal(expo$estimate, exp(plain$estimate), tolerance = 1e-12)
  expect_equal(expo$conf.low, exp(plain$conf.low), tolerance = 1e-12)
  expect_equal(expo$conf.high, exp(plain$conf.high), tolerance = 1e-12)
  expect_identical(expo$std.error, plain$std.error)
})

test_that("tidy() exponentiates the bounds it recomputed, not the stored ones", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")
  estimates <- res$estimates

  # The two arguments compose: the interval is rebuilt at the requested level on
  # the log scale, and only then exponentiated on the ratio rows.
  tidied <- tidy(res, conf.int = TRUE, conf.level = 0.9, exponentiate = TRUE)
  half <- qnorm(0.95) * estimates$std.err
  ratio <- estimates$effect %in% c("log(rr)", "log(or)")

  expect_equal(
    tidied$conf.low,
    ifelse(
      ratio,
      exp(estimates$estimate - half),
      estimates$estimate - half
    ),
    tolerance = 1e-10
  )
  expect_equal(
    tidied$conf.high,
    ifelse(
      ratio,
      exp(estimates$estimate + half),
      estimates$estimate + half
    ),
    tolerance = 1e-10
  )
})

# ---- glance ------------------------------------------------------------------

test_that("glance() summarizes a binary mestimation fit in one row", {
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  glanced <- glance(res)

  # The three estimate rows the fit holds summarize to this one. Every
  # observation of the fixture is used, and the parameters the stacked system
  # solves for are what the observations are spent on.
  expect_glance_contract(
    glanced,
    res,
    nobs = nrow(dat),
    df_residual = nrow(dat) - res$fit@n_params
  )
  expect_glance_matches_fit(glanced, res)
  expect_identical(glanced[["estimand"]], "ate")
})

test_that("glance() reports NA degrees of freedom without a deli fit", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization")

  # The linearization path stores no deli fit, so there is no stacked system to
  # count parameters against and the observations are the outcome model's. The
  # column stays present at its type so that the row still stacks with the rest.
  expect_null(res$fit)
  glanced <- glance(res)
  expect_glance_contract(
    glanced,
    res,
    nobs = nrow(dat),
    df_residual = NA_integer_
  )
  expect_identical(glanced[["nobs"]], as.integer(stats::nobs(res$outcome_mod)))
})

test_that("glance() summarizes a categorical fit in one row", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- sim_tidy_categorical()
  mods <- fit_tidy_categorical_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod)

  glanced <- glance(res)

  # Three exposure levels and six estimate rows still summarize to one row. The
  # multinomial propensity model puts more parameters into the stacked system
  # than a binary exposure does, and the residual degrees of freedom follow.
  expect_glance_contract(
    glanced,
    res,
    nobs = nrow(dat),
    df_residual = nrow(dat) - res$fit@n_params
  )
  expect_glance_matches_fit(glanced, res)
})

test_that("glance() summarizes a continuous exposure fit in one row", {
  dat <- sim_tidy_continuous()
  mods <- fit_tidy_continuous_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod)

  glanced <- glance(res)
  expect_glance_contract(
    glanced,
    res,
    nobs = nrow(dat),
    df_residual = nrow(dat) - res$fit@n_params
  )
  expect_glance_matches_fit(glanced, res)
})

test_that("glance() reports the estimand the fit was built for", {
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat, estimand = "att")
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  # The estimand comes from the weights the outcome model was fit with, so the
  # column follows it rather than naming the ATE the other routes happen to use.
  expect_identical(res$estimand, "att")
  glanced <- glance(res)
  expect_glance_contract(
    glanced,
    res,
    nobs = nrow(dat),
    df_residual = nrow(dat) - res$fit@n_params
  )
  expect_identical(glanced[["estimand"]], "att")
})

test_that("glance() returns the same columns and types on every build route", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  binary <- fit_tidy_binary_models(sim_tidy_binary())
  categorical <- fit_tidy_categorical_models(sim_tidy_categorical())
  continuous <- fit_tidy_continuous_models(sim_tidy_continuous())

  glanced <- list(
    mestimation = glance(
      ipw(binary$ps_mod, binary$outcome_mod, se_method = "mestimation")
    ),
    linearization = glance(
      ipw(binary$ps_mod, binary$outcome_mod, se_method = "linearization")
    ),
    categorical = glance(ipw(categorical$ps_mod, categorical$outcome_mod)),
    continuous = glance(ipw(continuous$ps_mod, continuous$outcome_mod))
  )

  for (route in names(glanced)) {
    expect_identical(nrow(glanced[[route]]), 1L, info = route)
    expect_identical(
      vapply(glanced[[route]], typeof, character(1)),
      glance_types(),
      info = route
    )
  }

  # Type stability is what makes the rows of several fits stackable, so stack
  # them: a route disagreeing on a column name or type would fail here.
  stacked <- vctrs::vec_rbind(!!!glanced)
  expect_identical(nrow(stacked), 4L)
  expect_named(stacked, names(glance_types()))
})

test_that("glance() rejects an argument that lands in the dots", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization")

  # The dots exist to match the generic and carry nothing. An argument absorbed
  # there would otherwise be silently ignored.
  expect_error(
    glance(res, conf.int = TRUE),
    class = "rlib_error_dots_nonempty"
  )
})

# ---- augment, binary exposure ------------------------------------------------

test_that("augment() adds the fit's own columns to the outcome model frame", {
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  augmented <- augment(res)

  # With no `data`, the source is the frame the outcome model was fit from,
  # which is the default broom's own `augment.lm` uses. That frame holds the
  # response, the terms of the outcome formula, and the `(weights)` column
  # `model.frame()` names. The variables of the formula are carried through; the
  # `(weights)` column is not, because the weights are reported as `.weights`,
  # and a frame naming an observation's weight twice would leave the two columns
  # to be told apart by name alone.
  mf <- stats::model.frame(mods$outcome_mod)
  expect_named(mf, c("y", "z", "(weights)"))
  expect_augment_contract(
    augmented,
    augment_source_frame(mods$outcome_mod),
    res
  )
  expect_false("(weights)" %in% names(augmented))

  expect_identical(
    augmented$.propensity,
    unname(stats::predict(mods$ps_mod, type = "response"))
  )
  expect_identical(augmented$.resid, dat$y - augmented$.fitted)

  # nothing is summarized away: every observation the outcome model saw keeps
  # its row, and the exposure column arrives in the order the data holds it
  expect_identical(nrow(augmented), 600L)
  expect_identical(augmented$z, dat$z)
})

test_that("augment() reports the propensity score the weight functions take", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  augmented <- augment(res)

  # `.propensity` is the propensity score in the sense this package's weight
  # functions use the word, so feeding the column back with the exposure and the
  # estimand the weights record returns those weights exactly. That is the
  # column's definition, and it is what makes the two columns usable together.
  rebuilt <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(augmented$.propensity, dat$z)
  )
  expect_identical(rebuilt, augmented$.weights)
})

test_that("augment() carries the weights of a non-default estimand", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat, estimand = "att")
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  augmented <- augment(res)
  expect_augment_contract(
    augmented,
    augment_source_frame(mods$outcome_mod),
    res
  )

  # The weights are the ones the outcome model was fit with, so they record the
  # estimand this fit targets rather than the ATE the other fixtures use, and
  # the round trip goes through that estimand's weight function.
  expect_identical(estimand(augmented$.weights), "att")
  rebuilt <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_att(augmented$.propensity, dat$z)
  )
  expect_identical(rebuilt, augmented$.weights)
})

test_that("augment() differences a factor outcome on the scale it was fit on", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)

  # The same weighted outcome model with its 0/1 response written as the factor
  # a user is as likely to hold it in. `glm()` reads the first level as the
  # failure, so this is the same fit, and `.resid` must be the same difference:
  # the outcome on the 0/1 scale its fitted values are on, not the level codes
  # a factor subtracts as.
  dat$yf <- factor(ifelse(dat$y == 1, "yes", "no"), levels = c("no", "yes"))
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(mods$ps_mod)
  )
  outcome_mod <- glm(
    yf ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )
  res <- ipw(mods$ps_mod, outcome_mod, se_method = "mestimation")

  augmented <- augment(res)
  mf <- augment_source_frame(outcome_mod)
  expect_augment_contract(augmented, mf, res)

  # the response arrives as the factor the frame holds, unconverted
  expect_identical(augmented$yf, mf$yf)
  expect_identical(augmented$.resid, dat$y - augmented$.fitted)
})

test_that("augment() returns the same frame on both standard error methods", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  mestimation <- ipw(
    mods$ps_mod,
    mods$outcome_mod,
    se_method = "mestimation"
  )
  linearization <- ipw(
    mods$ps_mod,
    mods$outcome_mod,
    se_method = "linearization"
  )

  # `augment()` reads the two models, and the standard error method changes
  # neither of them, so the per-observation frame is the same one on both
  # routes even though the linearization fit stores no deli object to read.
  expect_null(linearization$fit)
  expect_augment_contract(
    augment(linearization),
    augment_source_frame(mods$outcome_mod),
    linearization
  )
  expect_identical(augment(linearization), augment(mestimation))
})

# ---- augment, categorical exposure -------------------------------------------

test_that("augment() adds one propensity column per categorical level", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- sim_tidy_categorical()
  mods <- fit_tidy_categorical_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod)

  augmented <- augment(res)

  # A multinomial propensity model predicts a probability for every level, so
  # there is no single column to call `.propensity`: each level gets one, named
  # for it and ordered as the model orders its levels.
  lvls <- mods$ps_mod$lev
  expect_identical(lvls, c("a", "b", "c"))
  propensity_cols <- paste0(".propensity_", lvls)
  expect_augment_contract(
    augmented,
    augment_source_frame(mods$outcome_mod),
    res,
    propensity_cols = propensity_cols
  )

  probs <- stats::predict(mods$ps_mod, type = "probs")
  for (level in lvls) {
    expect_identical(
      augmented[[paste0(".propensity_", level)]],
      unname(probs[, level])
    )
  }

  # Those K columns are the propensity score matrix the categorical weight
  # functions take, so together they rebuild the weights the outcome model was
  # fit with, exactly as the single column does for a binary exposure.
  ps_matrix <- as.matrix(augmented[, propensity_cols])
  colnames(ps_matrix) <- lvls
  rebuilt <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_matrix, dat$a, exposure_type = "categorical")
  )
  expect_identical(rebuilt, augmented$.weights)
  expect_identical(augmented$.resid, dat$y - augmented$.fitted)
})

# ---- augment, continuous exposure --------------------------------------------

test_that("augment() reports the fitted exposure for a continuous exposure", {
  skip_on_cran()
  dat <- sim_tidy_continuous()
  mods <- fit_tidy_continuous_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod)

  augmented <- augment(res)
  expect_augment_contract(
    augmented,
    augment_source_frame(mods$outcome_mod),
    res
  )

  # For a continuous exposure the propensity model predicts the conditional mean
  # of the exposure, and that is what this package calls the propensity score:
  # it is the `.propensity` argument `wt_ate()` centers the conditional density
  # on. The density itself is one step further on and is not reported here, so
  # the column means the same thing on this route as on the binary one.
  expect_identical(
    augmented$.propensity,
    unname(stats::predict(mods$ps_mod, type = "response"))
  )

  # The round trip is not exact here: the weights were built from `fitted()` and
  # the column comes from `predict()`, which an `lm` computes from the design
  # matrix rather than reading back, so the two agree only to rounding.
  rebuilt <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(
      augmented$.propensity,
      dat$A,
      exposure_type = "continuous",
      stabilize = TRUE
    )
  )
  expect_true(is_stabilized(augmented$.weights))
  expect_equal(
    as.double(rebuilt),
    as.double(augmented$.weights),
    tolerance = 1e-8
  )

  # a gaussian outcome model reports its residuals on the outcome's own scale
  expect_identical(augmented$.resid, dat$yc - augmented$.fitted)
})

# ---- augment, the data argument ----------------------------------------------

test_that("augment(data = ) returns that data with the fit's columns added", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  augmented <- augment(res, data = dat)

  # broom's convention: `data` is the data the fit was produced from, carried
  # through in full so that covariates the outcome formula left out sit beside
  # the fit's own columns. The outcome model frame holds `y`, `z`, and the
  # weights alone, so `x1` and `x2` arrive only this way.
  expect_augment_contract(augmented, dat, res)
  expect_identical(augmented$x1, dat$x1)
  expect_identical(augmented$x2, dat$x2)

  # The dot columns describe the fit, so which frame they were attached to does
  # not change one of them.
  default <- augment(res)
  for (nm in c(".propensity", ".weights", ".fitted", ".resid")) {
    expect_identical(augmented[[nm]], default[[nm]])
  }
})

test_that("augment(data = ) keeps a weight column the supplied data holds", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  # The default path leaves `(weights)` out of the frame it builds for itself,
  # which is a decision about that frame and about no other. A frame supplied
  # through `data` is the caller's own, so a column of theirs survives whatever
  # it happens to be named, including the name the default path declines to
  # carry. Dropping it would delete a user's data for matching a name.
  user_weights <- 2 *
    as.double(stats::model.weights(stats::model.frame(mods$outcome_mod)))
  user_frame <- dat
  user_frame[["(weights)"]] <- user_weights

  augmented <- augment(res, data = user_frame)
  expect_augment_contract(augmented, user_frame, res)

  # The user's column arrives verbatim, as the scaled doubles they held rather
  # than as a copy of `.weights`, and the two sit side by side.
  expect_identical(augmented[["(weights)"]], user_weights)
  expect_s3_class(augmented$.weights, "psw")
  expect_identical(estimand(augmented$.weights), "ate")
})

test_that("augment(data = ) drops .resid when the data omits the outcome", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  covariates <- dat[c("x1", "x2", "z")]
  augmented <- augment(res, data = covariates)

  # A residual is an observed outcome minus a fitted value, and this frame holds
  # no outcome to subtract from, so the column is absent rather than missing.
  expect_augment_contract(augmented, covariates, res, resid = FALSE)
  expect_false(".resid" %in% names(augmented))
})

test_that("augment(data = ) rejects data that is not one row per observation", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  # `data` names the frame the fit's own columns are carried on, so a frame of
  # another length has no row to carry them on. Recycling or truncating would
  # attach one observation's answers to another observation's covariates.
  expect_error(
    augment(res, data = dat[seq_len(100), ]),
    class = "propensity_augment_data_error"
  )
})

test_that("augment(data = ) rejects data holding a column augment adds", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization")

  # `.fitted` is one of the columns the fit's answers are reported in, so a
  # frame that already holds a column of that name has nowhere for the fit's own
  # to go. Adding it beside the caller's would return a frame naming two columns
  # `.fitted`, and writing over it would delete their data.
  collide <- dat
  collide$.fitted <- 0

  expect_error(
    augment(res, data = collide),
    class = "propensity_augment_column_error"
  )

  # the refusal names the column in the way and what to do about it
  expect_propensity_error(augment(res, data = collide))
})

test_that("augment(data = ) names every column of the data it clashes with", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization")

  # A frame can clash on more than one column, and a report of one of them
  # leaves the caller to rename that column and meet the next refusal. Every
  # column that clashes is named at once. `.propensity` is among them here: a
  # binary or continuous exposure reports its propensity score in the one column
  # of that name, which is as much in the way as the other three.
  collide <- dat
  collide$.propensity <- 0.5
  collide$.weights <- 1
  collide$.fitted <- 0

  err <- expect_error(
    augment(res, data = collide),
    class = "propensity_augment_column_error"
  )
  msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
  expect_match(msg, ".propensity", fixed = TRUE)
  expect_match(msg, ".weights", fixed = TRUE)
  expect_match(msg, ".fitted", fixed = TRUE)

  # the sentence the three names are reported in
  expect_propensity_error(augment(res, data = collide))
})

test_that("augment(data = ) counts a .resid column only when it adds one", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization")

  # `.resid` is added only to a frame holding the outcome to difference, so
  # whether a `.resid` column of the caller's is in the way depends on the frame
  # it arrives in. A frame with no outcome column is given no residual, and the
  # caller's column of that name goes through as any other column of theirs
  # would.
  covariates <- dat[c("x1", "x2", "z")]
  covariates$.resid <- 0
  expect_augment_contract(
    augment(res, data = covariates),
    covariates,
    res,
    resid = FALSE
  )

  # The same column in a frame that does hold the outcome is a column the
  # residual would be written over.
  with_outcome <- dat
  with_outcome$.resid <- 0

  expect_error(
    augment(res, data = with_outcome),
    class = "propensity_augment_column_error"
  )
})

test_that("augment(data = ) clashes on the level columns of a categorical fit", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- sim_tidy_categorical()
  mods <- fit_tidy_categorical_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod)

  # A categorical exposure widens `.propensity` into one column per level, so
  # the propensity columns in the way of this fit are those, named for the
  # levels the propensity score model holds.
  collide <- dat
  collide$.propensity_b <- 0

  expect_error(
    augment(res, data = collide),
    class = "propensity_augment_column_error"
  )

  # the refusal names the level column rather than `.propensity`
  expect_propensity_error(augment(res, data = collide))

  # `.propensity` is not one of them on this route. No column of that name is
  # added, so a column of the caller's carrying it is theirs to keep, which is
  # what makes the clash a question about the columns this fit adds rather than
  # about a fixed list of names.
  kept <- dat
  kept$.propensity <- 0
  expect_augment_contract(
    augment(res, data = kept),
    kept,
    res,
    propensity_cols = paste0(".propensity_", mods$ps_mod$lev)
  )
})

test_that("augment() rejects an argument that lands in the dots", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization")

  # The dots exist to match the generic. `newdata` is a broom argument this
  # method does not take, and absorbing it there would return the fit's own rows
  # as though they were predictions for the frame supplied.
  expect_error(
    augment(res, newdata = dat),
    class = "rlib_error_dots_nonempty"
  )
})

# ---- augment, results ipw() would not have built ------------------------------

# `augment()` reads the two models a result holds and reports a column of each
# beside the other, which is an answer per observation only while the two models
# describe the same observations. `ipw()` checks that of the pair it is handed,
# so the pairs here are assembled into results directly: two fit to different
# rows, one fit to the same rows that the method has no reason to refuse, and
# one whose outcome model carries no weights at all.

test_that("augment() rejects a result whose models saw different counts", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_misaligned_models(dat, ps_row = 7)
  res <- new_tidy_ipw(mods$ps_mod, mods$outcome_mod)

  # The propensity score model dropped the row its covariate was missing on and
  # the outcome model kept every row, so from the seventh row on the two models
  # are describing different observations. Carrying the shorter column beside
  # the longer ones would report one observation's propensity score against
  # another's fitted value.
  expect_identical(as.integer(stats::nobs(mods$ps_mod)), 599L)
  expect_identical(nrow(stats::model.frame(mods$outcome_mod)), 600L)

  err <- expect_error(
    augment(res),
    class = "propensity_augment_alignment_error"
  )

  # Both counts are reported: which model dropped rows is the first thing a
  # reader needs, and the difference between the two is what says so.
  msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
  expect_match(msg, "\\b599\\b")
  expect_match(msg, "\\b600\\b")

  # the sentence the two counts are reported in
  expect_propensity_error(augment(res))
})

test_that("augment() rejects a result whose models saw different rows", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_misaligned_models(dat, ps_row = 7, outcome_row = 12)
  res <- new_tidy_ipw(mods$ps_mod, mods$outcome_mod)

  # Each model dropped one row and they dropped different ones, so the counts
  # agree and the observations do not. A count is all that a column of the right
  # length proves; what says whether the observation in a row of one frame is
  # the observation in that row of the other is the data, and the exposure is
  # the variable both frames hold.
  ps_frame <- stats::model.frame(mods$ps_mod)
  outcome_frame <- stats::model.frame(mods$outcome_mod)
  expect_identical(nrow(ps_frame), nrow(outcome_frame))
  expect_false(identical(ps_frame$z, outcome_frame$z))

  expect_error(
    augment(res),
    class = "propensity_augment_alignment_error"
  )

  # the refusal reports observations that agree in number and not in identity
  expect_propensity_error(augment(res))
})

test_that("augment() rejects models of different rows carrying equal labels", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_renumbered_models(dat, ps_drop = 7, outcome_drop = 12)
  res <- new_tidy_ipw(mods$ps_mod, mods$outcome_mod)

  # Both frames were renumbered from 1 before either model was fit, so the two
  # carry exactly the same row labels while holding different observations. A
  # label records where a row came from and survives nothing that renumbers it,
  # so agreeing labels are no evidence of agreeing rows and this fit has to be
  # caught by the data itself.
  ps_frame <- stats::model.frame(mods$ps_mod)
  outcome_frame <- stats::model.frame(mods$outcome_mod)
  expect_identical(rownames(ps_frame), rownames(outcome_frame))
  expect_identical(rownames(outcome_frame), as.character(1:599))
  expect_false(identical(ps_frame$z, outcome_frame$z))

  expect_error(
    augment(res),
    class = "propensity_augment_alignment_error"
  )
})

test_that("augment() carries a factor exposure against its numeric encoding", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  factor_dat <- dat
  factor_dat$z <- factor(dat$z)

  # The propensity score model was fit to the exposure as a factor and the
  # outcome model to the 0/1 numbers those labels spell, which is a pair
  # `ipw()` builds a result from. The two frames record one exposure in two
  # encodings and describe the same rows, so the columns read from either belong
  # beside the columns read from the other, and a comparison that read `"0"`
  # against 0 as a disagreement would refuse a fit with nothing wrong with it.
  ps_mod <- glm(z ~ x1 + x2, data = factor_dat, family = binomial())
  wts <- withr::with_options(list(propensity.quiet = TRUE), wt_ate(ps_mod))
  outcome_mod <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )
  res <- ipw(ps_mod, outcome_mod)

  augmented <- augment(res)
  expect_augment_contract(augmented, augment_source_frame(outcome_mod), res)

  # The encoding of the exposure the propensity score model was fit to is not
  # something the reported columns depend on, so the frame is the one the same
  # fit of the numeric exposure returns, column for column.
  numeric_mods <- fit_tidy_binary_models(dat)
  numeric_res <- ipw(numeric_mods$ps_mod, numeric_mods$outcome_mod)
  expect_identical(augmented, augment(numeric_res))
})

test_that("augment() carries an exposure recoded past what a number reads", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  labeled <- dat
  labeled$z <- factor(ifelse(dat$z == 1, "b", "a"), levels = c("a", "b"))

  # Here the two encodings are a factor of `"a"` and `"b"` against the 0 and 1 a
  # user recoded it to. The labels spell no numbers, so nothing lines the two up
  # position by position: their values differ at every position while their
  # observations agree at all of them. A comparison that cannot tell those apart
  # has proven nothing, and proving nothing is not a reason to refuse.
  ps_mod <- glm(z ~ x1 + x2, data = labeled, family = binomial())
  ps_labels <- as.character(stats::model.frame(ps_mod)$z)
  expect_true(anyNA(suppressWarnings(as.numeric(ps_labels))))

  wts <- withr::with_options(list(propensity.quiet = TRUE), wt_ate(ps_mod))
  outcome_mod <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )
  res <- ipw(ps_mod, outcome_mod)

  augmented <- augment(res)
  expect_augment_contract(augmented, augment_source_frame(outcome_mod), res)
  expect_identical(
    augmented$.propensity,
    unname(stats::predict(ps_mod, type = "response"))
  )
})

test_that("augment() rejects a factor exposure of rows the numbers deny", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_renumbered_models(
    dat,
    ps_drop = 7,
    outcome_drop = 12,
    ps_factor = TRUE
  )
  res <- new_tidy_ipw(mods$ps_mod, mods$outcome_mod)

  # The same two encodings as the fit above, over rows that are not the same
  # rows. Reading the labels as the numbers they spell is what makes the two
  # frames comparable, and once they are comparable the alternating exposure
  # shows the shift between them. An encoding the values can be read through is
  # no reason to stop looking at the values.
  ps_frame <- stats::model.frame(mods$ps_mod)
  outcome_frame <- stats::model.frame(mods$outcome_mod)
  expect_s3_class(ps_frame$z, "factor")
  expect_identical(rownames(ps_frame), rownames(outcome_frame))
  expect_false(identical(
    as.numeric(as.character(ps_frame$z)),
    as.numeric(outcome_frame$z)
  ))

  expect_error(
    augment(res),
    class = "propensity_augment_alignment_error"
  )
})

test_that("augment() carries models of the same rows carrying different labels", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_relabeled_models(dat, na_rows = c(7, 12, 400))
  res <- new_tidy_ipw(mods$ps_mod, mods$outcome_mod)

  # The propensity score model dropped the three incomplete rows itself and is
  # labeled around the gaps; the outcome model was fit to the same rows after
  # they had been renumbered from 1. The two describe the same 597 observations
  # in the same order, which is what makes the columns of one belong beside the
  # columns of the other, and their labels disagree throughout, which is nothing.
  ps_frame <- stats::model.frame(mods$ps_mod)
  outcome_frame <- stats::model.frame(mods$outcome_mod)
  expect_identical(nrow(ps_frame), 597L)
  expect_identical(rownames(outcome_frame), as.character(1:597))
  expect_false(identical(rownames(ps_frame), rownames(outcome_frame)))
  expect_identical(ps_frame$z, outcome_frame$z)

  augmented <- augment(res)
  expect_augment_contract(
    augmented,
    augment_source_frame(mods$outcome_mod),
    res
  )
  expect_identical(nrow(augmented), 597L)
  expect_identical(
    augmented$.propensity,
    unname(stats::predict(mods$ps_mod, type = "response"))
  )
})

test_that("augment() carries a fit whose two models dropped the same row", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_misaligned_models(dat, ps_row = 7, outcome_row = 7)
  res <- new_tidy_ipw(mods$ps_mod, mods$outcome_mod)

  # Both models were missing a covariate on the same row, so both dropped it and
  # both describe the same 599 observations. The rows they kept are numbered
  # around the gap that leaves, which is what a fit of incomplete data looks
  # like and is not a reason to refuse anything: what makes two models
  # comparable is that they kept the same rows, not that those rows run from one
  # to the number of them.
  outcome_rows <- rownames(stats::model.frame(mods$outcome_mod))
  expect_identical(outcome_rows, as.character(c(1:6, 8:600)))
  expect_identical(
    names(stats::predict(mods$ps_mod, type = "response")),
    outcome_rows
  )

  augmented <- augment(res)
  expect_augment_contract(
    augmented,
    augment_source_frame(mods$outcome_mod),
    res
  )
  expect_identical(nrow(augmented), 599L)
  expect_identical(
    augmented$.propensity,
    unname(stats::predict(mods$ps_mod, type = "response"))
  )
})

test_that("augment() reads an outcome model fit under na.exclude", {
  dat <- sim_tidy_binary()
  dat$x1[c(4, 31, 250)] <- NA
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- rep(NA_real_, nrow(dat))
  wts[-as.integer(ps_mod$na.action)] <- wt_ate(ps_mod)
  dat$w <- wts

  fit_outcome <- function(na_action) {
    glm(
      yc ~ z + x1,
      data = dat,
      weights = w,
      na.action = na_action
    )
  }
  omitted <- ipw(ps_mod, fit_outcome(na.omit), estimand = "ate")
  excluded <- ipw(ps_mod, fit_outcome(na.exclude), estimand = "ate")

  expect_equal(excluded$estimates, omitted$estimates)
  augmented <- augment(excluded)
  expect_identical(nrow(augmented), 597L)
  expect_equal(augmented, augment(omitted))
})

test_that("augment() reports an outcome model whose fitted values and frame disagree", {
  dat <- sim_tidy_binary()
  dat$x1[c(4, 31, 250)] <- NA
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  dat$w <- NA_real_
  dat$w[-as.integer(ps_mod$na.action)] <- as.numeric(wt_ate(ps_mod))

  # The outcome model keeps no frame, so `model.frame()` reads the data again
  # when `augment()` asks for it. Once three complete rows are added to the
  # data, the frame holds 600 rows and the fitted values, with the three rows
  # the fit omitted taken out, 597.
  outcome_mod <- glm(
    yc ~ z + x1,
    data = dat,
    weights = w,
    na.action = na.exclude,
    model = FALSE
  )
  res <- ipw(ps_mod, outcome_mod, estimand = "ate")
  expect_identical(nrow(augment(res)), 597L)

  dat <- rbind(dat, dat[1:3, ])
  expect_identical(nrow(stats::model.frame(outcome_mod)), 600L)
  expect_length(stats::predict(outcome_mod, type = "response"), 600L)

  expect_error(augment(res), class = "propensity_augment_alignment_error")
  expect_propensity_error(augment(res))
})

test_that("augment() rejects a result whose outcome model has no weights", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  unweighted <- glm(y ~ z, data = dat, family = quasibinomial())
  res <- new_tidy_ipw(mods$ps_mod, unweighted)

  # The outcome model of an IPW result is a weighted one by construction, so a
  # result reporting an outcome model with no weights to read is a result built
  # around something else. `.weights` has nothing to hold, and a frame of the
  # remaining columns would describe a fit the object does not name.
  expect_null(stats::model.weights(stats::model.frame(unweighted)))

  # The missing weights are the same fact `ipw()` refuses the pair for, so they
  # are reported under the class that names that fact. Which method noticed it
  # is not what a condition class is for.
  expect_error(
    augment(res),
    class = "propensity_ipw_weights_missing_error"
  )

  # the refusal says what an ipw() outcome model is fit with
  expect_propensity_error(augment(res))
})

# ---- the presentation mode ---------------------------------------------------

# `tidy()` reports the reading the result records unless `effects` names the
# other one for the call. The conditional reading is a coefficient table of the
# outcome model, which makes it the reading a `tidy()` method of any other model
# would return, so it takes the same columns in the same order as the marginal
# reading and the two stack. Its standard errors are the ones the joint
# estimation of the weights and the outcome implies, read through the accessors
# that report them, rather than the ones the outcome model computed for itself
# while treating the weights it was fit with as fixed.

test_that("tidy() reports the outcome model's coefficients conditionally", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  tidied <- tidy(res, effects = "conditional")

  # One row per coefficient of the outcome model in place of the three effect
  # measures the marginal reading of the same result reports, in the columns that
  # reading uses.
  expect_conditional_tidy_contract(tidied, res)
  expect_identical(tidied$term, names(coef(mods$outcome_mod)))
  expect_identical(tidied$term, c("(Intercept)", "z"))
  expect_identical(tidied$estimate, unname(coef(mods$outcome_mod)))
  expect_identical(
    tidy(res)$term,
    c("mean", "mean", "rd", "log(rr)", "log(or)")
  )

  expect_conditional_tidy_contract(
    tidy(res, conf.int = TRUE, effects = "conditional"),
    res,
    conf_int = TRUE
  )
})

test_that("the conditional tidy table is the result's own conditional table", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  # The result's own coercion surface reports the conditional reading, so the
  # tidier presents that table rather than assembling a second one beside it.
  # A tidied table is its columns, so the covariance the frame carries as an
  # attribute is the one thing that does not travel.
  expect_identical(family(mods$outcome_mod)$link, "logit")

  as_tidied <- function(...) {
    out <- tibble::as_tibble(as.data.frame(res, effects = "conditional", ...))
    attr(out, "ipw_vcov") <- NULL
    out
  }

  expect_identical(tidy(res, effects = "conditional"), as_tidied())
  expect_identical(
    tidy(res, conf.int = TRUE, effects = "conditional"),
    as_tidied(conf.int = TRUE)
  )
  expect_identical(
    tidy(res, exponentiate = TRUE, effects = "conditional"),
    as_tidied(exponentiate = TRUE)
  )
  expect_identical(
    tidy(res, conf.int = TRUE, exponentiate = TRUE, effects = "conditional"),
    as_tidied(conf.int = TRUE, exponentiate = TRUE)
  )
  expect_null(attr(
    tidy(res, conf.int = TRUE, effects = "conditional"),
    "ipw_vcov",
    exact = TRUE
  ))
})

test_that("tidy() reports the corrected standard errors conditionally", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  tidied <- tidy(res, conf.int = TRUE, effects = "conditional")

  # The standard errors are the diagonal of the block the stacked system leaves
  # for the outcome model, which is what the accessor reports and what the
  # printed reading of the same result tabulates.
  expect_identical(
    tidied$std.error,
    unname(sqrt(diag(vcov(res, effects = "conditional"))))
  )

  # That block is not the covariance the outcome model computed for itself: that
  # one treats the estimated weights as fixed and reports an uncertainty the
  # coefficients do not have. The two are far enough apart here that a tidier
  # reading the model instead of the result would be caught by the difference
  # rather than by rounding.
  naive <- unname(sqrt(diag(vcov(mods$outcome_mod))))
  expect_false(isTRUE(all.equal(tidied$std.error, naive, tolerance = 1e-3)))

  # Everything built from the standard error follows it there.
  expect_false(isTRUE(all.equal(
    tidied$statistic,
    tidied$estimate / naive,
    tolerance = 1e-3
  )))
  expect_false(isTRUE(all.equal(
    tidied$conf.low,
    tidied$estimate - qnorm(0.975) * naive,
    tolerance = 1e-3
  )))
})

test_that("tidy() follows the reading the result records", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")
  built <- ipw(
    mods$ps_mod,
    mods$outcome_mod,
    se_method = "mestimation",
    effects = "conditional"
  )

  # `effects = NULL`, the default, is the reading the result itself records, so a
  # result built in the conditional one tidies to that table with nothing named
  # at the call site, and so does a result moved there afterwards.
  expect_conditional_tidy_contract(tidy(built), built)
  expect_identical(tidy(built), tidy(res, effects = "conditional"))
  expect_identical(
    tidy(as_conditional(res)),
    tidy(res, effects = "conditional")
  )

  # Naming a reading at the call site answers in it, in both directions, which is
  # what keeps the marginal table reachable from a result that presents the other
  # one.
  expect_identical(tidy(as_conditional(res), effects = "marginal"), tidy(res))
  expect_identical(
    tidy(as_conditional(res), conf.int = TRUE, effects = "marginal"),
    tidy(res, conf.int = TRUE)
  )
  expect_identical(tidy(res, effects = "marginal"), tidy(res))

  # Naming one also leaves the result where it was, so the next call with nothing
  # named answers in the stored reading.
  expect_identical(res$effects, "marginal")
})

test_that("tidy() follows a dose basis result into its only reading", {
  skip_on_cran()
  dat <- sim_tidy_continuous()
  mods <- fit_tidy_continuous_models(dat, msm_rhs = c("A", "I(A^2)"))
  res <- ipw(mods$ps_mod, mods$outcome_mod)

  # An exposure entering the outcome model through several design columns has no
  # marginal reading to tidy, so the default is the conditional table and the
  # tidier reaches it with nothing named at the call site.
  tidied <- tidy(res)
  expect_conditional_tidy_contract(tidied, res)
  expect_identical(tidied$term, names(coef(mods$outcome_mod)))
  expect_identical(tidied, tidy(res, effects = "conditional"))

  # The standard errors are the diagonal of the block the stacked system leaves
  # for the outcome model, which is the same block the accessors report.
  expect_identical(
    tidied$std.error,
    unname(sqrt(diag(vcov(res))))
  )

  # Naming a reading the result does not declare is refused rather than answered
  # from the frame the stacked system happens to store. `tidy()` is this
  # package's own method, so the refusal it raises is pinned here: it comes from
  # the accessor that owns the argument rather than from a check of its own, and
  # a caller catching either class gets it whichever surface they asked at.
  err <- expect_error(
    tidy(res, effects = "marginal"),
    class = "causalgenerics_unsupported_reading_marginal"
  )
  expect_s3_class(err, "causalgenerics_unsupported_reading")
  expect_error(
    tidy(res, conf.int = TRUE, effects = "marginal"),
    class = "causalgenerics_unsupported_reading_marginal"
  )
})

test_that("tidy() rebuilds the conditional interval at the level asked for", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  at_default <- tidy(res, conf.int = TRUE, effects = "conditional")
  at_90 <- tidy(res, conf.int = TRUE, conf.level = 0.9, effects = "conditional")
  expect_conditional_tidy_contract(
    at_90,
    res,
    conf_int = TRUE,
    conf_level = 0.9
  )

  # The bounds the result stores describe the effects of the other reading, so
  # there are none to serve here and the limits are built at whatever level the
  # call asked for.
  half <- qnorm(0.95) * at_90$std.error
  expect_equal(at_90$conf.low, at_90$estimate - half, tolerance = 1e-10)
  expect_equal(at_90$conf.high, at_90$estimate + half, tolerance = 1e-10)
  expect_true(all(at_90$conf.low > at_default$conf.low))
  expect_true(all(at_90$conf.high < at_default$conf.high))

  # The level governs bounds that were asked for and nothing else, and it is
  # validated in this reading as in the other one.
  expect_identical(
    tidy(res, conf.level = 0.9, effects = "conditional"),
    tidy(res, effects = "conditional")
  )
  expect_error(
    tidy(res, conf.int = TRUE, conf.level = 1, effects = "conditional"),
    class = "causalgenerics_invalid_argument_conf.level"
  )
})

test_that("tidy() has no conditional reading of a linearization fit", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization")

  # Nothing was solved jointly here, so there is no corrected block for the
  # standard errors of a coefficient table to come from. A tidied row is its
  # estimate and its inference together, so the absence is reported rather than
  # filled in with the covariance the outcome model computed for itself, and it
  # is reported whether or not the call asked for bounds.
  expect_null(res$fit)
  expect_error(
    tidy(res, effects = "conditional"),
    class = "causalgenerics_no_conditional_vcov"
  )
  expect_error(
    tidy(res, conf.int = TRUE, effects = "conditional"),
    class = "causalgenerics_no_conditional_vcov"
  )
  expect_error(
    tidy(as_conditional(res)),
    class = "causalgenerics_no_conditional_vcov"
  )

  # The refusal is this package's, so that it reports the call the user made
  # rather than the coercion the tidier reaches the reading through. The classes
  # the coercion raises are kept, which is what the expectations above match on.
  expect_error(
    tidy(res, effects = "conditional"),
    class = "propensity_no_conditional_vcov_error"
  )
  expect_propensity_error(tidy(res, effects = "conditional"))

  # The accessors that own the reading report it against their own calls, which
  # this leaves alone: theirs is already the call that asked for it.
  vcov_refusal <- tryCatch(
    vcov(res, effects = "conditional"),
    error = function(e) e
  )
  confint_refusal <- tryCatch(
    confint(res, effects = "conditional"),
    error = function(e) e
  )
  expect_identical(conditionCall(vcov_refusal)[[1]], quote(vcov.ipw))
  expect_identical(conditionCall(confint_refusal)[[1]], quote(confint.ipw))
  expect_false(inherits(vcov_refusal, "propensity_error"))
  expect_false(inherits(confint_refusal, "propensity_error"))

  # The marginal reading of the same result is untouched by the absence, whether
  # it is the reading the result records or the one the call names.
  expect_tidy_contract(tidy(res), res, contrast = TRUE)
  expect_tidy_contract(
    tidy(as_conditional(res), effects = "marginal"),
    res,
    contrast = TRUE
  )
})

test_that("tidy() reports one conditional row per categorical coefficient", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- sim_tidy_categorical()
  mods <- fit_tidy_categorical_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod)

  tidied <- tidy(res, conf.int = TRUE, effects = "conditional")
  expect_conditional_tidy_contract(tidied, res, conf_int = TRUE)
  expect_identical(tidied$term, c("(Intercept)", "ab", "ac"))

  # The contrast column belongs to the marginal reading, which names the level a
  # counterfactual mean belongs to and the pair of levels a contrast compares. A
  # coefficient names neither, so the conditional table carries no such column
  # and reports three rows where the marginal reading of the same result reports
  # nine.
  expect_named(tidied, tidy_names(conf_int = TRUE))
  expect_identical(nrow(tidied), 3L)
  expect_identical(nrow(tidy(res, conf.int = TRUE)), 9L)
})

test_that("tidy() reports the conditional reading of a continuous fit", {
  skip_on_cran()
  dat <- sim_tidy_continuous()
  mods <- fit_tidy_continuous_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod)

  tidied <- tidy(res, conf.int = TRUE, effects = "conditional")
  expect_conditional_tidy_contract(tidied, res, conf_int = TRUE)

  # The marginal reading of a continuous exposure is the one slope row; the
  # conditional one is the marginal structural model it came from, intercept
  # included.
  expect_identical(tidied$term, c("(Intercept)", "A"))
  expect_identical(tidy(res)$term, "slope")
  expect_false(isTRUE(all.equal(
    tidied$std.error,
    unname(sqrt(diag(vcov(mods$outcome_mod)))),
    tolerance = 1e-3
  )))

  # The outcome model of this fixture has an identity link, so its coefficients
  # are on the outcome's own scale and there is nothing for an exponential to
  # undo.
  expect_identical(family(mods$outcome_mod)$link, "identity")
  expect_error(
    tidy(res, exponentiate = TRUE, effects = "conditional"),
    class = "propensity_exponentiate_error"
  )
})

# The conditional reading exponentiates by the link of the outcome model rather
# than by the labels of the rows, which is the one place the two readings differ
# in what `exponentiate` means. The marginal reading exponentiates the rows it
# labels as ratios and relabels them; a coefficient table has no such labels, and
# every coefficient of a log odds or log risk model is on the scale an
# exponential undoes, the intercept with the rest.
#
# What is done to the other columns is broom's convention, which
# `broom:::exponentiate()` implements for `tidy.lm()`, `tidy.glm()`, and every
# other method that takes the argument: the estimate and, when they were asked
# for, the interval bounds are exponentiated, and the standard error, the
# statistic, and the p-value are left describing the link scale. There is no
# delta-method rescaling of the standard error and no renaming of a term.

test_that("tidy(exponentiate = TRUE) exponentiates every conditional row", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  expect_identical(family(mods$outcome_mod)$link, "logit")
  plain <- tidy(res, conf.int = TRUE, effects = "conditional")
  expo <- tidy(
    res,
    conf.int = TRUE,
    exponentiate = TRUE,
    effects = "conditional"
  )

  # The intercept is a log odds here and is exponentiated with the rest, where
  # the marginal reading of the same result leaves its risk difference row alone.
  expect_named(expo, tidy_names(conf_int = TRUE))
  expect_identical(expo$term, plain$term)
  expect_equal(expo$estimate, exp(plain$estimate), tolerance = 1e-12)
  expect_equal(expo$conf.low, exp(plain$conf.low), tolerance = 1e-12)
  expect_equal(expo$conf.high, exp(plain$conf.high), tolerance = 1e-12)

  # The inference columns describe the link scale estimate and stay there.
  expect_identical(expo$std.error, plain$std.error)
  expect_identical(expo$statistic, plain$statistic)
  expect_identical(expo$p.value, plain$p.value)
  expect_false(isTRUE(all.equal(
    expo$std.error,
    expo$estimate * plain$std.error,
    tolerance = 1e-6
  )))

  # The transformation does not depend on bounds having been asked for, so a call
  # that asked for none still returns the exponentiated estimates.
  bare <- tidy(res, exponentiate = TRUE, effects = "conditional")
  expect_named(bare, tidy_names())
  expect_identical(bare$estimate, expo$estimate)
  expect_identical(bare$term, plain$term)

  # The policy belongs to the reading rather than to the argument that named it,
  # so a result that records the conditional reading exponentiates the same way.
  expect_identical(
    tidy(as_conditional(res), conf.int = TRUE, exponentiate = TRUE),
    expo
  )

  # The marginal reading of the same result keeps the policy it had: the ratio
  # rows exponentiated and relabeled, the risk difference row untouched.
  expect_identical(
    tidy(as_conditional(res), exponentiate = TRUE, effects = "marginal"),
    tidy(res, exponentiate = TRUE)
  )
  expect_identical(
    tidy(res, exponentiate = TRUE)$term,
    c("mean", "mean", "rd", "rr", "or")
  )
})

test_that("tidy(exponentiate = TRUE) exponentiates a log link conditionally", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat, outcome_link = "log")
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  # A log link outcome model reports log risks rather than log odds, and the
  # policy follows the link rather than the effect measure a reading of the
  # result happens to name, so this table exponentiates exactly as the logit one
  # does.
  expect_identical(family(mods$outcome_mod)$link, "log")
  plain <- tidy(res, conf.int = TRUE, effects = "conditional")
  expo <- tidy(
    res,
    conf.int = TRUE,
    exponentiate = TRUE,
    effects = "conditional"
  )

  expect_identical(expo$term, plain$term)
  expect_equal(expo$estimate, exp(plain$estimate), tolerance = 1e-12)
  expect_equal(expo$conf.low, exp(plain$conf.low), tolerance = 1e-12)
  expect_equal(expo$conf.high, exp(plain$conf.high), tolerance = 1e-12)
  expect_identical(expo$std.error, plain$std.error)
  expect_identical(expo$statistic, plain$statistic)
  expect_identical(expo$p.value, plain$p.value)
})

test_that("tidy(exponentiate = TRUE) rejects an identity link conditionally", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat, outcome_family = "gaussian")
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  # The coefficients of an identity link model are on the outcome's own scale,
  # and an exponential of one of them is a number that describes nothing. The
  # request is refused rather than answered with it, whichever way the reading
  # was arrived at and whether or not bounds were asked for.
  expect_identical(family(mods$outcome_mod)$link, "identity")
  expect_error(
    tidy(res, exponentiate = TRUE, effects = "conditional"),
    class = "propensity_exponentiate_error"
  )
  expect_error(
    tidy(res, conf.int = TRUE, exponentiate = TRUE, effects = "conditional"),
    class = "propensity_exponentiate_error"
  )
  expect_error(
    tidy(as_conditional(res), exponentiate = TRUE),
    class = "propensity_exponentiate_error"
  )

  # There is nothing to refuse without the argument, so the reading itself is
  # reported as it is on any other link.
  expect_conditional_tidy_contract(
    tidy(res, conf.int = TRUE, effects = "conditional"),
    res,
    conf_int = TRUE
  )

  # The refusal belongs to the conditional reading. The marginal reading of the
  # same result reports a difference in means, which is a row this argument has
  # always left alone rather than one it refuses.
  expect_identical(tidy(res, exponentiate = TRUE), tidy(res))
  expect_identical(
    tidy(as_conditional(res), exponentiate = TRUE, effects = "marginal"),
    tidy(res)
  )
})

test_that("tidy(exponentiate = TRUE) rejects the other binary links", {
  skip_on_cran()
  dat <- sim_tidy_binary()

  # A probit and a cloglog link are the other two links a binary outcome model
  # of this estimator can be fit with. Both put their coefficients on a scale of
  # their own rather than on a log one, so both are refused for the same reason
  # the identity link is: the policy is an allowlist of the two links an
  # exponential undoes rather than a list of the ones it does not.
  for (link in c("probit", "cloglog")) {
    mods <- fit_tidy_binary_models(dat, outcome_link = link)
    res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")
    expect_identical(family(mods$outcome_mod)$link, link)

    expect_error(
      tidy(res, exponentiate = TRUE, effects = "conditional"),
      class = "propensity_exponentiate_error"
    )
    expect_error(
      tidy(res, conf.int = TRUE, exponentiate = TRUE, effects = "conditional"),
      class = "propensity_exponentiate_error"
    )
    expect_error(
      tidy(as_conditional(res), exponentiate = TRUE),
      class = "propensity_exponentiate_error"
    )

    # There is nothing to refuse without the argument, so the reading itself is
    # reported as it is on any other link.
    expect_conditional_tidy_contract(
      tidy(res, conf.int = TRUE, effects = "conditional"),
      res,
      conf_int = TRUE
    )

    # The refusal belongs to the conditional reading. The marginal reading of
    # the same result reports ratio measures whatever the link of the model they
    # were computed from, and exponentiates them as it always has.
    expect_identical(
      tidy(res, exponentiate = TRUE)$term,
      c("mean", "mean", "rd", "rr", "or")
    )
  }
})

test_that("tidy() rejects an effects value naming neither reading", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "linearization")

  # The argument belongs to the accessors, which resolve it and reject a value
  # that names neither reading. Validating it here as well would leave two
  # validators to keep in step, so the value goes to theirs and the condition
  # they raise is the one that reaches the caller.
  expect_error(
    tidy(res, effects = "banana"),
    class = "causalgenerics_invalid_argument_effects"
  )
  expect_error(
    tidy(res, effects = c("marginal", "conditional")),
    class = "causalgenerics_invalid_argument_effects"
  )
  expect_error(
    tidy(res, effects = 1),
    class = "causalgenerics_invalid_argument_effects"
  )
  expect_error(
    tidy(res, conf.int = TRUE, effects = NA_character_),
    class = "causalgenerics_invalid_argument_effects"
  )

  # The value is rejected before the reading it names is looked for, so a result
  # that presents one reading answers a nonsense request the same way.
  expect_error(
    tidy(as_conditional(res), effects = "banana"),
    class = "causalgenerics_invalid_argument_effects"
  )

  # `effects` follows the dots, where an abbreviation of it does not match. A
  # partial name is an argument left in the dots rather than a silent request for
  # a reading.
  expect_error(
    tidy(res, effect = "conditional"),
    class = "rlib_error_dots_nonempty"
  )
})

test_that("glance() reports the same row in either reading", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  # `glance()` describes the fit rather than its estimates: what it targets and
  # how much information went into it, neither of which is a reading of those
  # estimates. The row is the same row whichever reading the result presents, and
  # the reading is not an argument this method takes.
  expect_identical(glance(as_conditional(res)), glance(res))
  expect_identical(
    glance(ipw(
      mods$ps_mod,
      mods$outcome_mod,
      se_method = "mestimation",
      effects = "conditional"
    )),
    glance(res)
  )
  expect_error(
    glance(res, effects = "conditional"),
    class = "rlib_error_dots_nonempty"
  )
})

test_that("augment() returns the same frame in either reading", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  # `augment()` works per observation and reads the two models the result holds,
  # neither of which the reading changes, so the frame is the same on either
  # reading, whichever source frame it is carried on.
  expect_identical(augment(as_conditional(res)), augment(res))
  expect_identical(
    augment(as_conditional(res), data = dat),
    augment(res, data = dat)
  )
  expect_error(
    augment(res, effects = "conditional"),
    class = "rlib_error_dots_nonempty"
  )
})

# ---- the argument shape mice's pooling calls the tidier with ----------------
#
# `mice::pool()` reaches the tidier through `summary.mira()`, which calls every
# fit with `tidy(fit, effects = "fixed", parametric = TRUE, exponentiate = FALSE)`.
# Two of those arguments are ones this method has no use for. `parametric`
# distinguishes a parametric coefficient table from a smooth one in the models
# mice was written against, and an ipw result reports one table either way.
# `"fixed"` names the fixed effects of a mixed model, which for a result that
# reports one reading at a time is the reading the result records.
#
# So the method accepts both and reports what it would have reported without
# them: `parametric` is taken and ignored, and `"fixed"` resolves to the
# result's own reading rather than naming a third one. The dots stay closed, so
# every other stray argument is still refused.

test_that("tidy() accepts the argument shape mice's pooling calls it with", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  expect_identical(
    tidy(res, effects = "fixed", parametric = TRUE, exponentiate = FALSE),
    tidy(res)
  )

  # A result recording the conditional reading reports that one, because
  # `"fixed"` asks for the reading the result records rather than for a
  # particular one of the two.
  conditional <- as_conditional(res)
  expect_identical(
    tidy(
      conditional,
      effects = "fixed",
      parametric = TRUE,
      exponentiate = FALSE
    ),
    tidy(conditional)
  )

  # The two readings are genuinely different tables, so the agreement above is
  # with each result's own reading rather than with one table twice.
  expect_false(identical(tidy(conditional), tidy(res)))
})

test_that("tidy() takes parametric on its own and reports without it", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  expect_identical(tidy(res, parametric = TRUE), tidy(res))

  # Whatever it is given, since nothing is read from it.
  expect_identical(tidy(res, parametric = FALSE), tidy(res))
  expect_identical(tidy(res, parametric = NULL), tidy(res))

  # It composes with the arguments the method does read.
  expect_identical(
    tidy(res, conf.int = TRUE, parametric = TRUE),
    tidy(res, conf.int = TRUE)
  )
})

test_that("a stray argument other than parametric is still refused", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  # A regression guard on the dots, which stay closed. Naming one argument the
  # method tolerates does not open them to the next one, and a misspelling of an
  # argument the method does read is still a misspelling.
  expect_error(tidy(res, banana = TRUE), class = "rlib_error_dots_nonempty")
  expect_error(
    tidy(res, parametric = TRUE, banana = TRUE),
    class = "rlib_error_dots_nonempty"
  )
  expect_error(
    tidy(res, parametic = TRUE),
    class = "rlib_error_dots_nonempty"
  )
  expect_error(
    tidy(res, conf.int = TRUE, exponentate = TRUE),
    class = "rlib_error_dots_nonempty"
  )

  # A prefix of `parametric` is refused too, which is what fixes where the
  # argument sits. R partial-matches a name against formals before the dots but
  # never against formals after them, so an argument placed before the dots
  # would answer to every prefix of its name and quietly take a call that meant
  # something else. These pin it after the dots, where the full name is the only
  # name that reaches it.
  expect_error(tidy(res, param = TRUE), class = "rlib_error_dots_nonempty")
  expect_error(tidy(res, parame = TRUE), class = "rlib_error_dots_nonempty")
})

test_that("the tolerance for parametric belongs to tidy() alone", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  # `mice::pool()` passes `parametric` to the tidier and to nothing else: it
  # reads the other two verbs through their own calls, which name no such
  # argument. So the tolerance stays where the need for it is, and the sibling
  # methods keep refusing what they always refused.
  expect_error(
    glance(res, parametric = TRUE),
    class = "rlib_error_dots_nonempty"
  )
  expect_error(
    augment(res, parametric = TRUE),
    class = "rlib_error_dots_nonempty"
  )
})

test_that("accepting fixed does not widen what effects otherwise accepts", {
  skip_on_cran()
  dat <- sim_tidy_binary()
  mods <- fit_tidy_binary_models(dat)
  res <- ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")

  # The two readings answer as they did before, on a result recording either.
  expect_identical(tidy(res, effects = "marginal"), tidy(res))
  expect_identical(
    tidy(res, effects = "conditional"),
    tidy(as_conditional(res))
  )
  expect_identical(tidy(as_conditional(res), effects = "marginal"), tidy(res))

  # `"fixed"` is the only name added. Every other value naming neither reading
  # is still refused by the accessors, under their condition.
  expect_error(
    tidy(res, effects = "both"),
    class = "causalgenerics_invalid_argument_effects"
  )
  expect_error(
    tidy(res, effects = "random"),
    class = "causalgenerics_invalid_argument_effects"
  )
  expect_error(
    tidy(res, effects = "fixe"),
    class = "causalgenerics_invalid_argument_effects"
  )
  expect_error(
    tidy(res, effects = c("fixed", "marginal")),
    class = "causalgenerics_invalid_argument_effects"
  )

  # The accessors themselves keep refusing `"fixed"`: the alias belongs to the
  # tidier, which is what mice calls, rather than to the surface underneath it.
  expect_error(
    coef(res, effects = "fixed"),
    class = "causalgenerics_invalid_argument_effects"
  )
})

# ---- the tidiers of a pooled result -----------------------------------------
#
# `pool_ipw()` combines the results fitted to each of a set of multiply imputed
# datasets into one object of class `ipw_pooled`, which carries its own coercion
# surface. The tidiers of that object stand to it as the tidiers of a single
# result stand to theirs: `tidy()` is the coercion surface read as a tibble, and
# `glance()` describes the pooled fit rather than its estimates.
#
# The pooling has already happened by the time either verb sees the object.
# Neither re-pools, and the arguments they take are the arguments the table is
# reported with: an interval, the level it is reported at, and the scale the
# ratio rows are put on.

# Three results from the same data-generating process with a small shift between
# them, which is what a set of imputations of one dataset looks like to the
# pooling: the same effects, estimated slightly differently. Small and seeded,
# because what is under test is the shape of the pooled table rather than the
# precision of any estimate.
pooled_binary_fit <- function(shift, n = 300, se_method = "mestimation") {
  x1 <- rnorm(n)
  z <- rbinom(n, 1, plogis(0.3 * x1))
  y <- rbinom(n, 1, plogis(-0.4 + 0.9 * z + 0.5 * x1 + shift))
  dat <- data.frame(x1, z, y)
  ps_mod <- glm(z ~ x1, data = dat, family = binomial())
  dat$w <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_mod)
  )
  outcome_mod <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = w
  )
  ipw(ps_mod, outcome_mod, se_method = se_method)
}

fit_pooled_binary <- function(seed = 2024) {
  withr::local_seed(seed)
  pool_ipw(lapply(c(0, 0.05, -0.05), pooled_binary_fit))
}

# The same three results on the standard error path that stacks no system. Their
# outcome models record no corrected covariance, so only one of the two readings
# has anything to pool, which is the case the pooling reports as unavailable.
fit_pooled_linearization <- function(seed = 2026) {
  withr::local_seed(seed)
  pool_ipw(lapply(
    c(0, 0.05, -0.05),
    pooled_binary_fit,
    se_method = "linearization"
  ))
}

pooled_categorical_fit <- function(shift, n = 300) {
  x1 <- rnorm(n)
  eta_b <- -0.2 + 0.5 * x1 + shift
  eta_c <- 0.1 - 0.4 * x1
  den <- 1 + exp(eta_b) + exp(eta_c)
  u <- runif(n)
  a <- factor(
    ifelse(u < 1 / den, "a", ifelse(u < (1 + exp(eta_b)) / den, "b", "c")),
    levels = c("a", "b", "c")
  )
  y <- rbinom(n, 1, plogis(-0.3 + 0.4 * (a == "b") + 0.8 * (a == "c")))
  dat <- data.frame(x1, a, y)
  ps_mod <- nnet::multinom(a ~ x1, data = dat, trace = FALSE)
  dat$w <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(
      predict(ps_mod, type = "probs"),
      dat$a,
      exposure_type = "categorical"
    )
  )
  outcome_mod <- glm(
    y ~ a,
    data = dat,
    family = quasibinomial(),
    weights = w
  )
  ipw(ps_mod, outcome_mod)
}

fit_pooled_categorical <- function(seed = 2025) {
  withr::local_seed(seed)
  pool_ipw(lapply(c(0, 0.05, -0.05), pooled_categorical_fit))
}

# The same contract `expect_tidy_wraps_frame()` asserts of a single result,
# against the pooled coercion surface and the three arguments it shares with the
# tidier. `conf.level` is swept here rather than pinned separately, because a
# pooled frame reports the level the pooling stored rather than a fixed default,
# so passing it through is the only way the two surfaces can be held together at
# a level other than that one.
expect_pooled_tidy_wraps_frame <- function(
  pooled,
  conf.int = FALSE,
  conf.level = NULL,
  exponentiate = FALSE
) {
  expected <- tibble::as_tibble(as.data.frame(
    pooled,
    conf.int = conf.int,
    conf.level = conf.level,
    exponentiate = exponentiate
  ))
  attr(expected, "ipw_vcov") <- NULL

  tidied <- tidy(
    pooled,
    conf.int = conf.int,
    conf.level = conf.level,
    exponentiate = exponentiate
  )
  expect_s3_class(tidied, c("tbl_df", "tbl", "data.frame"), exact = TRUE)
  expect_identical(tidied, expected)
  expect_null(attr(tidied, "ipw_vcov", exact = TRUE))

  invisible(tidied)
}

test_that("tidy() reports a pooled binary result as a tibble", {
  skip_on_cran()
  pooled <- fit_pooled_binary()

  # The attribute is on the frame to be dropped in the first place, which is
  # what makes its absence from the tibble a fact about the tidier.
  expect_false(is.null(
    attr(as.data.frame(pooled), "ipw_vcov", exact = TRUE)
  ))

  expect_pooled_tidy_wraps_frame(pooled)
  expect_pooled_tidy_wraps_frame(pooled, conf.int = TRUE)
  expect_pooled_tidy_wraps_frame(pooled, conf.int = TRUE, conf.level = 0.8)
  expect_pooled_tidy_wraps_frame(pooled, conf.int = TRUE, exponentiate = TRUE)
  expect_pooled_tidy_wraps_frame(
    pooled,
    conf.int = TRUE,
    conf.level = 0.8,
    exponentiate = TRUE
  )
  expect_pooled_tidy_wraps_frame(pooled, exponentiate = TRUE)
})

test_that("tidy() reports a pooled interval at the level the pooling stored", {
  skip_on_cran()
  withr::local_seed(2024)

  # Pooled at a level other than 0.95 on purpose. The default `conf.level` of
  # this method is `NULL`, which reports the level the pooled result stored
  # rather than one of the tidier's own, and a fixture pooled at the usual level
  # cannot tell the two apart.
  pooled <- pool_ipw(
    lapply(c(0, 0.05, -0.05), pooled_binary_fit),
    conf_level = 0.8
  )
  expect_identical(unique(pooled$estimates$conf.level), 0.8)

  tidied <- tidy(pooled, conf.int = TRUE)

  # The 80% bounds, rebuilt here from the pooled estimate and its standard error
  # referred to t on the pooled degrees of freedom, which is the interval the
  # pooling itself builds.
  estimates <- pooled$estimates
  half <- qt(0.9, estimates$df) * estimates$std.err
  expect_equal(tidied$conf.low, estimates$estimate - half, tolerance = 1e-10)
  expect_equal(tidied$conf.high, estimates$estimate + half, tolerance = 1e-10)

  # The same bounds the pooled frame reports under its own default, the two
  # surfaces reading one stored level rather than each carrying a default.
  frame <- as.data.frame(pooled, conf.int = TRUE)
  expect_identical(tidied$conf.low, frame$conf.low)
  expect_identical(tidied$conf.high, frame$conf.high)

  # A level named for the call is the other reading, so the default is the
  # stored one rather than 0.95 arrived at by another route.
  at_95 <- tidy(pooled, conf.int = TRUE, conf.level = 0.95)
  expect_true(all(at_95$conf.low < tidied$conf.low))
  expect_true(all(at_95$conf.high > tidied$conf.high))
})

test_that("tidy() reports a pooled categorical result as a tibble", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  pooled <- fit_pooled_categorical()

  expect_pooled_tidy_wraps_frame(pooled)
  expect_pooled_tidy_wraps_frame(pooled, conf.int = TRUE)
  expect_pooled_tidy_wraps_frame(pooled, conf.int = TRUE, exponentiate = TRUE)

  # The column naming the contrast a row reports travels into the tibble beside
  # the term it qualifies, which is where the pooled frame puts it.
  tidied <- tidy(pooled)
  expect_identical(names(tidied)[seq(1, 2)], c("term", "contrast"))
  expect_identical(
    tidied$contrast,
    c(c("a", "b", "c"), rep(c("b vs a", "c vs a"), each = 3))
  )
})

test_that("the tidied pooled table carries no covariance under any arguments", {
  skip_on_cran()
  pooled <- fit_pooled_binary()

  # Swept rather than left to the cases above, because the attribute is dropped
  # by the tidier on every path rather than by whichever argument happened to
  # have been passed. The frame carries it on some of these and not others.
  grid <- expand.grid(
    conf.int = c(FALSE, TRUE),
    exponentiate = c(FALSE, TRUE)
  )
  for (i in seq_len(nrow(grid))) {
    tidied <- tidy(
      pooled,
      conf.int = grid$conf.int[[i]],
      exponentiate = grid$exponentiate[[i]]
    )
    expect_null(attr(tidied, "ipw_vcov", exact = TRUE))
  }
})

test_that("glance() describes a pooled fit in one row", {
  skip_on_cran()
  pooled <- fit_pooled_binary()

  glanced <- glance(pooled)
  expect_s3_class(glanced, c("tbl_df", "tbl", "data.frame"), exact = TRUE)
  expect_identical(nrow(glanced), 1L)
  expect_named(glanced, c("estimand", "nobs", "m", "dfcom"))

  # The row describes the pooled fit rather than its estimates: what was
  # targeted, how many observations the smallest of the pooled results was
  # estimated from, how many results were pooled, and the complete-data degrees
  # of freedom the adjustment used. Read off the object rather than restated, so
  # the row and the object it describes cannot disagree.
  expect_identical(glanced$estimand, pooled$estimand)
  expect_identical(glanced$nobs, pooled$nobs)
  expect_identical(glanced$m, pooled$m)
  expect_identical(glanced$dfcom, pooled$dfcom)

  # The count comes from the accessor rather than from the field beneath it, so
  # the number this row reports and the number `nobs()` reports are the same
  # number rather than two readings that agree by construction.
  expect_identical(glanced$nobs, stats::nobs(pooled))

  # The types are part of the contract: a count is an integer and the
  # complete-data degrees of freedom are a double, which the Barnard-Rubin
  # adjustment can return a fractional value for.
  expect_type(glanced$estimand, "character")
  expect_type(glanced$nobs, "integer")
  expect_type(glanced$m, "integer")
  expect_type(glanced$dfcom, "double")
})

test_that("glance() describes a pooled fit in one row whatever it reports", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  pooled <- fit_pooled_categorical()

  # Nine effects, one mean per level and three measures for each of two
  # contrasts, and still one row: the row describes the fit rather than its
  # estimates, so it does not grow with them.
  expect_identical(nrow(tidy(pooled)), 9L)
  expect_identical(nrow(glance(pooled)), 1L)
  expect_named(glance(pooled), c("estimand", "nobs", "m", "dfcom"))
  expect_identical(glance(pooled)$m, 3L)
})

test_that("tidy() reports the conditional reading of a categorical pool", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  pooled <- fit_pooled_categorical()

  # The conditional reading pools the outcome models' coefficients, so a
  # categorical pool reports one row per exposure-level coefficient rather than
  # the nine rows the marginal reading reports, and no contrast column: a
  # coefficient is not a contrast of exposure levels.
  tidied <- tidy(pooled, effects = "conditional")
  expect_identical(tidied$term, c("(Intercept)", "ab", "ac"))
  expect_identical(nrow(tidied), 3L)
  expect_false("contrast" %in% names(tidied))

  # `effects` names the other reading for one call, so it reports what flipping
  # the whole object reports.
  expect_identical(tidied, tidy(as_conditional(pooled)))
})

test_that("the tidiers report a pooled conditional result", {
  skip_on_cran()
  withr::local_seed(2024)
  fits <- lapply(c(0, 0.05, -0.05), pooled_binary_fit)
  pooled <- pool_ipw(fits, effects = "conditional")

  # The pooled coercion surface read as a tibble, exactly as in the marginal
  # reading: the reading the pooling was asked for is settled before either
  # surface sees it.
  expect_pooled_tidy_wraps_frame(pooled)
  expect_pooled_tidy_wraps_frame(pooled, conf.int = TRUE)

  # The conditional reading pools the outcome models' coefficients, so a term is
  # a coefficient's name and there is no contrast column, a coefficient not
  # being a contrast of exposure levels.
  tidied <- tidy(pooled, conf.int = TRUE)
  expect_identical(tidied$term, c("(Intercept)", "z"))
  expect_named(
    tidied,
    c(
      "term",
      "estimate",
      "std.error",
      "statistic",
      "df",
      "p.value",
      "conf.low",
      "conf.high"
    )
  )

  # `glance()` describes the pooled fit rather than its estimates, so the
  # reading those estimates are in leaves the row it returns alone.
  expect_identical(glance(pooled), glance(pool_ipw(fits)))
})

test_that("the pooled tidier reports its refusals against tidy() too", {
  skip_on_cran()
  pooled <- fit_pooled_binary()

  expect_identical(
    condition_call_name(tidy(pooled, conf.int = TRUE, conf.level = 2)),
    "tidy"
  )
  expect_identical(
    condition_call_name(tidy(pooled, exponentiate = "yes")),
    "tidy"
  )
})

test_that("tidy() rejects an argument that lands in the pooled dots", {
  skip_on_cran()
  pooled <- fit_pooled_binary()

  # The dots exist to match the generic. A misspelled argument absorbed there
  # would otherwise return the stored interval as though it had been asked for.
  expect_error(
    tidy(pooled, bogus = 1),
    class = "rlib_error_dots_nonempty"
  )
})

test_that("glance() rejects an argument that lands in the pooled dots", {
  skip_on_cran()
  pooled <- fit_pooled_binary()

  # The dots exist to match the generic and carry nothing. An argument absorbed
  # there would otherwise be silently ignored.
  expect_error(
    glance(pooled, bogus = 1),
    class = "rlib_error_dots_nonempty"
  )

  # `effects` is the argument a reader expects the pooled tidier family to
  # take, since `tidy()` takes it, so the refusal of that name in particular is
  # worth naming. `glance()` describes the pooled fit rather than its
  # estimates, which the reading leaves alone.
  expect_error(
    glance(pooled, effects = "conditional"),
    class = "rlib_error_dots_nonempty"
  )
})

# ---- the reading a pooled result is reported in ------------------------------
#
# `pool_ipw()` pools both readings of the results it is given, records one of
# them, and keeps the other in the `alternate` field. So which reading a pooled
# result reports is settled after the pooling rather than by it:
# `as_marginal()` and `as_conditional()` flip the whole object, and `effects`
# names the other reading for one call. `tidy()` passes that argument to the
# pooled coercion surface, where the flip happens, so the two routes report one
# table rather than two assemblies of it.
#
# A reading the pooling could not produce is recorded as unavailable together
# with the reason rather than left out, and asking for it reports that absence
# rather than returning the reading that was pooled under the other one's name.

test_that("tidy() reports the pooled reading the call names", {
  skip_on_cran()
  pooled <- fit_pooled_binary()

  # The whole-object flip and the per-call argument are two routes to one table,
  # which is what makes `effects` a way of reading a pooled result rather than a
  # second pooling of it.
  expect_identical(
    tidy(pooled, effects = "conditional"),
    tidy(as_conditional(pooled))
  )

  # The conditional reading pools the outcome models' coefficients, so a term is
  # a coefficient's name rather than an effect measure, and there is no contrast
  # column, a coefficient not being a contrast of exposure levels.
  tidied <- tidy(pooled, effects = "conditional")
  expect_identical(tidied$term, c("(Intercept)", "z"))
  expect_identical(tidied$term, pooled$alternate$estimates$effect)
  expect_named(
    tidied,
    c("term", "estimate", "std.error", "statistic", "df", "p.value")
  )
})

test_that("tidy() defaults to the reading a marginal pool recorded", {
  skip_on_cran()
  pooled <- fit_pooled_binary()

  # `NULL` is the reading the pooled result records rather than a reading of the
  # tidier's own, and naming that reading is the same request. The three are
  # pinned pairwise, so a default reaching the recorded reading by a different
  # route than the named one would show up here.
  expect_identical(pooled$effects, "marginal")
  expect_identical(tidy(pooled, effects = "marginal"), tidy(pooled))
  expect_identical(tidy(pooled, effects = NULL), tidy(pooled))
  expect_identical(
    tidy(pooled, effects = NULL),
    tidy(pooled, effects = "marginal")
  )

  # The other reading is a genuinely different table, so the agreement above is
  # with one reading rather than with a table that does not move.
  expect_false(identical(tidy(pooled, effects = "conditional"), tidy(pooled)))
})

test_that("tidy() reports the marginal reading of a conditional pool", {
  skip_on_cran()
  withr::local_seed(2024)
  fits <- lapply(c(0, 0.05, -0.05), pooled_binary_fit)
  pooled <- pool_ipw(fits, effects = "conditional")

  expect_identical(pooled$effects, "conditional")
  expect_identical(
    tidy(pooled, effects = "marginal"),
    tidy(as_marginal(pooled))
  )

  # The direction the argument reads in is not the direction the pooling was
  # asked for: the marginal reading of a pool built in the other one is the
  # table pooling the same results marginally returns.
  expect_identical(tidy(pooled, effects = "marginal"), tidy(pool_ipw(fits)))
  expect_identical(
    tidy(pooled, effects = "marginal")$term,
    c("mean", "mean", "rd", "log(rr)", "log(or)")
  )
})

test_that("tidy() has no conditional reading of a linearization pool", {
  skip_on_cran()
  pooled <- fit_pooled_linearization()

  # Linearization stacks no system, so the outcome models record no corrected
  # covariance and the conditional reading has nothing to pool. The pooling
  # keeps the reason rather than the estimates, which is what the two-field
  # `alternate` says.
  expect_identical(names(pooled$alternate), c("effects", "reason"))
  expect_error(
    tidy(pooled, effects = "conditional"),
    class = "causalgenerics_pool_missing_surface_conditional"
  )
  expect_error(
    tidy(pooled, effects = "conditional"),
    class = "causalgenerics_pool_missing_surface"
  )

  # Reported whether or not the call asked for bounds, a tidied row being its
  # estimate and its inference together.
  expect_error(
    tidy(pooled, conf.int = TRUE, effects = "conditional"),
    class = "causalgenerics_pool_missing_surface"
  )

  # The reading the pooling did produce is untouched by the absence of the
  # other, whether it is the recorded reading or the one the call names.
  expect_pooled_tidy_wraps_frame(pooled)
  expect_identical(tidy(pooled, effects = "marginal"), tidy(pooled))
})

test_that("tidy() refuses an effects value naming neither pooled reading", {
  skip_on_cran()
  pooled <- fit_pooled_binary()

  # `tidy.ipw()` takes `"fixed"` because `mice::pool()` reaches an analysis
  # through the tidier and calls it with that value. It tidies the fits of the
  # individual imputations, and nothing in mice tidies a pooled result, so the
  # tolerance belongs to the method mice calls rather than to this one.
  expect_error(
    tidy(pooled, effects = "fixed"),
    class = "causalgenerics_invalid_argument_effects"
  )

  # The rest of what names neither reading is refused under the same condition,
  # so the value above is refused for naming no reading rather than for being
  # one particular name.
  expect_error(
    tidy(pooled, effects = "banana"),
    class = "causalgenerics_invalid_argument_effects"
  )
  expect_error(
    tidy(pooled, effects = c("marginal", "conditional")),
    class = "causalgenerics_invalid_argument_effects"
  )
  expect_error(
    tidy(pooled, conf.int = TRUE, effects = NA_character_),
    class = "causalgenerics_invalid_argument_effects"
  )
})

test_that("the pooled reading composes with the interval and the scale", {
  skip_on_cran()
  pooled <- fit_pooled_binary()

  # The reading is one of the things a call says about how the stored table is
  # reported, beside whether bounds come with it and what scale the estimates
  # are on, so the three are read together rather than one settling the table.
  expect_identical(
    tidy(pooled, effects = "conditional", conf.int = TRUE),
    tidy(as_conditional(pooled), conf.int = TRUE)
  )
  expect_identical(
    tidy(pooled, effects = "conditional", conf.int = TRUE, exponentiate = TRUE),
    tidy(as_conditional(pooled), conf.int = TRUE, exponentiate = TRUE)
  )

  # Both arguments took effect: the bounds are there, and the estimates are the
  # exponentials of the ones the same reading reports without the argument. The
  # outcome model's link settles the scale for every row of a conditional
  # reading at once, so no row is left behind and no term is relabeled.
  plain <- tidy(pooled, effects = "conditional")
  tidied <- tidy(
    pooled,
    effects = "conditional",
    conf.int = TRUE,
    exponentiate = TRUE
  )
  expect_true(all(c("conf.low", "conf.high") %in% names(tidied)))
  expect_equal(tidied$estimate, exp(plain$estimate))
  expect_identical(tidied$term, plain$term)
})
