skip_on_cran()

# Designs the fits could not separate, and solutions the solver could not pin
# down
#
# `ipw()` multiplies each fitted coefficient vector against its own design
# positionally, so a design whose columns are linearly dependent has no
# coefficient for the columns the fit dropped. `glm()` and `lm()` record that as
# an `NA` coefficient rather than as an error, and the `NA` travels: into the
# propensity scores the M-estimator rebuilds, into the seeded starting values,
# and into the stacked estimating functions. Both models are checked so the
# report names the model and the columns rather than arriving as a missing value
# in a condition, or in the M-estimator's own vocabulary.
#
# Separately, a fit whose estimating equations have no unique root can still
# return numbers. The solver says so; these tests pin that the report the user
# reads is in `ipw()`'s terms and names the effects whose standard errors are
# not meaningful.

rank_data <- function(seed = 2024, n = 400) {
  withr::local_seed(seed)
  x1 <- rnorm(n)
  x2 <- rbinom(n, 1, 0.4)
  z <- rbinom(n, 1, plogis(0.3 * x1 - 0.6 * x2))
  y <- rbinom(n, 1, plogis(-0.4 + 1.1 * z + 0.5 * x1 - 0.3 * x2))
  yc <- 1.5 + 0.8 * z + 0.6 * x1 - 0.4 * x2 + rnorm(n)
  dat <- data.frame(x1, x2, z, y, yc)
  # an exact copy and a copy perturbed far below the fits' pivot tolerance; both
  # leave the design rank deficient and the copy without a coefficient
  dat$x1_copy <- dat$x1
  dat$x1_near <- dat$x1 + 1e-12 * rnorm(n)
  dat
}

rank_weights <- function(ps_mod) {
  withr::with_options(list(propensity.quiet = TRUE), wt_ate(ps_mod))
}

# Default IRLS control throughout: several of these outcome models are
# deliberately rank deficient, and a tightened tolerance leaves the fit unable
# to reach it and warning about that at fitting time, which is not the condition
# under test.
#
# The weights are carried in as a column of the data rather than passed straight
# through. `glm()` resolves a `weights` symbol in `data` first and then in the
# formula's environment, never in this frame, so a bare `weights = wts` here
# reaches the caller's own frame and works only for as long as every caller
# names its variable `wts`. One that named it anything else would silently be
# fit on whatever that name found instead.
rank_outcome <- function(formula, data, wts) {
  data[["rank_wts"]] <- wts
  glm(formula, data = data, family = quasibinomial(), weights = rank_wts)
}

rank_msg <- function(cnd) {
  gsub("[[:space:]]+", " ", conditionMessage(cnd))
}

# ---- a propensity score design the fit could not separate -------------------
#
# The dropped coefficient reached the rebuilt propensity scores as an `NA`,
# which reached the count of saturated scores, which reached an `if`: the call
# stopped with base R's "missing value where TRUE/FALSE needed" and named
# neither model.

test_that("ipw() rejects a propensity score model with an unseparable design", {
  dat <- rank_data()
  ps_mod <- glm(z ~ x1 + x1_near + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  out <- rank_outcome(y ~ z + x1, dat, wts)

  err <- expect_error(
    ipw(ps_mod, out, se_method = "mestimation"),
    class = "propensity_ipw_rank_error"
  )
  msg <- rank_msg(err)
  expect_match(msg, "wt_mod", fixed = TRUE)
  expect_match(msg, "x1_near", fixed = TRUE)
  expect_false(grepl("missing value where TRUE/FALSE", msg, fixed = TRUE))
})

test_that("ipw() rejects an exactly duplicated propensity score column", {
  dat <- rank_data()
  ps_mod <- glm(z ~ x1 + x1_copy + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  out <- rank_outcome(y ~ z + x1, dat, wts)

  err <- expect_error(
    ipw(ps_mod, out, se_method = "mestimation"),
    class = "propensity_ipw_rank_error"
  )
  expect_match(rank_msg(err), "x1_copy", fixed = TRUE)
})

test_that("the linearization path rejects the same propensity score model", {
  # The guard sits in the shared design extraction, so both standard error
  # methods reach it. This route failed inside LAPACK as an exactly singular
  # system.
  dat <- rank_data()
  ps_mod <- glm(z ~ x1 + x1_copy + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  out <- rank_outcome(y ~ z, dat, wts)

  err <- expect_error(
    ipw(ps_mod, out, se_method = "linearization"),
    class = "propensity_ipw_rank_error"
  )
  msg <- rank_msg(err)
  expect_match(msg, "wt_mod", fixed = TRUE)
  expect_false(grepl("dgesv", msg, fixed = TRUE))
})

test_that("ipw() rejects an unseparable continuous propensity score design", {
  # An lm propensity model drops a dependent column the same way, and the report
  # is the same one. This reached the weight-consistency preflight, which
  # reported a disagreement about the estimand and the focal level.
  dat <- rank_data()
  withr::local_seed(11)
  dat$a <- 0.5 + 0.8 * dat$x1 + rnorm(nrow(dat))
  ps_mod <- lm(a ~ x1 + x1_copy, data = dat)
  wts <- wt_ate(
    fitted(ps_mod),
    dat$a,
    exposure_type = "continuous",
    stabilize = TRUE
  )
  out <- lm(yc ~ a, data = dat, weights = wts)

  err <- expect_error(
    ipw(ps_mod, out, se_method = "mestimation"),
    class = "propensity_ipw_rank_error"
  )
  msg <- rank_msg(err)
  expect_match(msg, "x1_copy", fixed = TRUE)
  expect_false(grepl("weights recomputed", msg, fixed = TRUE))
})

# ---- an outcome design the fit could not separate ---------------------------
#
# These passed every propensity-side guard and stopped inside the M-estimator,
# which reported that `stacked_equations` returned non-finite values at `init`.
# Neither name appears in anything the user wrote.

test_that("ipw() rejects an outcome model with an exactly duplicated column", {
  dat <- rank_data()
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  out <- rank_outcome(y ~ z + x1 + x1_copy, dat, wts)

  err <- expect_error(
    ipw(ps_mod, out, se_method = "mestimation"),
    class = "propensity_ipw_rank_error"
  )
  msg <- rank_msg(err)
  expect_match(msg, "outcome_mod", fixed = TRUE)
  expect_match(msg, "x1_copy", fixed = TRUE)
  expect_false(grepl("stacked_equations", msg, fixed = TRUE))
  expect_false(grepl("init", msg, fixed = TRUE))
})

test_that("ipw() rejects a near-collinear outcome design", {
  dat <- rank_data()
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  out <- rank_outcome(y ~ z + x1 + x1_near, dat, wts)

  err <- expect_error(
    ipw(ps_mod, out, se_method = "mestimation"),
    class = "propensity_ipw_rank_error"
  )
  expect_match(rank_msg(err), "x1_near", fixed = TRUE)
})

test_that("ipw() rejects an unseparable gaussian outcome design", {
  dat <- rank_data()
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  out <- lm(yc ~ z + x1 + x1_copy, data = dat, weights = wts)

  err <- expect_error(
    ipw(ps_mod, out, se_method = "mestimation"),
    class = "propensity_ipw_rank_error"
  )
  expect_match(rank_msg(err), "outcome_mod", fixed = TRUE)
})

test_that("ipw() rejects an unseparable outcome design for a categorical exposure", {
  skip_if_not_installed("nnet")
  dat <- rank_data()
  dat$g <- factor(
    ifelse(dat$x1 < -0.5, "a", ifelse(dat$x1 < 0.5, "b", "c")),
    levels = c("a", "b", "c")
  )
  ps_mod <- nnet::multinom(g ~ x2, data = dat, trace = FALSE)
  ps <- unname(predict(ps_mod, type = "probs"))
  colnames(ps) <- levels(dat$g)
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps, dat$g, exposure_type = "categorical")
  )
  out <- rank_outcome(y ~ g + x1 + x1_copy, dat, wts)

  err <- expect_error(
    ipw(ps_mod, out, se_method = "mestimation"),
    class = "propensity_ipw_rank_error"
  )
  expect_match(rank_msg(err), "x1_copy", fixed = TRUE)
})

test_that("the rank-deficient design errors read in the user's terms", {
  dat <- rank_data()
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  out <- rank_outcome(y ~ z + x1 + x1_copy, dat, wts)

  expect_snapshot(error = TRUE, ipw(ps_mod, out, se_method = "mestimation"))
})

test_that("the propensity rank error reads in the user's terms", {
  dat <- rank_data()
  ps_mod <- glm(z ~ x1 + x1_copy + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  out <- rank_outcome(y ~ z + x1, dat, wts)

  expect_snapshot(error = TRUE, ipw(ps_mod, out, se_method = "mestimation"))
})

# ---- fits the guards must leave alone ---------------------------------------

test_that("a correlated but separable design is still accepted", {
  # Correlation is not rank deficiency. A copy perturbed far enough for the
  # fits to keep a coefficient for it is a legitimate, if poorly conditioned,
  # model and must still run.
  dat <- rank_data()
  withr::local_seed(13)
  dat$x1_loose <- dat$x1 + 0.01 * rnorm(nrow(dat))
  ps_mod <- glm(z ~ x1 + x1_loose + x2, data = dat, family = binomial())
  expect_false(anyNA(coef(ps_mod)))
  wts <- rank_weights(ps_mod)
  out <- rank_outcome(y ~ z + x1 + x1_loose, dat, wts)
  expect_false(anyNA(coef(out)))

  res <- expect_no_warning(ipw(ps_mod, out, se_method = "mestimation"))
  expect_true(all(is.finite(res$estimates$std.err)))
})

test_that("a categorical propensity model keeps a duplicated column", {
  skip_if_not_installed("nnet")
  # The rank guard reads the `NA` a fit records for a column it dropped, and
  # `nnet::multinom()` records none: it optimizes rather than pivots and returns
  # a finite coefficient for a dependent column. Its design and its coefficient
  # matrix still agree, which is what the guard is about, so the fit runs and
  # gives the estimates the deduplicated fit gives. What is left of the
  # dependence is reported by the solver.
  dat <- rank_data()
  dat$x2_copy <- dat$x2
  dat$g <- factor(
    ifelse(dat$x1 < -0.5, "a", ifelse(dat$x1 < 0.5, "b", "c")),
    levels = c("a", "b", "c")
  )
  ps_dup <- nnet::multinom(g ~ x2 + x2_copy, data = dat, trace = FALSE)
  ps_plain <- nnet::multinom(g ~ x2, data = dat, trace = FALSE)
  expect_false(anyNA(coef(ps_dup)))

  cat_outcome <- function(mod) {
    ps <- unname(predict(mod, type = "probs"))
    colnames(ps) <- levels(dat$g)
    wts <- withr::with_options(
      list(propensity.quiet = TRUE),
      wt_ate(ps, dat$g, exposure_type = "categorical")
    )
    glm(y ~ g + x1, data = dat, family = quasibinomial(), weights = wts)
  }
  out_dup <- cat_outcome(ps_dup)
  out_plain <- cat_outcome(ps_plain)

  raised <- new.env(parent = emptyenv())
  raised$classes <- character()
  res <- withCallingHandlers(
    ipw(ps_dup, out_dup, se_method = "mestimation"),
    warning = function(w) {
      raised$classes <- c(raised$classes, class(w)[[1]])
      invokeRestart("muffleWarning")
    }
  )
  ref <- expect_no_warning(
    ipw(ps_plain, out_plain, se_method = "mestimation")
  )

  expect_setequal(raised$classes, "propensity_ipw_solver_warning")
  expect_equal(res$estimates$estimate, ref$estimates$estimate, tolerance = 1e-6)
})

# ---- a solution the estimating equations do not pin down --------------------
#
# A binomial outcome with no events in one exposure arm has no finite fit within
# that arm. The M-estimator still returns numbers, and the standard errors it
# reports for them are many orders of magnitude below the estimates they
# accompany. The only signal was the solver's own warning about rank deficiency
# in the estimating equations, which names neither the effects nor `ipw()`.

zero_event_fit <- function() {
  dat <- rank_data()
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  dat$y0 <- dat$y
  dat$y0[dat$z == 0] <- 0L
  out <- glm(
    y0 ~ z + x1,
    data = dat,
    family = quasibinomial(),
    weights = wts
  )
  list(ps_mod = ps_mod, out = out)
}

test_that("ipw() warns in its own terms when the equations have no unique root", {
  skip_if_not_installed("MASS")
  mods <- zero_event_fit()

  expect_warning(
    ipw(mods$ps_mod, mods$out, se_method = "mestimation"),
    class = "propensity_ipw_solver_warning"
  )
})

test_that("the unsolved-equations warning names the effects it applies to", {
  skip_if_not_installed("MASS")
  mods <- zero_event_fit()

  raised <- new.env(parent = emptyenv())
  raised$cnd <- NULL
  withCallingHandlers(
    ipw(mods$ps_mod, mods$out, se_method = "mestimation"),
    propensity_ipw_solver_warning = function(w) {
      raised$cnd <- w
      invokeRestart("muffleWarning")
    }
  )

  msg <- rank_msg(raised$cnd)
  expect_match(msg, "rd", fixed = TRUE)
  expect_match(msg, "log(rr)", fixed = TRUE)
  expect_match(msg, "log(or)", fixed = TRUE)
  expect_match(msg, "not meaningful", fixed = TRUE)
})

test_that("the unsolved-equations warning replaces the solver's own", {
  skip_if_not_installed("MASS")
  mods <- zero_event_fit()

  raised <- new.env(parent = emptyenv())
  raised$classes <- character()
  withCallingHandlers(
    ipw(mods$ps_mod, mods$out, se_method = "mestimation"),
    warning = function(w) {
      raised$classes <- c(raised$classes, class(w)[[1]])
      invokeRestart("muffleWarning")
    }
  )

  expect_setequal(raised$classes, "propensity_ipw_solver_warning")
})

test_that("the unsolved-equations warning is raised once per fit", {
  skip_if_not_installed("MASS")
  mods <- zero_event_fit()

  raised <- new.env(parent = emptyenv())
  raised$n_warnings <- 0L
  withCallingHandlers(
    ipw(mods$ps_mod, mods$out, se_method = "mestimation"),
    propensity_ipw_solver_warning = function(w) {
      raised$n_warnings <- raised$n_warnings + 1L
      invokeRestart("muffleWarning")
    }
  )

  expect_identical(raised$n_warnings, 1L)
})

test_that("the unsolved-equations warning leaves the estimates in the output", {
  skip_if_not_installed("MASS")
  mods <- zero_event_fit()

  res <- suppressWarnings(
    ipw(mods$ps_mod, mods$out, se_method = "mestimation")
  )

  expect_s3_class(res, "ipw")
  expect_identical(nrow(res$estimates), 5L)
  expect_true(all(is.finite(res$estimates$estimate)))
})

test_that("the unsolved-equations warning reads in the user's terms", {
  skip_if_not_installed("MASS")
  mods <- zero_event_fit()

  # The row labels name the effect measure and the contrast together, so the
  # table needs more than the 80 columns testthat pins or it wraps.
  withr::local_options(width = 120)

  # The collapsed standard errors and the statistics built from them are masked;
  # see `mask_degenerate_magnitudes()`.
  expect_snapshot(
    ipw(mods$ps_mod, mods$out, se_method = "mestimation"),
    transform = mask_degenerate_magnitudes
  )
})

# ---- a solve that produced no variance at all -------------------------------
#
# The solver can also return estimates the sandwich cannot be built around. When
# the derivatives of the stacked equations come back non-finite there is no
# bread to invert, and deli says so twice in its own vocabulary: a warning about
# a bread matrix holding NA values as it abandons the variance, and, when the
# standard errors are read, an error about a fit that has no variance to compute
# inference from. Neither names anything the user wrote, and the second discards
# the estimates on the way past. These pin the single report that stands in for
# both, and the structure it names when the fit carries one.

# An ill-conditioned design the fits still separate: the perturbation sits an
# order of magnitude above the tolerance the fits pivot at, so every coefficient
# is finite and the rank guard passes it, and the derivatives come back
# non-finite all the same. Nothing in this fit is degenerate in a way that can
# be named.
ill_conditioned_fit <- function() {
  dat <- rank_data()
  dat$x1_dup <- withr::with_seed(3, dat$x1 + 1e-10 * rnorm(nrow(dat)))
  ps_mod <- glm(z ~ x1 + x1_dup + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  out <- rank_outcome(y ~ z + x1, dat, wts)
  list(ps_mod = ps_mod, out = out)
}

# A binomial outcome that is an event for every exposed observation.
all_event_fit <- function() {
  dat <- rank_data()
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  dat$y1 <- dat$y
  dat$y1[dat$z == 1] <- 1L
  out <- rank_outcome(y1 ~ z + x1, dat, wts)
  list(ps_mod = ps_mod, out = out)
}

# The same shape for a categorical exposure: no events in one level.
no_event_level_fit <- function() {
  dat <- rank_data()
  dat$g <- factor(
    ifelse(dat$x1 < -0.5, "a", ifelse(dat$x1 < 0.5, "b", "c")),
    levels = c("a", "b", "c")
  )
  ps_mod <- nnet::multinom(g ~ x2, data = dat, trace = FALSE)
  ps <- unname(predict(ps_mod, type = "probs"))
  colnames(ps) <- levels(dat$g)
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps, dat$g, exposure_type = "categorical")
  )
  dat$y0 <- dat$y
  dat$y0[dat$g == "c"] <- 0L
  out <- rank_outcome(y0 ~ g + x1, dat, wts)
  list(ps_mod = ps_mod, out = out)
}

test_that("ipw() reports a fit whose variance could not be built", {
  mods <- ill_conditioned_fit()
  expect_false(anyNA(coef(mods$ps_mod)))

  err <- expect_error(
    ipw(mods$ps_mod, mods$out, se_method = "mestimation"),
    class = "propensity_ipw_variance_error"
  )
  msg <- rank_msg(err)
  expect_match(msg, "no finite derivative", fixed = TRUE)
  expect_false(grepl("bread", msg, fixed = TRUE))
})

test_that("the no-variance report replaces the ones deli makes", {
  mods <- ill_conditioned_fit()
  expect_false(anyNA(coef(mods$ps_mod)))

  raised <- new.env(parent = emptyenv())
  raised$classes <- character()
  withCallingHandlers(
    tryCatch(
      ipw(mods$ps_mod, mods$out, se_method = "mestimation"),
      error = function(e) NULL
    ),
    warning = function(w) {
      raised$classes <- c(raised$classes, class(w)[[1]])
      invokeRestart("muffleWarning")
    }
  )

  expect_length(raised$classes, 0L)
})

test_that("the no-variance error names an exposure arm whose outcome never varies", {
  mods <- all_event_fit()

  err <- suppressWarnings(expect_error(
    ipw(mods$ps_mod, mods$out, se_method = "mestimation"),
    class = "propensity_ipw_variance_error"
  ))
  msg <- rank_msg(err)
  expect_match(msg, "exposed group", fixed = TRUE)
  expect_match(msg, "nothing but events", fixed = TRUE)
})

test_that("the no-variance error names an exposure level whose outcome never varies", {
  skip_if_not_installed("nnet")
  mods <- no_event_level_fit()

  # The level with no events also drives its marginal mean to the boundary,
  # which the contrast reporter reports in its own right.
  err <- suppressWarnings(expect_error(
    ipw(mods$ps_mod, mods$out, se_method = "mestimation"),
    class = "propensity_ipw_variance_error"
  ))
  msg <- rank_msg(err)
  expect_match(msg, "the c level", fixed = TRUE)
  expect_match(msg, "no events", fixed = TRUE)
})

test_that("the no-variance error reads in the user's terms", {
  skip_if_not_installed("nnet")
  mods <- no_event_level_fit()

  expect_snapshot(
    error = TRUE,
    ipw(mods$ps_mod, mods$out, se_method = "mestimation")
  )
})

test_that("the undiagnosable no-variance error reads in the user's terms", {
  mods <- ill_conditioned_fit()
  expect_false(anyNA(coef(mods$ps_mod)))

  expect_snapshot(
    error = TRUE,
    ipw(mods$ps_mod, mods$out, se_method = "mestimation")
  )
})

# ---- healthy fits stay quiet ------------------------------------------------

test_that("a healthy binary fit raises no solver warning", {
  dat <- rank_data()
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  out <- rank_outcome(y ~ z + x1, dat, wts)

  expect_no_warning(ipw(ps_mod, out, se_method = "mestimation"))
})

test_that("a healthy gaussian outcome fit raises no solver warning", {
  dat <- rank_data()
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  out <- lm(yc ~ z + x1, data = dat, weights = wts)

  expect_no_warning(ipw(ps_mod, out, se_method = "mestimation"))
})

test_that("a healthy binary fit raises no solver warning under linearization", {
  dat <- rank_data()
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  out <- rank_outcome(y ~ z, dat, wts)

  expect_no_warning(ipw(ps_mod, out, se_method = "linearization"))
})

test_that("a healthy categorical fit raises no solver warning", {
  skip_if_not_installed("nnet")
  dat <- rank_data()
  dat$g <- factor(
    ifelse(dat$x1 < -0.5, "a", ifelse(dat$x1 < 0.5, "b", "c")),
    levels = c("a", "b", "c")
  )
  ps_mod <- nnet::multinom(g ~ x2, data = dat, trace = FALSE)
  ps <- unname(predict(ps_mod, type = "probs"))
  colnames(ps) <- levels(dat$g)
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps, dat$g, exposure_type = "categorical")
  )
  out <- rank_outcome(y ~ g + x1, dat, wts)

  expect_no_warning(ipw(ps_mod, out, se_method = "mestimation"))
})

test_that("a healthy continuous fit raises no solver warning", {
  dat <- rank_data()
  withr::local_seed(12)
  dat$a <- 0.5 + 0.8 * dat$x1 - 0.4 * dat$x2 + rnorm(nrow(dat))
  ps_mod <- lm(a ~ x1 + x2, data = dat)
  wts <- wt_ate(
    fitted(ps_mod),
    dat$a,
    exposure_type = "continuous",
    stabilize = TRUE
  )
  out <- lm(yc ~ a, data = dat, weights = wts)

  expect_no_warning(ipw(ps_mod, out, se_method = "mestimation"))
})

# ---- a solve that succeeded and still reports a certainty --------------------
#
# The degenerate-standard-error signature was consulted only when the solver
# said it had not converged. A fit whose equations solve cleanly can still land
# on a standard error many orders of magnitude below the estimate it accompanies,
# and that fit said nothing at all: an outcome constant within each exposure arm
# returns its contrast with an interval of no width and a p-value of zero.

constant_outcome_fit <- function() {
  dat <- rank_data()
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  # the outcome is the exposure, so it never varies within an arm and the
  # contrast is a fixed 1 rather than an estimate with any spread
  dat$yconst <- dat$z
  out <- lm(yconst ~ z, data = dat, weights = wts)
  list(ps_mod = ps_mod, out = out, dat = dat)
}

# Every row this fit reports collapses, the counterfactual means included. The
# outcome is the exposure, so the mean in the reference arm is zero and the mean
# in the exposed arm is one, each with no spread at all: the reference arm's mean
# comes back a few multiples of machine precision from zero with a standard error
# a further order below that, which is a number carrying no information rather
# than a small estimate measured precisely. All three rows are printed with an
# interval of no width and a p-value of zero, so all three have to be named.
constant_outcome_rows <- c("mean for 0", "mean for 1", "diff for 1 vs 0")

test_that("a solved fit with a collapsed standard error is reported", {
  mods <- constant_outcome_fit()

  w <- expect_warning(
    res <- ipw(mods$ps_mod, mods$out, se_method = "mestimation"),
    class = "propensity_ipw_degenerate_se_warning"
  )
  msg <- rank_msg(w)
  for (row in constant_outcome_rows) {
    expect_match(msg, row, fixed = TRUE)
  }

  # And read off the table directly, so the row set is held whether or not the
  # report reaches a message.
  expect_identical(
    ipw_degenerate_se_rows(res$estimates),
    constant_outcome_rows
  )
})

test_that("the linearization path reports a collapsed standard error too", {
  mods <- constant_outcome_fit()

  w <- expect_warning(
    res <- ipw(mods$ps_mod, mods$out, se_method = "linearization"),
    class = "propensity_ipw_degenerate_se_warning"
  )
  msg <- rank_msg(w)
  for (row in constant_outcome_rows) {
    expect_match(msg, row, fixed = TRUE)
  }
  expect_identical(
    ipw_degenerate_se_rows(res$estimates),
    constant_outcome_rows
  )
})

test_that("the collapsed standard error is reported once per fit", {
  mods <- constant_outcome_fit()

  raised <- new.env(parent = emptyenv())
  raised$classes <- character()
  withCallingHandlers(
    ipw(mods$ps_mod, mods$out, se_method = "mestimation"),
    warning = function(w) {
      raised$classes <- c(raised$classes, class(w)[[1]])
      invokeRestart("muffleWarning")
    }
  )

  expect_equal(raised$classes, "propensity_ipw_degenerate_se_warning")
})

# A gaussian outcome that is constant in one arm and varies in the other, with
# an outcome model that reads the exposure alone. Only the counterfactual mean
# in the constant arm collapses: the other mean and the contrast between them
# are ordinary estimates with a spread of their own.
mean_only_degenerate_fit <- function() {
  dat <- rank_data()
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  dat$ymean <- ifelse(dat$z == 1, 1, dat$yc)
  out <- lm(ymean ~ z, data = dat, weights = wts)
  list(ps_mod = ps_mod, out = out, dat = dat)
}

test_that("a collapsed counterfactual mean is reported as a mean", {
  mods <- mean_only_degenerate_fit()

  for (method in c("mestimation", "linearization")) {
    w <- expect_warning(
      res <- ipw(mods$ps_mod, mods$out, se_method = method),
      class = "propensity_ipw_degenerate_se_warning"
    )

    # One row collapses and it is a mean, so the report names that row and no
    # other.
    expect_identical(ipw_degenerate_se_rows(res$estimates), "mean for 1")
    expect_match(rank_msg(w), "mean for 1", fixed = TRUE)

    # The cause the message offers has to cover the row it named. A mean that
    # is a fixed value is what an arm the outcome does not vary within reports,
    # and speaking only of the contrast describes a row this fit reports with a
    # spread.
    expect_match(rank_msg(w), "counterfactual mean", fixed = TRUE)
  }
})

# The same collapse on a categorical exposure, where the rows the report names
# are qualified by the pair of levels each one compares. The label is built by
# reading that column off the estimates table by name, and it spells the labels
# its own way rather than the way the covariance block and the accessors spell
# theirs, so it is pinned separately from them: renaming the column without this
# code leaves it with nothing to find, and every row collapses to a bare "diff"
# naming neither pair.
constant_outcome_categorical_fit <- function() {
  dat <- rank_data()
  dat$g <- factor(
    ifelse(dat$x1 < -0.5, "a", ifelse(dat$x1 < 0.5, "b", "c")),
    levels = c("a", "b", "c")
  )
  ps_mod <- nnet::multinom(g ~ x2, data = dat, trace = FALSE)
  ps <- unname(predict(ps_mod, type = "probs"))
  colnames(ps) <- levels(dat$g)
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps, dat$g, exposure_type = "categorical")
  )
  # the outcome separates the reference level from the other two, so it never
  # varies within an arm and each contrast is a fixed 1
  dat$yconst <- as.numeric(dat$g != "a")
  out <- lm(yconst ~ g, data = dat, weights = wts)
  list(ps_mod = ps_mod, out = out, dat = dat)
}

test_that("a categorical collapsed standard error names the pair each row compares", {
  skip_if_not_installed("nnet")
  mods <- constant_outcome_categorical_fit()

  w <- expect_warning(
    res <- ipw(mods$ps_mod, mods$out, se_method = "mestimation"),
    class = "propensity_ipw_degenerate_se_warning"
  )
  msg <- rank_msg(w)
  expect_match(msg, "diff for b vs a", fixed = TRUE)
  expect_match(msg, "diff for c vs a", fixed = TRUE)

  # And read off the table directly, the way the signature itself is pinned
  # below, so the labels are held whether or not the report reaches a message.
  # The counterfactual means the contrasts are built from collapse with them,
  # each named by the level it belongs to. The reference level's mean is one of
  # them: the outcome is zero throughout that arm, so the mean comes back a few
  # multiples of machine precision from zero beside a standard error an order
  # further down, which is a number carrying no information rather than a small
  # quantity measured precisely.
  expect_identical(
    ipw_degenerate_se_rows(res$estimates),
    c(
      "mean for a",
      "mean for b",
      "mean for c",
      "diff for b vs a",
      "diff for c vs a"
    )
  )
})

test_that("a fit the solver could not pin down reports that rather than the collapse", {
  skip_if_not_installed("nnet")
  dat <- rank_data()
  dat$g <- factor(
    ifelse(dat$x1 < -0.5, "a", ifelse(dat$x1 < 0.5, "b", "c")),
    levels = c("a", "b", "c")
  )
  ps_mod <- nnet::multinom(g ~ x2, data = dat, trace = FALSE)
  ps <- unname(predict(ps_mod, type = "probs"))
  colnames(ps) <- levels(dat$g)
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps, dat$g, exposure_type = "categorical")
  )
  # a degenerate arm the solver notices, so the unsolved report owns the fit
  dat$y0 <- dat$y
  dat$y0[dat$g == "c"] <- 0L
  out <- rank_outcome(y0 ~ g, dat, wts)

  raised <- new.env(parent = emptyenv())
  raised$classes <- character()
  withCallingHandlers(
    tryCatch(
      ipw(ps_mod, out, se_method = "mestimation"),
      error = function(e) NULL
    ),
    warning = function(w) {
      raised$classes <- c(raised$classes, class(w)[[1]])
      invokeRestart("muffleWarning")
    }
  )

  expect_false("propensity_ipw_degenerate_se_warning" %in% raised$classes)
})

test_that("the collapsed standard error report reads in the user's terms", {
  mods <- constant_outcome_fit()

  # The row labels name the effect measure and the contrast together, so the
  # table needs more than the 80 columns testthat pins or it wraps.
  withr::local_options(width = 120)

  # The collapsed standard error and the statistics built from it are masked;
  # see `mask_degenerate_magnitudes()`.
  expect_snapshot(
    ipw(mods$ps_mod, mods$out, se_method = "mestimation"),
    transform = mask_degenerate_magnitudes
  )
})

# ---- a healthy fit of an outcome measured in small units --------------------
#
# The signature was an absolute floor on the standard error, the square root of
# machine epsilon against `pmax(1, abs(estimate))`, which is no floor at all
# once the estimate is smaller than one: a healthy weighted fit of an outcome in
# nanomolar units reports an estimate of 6e-10 and a standard error of 1e-10,
# and was told that its standard error sat many orders of magnitude below the
# scale of the estimate, of which every clause was false. The test statistic the
# two make is the same 6 whatever the units, and it is what the signature reads.

small_scale_outcome_fit <- function() {
  dat <- rank_data()
  # the same gaussian outcome, rescaled to units a thousand million times finer
  dat$yc_nm <- dat$yc * 1e-9
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  out <- lm(yc_nm ~ z, data = dat, weights = wts)
  list(ps_mod = ps_mod, out = out, dat = dat)
}

test_that("a healthy fit of a small-unit outcome reports no collapse", {
  mods <- small_scale_outcome_fit()

  for (se in c("mestimation", "linearization")) {
    expect_no_warning(ipw(mods$ps_mod, mods$out, se_method = se))
  }
})

test_that("a small-unit outcome keeps an informative test statistic", {
  mods <- small_scale_outcome_fit()
  est <- as.data.frame(
    ipw(mods$ps_mod, mods$out, se_method = "mestimation"),
    conf.int = TRUE
  )

  # the fit the report would have to be about: every number in the table near
  # machine precision, and an interval that excludes zero. Read off the contrast
  # row, which is the one whose collapse the report would concern.
  est <- est[est$term == "diff", ]
  expect_lt(abs(est$estimate), 1e-8)
  expect_lt(est$std.error, 1e-8)
  expect_gt(abs(est$statistic), 3)
  expect_gt(est$conf.low, 0)
})

# ---- a standard error of exactly zero ---------------------------------------

test_that("a standard error of exactly zero is reported whatever the estimate", {
  dat <- rank_data()
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  # an outcome that is constant at zero everywhere, so the contrast and its
  # standard error are both exactly zero and their ratio says nothing
  dat$yzero <- 0
  out <- lm(yzero ~ z, data = dat, weights = wts)

  for (se in c("mestimation", "linearization")) {
    w <- expect_warning(
      ipw(ps_mod, out, se_method = se),
      class = "propensity_ipw_degenerate_se_warning"
    )
    expect_match(rank_msg(w), "diff", fixed = TRUE)
  }
})

test_that("the degenerate signature reads the test statistic, not the scale", {
  threshold <- 1 / (1e6 * .Machine$double.eps)

  # a standard error of exactly zero, whatever the estimate beside it
  expect_true(ipw_degenerate_se(1, 0))
  expect_true(ipw_degenerate_se(0, 0))
  # an estimate of exactly zero beside an honest standard error is a null
  # result, not a collapse
  expect_false(ipw_degenerate_se(0, 0.05))
  expect_false(ipw_degenerate_se(0, 1e-30))
  # the scale of the pair does not enter
  expect_false(ipw_degenerate_se(6.1e-10, 1.01e-10))
  expect_false(ipw_degenerate_se(6.1e10, 1.01e10))
  # either side of the threshold
  expect_false(ipw_degenerate_se(1, 2 / threshold))
  expect_true(ipw_degenerate_se(1, 1 / (2 * threshold)))
  # a standard error that is not reported at all
  expect_false(ipw_degenerate_se(1, NA_real_))
  expect_false(ipw_degenerate_se(NA_real_, 1e-40))
  # vectorized over the rows of an estimates table
  expect_identical(
    ipw_degenerate_se(c(1, 1, 0), c(0.5, 1e-30, 0)),
    c(FALSE, TRUE, TRUE)
  )
})

# The margin the threshold rests on. A healthy fit reports an estimate and a
# standard error of the same order whatever the units the outcome is measured
# in, so its test statistic is an ordinary one; a degenerate fit reports a
# standard error many orders below its estimate. Measured across the exposure
# types and both standard error paths, since the threshold is shared, and
# including outcomes rescaled to units where every number in the table sits near
# machine precision.

degenerate_se_z <- function(res) {
  est <- as.data.frame(res)
  max(abs(est$estimate) / est$std.error)
}

# The smallest test statistic among the contrast rows. The margin this measures
# is the one the magnitude branch of the signature rests on, and the
# counterfactual means are not a case that branch decides: a mean the fit pins
# at zero divides one numerical zero by another and lands on whatever ratio the
# arithmetic left behind. Which rows are named is held by the report itself,
# against the whole table, rather than here.
degenerate_se_min_z <- function(res) {
  est <- as.data.frame(res)
  est <- est[est$term != "mean", ]
  min(abs(est$estimate) / est$std.error)
}

test_that("healthy fits clear the degenerate-standard-error threshold by orders", {
  skip_if_not_installed("nnet")
  threshold <- 1 / (1e6 * .Machine$double.eps)
  fits <- list()

  dat <- rank_data()
  dat$yc_nm <- dat$yc * 1e-9
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- rank_weights(ps_mod)
  binary_outcome <- rank_outcome(y ~ z, dat, wts)
  fits$binary_mest <- ipw(ps_mod, binary_outcome)
  fits$binary_mest_gaussian <- ipw(
    ps_mod,
    lm(yc ~ z, data = dat, weights = wts)
  )
  fits$binary_lin <- ipw(ps_mod, binary_outcome, se_method = "linearization")
  small_outcome <- lm(yc_nm ~ z, data = dat, weights = wts)
  fits$binary_small_mest <- ipw(ps_mod, small_outcome)
  fits$binary_small_lin <- ipw(
    ps_mod,
    small_outcome,
    se_method = "linearization"
  )

  dat$g <- factor(
    ifelse(dat$x1 < -0.5, "a", ifelse(dat$x1 < 0.5, "b", "c")),
    levels = c("a", "b", "c")
  )
  ps_cat <- nnet::multinom(g ~ x2, data = dat, trace = FALSE)
  ps <- unname(predict(ps_cat, type = "probs"))
  colnames(ps) <- levels(dat$g)
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps, dat$g, exposure_type = "categorical")
  )
  fits$categorical_mest <- ipw(ps_cat, rank_outcome(y ~ g, dat, wts))
  fits$categorical_small <- ipw(
    ps_cat,
    lm(yc_nm ~ g, data = dat, weights = wts)
  )

  withr::local_seed(12)
  dat$a <- 0.5 + 0.8 * dat$x1 - 0.4 * dat$x2 + rnorm(nrow(dat))
  ps_cont <- lm(a ~ x1 + x2, data = dat)
  wts <- wt_ate(
    fitted(ps_cont),
    dat$a,
    exposure_type = "continuous",
    stabilize = TRUE
  )
  fits$continuous_mest <- ipw(ps_cont, lm(yc ~ a, data = dat, weights = wts))
  fits$continuous_small <- ipw(
    ps_cont,
    lm(yc_nm ~ a, data = dat, weights = wts)
  )

  statistics <- vapply(fits, degenerate_se_z, numeric(1))
  expect_true(all(statistics < threshold / 1e6))
})

test_that("every reported row of a degenerate fit carries the signature", {
  skip_if_not_installed("MASS")
  threshold <- 1 / (1e6 * .Machine$double.eps)
  fits <- list()

  mods <- constant_outcome_fit()
  fits$constant_mest <- suppressWarnings(ipw(
    mods$ps_mod,
    mods$out,
    se_method = "mestimation"
  ))
  fits$constant_lin <- suppressWarnings(ipw(
    mods$ps_mod,
    mods$out,
    se_method = "linearization"
  ))

  unsolved <- zero_event_fit()
  fits$zero_event <- suppressWarnings(ipw(
    unsolved$ps_mod,
    unsolved$out,
    se_method = "mestimation"
  ))

  # Every reported row of a degenerate fit has to be named. Each one is printed
  # with an interval of no width and a p-value of zero, so a row the report
  # misses is a row the reader takes for an ordinary estimate.
  #
  # Asserted against the table rather than against `ipw_degenerate_se()`, whose
  # two arguments are one row's estimate and standard error and nothing else.
  # The pair a pinned mean reports is genuinely indistinguishable from the pair
  # a healthy fit of a nanomolar outcome reports, which the signature's own
  # tests require it to pass, so what separates them is the rest of the table
  # rather than either pair on its own.
  for (name in names(fits)) {
    estimates <- fits[[name]]$estimates
    expect_length(ipw_degenerate_se_rows(estimates), nrow(estimates))
  }

  # The margin the magnitude branch rests on, measured over the contrast rows.
  # Every one of them clears the threshold by orders, which is what separates a
  # degenerate fit from the healthy ones the test above measures. The mean rows
  # are left out because magnitude is not what decides them: a mean pinned at
  # zero reports whatever ratio the arithmetic left behind, so the report has to
  # reach it some other way, which is what the length check above holds.
  statistics <- vapply(fits, degenerate_se_min_z, numeric(1))
  expect_true(all(statistics > 1e6 * threshold))
})
