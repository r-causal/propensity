# How far a fitted model is from the root of its own estimating equations
#
# M-estimation seeds the stacked system at the coefficients of the models the
# caller fit and solves it to its root. A propensity score or numerator model
# whose fitting routine stopped short of the root of its own score moves there,
# the weights the system rebuilds move with it, and the rows `ipw()` reports
# then differ from the coefficients of the weighted outcome model. These tests
# pin the measure of that distance, in standard errors, and the warning `ipw()`
# raises when it is more than a hundredth of one.

# A binary treatment `a`, a three-level one `g`, a dose `e`, a positive dose
# `ep` for a log link, a four-level factor `f` for a random-effect smooth, and
# a continuous and a binary outcome.
score_gap_data <- function(seed = 7501, n = 300) {
  withr::local_seed(seed)
  d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.5), z = rnorm(n))
  d$a <- rbinom(n, 1, plogis(0.3 * d$x1 - 0.4 * d$x2))
  probs <- cbind(
    1,
    exp(-0.1 + 0.5 * d$x1 + 0.3 * d$x2),
    exp(-0.3 + 0.3 * d$x1 - 0.4 * d$x2)
  )
  probs <- probs / rowSums(probs)
  u <- stats::runif(n)
  d$g <- factor(
    c("lo", "mid", "hi")[1L + (u > probs[, 1]) + (u > probs[, 1] + probs[, 2])],
    levels = c("lo", "mid", "hi")
  )
  d$e <- 0.4 +
    0.5 * d$x1 -
    0.3 * d$x2 -
    0.8 * d$a +
    0.3 * (d$g == "mid") -
    0.4 * (d$g == "hi") +
    rnorm(n)
  d$y <- 1 +
    0.7 * d$a +
    0.2 * (d$g == "mid") +
    0.5 * d$e +
    0.4 * d$x1 +
    0.3 * d$z * d$x2 +
    rnorm(n)
  d$yb <- rbinom(n, 1, plogis(-0.4 + 0.6 * d$a + 0.4 * d$e))
  d$f <- factor(sample(c("p", "q", "r", "s"), n, replace = TRUE))
  d$ep <- exp(1 + 0.2 * d$x1 - 0.1 * d$x2) + rnorm(n)
  d
}

# A binomial model fit for one iteration, which stops well short of its root.
# `glm()` says so, and that report is beside the point here.
score_gap_short_glm <- function(formula, data) {
  withCallingHandlers(
    glm(
      formula,
      data = data,
      family = binomial(),
      control = glm.control(maxit = 1)
    ),
    warning = function(w) {
      if (grepl("did not converge", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

# The printed distance depends on the arithmetic of the platform the fit ran
# on, so the snapshots keep the sentence around it and not its digits.
mask_score_gap <- function(lines) {
  gsub(
    "about [0-9.e+-]+ standard errors",
    "about <gap> standard errors",
    lines
  )
}

expect_score_gap_snapshot <- function(expr) {
  quoted <- call("<-", quote(out), substitute(expr))
  env <- new.env(parent = parent.frame())
  eval(
    bquote(testthat::expect_snapshot(
      cnd_class = TRUE,
      transform = mask_score_gap,
      .(quoted)
    )),
    env
  )
  invisible(env$out)
}

# ---- the statistic ----------------------------------------------------------

test_that("the score gap is zero at the root of a model's own equations", {
  d <- score_gap_data()
  x <- model.matrix(~ x1 + x2, data = d)

  fit_lm <- lm(e ~ x1 + x2, data = d)
  rows_lm <- deli::ee_regression(coef(fit_lm), X = x, y = d$e, model = "linear")
  expect_lt(ipw_score_gap(rows_lm), 1e-10)

  fit_glm <- glm(
    a ~ x1 + x2,
    data = d,
    family = binomial(),
    control = glm.control(epsilon = 1e-14, maxit = 100)
  )
  rows_glm <- deli::ee_glm(
    coef(fit_glm),
    X = x,
    y = d$a,
    distribution = "binomial",
    link = "logit"
  )
  expect_lt(ipw_score_gap(rows_glm), 1e-10)
})

test_that("the score gap does not change when the rows are recombined", {
  d <- score_gap_data()
  x <- model.matrix(~ x1 + x2, data = d)
  fit <- score_gap_short_glm(a ~ x1 + x2, d)
  rows <- deli::ee_glm(
    coef(fit),
    X = x,
    y = d$a,
    distribution = "binomial",
    link = "logit"
  )
  withr::local_seed(11)
  recombine <- matrix(rnorm(9), 3, 3)
  expect_gt(abs(det(recombine)), 1e-3)

  expect_equal(
    ipw_score_gap(recombine %*% rows),
    ipw_score_gap(rows),
    tolerance = 1e-8
  )
})

test_that("the score gap does not depend on the location or scale of a covariate", {
  d <- score_gap_data()
  fit <- score_gap_short_glm(a ~ x1 + x2, d)
  beta <- unname(coef(fit))
  x <- model.matrix(~ x1 + x2, data = d)
  rows <- deli::ee_glm(
    beta,
    X = x,
    y = d$a,
    distribution = "binomial",
    link = "logit"
  )

  # The covariate becomes `1e4 + 40 x1`, and the coefficients move with it so
  # that every linear predictor is the one the fit gave.
  moved <- x
  moved[, "x1"] <- 1e4 + 40 * x[, "x1"]
  beta_moved <- c(beta[[1]] - beta[[2]] * 1e4 / 40, beta[[2]] / 40, beta[[3]])
  rows_moved <- deli::ee_glm(
    beta_moved,
    X = moved,
    y = d$a,
    distribution = "binomial",
    link = "logit"
  )

  gap <- ipw_score_gap(rows)
  expect_gt(gap, 0.1)
  expect_equal(ipw_score_gap(rows_moved), gap, tolerance = 1e-6)
})

test_that("a row that is the same for every observation adds nothing to the score gap", {
  d <- score_gap_data()
  fit <- score_gap_short_glm(a ~ x1 + x2, d)
  rows <- deli::ee_glm(
    coef(fit),
    X = model.matrix(~ x1 + x2, data = d),
    y = d$a,
    distribution = "binomial",
    link = "logit"
  )
  constant <- rbind(rows, rep(0.3, ncol(rows)))

  expect_equal(ipw_score_gap(constant), ipw_score_gap(rows), tolerance = 1e-8)
})

test_that("linearly dependent rows give the score gap of the rows they repeat", {
  d <- score_gap_data()
  fit <- score_gap_short_glm(a ~ x1 + x2, d)
  rows <- deli::ee_glm(
    coef(fit),
    X = model.matrix(~ x1 + x2, data = d),
    y = d$a,
    distribution = "binomial",
    link = "logit"
  )
  duplicated <- rbind(rows, rows[2, ])

  expect_equal(ipw_score_gap(duplicated), ipw_score_gap(rows), tolerance = 1e-8)
})

test_that("the score gap is the distance the solve moves a model, in standard errors", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  d <- score_gap_data()
  ps <- MASS::rlm(e ~ x1 + x2, data = d)
  d$w <- wt_ate(ps, stabilize = TRUE)
  om <- lm(y ~ e, data = d, weights = w)

  spec <- ipw_spec_continuous(ps, om)
  layout <- ipw_theta_layout(spec)
  positions <- layout$idx$ps[seq_along(coef(ps))]
  rows <- build_ipw_psi(spec, layout)(unname(layout$init))
  gap <- ipw_score_gap(rows[positions, , drop = FALSE])

  res <- expect_no_warning(ipw(ps, om))
  moved <- unname(res$fit@theta[positions] - coef(ps))
  variance <- unname(res$fit@variance[positions, positions])
  distance <- sqrt(drop(moved %*% solve(variance, moved)))

  expect_gt(gap, 1e-6)
  expect_equal(distance, gap, tolerance = 0.01)
})

# ---- fits the warning names --------------------------------------------------

test_that("ipw() warns when a multinomial propensity score model stopped short", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  d <- score_gap_data()
  ps <- nnet::multinom(g ~ x1 + x2, data = d, trace = FALSE, maxit = 3)
  d$w <- wt_ate(ps)
  om <- lm(y ~ g, data = d, weights = w)

  cnd <- expect_warning(
    ipw(ps, om),
    class = "propensity_ipw_convergence_warning"
  )
  expect_named(cnd$gap, "wt_mod")
  expect_gt(cnd$gap[["wt_mod"]], 1)
})

test_that("ipw() warns for a multinomial fit at its defaults with a covariate far from zero", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  d <- score_gap_data()
  d$x1 <- d$x1 + 1e4
  ps <- nnet::multinom(g ~ x1 + x2, data = d, trace = FALSE)
  d$w <- wt_ate(ps)
  om <- lm(y ~ g, data = d, weights = w)

  cnd <- expect_warning(
    ipw(ps, om),
    class = "propensity_ipw_convergence_warning"
  )
  expect_named(cnd$gap, "wt_mod")
  expect_gt(cnd$gap[["wt_mod"]], 1)
  expect_score_gap_snapshot(ipw(ps, om))
})

test_that("ipw() names the component of a joint treatment that stopped short", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  d <- score_gap_data()
  ps_g <- nnet::multinom(g ~ x1 + x2, data = d, trace = FALSE, maxit = 3)
  ps_e <- lm(e ~ g + x1 + x2, data = d)
  d$w <- wt_joint(
    wt_ate(ps_g),
    wt_ate(ps_e, stabilize = TRUE),
    exposure_type = c("categorical", "continuous")
  )
  om <- lm(y ~ g + e + x1, data = d, weights = w)
  models <- joint_wt_models(g = ps_g, e = ps_e)

  cnd <- expect_warning(
    ipw(models, om),
    class = "propensity_ipw_convergence_warning"
  )
  expect_named(cnd$gap, "g")
  expect_gt(cnd$gap[["g"]], 1)
  expect_no_match(conditionMessage(cnd), "wt_mod", fixed = TRUE)
  expect_score_gap_snapshot(ipw(models, om))
})

test_that("ipw() warns when a binomial propensity score model stopped short", {
  skip_on_cran()
  d <- score_gap_data()
  ps <- score_gap_short_glm(a ~ x1 + x2, d)
  d$w <- wt_ate(ps)
  om <- lm(y ~ a, data = d, weights = w)

  cnd <- expect_warning(
    ipw(ps, om),
    class = "propensity_ipw_convergence_warning"
  )
  expect_named(cnd$gap, "wt_mod")
  expect_gt(cnd$gap[["wt_mod"]], 0.1)
})

test_that("ipw() names a numerator model that stopped short and not the propensity score model", {
  skip_on_cran()
  d <- score_gap_data()
  ps <- glm(a ~ x1 + x2, data = d, family = binomial())
  d$w <- wt_ate(ps, stabilize = score_gap_short_glm(a ~ x2, d))
  om <- lm(y ~ a + x2, data = d, weights = w)

  cnd <- expect_warning(
    ipw(ps, om),
    class = "propensity_ipw_convergence_warning"
  )
  expect_named(cnd$gap, "stabilize")
  expect_gt(cnd$gap[["stabilize"]], 0.1)
})

test_that("ipw() names every model that stopped short in one warning", {
  skip_on_cran()
  d <- score_gap_data()
  ps <- score_gap_short_glm(a ~ x1 + x2, d)
  d$w <- wt_ate(ps, stabilize = score_gap_short_glm(a ~ x2, d))
  om <- lm(y ~ a + x2, data = d, weights = w)

  caught <- expect_no_warning(muffle_convergence_warning(ipw(ps, om)))
  expect_length(caught$warnings, 1L)
  cnd <- caught$warnings[[1]]
  expect_named(cnd$gap, c("wt_mod", "stabilize"))

  # One line for each model, and one remedy for the one class they share.
  message <- cli::ansi_strip(conditionMessage(cnd))
  expect_length(gregexpr("a <glm> fit", message, fixed = TRUE)[[1]], 2L)
  expect_length(gregexpr("glm.control", message, fixed = TRUE)[[1]], 1L)
  expect_score_gap_snapshot(ipw(ps, om))
})

test_that("ipw() warns when a robust dose model stopped short", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  d <- score_gap_data()
  ps <- MASS::rlm(e ~ x1 + x2, data = d, acc = 0.5)
  expect_true(ps$converged)
  d$w <- wt_ate(ps, stabilize = TRUE)
  om <- lm(y ~ e, data = d, weights = w)

  cnd <- expect_warning(
    ipw(ps, om),
    class = "propensity_ipw_convergence_warning"
  )
  expect_named(cnd$gap, "wt_mod")
  expect_gt(cnd$gap[["wt_mod"]], 0.02)
  expect_score_gap_snapshot(ipw(ps, om))
})

test_that("the warning changes nothing ipw() reports", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  quiet_ipw <- function(...) muffle_convergence_warning(ipw(...))$value

  # The stacked system's root does not depend on where a covariate sits, so
  # the fit far from zero, whose multinomial is well short of its root, reports
  # the rows of the fit near zero, whose multinomial is not.
  d <- score_gap_data()
  ps <- nnet::multinom(g ~ x1 + x2, data = d, trace = FALSE)
  d$w <- wt_ate(ps)
  near <- expect_no_warning(ipw(ps, lm(y ~ g, data = d, weights = w)))
  far <- d
  far$x1 <- far$x1 + 1e4
  ps_far <- nnet::multinom(g ~ x1 + x2, data = far, trace = FALSE)
  far$w <- wt_ate(ps_far)
  shifted <- quiet_ipw(ps_far, lm(y ~ g, data = far, weights = w))
  expect_equal(
    shifted$estimates$estimate,
    near$estimates$estimate,
    tolerance = 1e-6
  )
  expect_equal(
    shifted$estimates$std.err,
    near$estimates$std.err,
    tolerance = 1e-4
  )

  # The same system seeded at a fit that stopped after three iterations and at
  # one iterated to its root reaches the same root.
  joint_fit <- function(ps_g) {
    ps_e <- lm(e ~ g + x1 + x2, data = d)
    d$w <- wt_joint(
      wt_ate(ps_g),
      wt_ate(ps_e, stabilize = TRUE),
      exposure_type = c("categorical", "continuous")
    )
    om <- lm(y ~ g + e + x1, data = d, weights = w)
    list(models = joint_wt_models(g = ps_g, e = ps_e), outcome = om)
  }
  short <- joint_fit(
    nnet::multinom(g ~ x1 + x2, data = d, trace = FALSE, maxit = 3)
  )
  tight <- joint_fit(nnet::multinom(
    g ~ x1 + x2,
    data = d,
    trace = FALSE,
    reltol = 1e-12,
    maxit = 1000
  ))
  got <- quiet_ipw(short$models, short$outcome)
  want <- expect_no_warning(ipw(tight$models, tight$outcome))
  expect_equal(
    got$estimates$estimate,
    want$estimates$estimate,
    tolerance = 1e-6
  )
  expect_equal(got$estimates$std.err, want$estimates$std.err, tolerance = 1e-4)
  expect_false(isTRUE(all.equal(
    unname(coef(short$outcome)[c("gmid", "ghi", "e")]),
    got$estimates$estimate,
    tolerance = 1e-6
  )))
})

# ---- fits the warning leaves alone ------------------------------------------

test_that("ipw() does not warn for a multinomial fit at its defaults or tighter", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  d <- score_gap_data()
  fits <- list(
    nnet::multinom(g ~ x1 + x2, data = d, trace = FALSE),
    nnet::multinom(
      g ~ x1 + x2,
      data = d,
      trace = FALSE,
      reltol = 1e-12,
      maxit = 1000
    )
  )
  for (ps in fits) {
    d$w <- wt_ate(ps)
    expect_no_warning(ipw(ps, lm(y ~ g, data = d, weights = w)))
  }
})

test_that("ipw() does not warn for a robust dose model at its default tolerance", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  d <- score_gap_data()
  psis <- list(
    huber = MASS::psi.huber,
    bisquare = MASS::psi.bisquare,
    hampel = MASS::psi.hampel
  )
  for (psi in names(psis)) {
    ps <- MASS::rlm(e ~ x1 + x2, data = d, psi = psis[[psi]])
    d$w <- wt_ate(ps, stabilize = TRUE)
    om <- lm(y ~ e, data = d, weights = w)
    expect_no_warning(ipw(ps, om))
  }
})

test_that("ipw() does not warn for glm, lm, and gam fits at their defaults", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  d <- score_gap_data()

  for (link in c("logit", "probit", "cloglog")) {
    ps <- glm(a ~ x1 + x2, data = d, family = binomial(link))
    d$w <- wt_ate(ps)
    expect_no_warning(ipw(ps, lm(y ~ a, data = d, weights = w)))
  }

  doses <- list(
    lm = list(lm(e ~ x1 + x2, data = d), "e"),
    "gaussian log link" = list(
      glm(
        ep ~ x1 + x2,
        data = d,
        family = gaussian("log"),
        start = c(1, 0, 0)
      ),
      "ep"
    ),
    # A random-effect smooth needs its penalty to be identified, which leaves a
    # direction of its penalized rows that is the same for every observation.
    "random-effect smooth" = list(
      mgcv::gam(e ~ s(f, bs = "re") + x1, data = d, sp = 5),
      "e"
    )
  )
  for (dose in names(doses)) {
    ps <- doses[[dose]][[1]]
    d$w <- wt_ate(ps, stabilize = TRUE)
    om <- lm(
      stats::reformulate(doses[[dose]][[2]], response = "y"),
      data = d,
      weights = w
    )
    expect_no_warning(ipw(ps, om))
  }
})

test_that("rows .data leaves out are refused before any convergence warning", {
  skip_on_cran()
  d <- score_gap_data()
  d$y[1:30] <- NA
  ps <- glm(a ~ x1 + x2, data = d, family = binomial())
  d$w <- wt_ate(ps)
  om <- lm(y ~ a, data = d, weights = w)

  seen <- new.env(parent = emptyenv())
  seen$warned <- FALSE
  expect_error(
    withCallingHandlers(
      ipw(ps, om, .data = d),
      propensity_ipw_convergence_warning = function(cnd) {
        seen$warned <- TRUE
        invokeRestart("muffleWarning")
      }
    ),
    class = "propensity_ipw_rows_mismatch_error"
  )
  expect_false(seen$warned)
})

test_that("linearization does not check the propensity score model's convergence", {
  skip_on_cran()
  d <- score_gap_data()
  ps <- score_gap_short_glm(a ~ x1 + x2, d)
  d$w <- wt_ate(ps)
  om <- lm(y ~ a, data = d, weights = w)

  expect_no_condition(
    ipw(ps, om, se_method = "linearization"),
    class = "propensity_ipw_convergence_warning"
  )
})

test_that("ipw() does not check the outcome model's convergence", {
  skip_on_cran()
  d <- score_gap_data()
  ps <- glm(a ~ x1 + x2, data = d, family = binomial())
  d$w <- wt_ate(ps)
  om <- withCallingHandlers(
    glm(
      yb ~ a + x1,
      data = d,
      weights = w,
      family = quasibinomial(),
      control = glm.control(maxit = 1)
    ),
    warning = function(w) {
      if (grepl("did not converge", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )

  expect_no_condition(
    ipw(ps, om),
    class = "propensity_ipw_convergence_warning"
  )
})
