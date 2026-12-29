# How far a fitted model is from the root of its own estimating equations
#
# M-estimation seeds the stacked system at the coefficients of the models the
# caller fit and solves it to its root. A propensity score or numerator model
# whose fitting routine stopped short of the root of its own score moves there,
# the weights the system rebuilds move with it, and the rows `ipw()` reports
# then differ from the coefficients of the weighted outcome model and from the
# means and effects computed from them. These tests pin the measure of that
# distance, in standard errors, and the warning `ipw()` raises when it is more
# than a hundredth of a standard error and the solve moved the outcome model's
# coefficients, or the means and effects `ipw()` reports, by more than a
# hundredth of their standard errors.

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

# A binary treatment `a` and a three-level one `g` beside a covariate `r` that
# marks `k` units, all of them treated with `a` and none of them at the level
# `hi` of `g`. A propensity score model given `r` then has no finite root: its
# fitting routine stops at a large coefficient on `r`, and moving that
# coefficient further changes no weight.
score_gap_sparse_data <- function(k, seed = 21, n = 400) {
  withr::local_seed(seed)
  d <- data.frame(x1 = rnorm(n))
  d$a <- rbinom(n, 1, plogis(0.3 * d$x1))
  u <- stats::runif(n)
  d$g <- factor(
    c("lo", "mid", "hi")[1L + (u > 0.35) + (u > 0.7)],
    levels = c("lo", "mid", "hi")
  )
  d$y <- 1 + 0.7 * d$a + 0.3 * (d$g == "hi") + 0.4 * d$x1 + rnorm(n)
  d$r <- 0L
  marked <- sample(n, k)
  d$r[marked] <- 1L
  d$a[marked] <- 1L
  d$g[marked] <- sample(c("lo", "mid"), k, replace = TRUE)
  d
}

# The dose of `score_gap_data()` with a tenth of its units moved well away from
# the rest. `MASS::rlm()` at a loose `acc` then stops short of its root by
# enough to move the outcome model.
score_gap_contaminate <- function(d) {
  marked <- withr::with_seed(3, sample(nrow(d), 30))
  d$e[marked] <- d$e[marked] + 6 + 2 * d$x1[marked]
  d
}

# A binary treatment `a` and an outcome whose effect varies with `age`, a
# covariate measured far from zero beside its spread, as an age in years is.
score_gap_age_data <- function(seed = 2, n = 500) {
  withr::local_seed(seed)
  d <- data.frame(
    x1 = rnorm(n),
    x2 = rbinom(n, 1, 0.5),
    age = round(50 + 10 * rnorm(n))
  )
  d$a <- rbinom(
    n,
    1,
    plogis(-0.5 + 1.6 * d$x1 - 1.2 * d$x2 + 0.03 * (d$age - 50))
  )
  d$y <- 1 +
    0.7 * d$a +
    0.02 * d$age +
    0.01 * d$a * (d$age - 50) +
    0.8 * d$x1 +
    rnorm(n)
  d
}

# The models a spec seeds from that are short of their own root, read at the
# seed as `ipw()` reads them.
score_gaps_at_seed <- function(spec) {
  layout <- ipw_theta_layout(spec)
  ipw_score_gaps(spec, layout, ipw_standardize_spec(spec, layout))
}

# How far `ipw()`'s solve moved the outcome model of a spec, read from its
# result.
score_gap_move <- function(res, spec) {
  ipw_outcome_move(res$fit, ipw_theta_layout(spec))
}

# A binomial model fit for one iteration, or for `maxit`, which stops short of
# its root. `glm()` says so, and that report is beside the point here.
score_gap_short_glm <- function(formula, data, maxit = 1) {
  withCallingHandlers(
    glm(
      formula,
      data = data,
      family = binomial(),
      control = glm.control(maxit = maxit)
    ),
    warning = function(w) {
      if (grepl("did not converge", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )
}

# The printed distances depend on the arithmetic of the platform the fit ran
# on, so the snapshots keep the sentences around them and not their digits.
mask_score_gap <- function(lines) {
  lines <- gsub(
    "about [0-9.e+-]+ standard errors",
    "about <gap> standard errors",
    lines
  )
  gsub(
    "by up to [0-9.e+-]+ standard errors",
    "by up to <move> standard errors",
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

test_that("a row that repeats another up to rounding adds nothing to the score gap", {
  d <- score_gap_data()
  fit <- score_gap_short_glm(a ~ x1 + x2, d)
  rows <- deli::ee_glm(
    coef(fit),
    X = model.matrix(~ x1 + x2, data = d),
    y = d$a,
    distribution = "binomial",
    link = "logit"
  )
  # Differences near a trillionth of the row are what rounding leaves in rows
  # evaluated beside a covariate far from zero, and they resolve no direction.
  noise <- withr::with_seed(5, rnorm(ncol(rows)))
  near <- rbind(rows, rows[2, ] + 1e-12 * noise)

  expect_equal(ipw_score_gap(near), ipw_score_gap(rows), tolerance = 1e-8)
})

test_that("the score gap is the robust score statistic's square root", {
  # Rows whose sums are far from zero beside their spread, so that the
  # statistic is large beside the number of observations and centering the
  # rows changes it by much more than rounding.
  rows <- withr::with_seed(9, matrix(rnorm(3 * 40, mean = 0.2), 3, 40))
  total <- rowSums(rows)
  direct <- sqrt(drop(total %*% solve(tcrossprod(rows), total)))

  expect_gt(direct, 1)
  expect_equal(ipw_score_gap(rows), direct, tolerance = 1e-10)
})

test_that("the score gap of a covariate near 1e8 is the gap near zero", {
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

  # The covariate becomes `1e8 + x1`, and the intercept moves so that every
  # linear predictor is the one the fit gave. The intercept and the covariate
  # are then nearly the same column, and the direction that separates them is
  # small beside the others but carries a real part of the gap.
  moved <- x
  moved[, "x1"] <- 1e8 + x[, "x1"]
  beta_moved <- c(beta[[1]] - beta[[2]] * 1e8, beta[[2]], beta[[3]])
  rows_moved <- deli::ee_glm(
    beta_moved,
    X = moved,
    y = d$a,
    distribution = "binomial",
    link = "logit"
  )

  gap <- ipw_score_gap(rows)
  expect_gt(gap, 0.5)
  expect_equal(ipw_score_gap(rows_moved), gap, tolerance = 1e-6)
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

test_that("the outcome move is the largest move of an outcome coefficient, in standard errors", {
  skip_on_cran()
  d <- score_gap_data()
  ps <- glm(a ~ x1 + x2, data = d, family = binomial())
  d$w <- wt_ate(ps)
  om <- lm(y ~ a + x1, data = d, weights = w)
  spec <- ipw_spec_binary(ps, om)
  layout <- ipw_theta_layout(spec)
  fit <- ipw(ps, om)$fit
  out <- layout$idx$out
  std.err <- sqrt(diag(fit@variance)[out])

  layout$init <- fit@theta
  expect_identical(ipw_outcome_move(fit, layout), 0)

  layout$init[out] <- fit@theta[out] - c(0.5, 2, -0.25) * std.err
  expect_equal(ipw_outcome_move(fit, layout), 2, tolerance = 1e-12)

  # A coefficient whose standard error has collapsed or is missing is not read.
  collapsed <- fit
  variance <- collapsed@variance
  variance[out[[2]], out[[2]]] <- 0
  collapsed@variance <- variance
  expect_equal(ipw_outcome_move(collapsed, layout), 0.5, tolerance = 1e-12)

  missing <- fit
  variance <- missing@variance
  variance[out[[2]], out[[2]]] <- NA
  missing@variance <- variance
  expect_equal(ipw_outcome_move(missing, layout), 0.5, tolerance = 1e-12)

  # So is one that has not collapsed to zero but is negligible beside the
  # scale of the coefficients it sits among.
  scale <- max(abs(fit@theta[out]), std.err)
  negligible <- fit
  variance <- negligible@variance
  variance[out[[2]], out[[2]]] <- (1e-13 * scale)^2
  negligible@variance <- variance
  expect_equal(ipw_outcome_move(negligible, layout), 0.5, tolerance = 1e-12)

  variance <- fit@variance
  variance[out, out] <- 0
  none <- fit
  none@variance <- variance
  expect_identical(ipw_outcome_move(none, layout), 0)
})

test_that("the outcome move also reads the means and effects ipw() reports", {
  skip_on_cran()
  d <- score_gap_data()
  ps <- glm(a ~ x1 + x2, data = d, family = binomial())
  d$w <- wt_ate(ps)
  om <- lm(y ~ a + x1, data = d, weights = w)
  layout <- ipw_theta_layout(ipw_spec_binary(ps, om))
  fit <- ipw(ps, om)$fit
  idx <- layout$idx
  std.err <- sqrt(diag(fit@variance))

  layout$init <- fit@theta
  layout$init[idx$out] <- fit@theta[idx$out] - 0.5 * std.err[idx$out]
  layout$init[idx$contrast] <- fit@theta[idx$contrast] -
    3 * std.err[idx$contrast]
  expect_equal(ipw_outcome_move(fit, layout), 3, tolerance = 1e-12)

  layout$init[idx$contrast] <- fit@theta[idx$contrast]
  layout$init[idx$mu[[1]]] <- fit@theta[idx$mu[[1]]] + 2 * std.err[idx$mu[[1]]]
  expect_equal(ipw_outcome_move(fit, layout), 2, tolerance = 1e-12)

  # Every mean is read, not only the first.
  second <- layout
  second$init[idx$mu[[1]]] <- fit@theta[idx$mu[[1]]]
  second$init[idx$mu[[2]]] <- fit@theta[idx$mu[[2]]] + 2 * std.err[idx$mu[[2]]]
  expect_equal(ipw_outcome_move(fit, second), 2, tolerance = 1e-12)

  # A reported row whose standard error is negligible beside the scale of the
  # rows reported with it is not read.
  scale <- max(abs(fit@theta[c(idx$mu, idx$contrast)]))
  negligible <- fit
  variance <- negligible@variance
  variance[idx$mu[[1]], idx$mu[[1]]] <- (1e-13 * scale)^2
  negligible@variance <- variance
  expect_equal(ipw_outcome_move(negligible, layout), 0.5, tolerance = 1e-12)

  # The coefficients and the reported rows are each judged on their own scale.
  # A coefficient on a covariate measured in tiny units can be many orders of
  # magnitude above the means, whose standard errors are not negligible for it.
  wide <- fit
  wide@theta[idx$out[[3]]] <- 1e12
  variance <- wide@variance
  variance[idx$out[[3]], idx$out[[3]]] <- 1e22
  wide@variance <- variance
  layout$init <- wide@theta
  layout$init[idx$contrast] <- wide@theta[idx$contrast] -
    3 * std.err[idx$contrast]
  expect_equal(ipw_outcome_move(wide, layout), 3, tolerance = 1e-12)
})

test_that("the outcome move also reads the by-group means and effects", {
  skip_on_cran()
  d <- score_gap_data()
  d$v <- factor(d$x2)
  ps <- glm(a ~ x1 + v, data = d, family = binomial())
  d$w <- wt_ate(ps)
  om <- lm(y ~ a * v + x1, data = d, weights = w)
  layout <- ipw_theta_layout(
    ipw_spec_binary(ps, om, .by = rlang::quo(v))
  )
  fit <- ipw(ps, om, .by = v)$fit
  idx <- layout$idx
  std.err <- sqrt(diag(fit@variance))

  layout$init <- fit@theta
  expect_identical(ipw_outcome_move(fit, layout), 0)

  for (row in idx$by_mu) {
    layout$init <- fit@theta
    layout$init[row] <- fit@theta[row] - 2 * std.err[row]
    expect_equal(ipw_outcome_move(fit, layout), 2, tolerance = 1e-12)
  }

  for (row in idx$by_contrast) {
    layout$init <- fit@theta
    layout$init[row] <- fit@theta[row] - 3 * std.err[row]
    expect_equal(ipw_outcome_move(fit, layout), 3, tolerance = 1e-12)
  }
})

test_that("measuring the score gap raises nothing the psi reports", {
  skip_on_cran()
  withr::local_seed(11)
  n <- 300
  d <- data.frame(x1 = rnorm(n))
  d$a <- rbinom(n, 1, plogis(0.3 * d$x1))
  d$y <- ifelse(d$a == 1, 1L, rbinom(n, 1, 0.4))
  ps <- score_gap_short_glm(a ~ x1, d)
  d$w <- wt_ate(ps)
  om <- glm(
    y ~ a,
    data = d,
    family = quasibinomial(),
    weights = w,
    control = glm.control(epsilon = 1e-15, maxit = 200)
  )
  # An outcome coefficient this large puts the treated arm's mean at one, and
  # a contrast is then undefined at the seed. The psi reports that once, and
  # the solve has to be the call that does.
  spec <- ipw_spec_binary(ps, om)
  spec$outcome$coefs[["a"]] <- 60
  layout <- ipw_theta_layout(spec)
  expect_warning(
    build_ipw_psi(spec, layout)(unname(layout$init)),
    class = "propensity_ipw_contrast_warning"
  )

  expect_no_condition(short <- ipw_score_gaps(spec, layout))
  expect_named(short$gaps, "wt_mod")
})

# ---- the models measured -----------------------------------------------------

test_that("a categorical numerator model is measured on its own rows", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  d <- score_gap_data()
  ps <- nnet::multinom(g ~ x1 + x2, data = d, trace = FALSE)
  numerator <- nnet::multinom(g ~ x2, data = d, trace = FALSE, maxit = 3)
  d$w <- wt_ate(ps, stabilize = numerator)
  om <- lm(y ~ g + x2, data = d, weights = w)

  cnd <- expect_warning(
    ipw(ps, om),
    class = "propensity_ipw_convergence_warning"
  )
  expect_named(cnd$gap, "stabilize")
  expect_gt(cnd$move, 0.01)

  # The same fit given as the propensity score model solves the same equations.
  d$w_own <- wt_ate(numerator)
  own <- score_gaps_at_seed(
    ipw_spec_categorical(numerator, lm(y ~ g, data = d, weights = w_own))
  )
  expect_gt(own$gaps[["wt_mod"]], 1)
  expect_equal(cnd$gap[["stabilize"]], own$gaps[["wt_mod"]], tolerance = 1e-6)
})

test_that("a continuous numerator model is measured on its coefficients' rows alone", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  d <- score_gap_contaminate(score_gap_data())
  ps <- lm(e ~ x1 + x2, data = d)
  numerator <- MASS::rlm(e ~ x2, data = d, acc = 0.5)
  expect_true(numerator$converged)
  d$w <- wt_ate(ps, stabilize = numerator)
  om <- lm(y ~ e + x2, data = d, weights = w)

  cnd <- expect_warning(
    ipw(ps, om),
    class = "propensity_ipw_convergence_warning"
  )
  expect_named(cnd$gap, "stabilize")
  expect_gt(cnd$move, 0.01)

  # The numerator's block also carries the spread of its density, seeded at
  # its exact root, which belongs to no fit. Its coefficients' rows are those
  # of the same fit given as the propensity score model.
  d$w_own <- wt_ate(numerator, stabilize = TRUE)
  own <- score_gaps_at_seed(
    ipw_spec_continuous(numerator, lm(y ~ e, data = d, weights = w_own))
  )
  expect_gt(own$gaps[["wt_mod"]], 0.1)
  expect_equal(cnd$gap[["stabilize"]], own$gaps[["wt_mod"]], tolerance = 1e-6)
})

test_that("ipw() names the second component of a joint treatment when only it stopped short", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  skip_if_not_installed("MASS")
  d <- score_gap_contaminate(score_gap_data())
  ps_g <- nnet::multinom(
    g ~ x1 + x2,
    data = d,
    trace = FALSE,
    reltol = 1e-12,
    maxit = 1000
  )
  ps_e <- MASS::rlm(e ~ g + x1 + x2, data = d, acc = 0.5)
  expect_true(ps_e$converged)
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
  expect_named(cnd$gap, "e")
  expect_gt(cnd$move, 0.01)

  # The dose model's block also carries the spread of its density, seeded at
  # its exact root, which belongs to no fit. Its coefficients' rows are those
  # of the same fit given as the propensity score model of a single dose.
  d$w_own <- wt_ate(ps_e, stabilize = TRUE)
  own <- score_gaps_at_seed(
    ipw_spec_continuous(ps_e, lm(y ~ e, data = d, weights = w_own))
  )
  expect_gt(own$gaps[["wt_mod"]], 0.1)
  expect_equal(cnd$gap[["e"]], own$gaps[["wt_mod"]], tolerance = 1e-6)
})

test_that("ipw() names a joint dose's numerator model that stopped short", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  skip_if_not_installed("MASS")
  d <- score_gap_contaminate(score_gap_data())
  ps_g <- nnet::multinom(
    g ~ x1 + x2,
    data = d,
    trace = FALSE,
    reltol = 1e-12,
    maxit = 1000
  )
  ps_e <- MASS::rlm(e ~ g + x1 + x2, data = d, acc = 1e-10, maxit = 200)
  numerator <- MASS::rlm(e ~ g, data = d, acc = 0.5)
  expect_true(numerator$converged)
  d$w <- wt_joint(
    wt_ate(ps_g),
    wt_ate(ps_e, stabilize = numerator),
    exposure_type = c("categorical", "continuous")
  )
  om <- lm(y ~ g + e + x1 + x2, data = d, weights = w)
  models <- joint_wt_models(g = ps_g, e = ps_e)

  cnd <- expect_warning(
    ipw(models, om),
    class = "propensity_ipw_convergence_warning"
  )
  expect_named(cnd$gap, "the numerator model of e")
  expect_gt(cnd$move, 0.01)

  # The numerator's block also carries the spread of its density, which
  # belongs to no fit, so its gap is that of the same fit given as the
  # propensity score model of a single dose.
  d$w_own <- wt_ate(numerator, stabilize = TRUE)
  own <- score_gaps_at_seed(
    ipw_spec_continuous(numerator, lm(y ~ e, data = d, weights = w_own))
  )
  expect_gt(own$gaps[["wt_mod"]], 0.1)
  expect_equal(
    cnd$gap[["the numerator model of e"]],
    own$gaps[["wt_mod"]],
    tolerance = 1e-6
  )
})

test_that("ipw() names a joint component's numerator model that stopped short", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  d <- score_gap_data()
  ps_g <- nnet::multinom(
    g ~ x1 + x2,
    data = d,
    trace = FALSE,
    reltol = 1e-12,
    maxit = 1000
  )
  ps_e <- lm(e ~ g + x1 + x2, data = d)
  numerator <- nnet::multinom(g ~ x2, data = d, trace = FALSE, maxit = 3)
  probabilities <- unname(stats::predict(ps_g, type = "probs"))
  colnames(probabilities) <- ps_g$lev
  d$w <- wt_joint(
    wt_ate(
      probabilities,
      d$g,
      exposure_type = "categorical",
      stabilize = numerator
    ),
    wt_ate(ps_e, stabilize = TRUE),
    exposure_type = c("categorical", "continuous")
  )
  om <- lm(y ~ g + e + x1 + x2, data = d, weights = w)
  models <- joint_wt_models(g = ps_g, e = ps_e)

  cnd <- expect_warning(
    ipw(models, om),
    class = "propensity_ipw_convergence_warning"
  )
  expect_named(cnd$gap, "the numerator model of g")
  expect_gt(cnd$move, 0.01)
  message <- cli::ansi_strip(conditionMessage(cnd))
  expect_match(
    message,
    "The numerator model of `g`, a <multinom> fit",
    fixed = TRUE
  )
  expect_score_gap_snapshot(ipw(models, om))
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
  expect_gt(cnd$move, 0.01)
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
  expect_gt(cnd$move, 0.01)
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
  expect_gt(cnd$move, 0.01)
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
  expect_gt(cnd$move, 0.01)
})

test_that("ipw() names a numerator model that stopped short and not the propensity score model", {
  skip_on_cran()
  d <- score_gap_data()
  ps <- glm(a ~ x1 + x2, data = d, family = binomial())
  d$w <- wt_ate(ps, stabilize = score_gap_short_glm(a ~ x1, d))
  om <- lm(y ~ a + x1 + x2, data = d, weights = w)

  cnd <- expect_warning(
    ipw(ps, om),
    class = "propensity_ipw_convergence_warning"
  )
  expect_named(cnd$gap, "stabilize")
  expect_gt(cnd$gap[["stabilize"]], 0.1)
  expect_gt(cnd$move, 0.01)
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
  expect_gt(cnd$move, 0.01)

  # One line for each model, and one remedy for the one class they share.
  message <- cli::ansi_strip(conditionMessage(cnd))
  expect_length(gregexpr("a <glm> fit", message, fixed = TRUE)[[1]], 2L)
  expect_length(gregexpr("glm.control", message, fixed = TRUE)[[1]], 1L)

  # The snapshot masks the figures, so they are read against the fields here.
  message <- gsub("\\s+", " ", message)
  printed_gaps <- regmatches(
    message,
    gregexpr("about [^ ]+ standard errors", message)
  )[[1]]
  expect_identical(
    printed_gaps,
    sprintf("about %s standard errors", format(signif(cnd$gap, 2)))
  )
  expect_match(
    message,
    sprintf("by up to %s standard errors", format(signif(cnd$move, 2))),
    fixed = TRUE
  )
  expect_score_gap_snapshot(ipw(ps, om))
})

test_that("ipw() warns when a robust dose model stopped short", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  d <- score_gap_contaminate(score_gap_data())
  ps <- MASS::rlm(e ~ x1 + x2, data = d, acc = 0.5)
  expect_true(ps$converged)
  d$w <- wt_ate(ps, stabilize = TRUE)
  om <- lm(y ~ e, data = d, weights = w)

  cnd <- expect_warning(
    ipw(ps, om),
    class = "propensity_ipw_convergence_warning"
  )
  expect_named(cnd$gap, "wt_mod")
  expect_gt(cnd$gap[["wt_mod"]], 0.1)
  expect_gt(cnd$move, 0.01)
  expect_score_gap_snapshot(ipw(ps, om))
})

test_that("ipw() warns when the effect it reports moved, whatever the outcome model's parameterization", {
  skip_on_cran()
  d <- score_gap_age_data()
  ps <- score_gap_short_glm(a ~ x1 + x2 + age, d, maxit = 3)
  d$w <- wt_ate(ps)

  # With the interaction on `age` as measured, every coefficient of the
  # outcome model moves by less than a hundredth of its standard error, while
  # the difference, a combination of them, moves by more. Centering `age`
  # reports the same difference.
  for (formula in list(y ~ a * age, y ~ a * I(age - 50))) {
    om <- lm(formula, data = d, weights = w)
    cnd <- expect_warning(
      ipw(ps, om),
      class = "propensity_ipw_convergence_warning"
    )
    expect_named(cnd$gap, "wt_mod")

    res <- muffle_convergence_warning(ipw(ps, om))$value
    diff <- res$estimates[res$estimates$effect == "diff", ]
    seed <- mean(
      stats::predict(om, transform(d, a = 1)) -
        stats::predict(om, transform(d, a = 0))
    )
    diff_move <- abs(diff$estimate - seed) / diff$std.err
    expect_gt(diff_move, 0.01)
    expect_gte(cnd$move, diff_move - 1e-8)
  }

  om <- lm(y ~ a * age, data = d, weights = w)
  res <- muffle_convergence_warning(ipw(ps, om))$value
  out <- ipw_theta_layout(ipw_spec_binary(ps, om))$idx$out
  coefficient_move <- max(
    abs(res$fit@theta[out] - coef(om)) / sqrt(diag(res$fit@variance)[out])
  )
  expect_lt(coefficient_move, 0.01)
})

test_that("ipw() warns when the outcome model moved just over a hundredth of a standard error", {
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
  expect_gt(cnd$move, 0.01)
  expect_lt(cnd$move, 0.02)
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

test_that("ipw() does not warn when the outcome model moved just under a hundredth of a standard error", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  d <- score_gap_data()
  ps <- MASS::rlm(e ~ x1 + x2, data = d, acc = 0.5, psi = MASS::psi.bisquare)
  expect_true(ps$converged)
  d$w <- wt_ate(ps, stabilize = TRUE)
  om <- lm(y ~ e, data = d, weights = w)
  spec <- ipw_spec_continuous(ps, om)

  # The model is short of its root by more than the tolerance, so the move of
  # the outcome model is what decides.
  short <- score_gaps_at_seed(spec)
  expect_named(short$gaps, "wt_mod")
  expect_gt(short$gaps[["wt_mod"]], 0.01)

  res <- expect_no_warning(ipw(ps, om))
  move <- score_gap_move(res, spec)
  expect_lt(move, 0.01)
  expect_gt(move, 0.005)
})

test_that("ipw() does not warn for a binomial model with no finite root", {
  skip_on_cran()
  d <- score_gap_sparse_data(30)
  controls <- list(
    defaults = glm.control(),
    tight = glm.control(epsilon = 1e-12, maxit = 100)
  )
  for (control in names(controls)) {
    ps <- glm(
      a ~ x1 + r,
      data = d,
      family = binomial(),
      control = controls[[control]]
    )
    d$w <- wt_ate(ps)
    om <- lm(y ~ a, data = d, weights = w)

    res <- expect_no_warning(ipw(ps, om))
    diff <- res$estimates$estimate[res$estimates$effect == "diff"]
    expect_equal(diff, coef(om)[["a"]], tolerance = 1e-7, ignore_attr = TRUE)
  }
})

test_that("a binomial model with no finite root reads short of it however tightly it is fit", {
  skip_on_cran()
  d <- score_gap_sparse_data(30)
  ps <- glm(
    a ~ x1 + r,
    data = d,
    family = binomial(),
    control = glm.control(epsilon = 1e-12, maxit = 100)
  )
  d$w <- wt_ate(ps)
  om <- lm(y ~ a, data = d, weights = w)

  # The gap is the same; the outcome model's move is what keeps the warning
  # back.
  short <- score_gaps_at_seed(ipw_spec_binary(ps, om))
  expect_named(short$gaps, "wt_mod")
  expect_gt(short$gaps[["wt_mod"]], 4)
})

test_that("ipw() does not warn for a multinomial model with no finite root", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  d <- score_gap_sparse_data(10)
  ps <- nnet::multinom(g ~ x1 + r, data = d, trace = FALSE)
  d$w <- wt_ate(ps)
  om <- lm(y ~ g, data = d, weights = w)

  # A model this close to separation can leave the solve with other things to
  # report, which are beside the point here. The solve has to finish, so that
  # the move it made is what keeps the warning back.
  seen <- new.env(parent = emptyenv())
  seen$warned <- FALSE
  res <- withCallingHandlers(
    ipw(ps, om),
    warning = function(cnd) {
      if (inherits(cnd, "propensity_ipw_convergence_warning")) {
        seen$warned <- TRUE
      }
      invokeRestart("muffleWarning")
    }
  )
  expect_s3_class(res, "ipw")
  expect_true(all(is.finite(res$estimates$estimate)))
  expect_false(seen$warned)
  short <- score_gaps_at_seed(ipw_spec_categorical(ps, om))
  expect_named(short$gaps, "wt_mod")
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
