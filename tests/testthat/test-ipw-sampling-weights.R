# Sampling (survey) weights in `ipw()`.
#
# The propensity score model is fit with the sampling weights as case weights,
# the weight function is handed the same vector through `.sampling_weights`,
# and the outcome model is fit with the weights that returns, which are the
# balancing weights times the sampling weights. `ipw()` reads the sampling
# weights back off the propensity score model and multiplies every unit's
# estimating functions by its sampling weight, which is the pseudo-likelihood
# sandwich WeightIt computes for `s.weights`.

# ---- data -------------------------------------------------------------------

# A binary and a three-level treatment confounded by the covariates, an outcome
# that depends on the binary one, and sampling weights that depend on the
# covariates too, rescaled to a mean of 3 so that a result that silently
# normalised them would show. The reference numbers below were computed with
# WeightIt 2.2.0 on exactly this design.
ipw_sampling_data <- local({
  withr::local_seed(2026)
  n <- 500
  x1 <- rnorm(n)
  x2 <- rbinom(n, 1, 0.4)
  x3 <- runif(n)
  z <- rbinom(n, 1, plogis(-0.3 + 0.8 * x1 - 0.5 * x2 + 0.6 * x3))
  pr <- cbind(1, exp(0.5 * x1 + 0.3 * x2), exp(-0.4 * x1 + 0.7 * x3))
  pr <- pr / rowSums(pr)
  zm <- factor(apply(pr, 1, function(p) sample(c("a", "b", "c"), 1, prob = p)))
  a <- 1 + 0.7 * x1 - 0.4 * x2 + 0.5 * x3 + rnorm(n, sd = 1.2)
  y <- 1 + 2 * z + 1.5 * x1 - x2 + 0.5 * x3 + rnorm(n)
  s <- exp(0.6 * x1 + 0.4 * x2 + rnorm(n, sd = 0.4))
  s <- s / mean(s) * 3
  data.frame(
    x1,
    x2,
    x3,
    z,
    zm,
    a,
    y,
    s,
    yb = as.integer(y > stats::median(y)),
    g = factor(x2, levels = c(0, 1), labels = c("low", "high"))
  )
})

# The propensity score model fit with the sampling weights as case weights, the
# way the documentation asks for. The weights are a column of the data so that
# the fit can be refit from its own call.
ipw_sampling_ps <- function(
  data = ipw_sampling_data,
  weights = data$s,
  na.action = stats::na.omit
) {
  data$w_fit <- weights
  stats::glm(
    z ~ x1 + x2 + x3,
    data = data,
    weights = w_fit,
    family = stats::quasibinomial(),
    na.action = na.action,
    control = stats::glm.control(epsilon = 1e-14, maxit = 100)
  )
}

ipw_sampling_multinom <- function(data = ipw_sampling_data, weights = data$s) {
  data$w_fit <- weights
  nnet::multinom(
    zm ~ x1 + x2 + x3,
    data = data,
    weights = w_fit,
    trace = FALSE,
    reltol = 1e-14,
    abstol = 1e-14,
    maxit = 1000
  )
}

ipw_sampling_wt_fns <- list(
  ate = wt_ate,
  att = wt_att,
  ato = wt_ato
)

# The whole chain for one estimand: the weighted propensity score model, the
# sampling-weighted balancing weights, the outcome model fit with them, and
# `ipw()` on the pair.
ipw_sampling_fit <- function(
  estimand = "ate",
  data = ipw_sampling_data,
  weights = data$s,
  formula = y ~ z,
  outcome = "linear",
  ...,
  se_method = "mestimation"
) {
  ps_mod <- ipw_sampling_ps(data = data, weights = weights)
  data$wts <- ipw_sampling_wt_fns[[estimand]](
    ps_mod,
    ...,
    .sampling_weights = weights
  )
  outcome_mod <- if (identical(outcome, "linear")) {
    stats::lm(formula, data = data, weights = wts)
  } else {
    stats::glm(
      formula,
      data = data,
      weights = wts,
      family = stats::quasibinomial(),
      control = stats::glm.control(epsilon = 1e-14, maxit = 100)
    )
  }

  list(
    ps_mod = ps_mod,
    wts = data$wts,
    outcome_mod = outcome_mod,
    fit = ipw(ps_mod, outcome_mod, se_method = se_method)
  )
}

ipw_sampling_row <- function(fit, effect, contrast = NULL) {
  est <- fit$estimates
  keep <- est$effect == effect
  if (!is.null(contrast)) {
    keep <- keep & est$contrast == contrast
  }
  if ("group" %in% names(est)) {
    keep <- keep & est$group == "overall"
  }
  est[keep, , drop = FALSE]
}

# ---- agreement with WeightIt ------------------------------------------------

# WeightIt fits the propensity score model with `s.weights` as case weights,
# fits the outcome model with `$weights * $s.weights`, and multiplies every
# estimating function of a unit by its sampling weight, so its
# `vcov = "asympt"` standard error is an independent implementation of the
# sandwich `ipw()` reports. A hand-built stacked sandwich reproduces WeightIt's
# to about 1e-9 on this design. `ipw()` reports the difference of the two
# counterfactual means, which for `y ~ z` is the coefficient of `z`.

test_that("binary sampling-weighted ipw() matches WeightIt's M-estimation", {
  skip_on_cran()
  skip_if_not_installed("WeightIt", "2.0.0")
  dat <- ipw_sampling_data

  reference <- list(
    ate = c(1.9474116970, 0.1199806821),
    att = c(1.7842520645, 0.1437332446),
    ato = c(1.9775209804, 0.1148541690)
  )

  for (estimand in names(reference)) {
    ours <- ipw_sampling_fit(estimand)
    theirs_wt <- WeightIt::weightit(
      z ~ x1 + x2 + x3,
      data = dat,
      method = "glm",
      s.weights = "s",
      estimand = toupper(estimand)
    )
    theirs <- WeightIt::lm_weightit(
      y ~ z,
      data = dat,
      weightit = theirs_wt,
      vcov = "asympt"
    )

    # The premise of the comparison: both packages weight by the same numbers.
    expect_equal(
      as.numeric(ours$wts),
      theirs_wt$weights * theirs_wt$s.weights,
      tolerance = 1e-8,
      ignore_attr = TRUE
    )

    row <- ipw_sampling_row(ours$fit, "diff")
    expect_equal(
      row$estimate,
      unname(coef(theirs)[["z"]]),
      tolerance = 1e-8
    )
    expect_equal(
      row$std.err,
      sqrt(vcov(theirs)["z", "z"]),
      tolerance = 1e-6
    )
    expect_equal(row$estimate, reference[[estimand]][[1]], tolerance = 1e-8)
    expect_equal(row$std.err, reference[[estimand]][[2]], tolerance = 1e-6)
  }
})

test_that("a binary outcome's log odds ratio matches WeightIt's", {
  skip_on_cran()
  skip_if_not_installed("WeightIt", "2.0.0")
  dat <- ipw_sampling_data

  ours <- ipw_sampling_fit("ate", formula = yb ~ z, outcome = "binary")
  theirs_wt <- WeightIt::weightit(
    z ~ x1 + x2 + x3,
    data = dat,
    method = "glm",
    s.weights = "s",
    estimand = "ATE"
  )
  theirs <- WeightIt::glm_weightit(
    yb ~ z,
    data = dat,
    weightit = theirs_wt,
    family = stats::binomial(),
    vcov = "asympt"
  )

  # With the exposure the outcome model's only term, the contrast of the two
  # counterfactual means on the logit scale is the coefficient of `z`.
  row <- ipw_sampling_row(ours$fit, "log(or)")
  expect_equal(row$estimate, unname(coef(theirs)[["z"]]), tolerance = 1e-8)
  expect_equal(row$std.err, sqrt(vcov(theirs)["z", "z"]), tolerance = 1e-6)
  expect_equal(row$estimate, 1.8634367671, tolerance = 1e-8)
  expect_equal(row$std.err, 0.2305509487, tolerance = 1e-6)
})

test_that("categorical sampling-weighted ipw() matches WeightIt's M-estimation", {
  skip_on_cran()
  skip_if_not_installed("WeightIt", "2.0.0")
  skip_if_not_installed("nnet")
  dat <- ipw_sampling_data

  ps_mod <- ipw_sampling_multinom()
  dat$wts <- wt_ate(ps_mod, .sampling_weights = dat$s)
  outcome_mod <- lm(y ~ zm, data = dat, weights = wts)
  ours <- ipw(ps_mod, outcome_mod)

  theirs_wt <- WeightIt::weightit(
    zm ~ x1 + x2 + x3,
    data = dat,
    method = "glm",
    s.weights = "s",
    estimand = "ATE"
  )
  theirs <- WeightIt::lm_weightit(
    y ~ zm,
    data = dat,
    weightit = theirs_wt,
    vcov = "asympt"
  )

  # The two packages fit the multinomial model with different optimizers, so
  # the coefficients, and everything built from them, agree to the precision
  # those optimizers stop at rather than to floating-point noise.
  expect_equal(
    as.numeric(dat$wts),
    theirs_wt$weights * theirs_wt$s.weights,
    tolerance = 1e-5,
    ignore_attr = TRUE
  )
  for (level in c("b", "c")) {
    row <- ipw_sampling_row(ours, "diff", paste(level, "vs a"))
    term <- paste0("zm", level)
    expect_equal(row$estimate, unname(coef(theirs)[[term]]), tolerance = 1e-5)
    expect_equal(row$std.err, sqrt(vcov(theirs)[term, term]), tolerance = 1e-4)
  }
})

# ---- invariance -------------------------------------------------------------

test_that("unit sampling weights reproduce the unweighted fit exactly", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ones <- rep(1, nrow(dat))

  for (estimand in names(ipw_sampling_wt_fns)) {
    with_ones <- ipw_sampling_fit(estimand, weights = ones)

    ps_mod <- glm(
      z ~ x1 + x2 + x3,
      data = dat,
      family = quasibinomial(),
      control = glm.control(epsilon = 1e-14, maxit = 100)
    )
    dat$wts <- ipw_sampling_wt_fns[[estimand]](ps_mod)
    outcome_mod <- lm(y ~ z, data = dat, weights = wts)
    without <- ipw(ps_mod, outcome_mod)

    expect_identical(with_ones$fit$estimates, without$estimates)
  }
})

test_that("unit sampling weights reproduce the unweighted categorical fit", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- ipw_sampling_data
  ones <- rep(1, nrow(dat))

  ps_ones <- ipw_sampling_multinom(weights = ones)
  dat$wts_ones <- wt_ate(ps_ones, stabilize = TRUE, .sampling_weights = ones)
  with_ones <- ipw(ps_ones, lm(y ~ zm, data = dat, weights = wts_ones))

  ps_mod <- nnet::multinom(
    zm ~ x1 + x2 + x3,
    data = dat,
    trace = FALSE,
    reltol = 1e-14,
    abstol = 1e-14,
    maxit = 1000
  )
  dat$wts <- wt_ate(ps_mod, stabilize = TRUE)
  without <- ipw(ps_mod, lm(y ~ zm, data = dat, weights = wts))

  expect_identical(with_ones$estimates, without$estimates)
})

test_that("rescaling the sampling weights leaves estimates and errors alone", {
  skip_on_cran()
  dat <- ipw_sampling_data

  for (estimand in names(ipw_sampling_wt_fns)) {
    base <- ipw_sampling_fit(estimand)
    scaled <- ipw_sampling_fit(estimand, weights = 10 * dat$s)

    # The standard errors are read off a numerical derivative whose step is
    # fixed in absolute terms, so they agree to the precision of that step
    # rather than to the precision of the estimates.
    expect_equal(
      scaled$fit$estimates$estimate,
      base$fit$estimates$estimate,
      tolerance = 1e-8
    )
    expect_equal(
      scaled$fit$estimates$std.err,
      base$fit$estimates$std.err,
      tolerance = 1e-5
    )
  }
})

test_that("rescaling the sampling weights leaves a categorical fit alone", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- ipw_sampling_data

  fit_with <- function(s) {
    ps_mod <- ipw_sampling_multinom(weights = s)
    dat$wts <- wt_ate(ps_mod, stabilize = TRUE, .sampling_weights = s)
    ipw(ps_mod, lm(y ~ zm + x1, data = dat, weights = wts))
  }
  base <- fit_with(dat$s)
  scaled <- fit_with(10 * dat$s)

  expect_equal(
    scaled$estimates$estimate,
    base$estimates$estimate,
    tolerance = 1e-6
  )
  expect_equal(
    scaled$estimates$std.err,
    base$estimates$std.err,
    tolerance = 1e-5
  )
})

test_that("a stabilized sampling-weighted ATE estimates the weighted share", {
  skip_on_cran()
  dat <- ipw_sampling_data

  stabilized <- ipw_sampling_fit("ate", formula = y ~ z + x1, stabilize = TRUE)

  expect_true(is_stabilized(stabilized$wts))
  expect_true(is_sampling_weighted(stabilized$wts))

  # The stabilizer the system estimates is the sampling-weighted share of the
  # exposed units, the share the weights were built with.
  expect_equal(
    unname(coef(stabilized$fit$fit)[["stab_pi"]]),
    weighted.mean(dat$z, dat$s),
    tolerance = 1e-10
  )

  # The marginal means standardize the counterfactual predictions over the
  # sampling-weighted sample.
  beta <- coef(stabilized$outcome_mod)
  pred1 <- beta[["(Intercept)"]] + beta[["z"]] + beta[["x1"]] * dat$x1
  pred0 <- beta[["(Intercept)"]] + beta[["x1"]] * dat$x1
  expect_equal(
    ipw_sampling_row(stabilized$fit, "mean", "1")$estimate,
    weighted.mean(pred1, dat$s),
    tolerance = 1e-8
  )
  expect_equal(
    ipw_sampling_row(stabilized$fit, "mean", "0")$estimate,
    weighted.mean(pred0, dat$s),
    tolerance = 1e-8
  )

  # With the exposure the outcome model's only term, its coefficients are the
  # weighted means of the two arms, which a constant per arm does not move. The
  # effect is then the unstabilized one, and so is its error, since it does not
  # depend on the stabilizer the system estimates beside it.
  saturated <- ipw_sampling_fit("ate", stabilize = TRUE)
  unstabilized <- ipw_sampling_fit("ate")
  expect_equal(
    ipw_sampling_row(saturated$fit, "diff")$estimate,
    ipw_sampling_row(unstabilized$fit, "diff")$estimate,
    tolerance = 1e-8
  )
  expect_equal(
    ipw_sampling_row(saturated$fit, "diff")$std.err,
    ipw_sampling_row(unstabilized$fit, "diff")$std.err,
    tolerance = 1e-6
  )
})

test_that("a categorical stabilizer is the sampling-weighted level share", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- ipw_sampling_data

  ps_mod <- ipw_sampling_multinom()
  dat$wts <- wt_ate(ps_mod, stabilize = TRUE, .sampling_weights = dat$s)
  fit <- ipw(ps_mod, lm(y ~ zm + x1, data = dat, weights = wts))

  shares <- tapply(dat$s, dat$zm, sum) / sum(dat$s)
  expect_equal(
    unname(coef(fit$fit)[c("stab_b", "stab_c")]),
    unname(as.numeric(shares[c("b", "c")])),
    tolerance = 1e-10
  )
})

# ---- the hand-built sandwich ------------------------------------------------

# A central-difference Jacobian of the summed estimating functions. Its negative
# is the bread of a sandwich written out here, independently of the derivatives
# `ipw()` takes of its own stacked system.
ipw_sampling_jacobian <- function(fun, x, h = 1e-6) {
  vapply(
    seq_along(x),
    function(j) {
      e <- replace(numeric(length(x)), j, h)
      (fun(x + e) - fun(x - e)) / (2 * h)
    },
    numeric(length(fun(x)))
  )
}

test_that("sampling-weighted .by strata match a hand-built stacked sandwich", {
  skip_on_cran()
  dat <- ipw_sampling_data

  fits <- ipw_sampling_fit("ate", formula = y ~ z * g + x1)
  ours <- ipw(fits$ps_mod, fits$outcome_mod, .by = g)

  X <- model.matrix(~ x1 + x2 + x3, dat)
  out_formula <- ~ z * g + x1
  Xo <- model.matrix(out_formula, dat)
  X1 <- model.matrix(out_formula, transform(dat, z = 1))
  X0 <- model.matrix(out_formula, transform(dat, z = 0))
  s <- dat$s
  z <- dat$z
  y <- dat$y
  strata <- levels(dat$g)
  ind <- vapply(strata, function(v) as.numeric(dat$g == v), numeric(nrow(dat)))

  # Every row of a unit times its sampling weight: the propensity score's
  # binomial score, the outcome model's weighted least-squares score, and the
  # stratum means of the two counterfactual predictions.
  psi <- function(theta) {
    b <- theta[1:4]
    g <- theta[5:9]
    m <- theta[10:13]
    e <- plogis(drop(X %*% b))
    w <- z / e + (1 - z) / (1 - e)
    pred1 <- drop(X1 %*% g)
    pred0 <- drop(X0 %*% g)
    cbind(
      s * (z - e) * X,
      s * w * (y - drop(Xo %*% g)) * Xo,
      s * ind[, 1] * (pred1 - m[[1]]),
      s * ind[, 1] * (pred0 - m[[2]]),
      s * ind[, 2] * (pred1 - m[[3]]),
      s * ind[, 2] * (pred0 - m[[4]])
    )
  }

  beta <- coef(fits$ps_mod)
  gamma <- coef(fits$outcome_mod)
  pred1 <- drop(X1 %*% gamma)
  pred0 <- drop(X0 %*% gamma)
  means <- c(
    weighted.mean(pred1, s * ind[, 1]),
    weighted.mean(pred0, s * ind[, 1]),
    weighted.mean(pred1, s * ind[, 2]),
    weighted.mean(pred0, s * ind[, 2])
  )
  theta <- c(beta, gamma, means)
  expect_lt(max(abs(colSums(psi(theta)))), 1e-6)

  bread <- -ipw_sampling_jacobian(function(t) colSums(psi(t)), theta)
  meat <- crossprod(psi(theta))
  vcov_hand <- solve(bread) %*% meat %*% t(solve(bread))

  est <- ours$estimates
  for (v in seq_along(strata)) {
    group <- paste("g =", strata[[v]])
    at <- 9 + 2 * (v - 1)
    contrast <- numeric(length(theta))
    contrast[at + 1] <- 1
    contrast[at + 2] <- -1

    row <- est[est$effect == "diff" & est$group == group, , drop = FALSE]
    expect_equal(row$estimate, means[[2 * v - 1]] - means[[2 * v]])
    expect_equal(
      row$std.err,
      sqrt(drop(t(contrast) %*% vcov_hand %*% contrast)),
      tolerance = 1e-6
    )

    mean1 <- est[
      est$effect == "mean" & est$group == group & est$contrast == "1",
    ]
    expect_equal(mean1$estimate, means[[2 * v - 1]], tolerance = 1e-8)
    expect_equal(
      mean1$std.err,
      sqrt(vcov_hand[at + 1, at + 1]),
      tolerance = 1e-6
    )
  }

  # The difference between the strata's effects, read off the same sandwich.
  em <- numeric(length(theta))
  em[12:13] <- c(1, -1)
  em[10:11] <- c(-1, 1)
  row <- est[est$effect == "diff" & est$group == "g = high vs g = low", ]
  expect_equal(
    row$std.err,
    sqrt(drop(t(em) %*% vcov_hand %*% em)),
    tolerance = 1e-6
  )
})

test_that("an ATT .by request standardizes strata over the sampling-weighted tilt", {
  skip_on_cran()
  dat <- ipw_sampling_data

  fits <- ipw_sampling_fit("att", formula = y ~ z * g + x1)
  ours <- ipw(fits$ps_mod, fits$outcome_mod, .by = g)

  gamma <- coef(fits$outcome_mod)
  out_formula <- ~ z * g + x1
  pred1 <- drop(model.matrix(out_formula, transform(dat, z = 1)) %*% gamma)
  pred0 <- drop(model.matrix(out_formula, transform(dat, z = 0)) %*% gamma)
  e <- as.numeric(fitted(fits$ps_mod))

  est <- ours$estimates
  for (v in levels(dat$g)) {
    tilt <- dat$s * e * (dat$g == v)
    row <- est[est$effect == "diff" & est$group == paste("g =", v), ]
    expect_equal(
      row$estimate,
      weighted.mean(pred1, tilt) - weighted.mean(pred0, tilt),
      tolerance = 1e-8
    )
  }
})

# ---- categorical fits with covariates ---------------------------------------

# The counterfactual prediction of every unit at each level of the three-level
# exposure, from an outcome model's coefficients and the formula it was fit
# with. The exposure is set as a factor over all three levels, so each design
# keeps every column the fitted one has.
ipw_sampling_level_preds <- function(outcome_mod, formula, data) {
  gamma <- coef(outcome_mod)
  levs <- levels(data$zm)
  preds <- lapply(levs, function(l) {
    d <- data
    d$zm <- factor(l, levels = levs)
    drop(model.matrix(formula, d) %*% gamma)
  })
  names(preds) <- levs
  preds
}

ipw_sampling_level_row <- function(fit, effect, contrast, group = "overall") {
  est <- fit$estimates
  keep <- est$effect == effect & est$contrast == contrast
  if ("group" %in% names(est)) {
    keep <- keep & est$group == group
  }
  est[keep, , drop = FALSE]
}

test_that("categorical marginal means standardize over the sampling-weighted sample", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_multinom()
  p_b <- fitted(ps_mod)[, "b"]

  # The ate means weight each counterfactual prediction by the sampling weight
  # alone, and the att means by the sampling weight times the probability of
  # the focal level, which is the tilt the estimand standardizes to.
  cases <- list(
    ate = list(
      wts = wt_ate(ps_mod, .sampling_weights = dat$s),
      population = dat$s
    ),
    att = list(
      wts = wt_att(ps_mod, .focal_level = "b", .sampling_weights = dat$s),
      population = dat$s * p_b
    )
  )

  for (case in cases) {
    dat$wts <- case$wts
    outcome_mod <- lm(y ~ zm + x1, data = dat, weights = wts)
    fit <- ipw(ps_mod, outcome_mod)
    preds <- ipw_sampling_level_preds(outcome_mod, ~ zm + x1, dat)

    for (level in names(preds)) {
      expect_equal(
        ipw_sampling_level_row(fit, "mean", level)$estimate,
        weighted.mean(preds[[level]], case$population),
        tolerance = 1e-8
      )
    }
  }
})

test_that("categorical .by strata standardize over the sampling-weighted strata", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_multinom()
  p_b <- fitted(ps_mod)[, "b"]

  cases <- list(
    ate = list(
      wts = wt_ate(ps_mod, .sampling_weights = dat$s),
      population = dat$s
    ),
    att = list(
      wts = wt_att(ps_mod, .focal_level = "b", .sampling_weights = dat$s),
      population = dat$s * p_b
    )
  )

  for (case in cases) {
    dat$wts <- case$wts
    outcome_mod <- lm(y ~ zm * g + x1, data = dat, weights = wts)
    fit <- ipw(ps_mod, outcome_mod, .by = g)
    preds <- ipw_sampling_level_preds(outcome_mod, ~ zm * g + x1, dat)

    # Each stratum's mean is the population mean restricted to the stratum: the
    # sampling weight, times the tilt where there is one, times the stratum's
    # indicator, and the sampling weight enters once.
    for (v in levels(dat$g)) {
      group <- paste("g =", v)
      in_stratum <- as.numeric(dat$g == v)
      for (level in names(preds)) {
        expect_equal(
          ipw_sampling_level_row(fit, "mean", level, group)$estimate,
          weighted.mean(preds[[level]], case$population * in_stratum),
          tolerance = 1e-8
        )
      }
    }
  }
})

test_that("a categorical sampling-weighted fit matches a hand-built stacked sandwich", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_multinom()
  dat$wts <- wt_ate(ps_mod, stabilize = TRUE, .sampling_weights = dat$s)
  outcome_mod <- lm(y ~ zm + x1, data = dat, weights = wts)
  ours <- ipw(ps_mod, outcome_mod)

  X <- model.matrix(~ x1 + x2 + x3, dat)
  Z <- vapply(levels(dat$zm), function(l) as.numeric(dat$zm == l), numeric(500))
  out_formula <- ~ zm + x1
  Xo <- model.matrix(out_formula, dat)
  X_cf <- lapply(levels(dat$zm), function(l) {
    model.matrix(out_formula, transform(dat, zm = factor(l, levels(dat$zm))))
  })
  s <- dat$s
  y <- dat$y

  # Every row of a unit times its sampling weight: the multinomial score of the
  # propensity score model, the two free level shares the stabilizer estimates,
  # the outcome model's weighted least-squares score, and the three
  # counterfactual means. The weight is the share of the level a unit took over
  # its probability of taking it.
  psi <- function(theta) {
    b <- theta[1:4]
    c <- theta[5:8]
    share <- theta[9:10]
    gamma <- theta[11:14]
    m <- theta[15:17]
    odds <- cbind(1, exp(drop(X %*% b)), exp(drop(X %*% c)))
    p <- odds / rowSums(odds)
    w <- drop(Z %*% c(1 - sum(share), share)) / rowSums(Z * p)
    preds <- lapply(X_cf, function(x) drop(x %*% gamma))
    cbind(
      s * (Z[, 2] - p[, 2]) * X,
      s * (Z[, 3] - p[, 3]) * X,
      s * (Z[, 2] - share[[1]]),
      s * (Z[, 3] - share[[2]]),
      s * w * (y - drop(Xo %*% gamma)) * Xo,
      s * (preds[[1]] - m[[1]]),
      s * (preds[[2]] - m[[2]]),
      s * (preds[[3]] - m[[3]])
    )
  }

  gamma <- coef(outcome_mod)
  means <- vapply(
    X_cf,
    function(x) weighted.mean(drop(x %*% gamma), s),
    numeric(1)
  )
  theta <- c(
    as.vector(t(coef(ps_mod))),
    colSums(Z[, 2:3] * s) / sum(s),
    gamma,
    means
  )
  # The multinomial fit stops at its optimizer's tolerance rather than at the
  # exact root, which leaves its score a little away from zero.
  expect_lt(max(abs(colSums(psi(theta)))), 1e-4)

  bread <- -ipw_sampling_jacobian(function(t) colSums(psi(t)), theta)
  meat <- crossprod(psi(theta))
  vcov_hand <- solve(bread) %*% meat %*% t(solve(bread))

  levs <- levels(dat$zm)
  for (j in seq_along(levs)) {
    row <- ipw_sampling_level_row(ours, "mean", levs[[j]])
    expect_equal(row$estimate, means[[j]], tolerance = 1e-6)
    expect_equal(
      row$std.err,
      sqrt(vcov_hand[14 + j, 14 + j]),
      tolerance = 1e-5
    )
  }
  for (j in 2:3) {
    contrast <- numeric(length(theta))
    contrast[c(15, 14 + j)] <- c(-1, 1)
    row <- ipw_sampling_level_row(ours, "diff", paste(levs[[j]], "vs a"))
    expect_equal(row$estimate, means[[j]] - means[[1]], tolerance = 1e-6)
    expect_equal(
      row$std.err,
      sqrt(drop(t(contrast) %*% vcov_hand %*% contrast)),
      tolerance = 1e-5
    )
  }
})

test_that("a categorical numerator model fit with the same case weights is accepted", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_multinom()
  dat$w_fit <- dat$s
  num_mod <- nnet::multinom(
    zm ~ x2,
    data = dat,
    weights = w_fit,
    trace = FALSE,
    reltol = 1e-14,
    abstol = 1e-14,
    maxit = 1000
  )
  dat$wts <- wt_ate(ps_mod, stabilize = num_mod, .sampling_weights = dat$s)
  outcome_mod <- lm(y ~ zm * x2, data = dat, weights = wts)

  fit <- ipw(ps_mod, outcome_mod)

  # The numerator's coefficients are the root of its own sampling-weighted
  # score, so the system leaves them where the weighted fit put them, to the
  # precision the multinomial optimizer stops at.
  stab <- coef(fit$fit)[startsWith(names(coef(fit$fit)), "stab_")]
  expect_length(stab, 4)
  expect_equal(
    unname(stab),
    as.vector(t(coef(num_mod))),
    tolerance = 1e-5
  )

  # The outcome model's coefficients move with the numerator's, by as little,
  # so the effects agree with the weighted standardization to that precision.
  preds <- ipw_sampling_level_preds(outcome_mod, ~ zm * x2, dat)
  for (level in c("b", "c")) {
    expect_equal(
      ipw_sampling_level_row(fit, "diff", paste(level, "vs a"))$estimate,
      weighted.mean(preds[[level]], dat$s) - weighted.mean(preds$a, dat$s),
      tolerance = 1e-6
    )
  }
})

test_that("a categorical stratum whose units at a level all have sampling weight zero is refused", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- ipw_sampling_data
  s <- dat$s
  s[dat$g == "high" & dat$zm == "b"] <- 0

  ps_mod <- ipw_sampling_multinom(weights = s)
  dat$wts <- wt_ate(ps_mod, .sampling_weights = s)
  outcome_mod <- lm(y ~ zm * g + x1, data = dat, weights = wts)

  expect_propensity_error(ipw(ps_mod, outcome_mod, .by = g))
  expect_error(
    ipw(ps_mod, outcome_mod, .by = g),
    class = "propensity_ipw_by_levels_error"
  )
})

# ---- a declared joint exposure ----------------------------------------------

test_that("a declared joint exposure through one weighted multinom matches the plain factor", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- ipw_sampling_data
  dat$joint <- causalgenerics::joint_exposure(z = dat$z, g = dat$g)
  dat$plain <- factor(as.character(dat$joint), levels = levels(dat$joint))
  dat$w_fit <- dat$s

  # One multinomial model over the four cells is a categorical fit, whether or
  # not the exposure declares the crossing; the declaration changes which
  # contrasts are reported, not the cell means or their errors.
  fit_cells <- function(exposure) {
    dat$cells <- dat[[exposure]]
    ps_mod <- nnet::multinom(
      cells ~ x1 + x3,
      data = dat,
      weights = w_fit,
      trace = FALSE,
      reltol = 1e-14,
      abstol = 1e-14,
      maxit = 1000
    )
    dat$wts <- wt_ate(ps_mod, .sampling_weights = dat$s)
    outcome_mod <- lm(y ~ cells + x1, data = dat, weights = wts)
    est <- ipw(ps_mod, outcome_mod)$estimates
    est <- est[est$effect == "mean", , drop = FALSE]
    est[match(levels(dat$joint), est$contrast), , drop = FALSE]
  }

  declared <- fit_cells("joint")
  plain <- fit_cells("plain")

  expect_identical(declared$contrast, levels(dat$joint))
  expect_equal(declared$estimate, plain$estimate, tolerance = 1e-10)
  # The two systems stack the same cells under different contrasts, so their
  # derivatives are taken along different directions, and the standard errors
  # agree to the precision of those numerical derivatives.
  expect_equal(declared$std.err, plain$std.err, tolerance = 1e-6)
})

# ---- units of sampling weight zero ------------------------------------------

test_that("units of sampling weight zero drop out of the fit", {
  skip_on_cran()
  dat <- ipw_sampling_data
  s <- dat$s
  s[seq(1, nrow(dat), by = 7)] <- 0

  for (estimand in names(ipw_sampling_wt_fns)) {
    with_zeros <- ipw_sampling_fit(estimand, weights = s, formula = y ~ z + x1)

    kept <- dat[s > 0, , drop = FALSE]
    dropped <- ipw_sampling_fit(
      estimand,
      data = kept,
      weights = kept$s,
      formula = y ~ z + x1
    )

    expect_equal(
      as.numeric(with_zeros$wts)[s == 0],
      rep(0, sum(s == 0))
    )
    expect_equal(
      with_zeros$fit$estimates$estimate,
      dropped$fit$estimates$estimate,
      tolerance = 1e-8
    )
    expect_equal(
      with_zeros$fit$estimates$std.err,
      dropped$fit$estimates$std.err,
      tolerance = 1e-6
    )
  }
})

test_that("the seeds sit at the root of the sampling-weighted system", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- ipw_sampling_data

  # The system is seeded at the fits' own parameters and at the weighted means
  # they imply, so every row whose seed is computed rather than fit sits at its
  # root there. A mean seeded without the sampling weights would leave its row,
  # and the stratum rows seeded beside it, away from zero. The stabilized fits
  # are read without strata, since a marginal stabilizer under `.by` is warned
  # about on its own account; the att fits are read with them.
  expect_rows_at_root <- function(spec) {
    layout <- ipw_theta_layout(spec)
    sums <- rowSums(build_ipw_psi(spec, layout)(layout$init))
    computed <- c(
      layout$idx$stab,
      layout$idx$out,
      layout$idx$mu,
      layout$idx$by_mu
    )
    expect_false(anyNA(sums))
    expect_lt(max(abs(sums[computed])) / spec$n, 1e-10)
  }

  stabilized <- ipw_sampling_fit("ate", formula = y ~ z + x1, stabilize = TRUE)
  expect_rows_at_root(ipw_spec_binary(
    stabilized$ps_mod,
    stabilized$outcome_mod
  ))
  tilted <- ipw_sampling_fit("att", formula = y ~ z * g + x1)
  expect_rows_at_root(ipw_spec_binary(
    tilted$ps_mod,
    tilted$outcome_mod,
    .by = rlang::quo(g)
  ))

  ps_mod <- ipw_sampling_multinom()
  dat$wts <- wt_ate(ps_mod, stabilize = TRUE, .sampling_weights = dat$s)
  outcome_mod <- lm(y ~ zm + x1, data = dat, weights = wts)
  expect_rows_at_root(ipw_spec_categorical(ps_mod, outcome_mod))

  dat$wts <- wt_att(ps_mod, .focal_level = "b", .sampling_weights = dat$s)
  outcome_mod <- lm(y ~ zm * g + x1, data = dat, weights = wts)
  expect_rows_at_root(ipw_spec_categorical(
    ps_mod,
    outcome_mod,
    .by = rlang::quo(g)
  ))
})

test_that("a unit of sampling weight zero contributes zero where its factors are not finite", {
  skip_on_cran()
  dat <- ipw_sampling_data
  # An unexposed unit far out on the first covariate, with sampling weight zero.
  # The fitted score leaves it inside (0, 1), but a value of theta the solver
  # can pass through drives its score to exactly 1, where its balancing weight
  # is infinite and its binomial score divides zero by zero.
  i <- which(dat$z == 0)[[1]]
  dat$x1[[i]] <- 8
  s <- dat$s
  s[[i]] <- 0

  fits <- ipw_sampling_fit("ate", data = dat, weights = s, formula = y ~ z + x1)
  spec <- ipw_spec_binary(fits$ps_mod, fits$outcome_mod)
  layout <- ipw_theta_layout(spec)
  theta <- layout$init
  theta[layout$idx$ps][[2]] <- 6

  e <- plogis(drop(spec$ps$X %*% theta[layout$idx$ps]))
  expect_identical(unname(which(e == 1)), i)
  expect_true(all(e > 0))

  mat <- build_ipw_psi(spec, layout)(theta)
  expect_false(anyNA(mat))
  expect_true(all(is.finite(mat)))
  expect_identical(unname(mat[, i]), rep(0, nrow(mat)))
})

test_that("the sampling-weight products are exactly zero at units of weight zero", {
  # Within the stacked system the outcome rows built from the product weights
  # are zeroed again by column, so a non-finite product there is caught twice.
  # Each helper still owes its own zeros, and the weights the preflight rebuilds
  # pass through the product alone.
  expect_identical(
    ipw_sampling_product(c(Inf, NaN, 2), c(0, 0, 3)),
    c(0, 0, 6)
  )

  rows <- rbind(c(NaN, 1, Inf), c(-Inf, 2, 3))
  expect_identical(
    ipw_sampled_rows(rows, c(0, 1, 0)),
    rbind(c(0, 1, 0), c(0, 2, 0))
  )
  expect_identical(
    ipw_sampling_rows(rows, c(0, 2, 0)),
    rbind(c(0, 2, 0), c(0, 4, 0))
  )
})

test_that("a stratum whose units all have sampling weight zero is refused", {
  skip_on_cran()
  dat <- ipw_sampling_data
  s <- dat$s
  s[dat$g == "high" & dat$z == 1] <- 0

  ps_mod <- ipw_sampling_ps(weights = s)
  dat$wts <- wt_ate(ps_mod, .sampling_weights = s)
  outcome_mod <- lm(y ~ z * g + x1, data = dat, weights = wts)

  # The exposed units of the stratum are all of sampling weight zero, so the
  # population the fit describes holds no exposed unit there.
  expect_propensity_error(ipw(ps_mod, outcome_mod, .by = g))
  expect_error(
    ipw(ps_mod, outcome_mod, .by = g),
    class = "propensity_ipw_by_levels_error"
  )
})

# ---- rows the fits dropped --------------------------------------------------

# A propensity score model fit under `na.exclude` with `.data` the full frame it
# was given, against the same chain fit to the complete rows. `missing` names
# the columns a few values are removed from.
ipw_sampling_padded <- function(missing) {
  dat <- ipw_sampling_data
  for (column in missing) {
    dat[[column]][c(3, 40, 77) + match(column, missing)] <- NA
  }
  complete <- dat[stats::complete.cases(dat), , drop = FALSE]

  ps_padded <- ipw_sampling_ps(data = dat, na.action = stats::na.exclude)
  dat$wts <- wt_ate(ps_padded, .sampling_weights = dat$s)
  out_padded <- lm(y ~ z + x1, data = dat, weights = wts)

  ps_complete <- ipw_sampling_ps(data = complete)
  complete$wts <- wt_ate(ps_complete, .sampling_weights = complete$s)
  out_complete <- lm(y ~ z + x1, data = complete, weights = wts)

  list(
    padded = function() ipw(ps_padded, out_padded, .data = dat),
    reference = function() ipw(ps_complete, out_complete)
  )
}

test_that("the sampling weights follow a fit's rows under na.exclude", {
  skip_on_cran()

  # Values missing from a covariate of the propensity score model alone: the
  # model drops those rows, its weights are missing there, and the outcome
  # model drops the same rows, so the two chains are fit to the same rows.
  fits <- ipw_sampling_padded("x3")
  expect_equal(
    fits$padded()$estimates,
    fits$reference()$estimates,
    tolerance = 1e-8
  )
})

test_that("the sampling weights follow `.data` to the refusal of rows the outcome dropped", {
  skip_on_cran()

  # The outcome model drops rows the propensity score model kept, so the case
  # weights are padded and restricted to the rows `.data` is restricted to,
  # which places them, and the call reaches the refusal M-estimation makes of
  # such a pair with or without sampling weights: solving the propensity score
  # equations again over the rows with an outcome would estimate another model.
  fits <- ipw_sampling_padded(c("x3", "y"))
  expect_error(
    fits$padded(),
    class = "propensity_ipw_rows_mismatch_error"
  )
})

test_that("the refusal of rows the outcome dropped offers no linearization to sampled weights", {
  skip_on_cran()
  dat <- ipw_sampling_data
  dat$y[c(10, 60, 90)] <- NA
  # A column of `.data`, so that the linearization below reads the case weights
  # from its rows.
  dat$w_fit <- dat$s
  ps_mod <- ipw_sampling_ps(data = dat)

  # Plain numbers equal to the balancing weights times the case weights record
  # nothing about sampling weights, but they agree with the weights M-estimation
  # rebuilds, which makes the case weights sampling weights. The linearization
  # refuses such weights, so the refusal of the rows the outcome model dropped
  # does not point to it.
  dat$wts <- as.numeric(wt_ate(ps_mod, .sampling_weights = dat$s))
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)

  err <- expect_error(
    ipw(ps_mod, outcome_mod, .data = dat, estimand = "ate"),
    class = "propensity_ipw_rows_mismatch_error"
  )
  expect_no_match(
    cli::ansi_strip(conditionMessage(err)),
    "linearization",
    fixed = TRUE
  )
  expect_error(
    ipw(
      ps_mod,
      outcome_mod,
      .data = dat,
      estimand = "ate",
      se_method = "linearization"
    ),
    class = "propensity_ipw_ps_weights_error"
  )
})

test_that("the two readers of case weights from `.data` agree", {
  # M-estimation reads a propensity score model's case weights off the fit,
  # padded under `na.exclude` and restricted to the rows of `.data` the models
  # were fit to. The linearization reads them by evaluating the fit's `weights`
  # over those rows. For a fit whose weights are a column of the frame it was
  # given, the two have to be the same sampling weights.
  dat <- ipw_sampling_data
  dat$x3[c(4, 41, 78)] <- NA
  dat$w_fit <- dat$s
  ps_mod <- stats::glm(
    z ~ x1 + x2 + x3,
    data = dat,
    weights = w_fit,
    family = stats::quasibinomial(),
    na.action = stats::na.exclude
  )
  kept <- stats::complete.cases(dat[c("z", "x1", "x2", "x3")])

  from_fit <- ipw_ps_sampling_weights(ps_mod, sum(kept), data_rows = kept)
  from_data <- ipw_read_prior_weights(
    ps_mod,
    dat[kept, , drop = FALSE],
    call = rlang::current_env()
  )
  expect_identical(from_fit, from_data)
  expect_identical(from_fit, dat$s[kept])
})

test_that("a .data whose rows the sampling weights do not cover is refused", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_ps()
  dat$wts <- wt_ate(ps_mod, .sampling_weights = dat$s)
  short <- dat[-(1:5), , drop = FALSE]
  outcome_mod <- lm(y ~ z, data = short, weights = wts)

  # The outcome model was fit to fewer rows than the propensity score model, so
  # its case weights cannot be placed on the rows of `.data`, and the pair is
  # refused as the row mismatch it is.
  expect_propensity_error(ipw(ps_mod, outcome_mod, .data = short))
  expect_error(
    ipw(ps_mod, outcome_mod, .data = short),
    class = "propensity_ipw_rows_mismatch_error"
  )
  expect_identical(
    condition_call_name(ipw(ps_mod, outcome_mod, .data = short)),
    "ipw"
  )
})

test_that("an na.omit fit whose case weights cannot follow `.data` is refused", {
  skip_on_cran()
  dat <- ipw_sampling_data
  dat$x3[c(4, 41)] <- NA
  dat$y[c(10, 60, 90)] <- NA

  # The propensity score model drops the rows its covariate is missing from and
  # keeps no padding for its case weights, so once the outcome model has dropped
  # other rows there is no way to tell which of the case weights belong to the
  # rows of `.data` both models kept. The pair is refused as the row mismatch
  # it is, since the outcome model dropped rows the propensity score model
  # kept, rather than as case weights that disagree with `.data`.
  ps_mod <- ipw_sampling_ps(data = dat, na.action = stats::na.omit)
  kept <- !is.na(dat$x3)
  dat$wts <- NA_real_
  dat$wts[kept] <- wt_ate(ps_mod, .sampling_weights = dat$s[kept])
  outcome_mod <- lm(y ~ z + x1, data = dat, weights = wts)

  expect_propensity_error(ipw(ps_mod, outcome_mod, .data = dat))
  expect_error(
    ipw(ps_mod, outcome_mod, .data = dat),
    class = "propensity_ipw_rows_mismatch_error"
  )
  expect_identical(
    condition_call_name(ipw(ps_mod, outcome_mod, .data = dat)),
    "ipw"
  )
})

# ---- outcome weights that disagree with the propensity score model ----------

test_that("outcome weights built without the sampling weights are diagnosed", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_ps()
  # The model is weighted, but the weight function was not told so, and it
  # never reads sampling weights off a model on its own.
  dat$wts <- wt_ate(ps_mod)
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)

  expect_propensity_error(ipw(ps_mod, outcome_mod))
  err <- expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_weights_mismatch_error"
  )

  # Such weights describe the unweighted sample, which the linearization reads
  # for a binary exposure, so the hint names that reading as well.
  expect_match(
    cli::ansi_strip(conditionMessage(err)),
    "se_method = \"linearization\"",
    fixed = TRUE
  )
  expect_s3_class(
    ipw(ps_mod, outcome_mod, se_method = "linearization"),
    "ipw"
  )
})

test_that("stabilized outcome weights built without the sampling weights are diagnosed", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_ps()
  # Without `.sampling_weights` the stabilizer is the unweighted share of the
  # exposed units, while the weights rebuilt from the weighted model carry the
  # sampling-weighted share, so the two differ by more than the sampling
  # weights.
  dat$wts <- wt_ate(ps_mod, stabilize = TRUE)
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)

  expect_propensity_error(ipw(ps_mod, outcome_mod))
  err <- expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_weights_mismatch_error"
  )
  expect_match(
    cli::ansi_strip(conditionMessage(err)),
    "through `.sampling_weights`",
    fixed = TRUE
  )
})

test_that("stabilized categorical outcome weights built without the sampling weights are diagnosed", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_multinom()
  dat$wts <- wt_ate(ps_mod, stabilize = TRUE)
  outcome_mod <- lm(y ~ zm, data = dat, weights = wts)

  err <- expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_weights_mismatch_error"
  )
  expect_match(
    cli::ansi_strip(conditionMessage(err)),
    "through `.sampling_weights`",
    fixed = TRUE
  )
  # The linearization reads a binary exposure only, so the hint does not name
  # it for a categorical one.
  expect_no_match(
    cli::ansi_strip(conditionMessage(err)),
    "linearization",
    fixed = TRUE
  )
})

test_that("the unsampled outcome weights hint names the linearization only for the estimands it reads", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_ps()
  wt_fns <- list(
    att = wt_att,
    ato = wt_ato,
    atm = wt_atm,
    atu = wt_atu,
    entropy = wt_entropy
  )

  for (estimand in names(wt_fns)) {
    dat$wts <- wt_fns[[estimand]](ps_mod)
    outcome_mod <- lm(y ~ z, data = dat, weights = wts)
    err <- expect_error(
      ipw(ps_mod, outcome_mod),
      class = "propensity_ipw_weights_mismatch_error"
    )
    msg <- cli::ansi_strip(conditionMessage(err))
    # The hint still asks for the sampling weights whatever the estimand.
    expect_match(msg, "through `.sampling_weights`", fixed = TRUE)

    if (estimand %in% c("atu", "entropy")) {
      # The linearization has no influence functions for these estimands and
      # refuses them, so naming it would send the reader back here.
      expect_no_match(msg, "linearization", fixed = TRUE)
      expect_error(
        ipw(ps_mod, outcome_mod, se_method = "linearization"),
        class = "propensity_method_error"
      )
    } else {
      expect_match(msg, "se_method = \"linearization\"", fixed = TRUE)
      expect_s3_class(
        ipw(ps_mod, outcome_mod, se_method = "linearization"),
        "ipw"
      )
    }
  }
})

test_that("the unsampled outcome weights hint leaves the linearization out for a call it refuses", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_ps()
  dat$wts <- wt_ate(ps_mod)

  # Each of these outcome models, and a `.by`, is one the linearization
  # refuses, so naming it would send the reader back to M-estimation.
  expect_hint_omits <- function(err) {
    msg <- cli::ansi_strip(conditionMessage(err))
    expect_match(msg, "through `.sampling_weights`", fixed = TRUE)
    expect_no_match(msg, "linearization", fixed = TRUE)
  }

  refused <- list(
    adjusted = lm(y ~ z + x1, data = dat, weights = wts),
    # A factor exposure, whose no-intercept coding M-estimation reads.
    no_intercept = lm(
      y ~ 0 + z,
      data = transform(dat, z = factor(z)),
      weights = wts
    )
  )
  for (outcome_mod in refused) {
    expect_hint_omits(expect_error(
      ipw(ps_mod, outcome_mod),
      class = "propensity_ipw_weights_mismatch_error"
    ))
    expect_error(
      ipw(ps_mod, outcome_mod, se_method = "linearization"),
      class = "propensity_method_error"
    )
  }

  outcome_mod <- lm(y ~ z * g, data = dat, weights = wts)
  expect_hint_omits(expect_error(
    ipw(ps_mod, outcome_mod, .data = dat, .by = g),
    class = "propensity_ipw_weights_mismatch_error"
  ))
  expect_error(
    ipw(ps_mod, outcome_mod, .data = dat, .by = g, se_method = "linearization"),
    class = "propensity_ipw_by_method_error"
  )
})

test_that("the linearization is offered exactly where it accepts the call", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- glm(z ~ x1 + x2 + x3, data = dat, family = quasibinomial())

  dat$wts <- wt_ate(ps_mod)
  plain <- lm(y ~ z, data = dat, weights = wts)
  expect_true(ipw_linearization_accepts(ps_mod, plain))

  # The linearization refuses weights stabilized on a numerator model, which
  # cannot reach the hint through `ipw()`: such weights are refused before the
  # comparison is made.
  numerator <- glm(z ~ 1, data = dat, family = quasibinomial())
  dat$wts <- wt_ate(ps_mod, stabilize = numerator)
  stabilized <- lm(y ~ z, data = dat, weights = wts)
  expect_error(
    ipw(ps_mod, stabilized, se_method = "linearization"),
    class = "propensity_method_error"
  )
  expect_false(ipw_linearization_accepts(ps_mod, stabilized))
  expect_false(ipw_linearization_accepts(ps_mod, plain, .by = rlang::quo(g)))

  # The hint names the linearization only on that answer.
  observed <- c(1, 2, 4)
  hint <- function(accepts) {
    ipw_sampling_weights_hint(
      unsampled = observed,
      recomputed = observed * c(2, 3, 5),
      observed = observed,
      sampling_weights = c(2, 3, 5),
      sampled_outcome = FALSE,
      exposure_type = "binary",
      linearization_accepts = function() accepts
    )
  }
  expect_match(hint(TRUE), "linearization", fixed = TRUE)
  expect_no_match(hint(FALSE), "linearization", fixed = TRUE)
})

test_that("sampling-weighted outcome weights on an unweighted model are diagnosed", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- glm(z ~ x1 + x2 + x3, data = dat, family = quasibinomial())
  dat$wts <- wt_ate(ps_mod, .sampling_weights = dat$s)
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)

  expect_propensity_error(ipw(ps_mod, outcome_mod))
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_weights_mismatch_error"
  )
})

test_that("sampling-weighted categorical outcome weights on an unweighted model are diagnosed", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_multinom(weights = rep(1, nrow(dat)))
  dat$wts <- wt_ate(ps_mod, .sampling_weights = dat$s)
  outcome_mod <- lm(y ~ zm, data = dat, weights = wts)

  err <- expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_weights_mismatch_error"
  )
  expect_match(
    cli::ansi_strip(conditionMessage(err)),
    "sampling weights as case weights",
    fixed = TRUE
  )
})

test_that("sampling weights proportional to the model's case weights are diagnosed", {
  skip_on_cran()
  dat <- ipw_sampling_data
  # The weight function accepts a model fit with case weights proportional to
  # the sampling weights, but `ipw()` reads the sampling weights off the model,
  # so the two have to be the same vector.
  ps_mod <- ipw_sampling_ps(weights = 2 * dat$s)
  dat$wts <- wt_ate(ps_mod, .sampling_weights = dat$s)
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)

  expect_propensity_error(ipw(ps_mod, outcome_mod))
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_weights_mismatch_error"
  )
})

# ---- numerator models -------------------------------------------------------

test_that("a numerator model fit with the same case weights is accepted", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_ps()
  dat$w_fit <- dat$s
  num_mod <- glm(
    z ~ x2,
    data = dat,
    weights = w_fit,
    family = quasibinomial(),
    control = glm.control(epsilon = 1e-14, maxit = 100)
  )
  dat$wts <- wt_ate(ps_mod, stabilize = num_mod, .sampling_weights = dat$s)
  outcome_mod <- lm(y ~ z * x2, data = dat, weights = wts)

  fit <- ipw(ps_mod, outcome_mod)

  # The numerator's coefficients are the root of its own weighted score, so the
  # system leaves them where the fit put them.
  expect_equal(
    unname(coef(fit$fit)[c("stab_(Intercept)", "stab_x2")]),
    unname(coef(num_mod)),
    tolerance = 1e-8
  )

  beta <- coef(outcome_mod)
  pred1 <- beta[["(Intercept)"]] +
    beta[["z"]] +
    (beta[["x2"]] + beta[["z:x2"]]) * dat$x2
  pred0 <- beta[["(Intercept)"]] + beta[["x2"]] * dat$x2
  expect_equal(
    ipw_sampling_row(fit, "diff")$estimate,
    weighted.mean(pred1, dat$s) - weighted.mean(pred0, dat$s),
    tolerance = 1e-8
  )
})

test_that("a numerator model fit with other case weights is refused", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_ps()
  dat$w_fit <- 2 * dat$s
  num_mod <- glm(z ~ x2, data = dat, weights = w_fit, family = quasibinomial())
  dat$wts <- wt_ate(ps_mod, stabilize = num_mod, .sampling_weights = dat$s)
  outcome_mod <- lm(y ~ z * x2, data = dat, weights = wts)

  expect_propensity_error(ipw(ps_mod, outcome_mod))
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_ps_weights_error"
  )
})

test_that("an unweighted numerator model of a weighted fit is refused", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_ps()
  num_mod <- glm(z ~ x2, data = dat, family = quasibinomial())
  dat$wts <- wt_ate(ps_mod, stabilize = num_mod, .sampling_weights = dat$s)
  outcome_mod <- lm(y ~ z * x2, data = dat, weights = wts)

  expect_propensity_error(ipw(ps_mod, outcome_mod))
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_ps_weights_error"
  )
})

test_that("a categorical numerator model fit with other case weights is refused", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_multinom()
  dat$w_fit <- 2 * dat$s
  num_mod <- nnet::multinom(zm ~ x2, data = dat, weights = w_fit, trace = FALSE)
  dat$wts <- wt_ate(ps_mod, stabilize = num_mod, .sampling_weights = dat$s)
  outcome_mod <- lm(y ~ zm * x2, data = dat, weights = wts)

  expect_propensity_error(ipw(ps_mod, outcome_mod))
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_ps_weights_error"
  )
})

# ---- survey-scale sampling weights ------------------------------------------

test_that("a propensity score model stalled by survey-scale weights is reported as such", {
  skip_on_cran()
  dat <- ipw_sampling_data
  big <- dat$s / mean(dat$s) * 90000

  # Survey weights of this size make the iterations of a weighted binomial fit
  # diverge. The fit stops at coefficients that fit the exposure worse than the
  # intercept alone, and the scores rebuilt from them saturate, which used to be
  # reported as separation.
  ps_mod <- suppressWarnings(ipw_sampling_ps(weights = big))
  expect_false(ps_mod$converged)
  expect_gt(ps_mod$deviance, ps_mod$null.deviance)
  dat$wts <- wt_ate(ps_mod, .sampling_weights = big)
  outcome_mod <- stats::lm(y ~ z, data = dat, weights = wts)

  expect_propensity_error(ipw(ps_mod, outcome_mod))
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_convergence_error"
  )
  expect_identical(condition_call_name(ipw(ps_mod, outcome_mod)), "ipw")

  # The remedy the message gives: the same weights divided by their mean give a
  # fit that converges, and the estimates of the weights of mean three.
  rescaled <- big / mean(big)
  fit_with <- function(s) {
    ps_mod <- ipw_sampling_ps(weights = s)
    dat$wts <- wt_ate(ps_mod, .sampling_weights = s)
    ipw(ps_mod, stats::lm(y ~ z, data = dat, weights = wts))
  }
  fit <- fit_with(rescaled)
  base <- fit_with(dat$s)
  expect_equal(
    fit$estimates$estimate,
    base$estimates$estimate,
    tolerance = 1e-8
  )
  expect_equal(fit$estimates$std.err, base$estimates$std.err, tolerance = 1e-6)
})

test_that("a diverged fit that reports convergence is reported as divergence", {
  skip_on_cran()
  # With weights of mean 1000 on this smaller design the iterations diverge
  # until every fitted value saturates. The deviance then stops changing, so
  # `glm` reports `converged = TRUE` at a deviance far above the null deviance,
  # and the saturated scores used to be reported as separation.
  dat <- local({
    withr::local_seed(4)
    n <- 100
    x1 <- rnorm(n)
    x2 <- rbinom(n, 1, 0.4)
    x3 <- runif(n)
    z <- rbinom(n, 1, plogis(-0.3 + 0.8 * x1 - 0.5 * x2 + 0.6 * x3))
    y <- 1 + 2 * z + 1.5 * x1 + rnorm(n)
    s <- exp(0.6 * x1 + 0.4 * x2 + rnorm(n, sd = 0.4))
    data.frame(x1, x2, x3, z, y, s = s / mean(s) * 1000)
  })
  ps_mod <- suppressWarnings(stats::glm(
    z ~ x1 + x2 + x3,
    data = dat,
    weights = s,
    family = stats::quasibinomial()
  ))
  expect_true(ps_mod$converged)
  expect_gt(ps_mod$deviance, ps_mod$null.deviance)
  dat$wts <- wt_ate(ps_mod, .sampling_weights = dat$s)
  outcome_mod <- stats::lm(y ~ z, data = dat, weights = wts)

  expect_propensity_error(ipw(ps_mod, outcome_mod))
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_convergence_error"
  )
  expect_identical(condition_call_name(ipw(ps_mod, outcome_mod)), "ipw")

  # The remedy the message gives converges and is analyzed.
  dat$s1 <- dat$s / mean(dat$s)
  rescaled <- stats::glm(
    z ~ x1 + x2 + x3,
    data = dat,
    weights = s1,
    family = stats::quasibinomial()
  )
  expect_true(rescaled$converged)
  dat$wts1 <- wt_ate(rescaled, .sampling_weights = dat$s1)
  expect_s3_class(
    ipw(rescaled, stats::lm(y ~ z, data = dat, weights = wts1)),
    "ipw"
  )
})

test_that("a binomial outcome model that diverged is reported as divergence", {
  skip_on_cran()
  # With sampling weights of mean 111 the propensity score model converges,
  # but the binomial outcome model fit with the weights they give diverges, to
  # coefficients of the order of 1e15 and a deviance above its null deviance.
  # The stacked system cannot be evaluated at such coefficients.
  dat <- ipw_sampling_data
  dat$big <- dat$s * 37
  ps_mod <- ipw_sampling_ps(weights = dat$big)
  expect_lt(ps_mod$deviance, ps_mod$null.deviance)
  dat$wts <- wt_ate(ps_mod, .sampling_weights = dat$big)
  outcome_mod <- suppressWarnings(stats::glm(
    yb ~ z,
    data = dat,
    weights = wts,
    family = stats::quasibinomial()
  ))
  expect_gt(outcome_mod$deviance, outcome_mod$null.deviance)

  expect_propensity_error(ipw(ps_mod, outcome_mod))
  for (se_method in c("mestimation", "linearization")) {
    expect_error(
      ipw(ps_mod, outcome_mod, se_method = se_method),
      class = "propensity_ipw_convergence_error"
    )
  }
  expect_identical(condition_call_name(ipw(ps_mod, outcome_mod)), "ipw")

  # The remedy the message gives: the same sampling weights divided by their
  # mean give fits that converge, and the estimates of the weights of mean
  # three.
  fit_with <- function(s) {
    ps_mod <- ipw_sampling_ps(weights = s)
    dat$wts <- wt_ate(ps_mod, .sampling_weights = s)
    outcome_mod <- stats::glm(
      yb ~ z,
      data = dat,
      weights = wts,
      family = stats::quasibinomial()
    )
    ipw(ps_mod, outcome_mod)
  }
  fit <- fit_with(dat$big / mean(dat$big))
  base <- fit_with(dat$s)
  expect_equal(
    fit$estimates$estimate,
    base$estimates$estimate,
    tolerance = 1e-8
  )
  expect_equal(fit$estimates$std.err, base$estimates$std.err, tolerance = 1e-6)

  # Outcome weights that carry no sampling weights have none to rescale, so
  # the remedy is the generic one.
  expect_propensity_error(
    check_ipw_outcome_convergence(outcome_mod, as.numeric(dat$wts))
  )
})

# ---- standard error methods and sampling-weighted outcome weights -----------

test_that("linearization and robust errors refuse sampling-weighted outcome weights", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_ps()
  dat$wts <- wt_ate(ps_mod, .sampling_weights = dat$s)
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)

  # The outcome weights are the balancing weights times the case weights, so
  # the case weights are sampling weights, which neither route has influence
  # functions for. M-estimation takes the same fit.
  expect_propensity_error(
    ipw(ps_mod, outcome_mod, se_method = "linearization")
  )
  for (se_method in c("linearization", "robust")) {
    cnd <- expect_error(
      ipw(ps_mod, outcome_mod, se_method = se_method),
      class = "propensity_ipw_ps_weights_error"
    )
    expect_s3_class(cnd, "propensity_ipw_se_method_unavailable_error")
    expect_identical(
      condition_call_name(ipw(ps_mod, outcome_mod, se_method = se_method)),
      "ipw"
    )
  }
  expect_s3_class(ipw(ps_mod, outcome_mod), "ipw")

  # Weights that record sampling weights are refused whatever the propensity
  # score model was fit with.
  ps_plain <- ipw_sampling_ps(weights = rep(1, nrow(dat)))
  dat$wts_plain <- wt_ate(ps_plain, .sampling_weights = dat$s)
  outcome_plain <- lm(y ~ z, data = dat, weights = wts_plain)
  for (se_method in c("linearization", "robust")) {
    expect_error(
      ipw(ps_plain, outcome_plain, se_method = se_method),
      class = "propensity_ipw_ps_weights_error"
    )
  }
})

test_that("the refusal of sampled outcome weights asks for case weights on an unweighted model", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_plain <- ipw_sampling_ps(weights = rep(1, nrow(dat)))
  dat$wts <- wt_ate(ps_plain, .sampling_weights = dat$s)
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)

  # M-estimation reads the sampling weights off the propensity score model, and
  # this one was fit without case weights, so it refuses these weights too. The
  # refusal asks for the model to be refit with them before it points there.
  expect_propensity_error(
    ipw(ps_plain, outcome_mod, se_method = "linearization")
  )
  err <- expect_error(
    ipw(ps_plain, outcome_mod, se_method = "linearization"),
    class = "propensity_ipw_ps_weights_error"
  )
  message <- cli::ansi_strip(conditionMessage(err))
  expect_match(message, "sampling weights as case weights", fixed = TRUE)
  expect_no_match(message, "reads the case weights", fixed = TRUE)
  expect_error(
    ipw(ps_plain, outcome_mod),
    class = "propensity_ipw_weights_mismatch_error"
  )

  # With case weights on the model the refusal points to M-estimation, which
  # then takes the call.
  ps_mod <- ipw_sampling_ps()
  dat$wts <- wt_ate(ps_mod, .sampling_weights = dat$s)
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)
  err <- expect_error(
    ipw(ps_mod, outcome_mod, se_method = "linearization"),
    class = "propensity_ipw_ps_weights_error"
  )
  expect_match(
    cli::ansi_strip(conditionMessage(err)),
    "reads the case weights",
    fixed = TRUE
  )
  expect_s3_class(ipw(ps_mod, outcome_mod), "ipw")
})

test_that("linearization and robust errors refuse plain outcome weights that multiply in the case weights", {
  skip_on_cran()
  dat <- ipw_sampling_data
  dat$w_fit <- dat$s
  ps_mod <- stats::glm(
    z ~ x1 + x2 + x3,
    data = dat,
    weights = w_fit,
    family = stats::quasibinomial(),
    control = stats::glm.control(epsilon = 1e-14, maxit = 100)
  )

  # Plain numbers that record nothing about sampling weights: the balancing
  # weights times the case weights, and the same product times a constant,
  # which sampling weights proportional to the case weights give.
  dat$wts <- as.numeric(wt_ate(ps_mod)) * dat$s
  dat$wts_scaled <- 4 * dat$wts
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)
  outcome_scaled <- lm(y ~ z, data = dat, weights = wts_scaled)

  expect_propensity_error(
    ipw(ps_mod, outcome_mod, estimand = "ate", se_method = "robust")
  )
  for (se_method in c("linearization", "robust")) {
    for (fit in list(outcome_mod, outcome_scaled)) {
      expect_error(
        ipw(ps_mod, fit, estimand = "ate", se_method = se_method),
        class = "propensity_ipw_ps_weights_error"
      )
      # With `.data` the case weights are read from its rows.
      expect_error(
        ipw(ps_mod, fit, .data = dat, estimand = "ate", se_method = se_method),
        class = "propensity_ipw_ps_weights_error"
      )
    }
  }
})

test_that("linearization and robust errors read the balancing weights alone as the unweighted sample", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_ps()
  dat$wts <- wt_ate(ps_mod)
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)

  # Outcome weights without the case weights describe the unweighted sample,
  # which both routes take and M-estimation, reading the case weights as
  # sampling weights, refuses.
  for (se_method in c("linearization", "robust")) {
    expect_s3_class(ipw(ps_mod, outcome_mod, se_method = se_method), "ipw")
  }
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_weights_mismatch_error"
  )
})

# ---- continuous exposures ---------------------------------------------------

# The dose `a` of the data above modeled on the covariates with the sampling
# weights as case weights, under each class the continuous route stacks. The
# robust fit is made under `wt.method = "case"`, the one that reads its weights
# as case weights, and to a tolerance tight enough that its coefficients sit at
# the root of the score the system writes for them.
ipw_sampling_dose <- function(
  type = c("lm", "glm", "rlm", "gam"),
  data = ipw_sampling_data,
  weights = data$s,
  na.action = stats::na.omit
) {
  type <- match.arg(type)
  data$w_fit <- weights
  switch(
    type,
    lm = stats::lm(
      a ~ x1 + x2 + x3,
      data = data,
      weights = w_fit,
      na.action = na.action
    ),
    glm = stats::glm(
      a ~ x1 + x2 + x3,
      data = data,
      weights = w_fit,
      family = stats::gaussian(),
      na.action = na.action
    ),
    rlm = MASS::rlm(
      a ~ x1 + x2 + x3,
      data = data,
      weights = w_fit,
      wt.method = "case",
      acc = 1e-12,
      maxit = 200,
      na.action = na.action
    ),
    gam = mgcv::gam(
      a ~ s(x1) + x2 + x3,
      data = data,
      weights = w_fit,
      method = "REML",
      na.action = na.action
    )
  )
}

# A numerator model of the dose, fit with the sampling weights as case weights
# unless other weights are given.
ipw_sampling_dose_numerator <- function(
  data = ipw_sampling_data,
  weights = data$s
) {
  data$w_fit <- weights
  stats::lm(a ~ x2, data = data, weights = w_fit)
}

# The weights a dose model gives with the sampling weights handed to the weight
# function, the marginal structural model fit with them, and the `ipw()` fit of
# the two.
ipw_sampling_dose_fit <- function(
  ps_mod,
  data = ipw_sampling_data,
  s = data$s,
  outcome = y ~ a,
  stabilize = TRUE,
  ...,
  .data = NULL
) {
  data$wts <- wt_ate(ps_mod, stabilize = stabilize, ..., .sampling_weights = s)
  outcome_mod <- stats::lm(outcome, data = data, weights = wts)

  list(
    ps_mod = ps_mod,
    wts = data$wts,
    outcome_mod = outcome_mod,
    fit = ipw(ps_mod, outcome_mod, .data = .data, effects = "conditional")
  )
}

# An independent stacked sandwich for a dose with sampling weights, written from
# the estimating equations rather than read from the package. Each unit
# contributes its propensity score model's score, the equation of the spread
# its conditional density is read at, its numerator's equations, and its
# weighted outcome score, every one multiplied by its sampling weight; the bread
# is a central-difference Jacobian of their sum. The root is found here too:
# the model coefficients are the fits' own, and every spread, mean, and outcome
# coefficient is solved for directly.
#
# `ps_score` is a unit's unweighted score at its residual, `penalty` the fixed
# penalty an additive fit subtracts, spread evenly over the units of positive
# sampling weight. `var_form =
# "weightit"` writes the equation of the conditional spread the way WeightIt
# does, `s r^2 - sigma^2` with `s` normalized to a mean of one, in place of
# `s (r^2 - sigma^2)`. The two share their root, so they differ in the meat
# alone. `numerator = "none"` and `"score"` read no numerator parameters, the
# second dividing by the fixed `score`, and a `sigma` holds the conditional
# spread fixed, with no equation for it.
ipw_sampling_hand <- function(
  a,
  X,
  s,
  y,
  Xo,
  beta,
  ps_score = function(r, X) r * X,
  penalty = NULL,
  family = c("normal", "t", "laplace"),
  df = NULL,
  numerator = c("marginal", "integrated", "model", "none", "score"),
  V = NULL,
  gamma = NULL,
  score = NULL,
  sigma = NULL,
  var_form = c("conventional", "weightit")
) {
  family <- match.arg(family)
  numerator <- match.arg(numerator)
  var_form <- match.arg(var_form)
  n <- length(a)
  p <- ncol(X)
  q <- if (identical(numerator, "model")) ncol(V) else 0L

  g <- switch(
    family,
    normal = stats::dnorm,
    t = function(z) stats::dt(z, df = df),
    laplace = function(z) exp(-abs(z)) / 2
  )
  scale_eq <- function(r, sigma) {
    switch(
      family,
      normal = r^2 - sigma^2,
      t = (df + 1) * r^2 / (df * sigma^2 + r^2) - 1,
      laplace = abs(r) - sigma
    )
  }
  solve_scale <- function(r) {
    rms <- sqrt(sum(s * r^2) / sum(s))
    stats::uniroot(
      function(sigma) sum(s * scale_eq(r, sigma)),
      interval = c(rms / 100, rms * 100),
      tol = 1e-15
    )$root
  }

  fixed <- !is.null(sigma)

  unpack <- function(theta) {
    k <- if (fixed) p else p + 1L
    parts <- list(
      beta = theta[seq_len(p)],
      sigma = if (fixed) sigma else theta[[k]]
    )
    if (identical(numerator, "marginal")) {
      parts$mu_a <- theta[[k + 1L]]
      parts$sigma_a <- theta[[k + 2L]]
      k <- k + 2L
    } else if (identical(numerator, "model")) {
      parts$gamma <- theta[k + seq_len(q)]
      parts$sigma_n <- theta[[k + q + 1L]]
      k <- k + q + 1L
    }
    parts$coefs <- theta[-seq_len(k)]
    parts
  }

  weights_at <- function(parts) {
    mu <- drop(X %*% parts$beta)
    f_den <- g((a - mu) / parts$sigma) / parts$sigma
    f_num <- switch(
      numerator,
      marginal = g((a - parts$mu_a) / parts$sigma_a) / parts$sigma_a,
      model = {
        mu_n <- drop(V %*% parts$gamma)
        g((a - mu_n) / parts$sigma_n) / parts$sigma_n
      },
      none = 1,
      score = score,
      integrated = {
        grid <- seq(min(a), max(a), length.out = 50)
        on_grid <- vapply(
          grid,
          function(t) sum(s * g((t - mu) / parts$sigma)) / sum(s),
          numeric(1)
        ) /
          parts$sigma
        stats::spline(grid, on_grid, xout = a, method = "fmm")$y
      }
    )
    f_num / f_den
  }

  psi <- function(theta) {
    parts <- unpack(theta)
    r <- a - drop(X %*% parts$beta)
    ps_rows <- s * ps_score(r, X)
    if (!is.null(penalty)) {
      # Spread over the units of positive weight, since a unit of weight zero
      # takes no part in the population.
      sampled <- s > 0
      ps_rows[sampled, ] <- sweep(
        ps_rows[sampled, , drop = FALSE],
        2,
        drop(penalty %*% parts$beta) / sum(sampled)
      )
    }
    scale_rows <- if (fixed) {
      NULL
    } else if (identical(var_form, "weightit")) {
      (s / mean(s)) * r^2 - parts$sigma^2
    } else {
      s * scale_eq(r, parts$sigma)
    }
    num_rows <- switch(
      numerator,
      marginal = cbind(
        s * (a - parts$mu_a),
        s * scale_eq(a - parts$mu_a, parts$sigma_a)
      ),
      model = {
        r_n <- a - drop(V %*% parts$gamma)
        cbind(s * r_n * V, s * scale_eq(r_n, parts$sigma_n))
      },
      NULL
    )
    w <- weights_at(parts)
    out_rows <- s * w * drop(y - Xo %*% parts$coefs) * Xo
    cbind(ps_rows, scale_rows, num_rows, out_rows)
  }

  r <- a - drop(X %*% beta)
  theta <- c(beta, if (!fixed) solve_scale(r))
  if (identical(numerator, "marginal")) {
    mu_a <- sum(s * a) / sum(s)
    theta <- c(theta, mu_a, solve_scale(a - mu_a))
  } else if (identical(numerator, "model")) {
    theta <- c(theta, gamma, solve_scale(a - drop(V %*% gamma)))
  }
  w <- weights_at(unpack(c(theta, rep(0, ncol(Xo)))))
  theta <- c(theta, stats::lm.wfit(Xo, y, s * w)$coefficients)

  jacobian <- vapply(
    seq_along(theta),
    function(j) {
      h <- 1e-5 * max(1, abs(theta[[j]]))
      up <- theta
      down <- theta
      up[[j]] <- up[[j]] + h
      down[[j]] <- down[[j]] - h
      (colSums(psi(up)) - colSums(psi(down))) / (2 * h)
    },
    numeric(length(theta))
  )
  bread_inv <- solve(-jacobian)
  vcov <- bread_inv %*% crossprod(psi(theta)) %*% t(bread_inv)
  out <- length(theta) - ncol(Xo) + seq_len(ncol(Xo))

  list(
    coefs = unname(theta[out]),
    se = unname(sqrt(diag(vcov))[out]),
    weights = unname(w)
  )
}

# The hand sandwich read at the data and the dose model above.
ipw_sampling_dose_hand <- function(
  ps_mod,
  data = ipw_sampling_data,
  s = data$s,
  Xo = cbind(1, data$a),
  ...
) {
  ipw_sampling_hand(
    a = data$a,
    X = stats::model.matrix(ps_mod),
    s = s,
    y = data$y,
    Xo = Xo,
    beta = unname(stats::coef(ps_mod)),
    ...
  )
}

test_that("a sampling-weighted dose reproduces the reference slope and a hand sandwich", {
  skip_on_cran()
  ps_mod <- ipw_sampling_dose("glm")
  fits <- ipw_sampling_dose_fit(ps_mod, numerator = "integrated")
  hand <- ipw_sampling_dose_hand(ps_mod, numerator = "integrated")

  # The slope WeightIt 2.2.0 reports for this design, with the weights built
  # as it builds them.
  expect_equal(fits$fit$estimates$estimate, 0.1884447069, tolerance = 1e-9)
  expect_equal(
    as.numeric(fits$wts),
    hand$weights * ipw_sampling_data$s,
    tolerance = 1e-10
  )
  expect_equal(fits$fit$estimates$estimate, hand$coefs[[2]], tolerance = 1e-9)
  expect_equal(fits$fit$estimates$std.err, hand$se[[2]], tolerance = 1e-6)
  expect_equal(fits$fit$estimates$std.err, 0.1020, tolerance = 1e-3)
})

test_that("a sampling-weighted dose matches WeightIt in all but the spread's row", {
  skip_on_cran()
  skip_if_not_installed("WeightIt", "2.0.0")
  dat <- ipw_sampling_data
  theirs_wt <- WeightIt::weightit(
    a ~ x1 + x2 + x3,
    data = dat,
    method = "glm",
    s.weights = "s"
  )
  theirs <- WeightIt::lm_weightit(
    y ~ a,
    data = dat,
    weightit = theirs_wt,
    vcov = "asympt"
  )

  ps_mod <- ipw_sampling_dose("lm")
  fits <- ipw_sampling_dose_fit(ps_mod, numerator = "integrated")

  expect_equal(
    as.numeric(fits$wts),
    as.numeric(theirs_wt$weights * theirs_wt$s.weights),
    tolerance = 1e-10
  )
  expect_equal(
    fits$fit$estimates$estimate,
    unname(coef(theirs)[["a"]]),
    tolerance = 1e-8
  )

  # WeightIt multiplies only the squared residual of the spread's equation by
  # the sampling weight. Written that way the hand sandwich is WeightIt's, and
  # written with the whole equation multiplied it is the one `ipw()` reports,
  # so the two standard errors differ by that row and nothing else.
  their_se <- sqrt(vcov(theirs)["a", "a"])
  weightit_form <- ipw_sampling_dose_hand(
    ps_mod,
    numerator = "integrated",
    var_form = "weightit"
  )
  expect_equal(weightit_form$se[[2]], their_se, tolerance = 1e-6)
  expect_gt(abs(fits$fit$estimates$std.err - their_se), 1e-3)
})

test_that("a sampling-weighted dose matches the hand sandwich for each family and numerator", {
  skip_on_cran()
  ps_mod <- ipw_sampling_dose("lm")
  families <- list(
    list(density = "normal", family = "normal", df = NULL),
    list(density = dens_t(df = 5), family = "t", df = 5),
    list(density = dens_laplace(), family = "laplace", df = NULL)
  )

  for (family in families) {
    for (numerator in c("marginal", "integrated")) {
      fits <- ipw_sampling_dose_fit(
        ps_mod,
        .density = family$density,
        numerator = numerator
      )
      hand <- ipw_sampling_dose_hand(
        ps_mod,
        family = family$family,
        df = family$df,
        numerator = numerator
      )
      label <- paste(family$family, numerator)

      expect_equal(
        as.numeric(fits$wts),
        hand$weights * ipw_sampling_data$s,
        tolerance = 1e-8,
        label = label
      )
      expect_equal(
        fits$fit$estimates$estimate,
        hand$coefs[[2]],
        tolerance = 1e-8,
        label = label
      )
      expect_equal(
        fits$fit$estimates$std.err,
        hand$se[[2]],
        tolerance = 1e-6,
        label = label
      )
    }
  }
})

test_that("a sampling-weighted dose matches the hand sandwich without an estimated numerator", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_dose("lm")
  score <- seq(0.2, 0.4, length.out = nrow(dat))

  settings <- list(
    list(ours = list(stabilize = FALSE), hand = list(numerator = "none")),
    list(
      ours = list(stabilization_score = score),
      hand = list(numerator = "score", score = score)
    ),
    list(
      ours = list(.sigma = 1.3),
      hand = list(numerator = "marginal", sigma = 1.3)
    )
  )
  for (setting in settings) {
    fits <- rlang::exec(ipw_sampling_dose_fit, ps_mod, !!!setting$ours)
    hand <- rlang::exec(ipw_sampling_dose_hand, ps_mod, !!!setting$hand)
    label <- setting$hand$numerator

    expect_equal(
      as.numeric(fits$wts),
      hand$weights * dat$s,
      tolerance = 1e-10,
      label = label
    )
    expect_equal(
      fits$fit$estimates$estimate,
      hand$coefs[[2]],
      tolerance = 1e-8,
      label = label
    )
    expect_equal(
      fits$fit$estimates$std.err,
      hand$se[[2]],
      tolerance = 1e-6,
      label = label
    )
  }
})

test_that("the dose seeds sit at the root of the sampling-weighted system", {
  skip_on_cran()
  ps_mod <- ipw_sampling_dose("lm")
  num_mod <- ipw_sampling_dose_numerator()

  settings <- list(
    list(numerator = "marginal"),
    list(numerator = "integrated"),
    list(.density = dens_t(df = 5)),
    list(.density = dens_laplace()),
    # A numerator reading `x2` leaves `x2` predicting the dose in the
    # weighted sample, so the outcome model reads it too.
    list(stabilize = num_mod, outcome = y ~ a + x2)
  )
  for (setting in settings) {
    fits <- rlang::exec(ipw_sampling_dose_fit, ps_mod, !!!setting)
    spec <- ipw_spec_continuous(ps_mod, fits$outcome_mod)
    layout <- ipw_theta_layout(spec)
    sums <- rowSums(build_ipw_psi(spec, layout)(layout$init))

    expect_false(anyNA(sums))
    expect_lt(max(abs(sums)) / spec$n, 1e-10)
  }
})

test_that("sampling weights of one leave a dose fit as it was", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ones <- rep(1, nrow(dat))
  weighted <- ipw_sampling_dose("lm", weights = ones)
  stripped <- weighted
  stripped$weights <- NULL
  plain <- stats::lm(a ~ x1 + x2 + x3, data = dat)

  for (numerator in c("marginal", "integrated")) {
    with_ones <- ipw_sampling_dose_fit(
      weighted,
      s = ones,
      numerator = numerator
    )

    # Case weights that are all one are no sampling weights at all, so the fit
    # takes exactly the route the same model takes without them.
    expect_identical(
      with_ones$fit$estimates,
      ipw(stripped, with_ones$outcome_mod, effects = "conditional")$estimates
    )

    # A model fit without weights is the same fit up to the arithmetic of the
    # weighted least squares solve, and so is everything built from it.
    dat$wts <- wt_ate(plain, stabilize = TRUE, numerator = numerator)
    outcome_mod <- stats::lm(y ~ a, data = dat, weights = wts)
    expect_equal(
      with_ones$fit$estimates,
      ipw(plain, outcome_mod)$estimates,
      tolerance = 1e-6
    )
  }
})

test_that("rescaling the sampling weights leaves a dose fit unchanged", {
  skip_on_cran()
  dat <- ipw_sampling_data
  settings <- list(
    list(numerator = "marginal"),
    list(numerator = "integrated"),
    list(.density = dens_t(df = 5))
  )

  for (setting in settings) {
    base <- rlang::exec(
      ipw_sampling_dose_fit,
      ipw_sampling_dose("lm"),
      !!!setting
    )
    scaled <- rlang::exec(
      ipw_sampling_dose_fit,
      ipw_sampling_dose("lm", weights = 10 * dat$s),
      s = 10 * dat$s,
      !!!setting
    )

    # As for a binary fit, the standard errors agree to the precision of the
    # numerical derivative they are read off.
    expect_equal(
      scaled$fit$estimates$estimate,
      base$fit$estimates$estimate,
      tolerance = 1e-10
    )
    expect_equal(
      scaled$fit$estimates$std.err,
      base$fit$estimates$std.err,
      tolerance = 1e-5
    )
  }
})

# ---- units of sampling weight zero in a dose --------------------------------

# A dose confounded by three covariates with twenty units of sampling weight
# zero moved 45 standard deviations out into the tail, where the normal
# conditional density underflows to exactly zero. The outcome is drawn before
# the move, so it describes the doses the units had.
ipw_sampling_tail <- local({
  withr::local_seed(11)
  n <- 400
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rbinom(n, 1, 0.4))
  d$a <- 1 + 0.5 * d$x1 - 0.3 * d$x2 + 0.4 * d$x3 + rnorm(n)
  d$y <- 1 + 0.3 * d$a + 0.5 * d$x1 - 0.2 * d$x2 + rnorm(n)
  d$s <- rexp(n) + 0.1
  d$s[1:20] <- 0
  d$a[1:20] <- d$a[1:20] + 45
  d
})

test_that("dose units of sampling weight zero drop out of the fit", {
  skip_on_cran()
  d <- ipw_sampling_tail
  rest <- d[-(1:20), ]

  settings <- list(
    list(),
    list(.density = dens_t(df = 5)),
    list(.density = dens_laplace())
  )
  for (setting in settings) {
    with_zeros <- rlang::exec(
      ipw_sampling_dose_fit,
      ipw_sampling_dose("lm", data = d),
      data = d,
      !!!setting
    )
    dropped <- rlang::exec(
      ipw_sampling_dose_fit,
      ipw_sampling_dose("lm", data = rest),
      data = rest,
      !!!setting
    )

    expect_identical(as.numeric(with_zeros$wts[1:20]), rep(0, 20))
    expect_equal(
      with_zeros$fit$estimates$estimate,
      dropped$fit$estimates$estimate,
      tolerance = 1e-8
    )
    expect_equal(
      with_zeros$fit$estimates$std.err,
      dropped$fit$estimates$std.err,
      tolerance = 1e-6
    )
  }
})

test_that("dose units of sampling weight zero leave an integrated fit finite", {
  skip_on_cran()
  d <- ipw_sampling_tail
  fits <- ipw_sampling_dose_fit(
    ipw_sampling_dose("lm", data = d),
    data = d,
    numerator = "integrated"
  )

  # The grid the numerator is interpolated from spans the units in the tail, as
  # it does in `wt_ate()`, so the fit is not the one with them dropped; it is a
  # fit, with every unit in the tail weighted zero.
  expect_identical(as.numeric(fits$wts[1:20]), rep(0, 20))
  expect_true(all(is.finite(fits$fit$estimates$estimate)))
  expect_true(all(is.finite(fits$fit$estimates$std.err)))
  expect_gt(fits$fit$estimates$std.err, 0)
})

test_that("dose units of sampling weight zero contribute zero columns", {
  skip_on_cran()
  d <- ipw_sampling_tail
  num_mod <- ipw_sampling_dose_numerator(data = d)

  for (setting in list(
    list(),
    list(numerator = "integrated"),
    list(stabilize = num_mod, outcome = y ~ a + x2)
  )) {
    fits <- rlang::exec(
      ipw_sampling_dose_fit,
      ipw_sampling_dose("lm", data = d),
      data = d,
      !!!setting
    )
    spec <- ipw_spec_continuous(fits$ps_mod, fits$outcome_mod)
    layout <- ipw_theta_layout(spec)

    mat <- build_ipw_psi(spec, layout)(layout$init)
    expect_true(all(is.finite(mat)))
    expect_identical(unname(mat[, 1:20]), matrix(0, nrow(mat), 20))
  }
})

test_that("a dose unit of sampling weight zero contributes zero where its factors are not finite", {
  skip_on_cran()
  dat <- ipw_sampling_data
  dat$a <- dat$a + 8
  # A unit far out on the third covariate, with sampling weight zero. Its
  # fitted mean under the log link is large but finite, and a value of theta
  # the solver can pass through takes it far enough that its score overflows,
  # leaving its share of the weighted score zero times an infinity.
  i <- 1L
  dat$x3[[i]] <- 400
  s <- dat$s
  s[[i]] <- 0
  dat$w_fit <- s
  ps_mod <- stats::glm(
    a ~ x1 + x2 + x3,
    data = dat,
    weights = w_fit,
    family = stats::gaussian(link = "log"),
    control = stats::glm.control(epsilon = 1e-14, maxit = 200)
  )

  for (numerator in c("marginal", "integrated")) {
    fits <- ipw_sampling_dose_fit(
      ps_mod,
      data = dat,
      s = s,
      numerator = numerator
    )
    spec <- ipw_spec_continuous(ps_mod, fits$outcome_mod)
    layout <- ipw_theta_layout(spec)
    theta <- layout$init
    theta[layout$idx$ps][[4]] <- theta[layout$idx$ps][[4]] + 0.86

    mu <- exp(drop(spec$ps$X %*% theta[layout$idx$ps][1:4]))
    expect_true(is.finite(mu[[i]]))
    expect_false(is.finite(mu[[i]]^2))

    mat <- build_ipw_psi(spec, layout)(theta)
    expect_true(all(is.finite(mat)))
    expect_identical(unname(mat[, i]), rep(0, nrow(mat)))
  }
})

test_that("the integrated average sets units of sampling weight zero aside", {
  skip_on_cran()
  d <- ipw_sampling_tail
  fits <- ipw_sampling_dose_fit(
    ipw_sampling_dose("lm", data = d),
    data = d,
    numerator = "integrated"
  )
  spec <- ipw_spec_continuous(fits$ps_mod, fits$outcome_mod)
  layout <- ipw_theta_layout(spec)

  # The units of sampling weight zero have no mean in the average, as in
  # `wt_ate()`, so nothing about their means can decide what the average is,
  # and every other unit counts for its sampling weight.
  inputs <- ipw_continuous_inputs(spec, layout$init[layout$idx$ps], numeric(0))
  expect_true(all(is.na(inputs$extras$mu_avg[1:20])))
  expect_false(anyNA(inputs$extras$mu_avg[-(1:20)]))
  expect_identical(inputs$extras$avg_weights, d$s)
  expect_identical(inputs$extras$idle, d$s == 0)
})

test_that("an additive dose with units of sampling weight zero stays at its fit", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  dat <- ipw_sampling_data
  s <- dat$s
  s[seq(1, nrow(dat), by = 7)] <- 0
  ps_mod <- ipw_sampling_dose("gam", weights = s)
  fits <- ipw_sampling_dose_fit(ps_mod, s = s)

  # The penalty is one term of the whole score, spread over the units of
  # positive weight, so the columns sum to the score the fit solves however
  # many units count for nothing.
  smooth <- ps_mod$smooth[[1]]
  penalty <- matrix(0, length(coef(ps_mod)), length(coef(ps_mod)))
  idx <- smooth$first.para:smooth$last.para
  penalty[idx, idx] <- ps_mod$sp[[1]] * smooth$S[[1]]
  hand <- ipw_sampling_dose_hand(ps_mod, s = s, penalty = penalty)

  expect_equal(
    unname(coef(fits$fit$fit)[seq_along(coef(ps_mod))]),
    unname(coef(ps_mod)),
    tolerance = 1e-6
  )
  expect_equal(fits$fit$estimates$estimate, hand$coefs[[2]], tolerance = 1e-6)
  expect_equal(fits$fit$estimates$std.err, hand$se[[2]], tolerance = 1e-5)
})

# ---- each dose model --------------------------------------------------------

test_that("a sampling-weighted gaussian glm dose is the lm dose", {
  skip_on_cran()
  lm_fit <- ipw_sampling_dose_fit(ipw_sampling_dose("lm"))
  glm_fit <- ipw_sampling_dose_fit(ipw_sampling_dose("glm"))

  expect_equal(
    glm_fit$fit$estimates$estimate,
    lm_fit$fit$estimates$estimate,
    tolerance = 1e-8
  )
  expect_equal(
    glm_fit$fit$estimates$std.err,
    lm_fit$fit$estimates$std.err,
    tolerance = 1e-6
  )
})

test_that("a sampling-weighted log-link dose stays at its fit", {
  skip_on_cran()
  dat <- ipw_sampling_data
  dat$a <- dat$a + 8
  dat$w_fit <- dat$s
  ps_mod <- stats::glm(
    a ~ x1 + x2 + x3,
    data = dat,
    weights = w_fit,
    family = stats::gaussian(link = "log"),
    control = stats::glm.control(epsilon = 1e-14, maxit = 200)
  )
  fits <- ipw_sampling_dose_fit(ps_mod, data = dat)

  # The coefficients are the root of the weighted score, so the system leaves
  # them where the fit put them.
  expect_equal(
    unname(coef(fits$fit$fit)[seq_along(coef(ps_mod))]),
    unname(coef(ps_mod)),
    tolerance = 1e-8
  )
})

test_that("a sampling-weighted robust dose matches the hand sandwich", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  ps_mod <- ipw_sampling_dose("rlm")
  fits <- ipw_sampling_dose_fit(ps_mod)

  # The Huber score clips the raw residual at the psi's constant times the
  # scale the fit settled on.
  clip <- 1.345 * ps_mod$s
  hand <- ipw_sampling_dose_hand(
    ps_mod,
    ps_score = function(r, X) pmin(pmax(r, -clip), clip) * X
  )

  expect_equal(
    unname(coef(fits$fit$fit)[seq_along(coef(ps_mod))]),
    unname(coef(ps_mod)),
    tolerance = 1e-8
  )
  expect_equal(fits$fit$estimates$estimate, hand$coefs[[2]], tolerance = 1e-8)
  expect_equal(fits$fit$estimates$std.err, hand$se[[2]], tolerance = 1e-6)
})

test_that("a robust dose fit with inverse-variance weights is refused", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  dat <- ipw_sampling_data
  dat$w_fit <- dat$s
  ps_mod <- MASS::rlm(a ~ x1 + x2 + x3, data = dat, weights = w_fit)
  # The weight functions refuse this fit as well, so the weights are built from
  # its fitted values, the way a caller who bypasses that refusal would.
  dat$wts <- wt_ate(
    as.numeric(fitted(ps_mod)),
    dat$a,
    stabilize = TRUE,
    .sampling_weights = dat$s
  )
  outcome_mod <- stats::lm(y ~ a, data = dat, weights = wts)

  expect_propensity_error(ipw(ps_mod, outcome_mod))
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_ps_weights_error"
  )
  expect_identical(condition_call_name(ipw(ps_mod, outcome_mod)), "ipw")

  # A propensity score model whose reading of its weights cannot be read off
  # its call is refused the same way.
  case_mod <- MASS::rlm(
    a ~ x1 + x2 + x3,
    data = dat,
    weights = w_fit,
    wt.method = "case"
  )
  dat$wts <- wt_ate(case_mod, stabilize = TRUE, .sampling_weights = dat$s)
  outcome_mod <- stats::lm(y ~ a, data = dat, weights = wts)
  case_mod$call$wt.method <- "bogus"
  expect_error(
    ipw(case_mod, outcome_mod),
    class = "propensity_ipw_ps_weights_error"
  )

  # A robust numerator model is held to the same reading of its weights.
  ps_mod <- ipw_sampling_dose("lm")
  fit_numerator <- function(wt_method) {
    MASS::rlm(
      a ~ x2,
      data = dat,
      weights = w_fit,
      wt.method = wt_method,
      acc = 1e-12,
      maxit = 200
    )
  }
  num_mod <- fit_numerator("case")
  dat$wts <- wt_ate(ps_mod, stabilize = num_mod, .sampling_weights = dat$s)
  outcome_mod <- stats::lm(y ~ a + x2, data = dat, weights = wts)
  fit <- ipw(ps_mod, outcome_mod)
  expect_equal(
    unname(coef(fit$fit)[c("stab_(Intercept)", "stab_x2")]),
    unname(coef(num_mod)),
    tolerance = 1e-8
  )

  # The weight functions refuse a numerator fit under the inverse-variance
  # reading, so the weights a caller who bypasses that refusal would hold are
  # built from the case fit and record the other one as their numerator model.
  inv_var_mod <- fit_numerator("inv.var")
  wts <- dat$wts
  attr(wts, "numerator_model") <- inv_var_mod
  expect_identical(numerator_model(wts), inv_var_mod)
  dat$wts <- wts
  outcome_mod <- stats::lm(y ~ a + x2, data = dat, weights = wts)
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_ps_weights_error"
  )
})

test_that("a sampling-weighted additive dose matches the hand sandwich", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  ps_mod <- ipw_sampling_dose("gam")
  fits <- ipw_sampling_dose_fit(ps_mod)

  # The penalty of the one smooth term, at the smoothing parameter the fit
  # chose, placed at the coefficients it owns.
  smooth <- ps_mod$smooth[[1]]
  penalty <- matrix(0, length(coef(ps_mod)), length(coef(ps_mod)))
  idx <- smooth$first.para:smooth$last.para
  penalty[idx, idx] <- ps_mod$sp[[1]] * smooth$S[[1]]
  hand <- ipw_sampling_dose_hand(ps_mod, penalty = penalty)

  expect_equal(
    unname(coef(fits$fit$fit)[seq_along(coef(ps_mod))]),
    unname(coef(ps_mod)),
    tolerance = 1e-6
  )
  expect_equal(fits$fit$estimates$estimate, hand$coefs[[2]], tolerance = 1e-6)
  expect_equal(fits$fit$estimates$std.err, hand$se[[2]], tolerance = 1e-5)
})

test_that("an additive dose is stacked at sampling weights of survey scale", {
  skip_on_cran()
  skip_if_not_installed("mgcv")

  # Survey weights often have a mean in the tens of thousands, and a dose can
  # be recorded in units that make it large too. The penalized score of a fit
  # made under such weights is a sum over the weights, so its rounding grows
  # with them, and the check that the fit sits at its root has to read it per
  # unit of weight to accept the same fit at every scale of the weights.
  dat <- ipw_sampling_data
  dat$a <- 1000 * dat$a
  big <- 1e4 * dat$s

  base <- ipw_sampling_dose_fit(
    ipw_sampling_dose("gam", data = dat),
    data = dat
  )
  scaled <- ipw_sampling_dose_fit(
    ipw_sampling_dose("gam", data = dat, weights = big),
    data = dat,
    s = big
  )
  expect_equal(
    scaled$fit$estimates$estimate,
    base$fit$estimates$estimate,
    tolerance = 1e-8
  )
  expect_equal(
    scaled$fit$estimates$std.err,
    base$fit$estimates$std.err,
    tolerance = 1e-5
  )

  # A numerator model reaches the same check, so an additive numerator fit under
  # the same weights is stacked too.
  fit_numerator <- function(s) {
    dat$w_fit <- s
    ps_mod <- ipw_sampling_dose("lm", data = dat, weights = s)
    num_mod <- mgcv::gam(
      a ~ s(x1),
      data = dat,
      weights = w_fit,
      method = "REML"
    )
    ipw_sampling_dose_fit(
      ps_mod,
      data = dat,
      s = s,
      stabilize = num_mod,
      outcome = y ~ a + x1
    )
  }
  base <- fit_numerator(dat$s)
  scaled <- fit_numerator(big)
  expect_equal(
    scaled$fit$estimates$estimate,
    base$fit$estimates$estimate,
    tolerance = 1e-8
  )
  # The numerical derivative the standard errors are read off takes a step that
  # is fixed in absolute terms, and the dose's scale moves the numerator's
  # spread three orders of magnitude away from it. Doubling the weights alone
  # moves this standard error in its sixth digit, so it is held to the fifth.
  expect_equal(
    scaled$fit$estimates$std.err,
    base$fit$estimates$std.err,
    tolerance = 1e-4
  )
})

test_that("a sampling-weighted dose basis matches the hand sandwich", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_dose("lm")
  fits <- ipw_sampling_dose_fit(ps_mod, outcome = y ~ a + I(a^2))
  hand <- ipw_sampling_dose_hand(ps_mod, Xo = cbind(1, dat$a, dat$a^2))

  expect_equal(fits$fit$estimates$estimate, hand$coefs[-1], tolerance = 1e-8)
  expect_equal(fits$fit$estimates$std.err, hand$se[-1], tolerance = 1e-6)
})

# ---- dose numerator models --------------------------------------------------

test_that("a dose numerator model fit with the same case weights is accepted", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_dose("lm")
  num_mod <- ipw_sampling_dose_numerator()
  # The numerator reads `x2`, which leaves `x2` predicting the dose in the
  # weighted sample, so the outcome model reads it too.
  fits <- ipw_sampling_dose_fit(
    ps_mod,
    stabilize = num_mod,
    outcome = y ~ a + x2
  )
  hand <- ipw_sampling_dose_hand(
    ps_mod,
    Xo = cbind(1, dat$a, dat$x2),
    numerator = "model",
    V = stats::model.matrix(num_mod),
    gamma = unname(coef(num_mod))
  )

  expect_equal(
    unname(coef(fits$fit$fit)[c("stab_(Intercept)", "stab_x2")]),
    unname(coef(num_mod)),
    tolerance = 1e-8
  )
  expect_equal(fits$fit$estimates$estimate, hand$coefs[[2]], tolerance = 1e-8)
  expect_equal(fits$fit$estimates$std.err, hand$se[[2]], tolerance = 1e-6)
})

test_that("a dose numerator model fit with other case weights is refused", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_dose("lm")
  others <- list(
    ipw_sampling_dose_numerator(weights = 2 * dat$s),
    stats::lm(a ~ x2, data = dat)
  )

  for (num_mod in others) {
    dat$wts <- wt_ate(ps_mod, stabilize = num_mod, .sampling_weights = dat$s)
    outcome_mod <- stats::lm(y ~ a + x2, data = dat, weights = wts)
    expect_error(
      ipw(ps_mod, outcome_mod),
      class = "propensity_ipw_ps_weights_error"
    )
  }
  expect_propensity_error(ipw(ps_mod, outcome_mod))
})

test_that("a numerator model under na.exclude is held to the case weights of the rows it kept", {
  skip_on_cran()

  # The numerator reads a covariate the propensity score model does not, with
  # values missing from it, so the numerator model keeps fewer rows than the
  # propensity score model and its case weights are the sampling weights of
  # those rows alone. Padded to the frame both were fit to, they are the
  # propensity score model's case weights wherever both have one, so the
  # numerator passes the check of its case weights. The weights are missing at
  # the rows it dropped, so the outcome model drops them too, and the call
  # reaches the refusal M-estimation makes of an outcome model fit to fewer
  # rows than the propensity score model.
  dat <- ipw_sampling_data
  dat$v <- dat$x1 + stats::rnorm(nrow(dat), sd = 0.5)
  dat$v[c(5, 60, 222)] <- NA
  dat$w_fit <- dat$s

  chains <- list(
    dose = list(
      ps = function(d) ipw_sampling_dose("lm", data = d, weights = d$s),
      num = function(d, na.action) {
        stats::lm(a ~ v, data = d, weights = w_fit, na.action = na.action)
      },
      outcome = y ~ a + v
    ),
    binary = list(
      ps = function(d) ipw_sampling_ps(data = d, weights = d$s),
      num = function(d, na.action) {
        stats::glm(
          z ~ v,
          data = d,
          weights = w_fit,
          family = stats::quasibinomial(),
          na.action = na.action,
          control = stats::glm.control(epsilon = 1e-14, maxit = 100)
        )
      },
      outcome = y ~ z + v
    )
  )

  for (chain in chains) {
    ps_mod <- chain$ps(dat)
    num_mod <- chain$num(dat, stats::na.exclude)
    expect_no_error(
      check_ipw_numerator_model_weights(
        num_mod,
        ps_weights = ipw_padded_prior_weights(ps_mod)
      )
    )

    dat$wts <- wt_ate(ps_mod, stabilize = num_mod, .sampling_weights = dat$s)
    outcome_mod <- stats::lm(chain$outcome, data = dat, weights = wts)
    expect_error(
      ipw(ps_mod, outcome_mod, .data = dat),
      class = "propensity_ipw_rows_mismatch_error"
    )
  }
})

test_that("a numerator model fit to other rows is reported as that", {
  dat <- ipw_sampling_data
  dat$w_fit <- dat$s
  num_mod <- stats::lm(a ~ x2, data = dat[-(1:5), ], weights = w_fit)

  # Case weights over another set of rows are not case weights that disagree
  # with the propensity score model's, so the report is about the rows.
  expect_propensity_error(
    check_ipw_numerator_model_weights(num_mod, ps_weights = dat$s)
  )
  expect_error(
    check_ipw_numerator_model_weights(num_mod, ps_weights = dat$s),
    class = "propensity_ipw_numerator_error"
  )
})

# ---- dose rows the fits dropped ---------------------------------------------

test_that("the sampling weights follow a dose fit's rows under na.exclude", {
  skip_on_cran()
  dat <- ipw_sampling_data
  dat$x3[c(4, 41, 78)] <- NA
  complete <- dat[stats::complete.cases(dat), , drop = FALSE]

  for (numerator in c("marginal", "integrated")) {
    padded <- ipw_sampling_dose_fit(
      ipw_sampling_dose("lm", data = dat, na.action = stats::na.exclude),
      data = dat,
      numerator = numerator
    )
    reference <- ipw_sampling_dose_fit(
      ipw_sampling_dose("lm", data = complete),
      data = complete,
      numerator = numerator
    )
    expect_equal(
      padded$fit$estimates,
      reference$fit$estimates,
      tolerance = 1e-8
    )

    with_data <- ipw(padded$ps_mod, padded$outcome_mod, .data = dat)
    expect_equal(
      with_data$estimates,
      reference$fit$estimates,
      tolerance = 1e-8
    )
  }
})

# ---- dose weights that disagree with the propensity score model -------------

test_that("dose weights built without the sampling weights are diagnosed", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_dose("lm")
  # The spread and the marginal moments of weights built without the sampling
  # weights are the unweighted ones, so the weights differ from the ones
  # rebuilt here by more than the sampling weights.
  dat$wts <- wt_ate(ps_mod, stabilize = TRUE)
  outcome_mod <- stats::lm(y ~ a, data = dat, weights = wts)

  expect_propensity_error(ipw(ps_mod, outcome_mod))
  err <- expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_weights_mismatch_error"
  )
  expect_match(
    cli::ansi_strip(conditionMessage(err)),
    "through `.sampling_weights`",
    fixed = TRUE
  )
})

test_that("sampling-weighted dose weights on an unweighted model are diagnosed", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- stats::lm(a ~ x1 + x2 + x3, data = dat)
  dat$wts <- wt_ate(ps_mod, stabilize = TRUE, .sampling_weights = dat$s)
  outcome_mod <- stats::lm(y ~ a, data = dat, weights = wts)

  expect_propensity_error(ipw(ps_mod, outcome_mod))
  err <- expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_weights_mismatch_error"
  )
  expect_match(
    cli::ansi_strip(conditionMessage(err)),
    "lm(..., weights = s)",
    fixed = TRUE
  )
})

# ---- dose routes that stay refused ------------------------------------------

test_that("a kernel density on a sampling-weighted dose is still refused", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_dose("lm")

  # The weight function refuses a kernel with sampling weights, and weights
  # built without them are refused by `ipw()` for the kernel itself, before any
  # comparison with the sampling weights is made.
  expect_error(
    wt_ate(
      ps_mod,
      stabilize = TRUE,
      .density = "kernel",
      .sampling_weights = dat$s
    ),
    class = "propensity_sampling_weights_density_error"
  )
  dat$wts <- wt_ate(ps_mod, stabilize = TRUE, .density = "kernel")
  outcome_mod <- stats::lm(y ~ a, data = dat, weights = wts)
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_se_method_unavailable_error"
  )
})

test_that("`.by` on a sampling-weighted dose is still refused", {
  skip_on_cran()
  fits <- ipw_sampling_dose_fit(ipw_sampling_dose("lm"))

  expect_error(
    ipw(fits$ps_mod, fits$outcome_mod, .by = g),
    class = "propensity_ipw_by_exposure_error"
  )
})
