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

    expect_equal(
      scaled$fit$estimates$estimate,
      base$fit$estimates$estimate,
      tolerance = 1e-8
    )
    expect_equal(
      scaled$fit$estimates$std.err,
      base$fit$estimates$std.err,
      tolerance = 1e-6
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
  expect_equal(declared$std.err, plain$std.err, tolerance = 1e-10)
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
    padded = ipw(ps_padded, out_padded, .data = dat),
    reference = ipw(ps_complete, out_complete)
  )
}

test_that("the sampling weights follow a fit's rows under na.exclude", {
  skip_on_cran()

  # Values missing from a covariate of the propensity score model alone: the
  # model drops those rows, its weights are missing there, and the outcome
  # model drops the same rows, so the two chains are fit to the same rows.
  fits <- ipw_sampling_padded("x3")
  expect_equal(
    fits$padded$estimates,
    fits$reference$estimates,
    tolerance = 1e-8
  )
})

test_that("the sampling weights follow `.data` past rows the outcome dropped", {
  skip_on_cran()

  # The outcome model drops rows the propensity score model kept, so the case
  # weights are padded and then restricted to the rows `.data` is restricted
  # to. The propensity score model was fit to the rows the stacked system
  # leaves out as well, so the system solves its score again over the rows that
  # remain, and the two chains agree to the precision of that solve.
  fits <- ipw_sampling_padded(c("x3", "y"))
  expect_equal(
    fits$padded$estimates$estimate,
    fits$reference$estimates$estimate,
    tolerance = 1e-6
  )
  expect_equal(
    fits$padded$estimates$std.err,
    fits$reference$estimates$std.err,
    tolerance = 1e-6
  )
})

test_that("a .data whose rows the sampling weights do not cover is refused", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_ps()
  dat$wts <- wt_ate(ps_mod, .sampling_weights = dat$s)
  short <- dat[-(1:5), , drop = FALSE]
  outcome_mod <- lm(y ~ z, data = short, weights = wts)

  expect_propensity_error(ipw(ps_mod, outcome_mod, .data = short))
  expect_error(
    ipw(ps_mod, outcome_mod, .data = short),
    class = "propensity_ipw_data_error"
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
  # rows of `.data` both models kept.
  ps_mod <- ipw_sampling_ps(data = dat, na.action = stats::na.omit)
  kept <- !is.na(dat$x3)
  dat$wts <- NA_real_
  dat$wts[kept] <- wt_ate(ps_mod, .sampling_weights = dat$s[kept])
  outcome_mod <- lm(y ~ z + x1, data = dat, weights = wts)

  expect_propensity_error(ipw(ps_mod, outcome_mod, .data = dat))
  err <- expect_error(
    ipw(ps_mod, outcome_mod, .data = dat),
    class = "propensity_ipw_data_error"
  )
  expect_match(
    cli::ansi_strip(conditionMessage(err)),
    "na.action = na.exclude",
    fixed = TRUE
  )
  # The report gives the size of `.data` as supplied, beside the rows of it the
  # case weights were matched to.
  expect_match(
    cli::ansi_strip(conditionMessage(err)),
    "`.data` has 500 rows, 495 of them",
    fixed = TRUE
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
  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_weights_mismatch_error"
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

# ---- standard error methods that refuse case weights ------------------------

test_that("linearization and robust errors refuse a weighted propensity model", {
  skip_on_cran()
  dat <- ipw_sampling_data
  ps_mod <- ipw_sampling_ps()
  dat$wts <- wt_ate(ps_mod, .sampling_weights = dat$s)
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)

  expect_propensity_error(
    ipw(ps_mod, outcome_mod, se_method = "linearization")
  )
  for (se_method in c("linearization", "robust")) {
    expect_error(
      ipw(ps_mod, outcome_mod, se_method = se_method),
      class = "propensity_ipw_ps_weights_error"
    )
    expect_identical(
      condition_call_name(ipw(ps_mod, outcome_mod, se_method = se_method)),
      "ipw"
    )
  }
})

test_that("linearization refuses a weighted propensity model without sampling weights", {
  skip_on_cran()
  dat <- ipw_sampling_data
  # Before this refusal the linearization and robust routes accepted any
  # weighted propensity score model and treated its case weights as absent.
  ps_mod <- glm(
    z ~ x1 + x2 + x3,
    data = dat,
    family = binomial(),
    weights = rep(c(1, 2), length.out = nrow(dat))
  )
  dat$wts <- wt_ate(ps_mod)
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)

  expect_propensity_error(ipw(ps_mod, outcome_mod, se_method = "robust"))
  for (se_method in c("linearization", "robust")) {
    expect_error(
      ipw(ps_mod, outcome_mod, se_method = se_method),
      class = "propensity_ipw_ps_weights_error"
    )
  }
})

test_that("a weighted continuous propensity model is still refused", {
  skip_on_cran()
  dat <- ipw_sampling_data
  dat$w_fit <- dat$s
  ps_mod <- lm(a ~ x1 + x2 + x3, data = dat, weights = w_fit)
  dat$wts <- wt_ate(ps_mod, .sampling_weights = dat$s)
  outcome_mod <- lm(y ~ a, data = dat, weights = wts)

  expect_error(
    ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_ps_weights_error"
  )
})
