# Sampling (survey) weights in the weight functions.
#
# A sampling weight says how many units of the target population a sampled unit
# stands for. The propensity score model is fit with the sampling weights as
# case weights, and `.sampling_weights` hands the same vector to the weight
# functions, which return the balancing weight times the sampling weight. The
# one population quantity the balancing weights themselves estimate, the
# marginal share a stabilized ATE weight is multiplied by, is read in the
# sampling-weighted population.
#
# WeightIt is the reference: its `$weights` hold the balancing weights alone and
# its `$s.weights` the sampling weights, so the quantity these functions return
# is the product of the two.

# ---- data -------------------------------------------------------------------

# A binary and a three-level treatment, both confounded by the covariates, and
# sampling weights that depend on the covariates too, so that weighting the
# propensity score model by them changes its fit. The sampling weights are
# rescaled to a mean of 3 rather than 1, so a result that silently normalized
# them would show.
sampling_data <- local({
  withr::local_seed(2026)
  n <- 400
  x1 <- rnorm(n)
  x2 <- rbinom(n, 1, 0.4)
  x3 <- runif(n)
  z <- rbinom(n, 1, plogis(-0.3 + 0.8 * x1 - 0.5 * x2 + 0.6 * x3))
  pr <- cbind(1, exp(0.5 * x1 + 0.3 * x2), exp(-0.4 * x1 + 0.7 * x3))
  pr <- pr / rowSums(pr)
  zm <- factor(apply(pr, 1, function(p) sample(c("a", "b", "c"), 1, prob = p)))
  a <- 1 + 0.7 * x1 - 0.4 * x2 + rnorm(n)
  s <- exp(0.6 * x1 + 0.4 * x2 + rnorm(n, sd = 0.4))
  s <- s / mean(s) * 3
  data.frame(x1, x2, x3, z, zm, a, s)
})

sampling_glm <- function(
  weights = sampling_data$s,
  data = sampling_data,
  na.action = stats::na.omit
) {
  data$w_fit <- weights
  stats::glm(
    z ~ x1 + x2 + x3,
    data = data,
    weights = w_fit,
    family = stats::quasibinomial(),
    na.action = na.action
  )
}

sampling_multinom <- function(weights = sampling_data$s) {
  data <- sampling_data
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

# Every estimand the binary route offers, by the weight function that builds it.
sampling_binary_fns <- list(
  ate = wt_ate,
  att = wt_att,
  atu = wt_atu,
  atm = wt_atm,
  ato = wt_ato,
  entropy = wt_entropy
)

without_sampling_flag <- function(x) {
  attrs <- attributes(x)
  attrs[setdiff(names(attrs), "sampling_weighted")]
}

# A dose model fit with the sampling weights as case weights, the way the
# documentation asks for. `ps_refit()` refits from the model's own call, so the
# weights are named by a column of the data the model is fit to.
sampling_lm <- function(
  weights = sampling_data$s,
  data = sampling_data,
  na.action = stats::na.omit
) {
  data$w_fit <- weights
  stats::lm(
    a ~ x1 + x2 + x3,
    data = data,
    weights = w_fit,
    na.action = na.action
  )
}

# The sampling-weighted moments every spread of a continuous exposure's weights
# is read by, written out over the units that have a residual: the weighted
# mean, the weighted uncentered root mean square, and the weighted mean absolute
# value.
sw_mean <- function(x, s) {
  keep <- !is.na(x)
  sum(s[keep] * x[keep]) / sum(s[keep])
}

sw_rms <- function(r, s) {
  sqrt(sw_mean(r^2, s))
}

sw_mean_abs <- function(r, s) {
  sw_mean(abs(r), s)
}

# The maximum likelihood scale of a Student's t fit to residuals that each count
# for their sampling weight. Like `t_scale_mle()`, the oracle maximizes the
# weighted likelihood itself and then polishes the maximum by Newton steps on
# the weighted score, so that the estimating equation the package solves is not
# assumed.
sw_t_scale_mle <- function(r, s, df) {
  keep <- !is.na(r)
  r <- r[keep]
  s <- s[keep]
  rms <- sqrt(sum(s * r^2) / sum(s))

  loglik <- function(log_scale) {
    sum(s * (stats::dt(r / exp(log_scale), df = df, log = TRUE) - log_scale))
  }
  log_scale <- stats::optimize(
    loglik,
    interval = log(rms) + c(-40, 5),
    maximum = TRUE,
    tol = .Machine$double.eps^0.5
  )$maximum

  score <- function(scale) {
    sum(s * (df + 1) * r^2 / (df * scale^2 + r^2)) / sum(s) - 1
  }
  slope <- function(scale) {
    sum(s * -2 * df * (df + 1) * scale^2 * r^2 / (df * scale^2 + r^2)^2) /
      sum(s)
  }
  for (i in seq_len(3)) {
    scale <- exp(log_scale)
    log_scale <- log_scale - score(scale) / slope(scale)
  }

  exp(log_scale)
}

# The same for a Laplace density, maximized directly rather than read off the
# closed form the package uses.
sw_laplace_scale_mle <- function(r, s) {
  keep <- !is.na(r)
  r <- r[keep]
  s <- s[keep]
  loglik <- function(log_scale) {
    sum(s * (-log(2) - log_scale - abs(r) / exp(log_scale)))
  }
  exp(
    stats::optimize(
      loglik,
      interval = log(sqrt(sum(s * r^2) / sum(s))) + c(-6, 6),
      maximum = TRUE,
      tol = .Machine$double.eps^0.5
    )$maximum
  )
}

# Sampling-weighted weights with a marginal normal numerator, written out: the
# sampling weight times the normal density at the exposure's weighted mean and
# weighted spread over the normal density at the fitted mean and the weighted
# spread of the residuals. `sigma` replaces the conditional spread where one is
# given.
sw_marginal_normal <- function(a, mu, s, sigma = NULL) {
  kept <- !is.na(a) & !is.na(mu)
  if (is.null(sigma)) {
    sigma <- sw_rms((a - mu)[kept], s[kept])
  }
  mu_a <- sw_mean(a[kept], s[kept])
  sigma_a <- sw_rms(a[kept] - mu_a, s[kept])
  w <- s * stats::dnorm(a, mu_a, sigma_a) / stats::dnorm(a, mu, sigma)
  w[!kept] <- NA_real_
  w
}

# The integrated numerator with the units' conditional densities averaged with
# their sampling weights on the 50-point grid the package marginalizes over,
# interpolated back to each exposure as WeightIt interpolates it.
sw_integrated <- function(g, a, mu, s, sigma) {
  grid <- seq(min(a), max(a), length.out = 50)
  standardized <- outer(grid, mu, "-") / sigma
  on_grid <- drop(matrix(g(as.vector(standardized)), nrow = 50) %*% s) /
    sum(s) /
    sigma
  f_num <- stats::spline(grid, on_grid, xout = a, method = "fmm")$y
  f_den <- g((a - mu) / sigma) / sigma
  s * f_num / f_den
}

# ---- agreement with WeightIt ------------------------------------------------

test_that("binary weights equal WeightIt's balancing weights times s", {
  skip_on_cran()
  skip_if_not_installed("WeightIt", "2.0.0")

  fit <- sampling_glm()
  s <- sampling_data$s

  weightit_product <- function(estimand, ...) {
    w <- WeightIt::weightit(
      z ~ x1 + x2 + x3,
      data = sampling_data,
      method = "glm",
      estimand = estimand,
      s.weights = "s",
      ...
    )
    w$weights * w$s.weights
  }

  expect_equal(
    as.numeric(wt_ate(fit, .sampling_weights = s)),
    weightit_product("ATE"),
    tolerance = 1e-8,
    ignore_attr = "names"
  )
  expect_equal(
    as.numeric(wt_ate(fit, stabilize = TRUE, .sampling_weights = s)),
    weightit_product("ATE", stabilize = TRUE),
    tolerance = 1e-8,
    ignore_attr = "names"
  )
  expect_equal(
    as.numeric(wt_att(fit, .sampling_weights = s)),
    weightit_product("ATT"),
    tolerance = 1e-8,
    ignore_attr = "names"
  )
  expect_equal(
    as.numeric(wt_atc(fit, .sampling_weights = s)),
    weightit_product("ATC"),
    tolerance = 1e-8,
    ignore_attr = "names"
  )
  expect_equal(
    as.numeric(wt_ato(fit, .sampling_weights = s)),
    weightit_product("ATO"),
    tolerance = 1e-8,
    ignore_attr = "names"
  )
  expect_equal(
    as.numeric(wt_atm(fit, .sampling_weights = s)),
    weightit_product("ATM"),
    tolerance = 1e-8,
    ignore_attr = "names"
  )
})

test_that("multinomial weights equal WeightIt's balancing weights times s", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  skip_if_not_installed("WeightIt", "2.0.0")

  # WeightIt fits the multinomial model with its own maximum likelihood routine
  # rather than with `nnet::multinom()`, so the fitted probabilities agree to
  # the accuracy of the two optimizers rather than exactly.
  fit <- sampling_multinom()
  s <- sampling_data$s

  weightit_product <- function(estimand, ...) {
    w <- WeightIt::weightit(
      zm ~ x1 + x2 + x3,
      data = sampling_data,
      method = "glm",
      estimand = estimand,
      s.weights = "s",
      ...
    )
    w$weights * w$s.weights
  }

  expect_equal(
    as.numeric(wt_ate(fit, .sampling_weights = s)),
    weightit_product("ATE"),
    tolerance = 1e-5,
    ignore_attr = "names"
  )
  expect_equal(
    as.numeric(wt_ate(fit, stabilize = TRUE, .sampling_weights = s)),
    weightit_product("ATE", stabilize = TRUE),
    tolerance = 1e-5,
    ignore_attr = "names"
  )
  for (focal in levels(sampling_data$zm)) {
    expect_equal(
      as.numeric(wt_att(fit, .focal_level = focal, .sampling_weights = s)),
      weightit_product("ATT", focal = focal),
      tolerance = 1e-5,
      ignore_attr = "names",
      label = paste("ATT weights with focal =", focal)
    )
  }
})

# ---- hand formulas ----------------------------------------------------------

test_that("the binary ATE stabilizer is the sampling-weighted share", {
  e <- fitted(sampling_glm())
  z <- sampling_data$z
  s <- sampling_data$s

  p1 <- sum(s[z == 1]) / sum(s)
  expected <- s * (z * p1 / e + (1 - z) * (1 - p1) / (1 - e))

  w <- wt_ate(e, z, stabilize = TRUE, .sampling_weights = s)
  expect_equal(
    as.numeric(w),
    expected,
    tolerance = 1e-12,
    ignore_attr = "names"
  )
  expect_true(is_stabilized(w))
  expect_true(is_sampling_weighted(w))

  # The share is not the unweighted one, which is what the default stabilizer
  # reads without sampling weights.
  expect_false(isTRUE(all.equal(p1, mean(z))))
})

test_that("the default stabilizer seed reads sampling weights when given", {
  z <- c(1, 0, 1, NA, 0)
  s <- c(1, 2, 3, 4, 0)

  expect_identical(ipw_default_stab_seed(z), mean(z, na.rm = TRUE))
  expect_identical(ipw_default_stab_seed(z, NULL), mean(z, na.rm = TRUE))
  expect_equal(ipw_default_stab_seed(z, s), 4 / 6)
})

test_that("the categorical ATE stabilizer is the sampling-weighted share", {
  skip_if_not_installed("nnet")
  ps <- stats::predict(sampling_multinom(), type = "probs")
  zm <- sampling_data$zm
  s <- sampling_data$s

  share <- tapply(s, zm, sum) / sum(s)
  e_actual <- ps[cbind(seq_along(zm), as.integer(zm))]
  expected <- s * as.numeric(share[as.character(zm)]) / e_actual

  w <- wt_ate(
    ps,
    zm,
    exposure_type = "categorical",
    stabilize = TRUE,
    .sampling_weights = s
  )
  expect_equal(as.numeric(w), expected, tolerance = 1e-12)
  expect_true(is_sampling_weighted(w))
})

test_that("a missing exposure takes no part in the sampling-weighted share", {
  e <- c(0.3, 0.6, 0.4, 0.7, 0.5)
  z <- c(1, 0, NA, 1, 0)
  s <- c(2, 1, 5, 3, 1)

  p1 <- (2 + 3) / (2 + 1 + 3 + 1)
  expected <- s * (z * p1 / e + (1 - z) * (1 - p1) / (1 - e))

  w <- wt_ate(
    e,
    z,
    exposure_type = "binary",
    stabilize = TRUE,
    .sampling_weights = s
  )
  expect_equal(as.numeric(w), expected)
  expect_true(is.na(w[[3]]))

  lv <- factor(c("a", "b", NA, "c", "a"), levels = c("a", "b", "c"))
  ps <- matrix(
    c(
      0.2,
      0.5,
      0.3,
      0.3,
      0.3,
      0.4,
      0.4,
      0.4,
      0.2,
      0.5,
      0.2,
      0.3,
      0.6,
      0.2,
      0.2
    ),
    ncol = 3,
    byrow = TRUE,
    dimnames = list(NULL, c("a", "b", "c"))
  )
  observed <- !is.na(lv)
  share <- tapply(s[observed], lv[observed], sum) / sum(s[observed])
  e_actual <- ps[cbind(1:5, as.integer(lv))]
  w_cat <- wt_ate(
    ps,
    lv,
    exposure_type = "categorical",
    stabilize = TRUE,
    .sampling_weights = s
  )
  expect_equal(
    as.numeric(w_cat),
    s * as.numeric(share[as.character(lv)]) / e_actual
  )
})

test_that("a level held only by units of sampling weight zero has share zero", {
  ps <- matrix(
    c(0.2, 0.5, 0.3, 0.3, 0.3, 0.4, 0.4, 0.4, 0.2, 0.5, 0.2, 0.3),
    ncol = 3,
    byrow = TRUE,
    dimnames = list(NULL, c("a", "b", "c"))
  )
  lv <- factor(c("a", "b", "c", "a"), levels = c("a", "b", "c"))
  s <- c(1, 2, 0, 1)

  w <- wt_ate(
    ps,
    lv,
    exposure_type = "categorical",
    stabilize = TRUE,
    .sampling_weights = s
  )
  e_actual <- ps[cbind(1:4, as.integer(lv))]
  share <- c(a = 2 / 4, b = 2 / 4, c = 0)
  expect_equal(
    as.numeric(w),
    s * share[as.character(lv)] / e_actual,
    ignore_attr = "names"
  )
})

test_that("the tilted estimands are the balancing weights times s", {
  e <- fitted(sampling_glm())
  z <- sampling_data$z
  s <- sampling_data$s

  for (estimand in names(sampling_binary_fns)) {
    fn <- sampling_binary_fns[[estimand]]
    expect_equal(
      as.numeric(fn(e, z, .sampling_weights = s)),
      as.numeric(fn(e, z)) * s,
      tolerance = 1e-12,
      label = estimand
    )
  }

  skip_if_not_installed("nnet")
  ps <- stats::predict(sampling_multinom(), type = "probs")
  zm <- sampling_data$zm
  expect_equal(
    as.numeric(wt_ato(ps, zm, .sampling_weights = s)),
    as.numeric(wt_ato(ps, zm)) * s,
    tolerance = 1e-12
  )
  expect_equal(
    as.numeric(wt_atu(ps, zm, .focal_level = "b", .sampling_weights = s)),
    as.numeric(wt_atu(ps, zm, .focal_level = "b")) * s,
    tolerance = 1e-12
  )
})

test_that("censoring weights for a binary indicator read the sampling weights", {
  # `z` is read as the censoring indicator, 1 for a censored unit, and `e` as
  # each unit's probability of being censored.
  e <- unname(fitted(sampling_glm()))
  z <- sampling_data$z
  s <- sampling_data$s
  censored <- z == 1

  # An uncensored unit's weight is its sampling weight over its probability of
  # remaining uncensored, and a censored unit's is zero whatever its sampling
  # weight.
  unstabilized <- wt_cens(e, z, stabilize = FALSE, .sampling_weights = s)
  expect_identical(estimand(unstabilized), "uncensored")
  expect_true(is_sampling_weighted(unstabilized))
  expect_equal(
    as.numeric(unstabilized),
    ifelse(censored, 0, s / (1 - e)),
    tolerance = 1e-12
  )

  # The stabilizer is the sampling-weighted share of uncensored units, which
  # differs from the unweighted share for these sampling weights.
  share <- sum(s[!censored]) / sum(s)
  expect_gt(abs(share - mean(!censored)), 1e-3)
  stabilized <- wt_cens(e, z, stabilize = TRUE, .sampling_weights = s)
  expect_true(is_sampling_weighted(stabilized))
  expect_equal(
    as.numeric(stabilized),
    ifelse(censored, 0, share * s / (1 - e)),
    tolerance = 1e-12
  )
  expect_true(all(as.numeric(stabilized)[censored] == 0))
})

# ---- invariance -------------------------------------------------------------

test_that("sampling weights of one give the weights built without them", {
  e <- fitted(sampling_glm(weights = rep(1, nrow(sampling_data))))
  z <- sampling_data$z
  ones <- rep(1, length(z))

  for (estimand in names(sampling_binary_fns)) {
    fn <- sampling_binary_fns[[estimand]]
    with_s <- fn(e, z, .sampling_weights = ones)
    without <- fn(e, z)
    expect_identical(vec_data(with_s), vec_data(without), label = estimand)
    expect_identical(
      without_sampling_flag(with_s),
      without_sampling_flag(without),
      label = estimand
    )
    expect_true(is_sampling_weighted(with_s))
    expect_false(is_sampling_weighted(without))
  }

  with_s <- wt_ate(e, z, stabilize = TRUE, .sampling_weights = ones)
  without <- wt_ate(e, z, stabilize = TRUE)
  expect_equal(vec_data(with_s), vec_data(without), tolerance = 1e-14)
  expect_identical(
    without_sampling_flag(with_s),
    without_sampling_flag(without)
  )

  skip_if_not_installed("nnet")
  ps <- stats::predict(
    sampling_multinom(weights = rep(1, nrow(sampling_data))),
    type = "probs"
  )
  zm <- sampling_data$zm
  with_s <- wt_ate(ps, zm, stabilize = TRUE, .sampling_weights = ones)
  without <- wt_ate(ps, zm, stabilize = TRUE)
  expect_equal(vec_data(with_s), vec_data(without), tolerance = 1e-14)
  expect_identical(
    without_sampling_flag(with_s),
    without_sampling_flag(without)
  )
})

test_that("constant sampling weights scale the weights by that constant", {
  e <- fitted(sampling_glm(weights = rep(1, nrow(sampling_data))))
  z <- sampling_data$z
  const <- rep(2.5, length(z))

  for (estimand in names(sampling_binary_fns)) {
    fn <- sampling_binary_fns[[estimand]]
    expect_equal(
      as.numeric(fn(e, z, .sampling_weights = const)),
      2.5 * as.numeric(fn(e, z)),
      tolerance = 1e-12,
      label = estimand
    )
  }

  expect_equal(
    as.numeric(wt_ate(e, z, stabilize = TRUE, .sampling_weights = const)),
    2.5 * as.numeric(wt_ate(e, z, stabilize = TRUE)),
    tolerance = 1e-12
  )

  skip_if_not_installed("nnet")
  ps <- stats::predict(
    sampling_multinom(weights = rep(1, nrow(sampling_data))),
    type = "probs"
  )
  zm <- sampling_data$zm
  expect_equal(
    as.numeric(wt_ate(ps, zm, stabilize = TRUE, .sampling_weights = const)),
    2.5 * as.numeric(wt_ate(ps, zm, stabilize = TRUE)),
    tolerance = 1e-12
  )
})

test_that("the balancing part is unchanged when the sampling weights are rescaled", {
  s <- sampling_data$s
  fit <- sampling_glm(weights = s)
  fit_10 <- sampling_glm(weights = 10 * s)

  for (stabilize in c(FALSE, TRUE)) {
    w <- wt_ate(fit, stabilize = stabilize, .sampling_weights = s)
    w_10 <- wt_ate(fit_10, stabilize = stabilize, .sampling_weights = 10 * s)
    expect_equal(
      as.numeric(w_10) / (10 * s),
      as.numeric(w) / s,
      tolerance = 1e-7
    )
  }

  # On the numeric route the scores are fixed, so only the share and the
  # product read the sampling weights, and the balancing part is unchanged to
  # rounding.
  e <- fitted(fit)
  z <- sampling_data$z
  expect_equal(
    as.numeric(wt_ate(e, z, stabilize = TRUE, .sampling_weights = 10 * s)) /
      (10 * s),
    as.numeric(wt_ate(e, z, stabilize = TRUE, .sampling_weights = s)) / s,
    tolerance = 1e-12
  )
})

# ---- routes -----------------------------------------------------------------

test_that("every route to the weights accepts sampling weights", {
  e <- fitted(sampling_glm())
  z <- sampling_data$z
  s <- sampling_data$s
  expected <- as.numeric(wt_ate(e, z)) * s

  # A data frame of scores.
  ps_df <- data.frame(control = 1 - e, treated = e)
  expect_equal(
    as.numeric(wt_ate(
      ps_df,
      z,
      .propensity_col = treated,
      .sampling_weights = s
    )),
    expected
  )

  # A fitted model, read with its own exposure.
  expect_equal(
    as.numeric(wt_ate(sampling_glm(), .sampling_weights = s)),
    expected
  )

  # Scores modified before weighting keep their treatment, times s.
  # `ps_refit()` refits from the model's own call, so the fit names its weights
  # by a column of the data it was fit to.
  fit <- stats::glm(
    z ~ x1 + x2 + x3,
    data = sampling_data,
    weights = s,
    family = stats::quasibinomial()
  )
  trimmed <- ps_refit(ps_trim(fit, lower = 0.1, upper = 0.9), fit)
  expect_equal(
    as.numeric(wt_ate(trimmed, z, .sampling_weights = s)),
    as.numeric(wt_ate(trimmed, z)) * s
  )
  expect_true(is_sampling_weighted(wt_att(trimmed, z, .sampling_weights = s)))

  truncated <- ps_trunc(e, lower = 0.1, upper = 0.9)
  expect_equal(
    as.numeric(wt_ato(truncated, z, .sampling_weights = s)),
    as.numeric(wt_ato(truncated, z)) * s
  )

  calibrated <- ps_calibrate(e, z, smooth = FALSE)
  expect_equal(
    as.numeric(wt_ate(calibrated, z, .sampling_weights = s)),
    as.numeric(wt_ate(calibrated, z)) * s
  )
  expect_true(is_ps_calibrated(wt_ate(calibrated, z, .sampling_weights = s)))
})

# A smaller sample for the route table, kept at file level because
# `ps_refit()` refits a model from its own call, which names the data it was fit
# to.
sampling_route_data <- sampling_data[seq_len(150), ]

# A trimmed score that was not refit warns at every weight function it reaches,
# which is true of the fixture and beside the point of the table.
muffle_no_refit <- function(expr) {
  withCallingHandlers(
    expr,
    propensity_no_refit_warning = function(cnd) {
      invokeRestart("muffleWarning")
    }
  )
}

# Every route into every weight function, read with and without sampling
# weights. Each route is a list of the arguments a weight function is called
# with, so a route that forwards nothing would hand the numeric method weights
# built for the sample alone, and the product would not hold.
sampling_routes <- function() {
  d <- sampling_route_data
  s <- d$s
  fit <- stats::glm(
    z ~ x1 + x2 + x3,
    data = sampling_route_data,
    weights = s,
    family = stats::quasibinomial()
  )
  e <- unname(fitted(fit))
  z <- d$z

  binary <- list(
    numeric = list(e, z),
    glm = list(fit),
    data_frame = list(data.frame(control = 1 - e, treated = e), z),
    modified_column = list(
      data.frame(
        control = 1 - e,
        treated = ps_trunc(e, lower = 0.1, upper = 0.9)
      ),
      z
    ),
    ps_trim_refit = list(
      ps_refit(ps_trim(fit, lower = 0.1, upper = 0.9), fit),
      z
    ),
    ps_trim = list(ps_trim(e, lower = 0.1, upper = 0.9), z),
    ps_trunc = list(ps_trunc(e, lower = 0.1, upper = 0.9), z),
    ps_calib = list(ps_calibrate(e, z, smooth = FALSE), z)
  )

  categorical <- list()
  if (rlang::is_installed("nnet")) {
    mfit <- nnet::multinom(
      zm ~ x1 + x2 + x3,
      data = sampling_route_data,
      weights = s,
      trace = FALSE
    )
    ps <- stats::predict(mfit, type = "probs")
    zm <- d$zm
    categorical <- list(
      numeric = list(ps, zm),
      multinom = list(mfit),
      data_frame = list(as.data.frame(ps), zm),
      ps_trim_matrix = list(
        ps_trim(ps, .exposure = zm, method = "ps", lower = 0.05),
        zm
      ),
      ps_trunc_matrix = list(
        ps_trunc(ps, .exposure = zm, method = "ps", lower = 0.05),
        zm
      )
    )
  }

  # A dose model, read by every route a continuous exposure takes. The density
  # trims record the spread the trim was read at, which the weights use as
  # given, so each route carries the fitted means and the spread its weights
  # are read at. A density trim set with the sampling weights must be weighted
  # with them, so its unweighted reading uses the same trim set without them.
  fit_dose <- stats::lm(
    a ~ x1 + x2 + x3,
    data = sampling_route_data,
    weights = s
  )
  glm_dose <- stats::glm(
    a ~ x1 + x2 + x3,
    data = sampling_route_data,
    weights = s,
    family = stats::gaussian()
  )
  mu <- unname(fitted(fit_dose))
  a <- d$a
  trimmed <- ps_trim(
    fit_dose,
    method = "density",
    lower = 0.05,
    .sampling_weights = s
  )
  refit <- ps_refit(trimmed, fit_dose, .sampling_weights = s)
  trimmed_sample <- ps_trim(fit_dose, method = "density", lower = 0.05)
  refit_sample <- ps_refit(trimmed_sample, fit_dose)
  continuous <- list(
    numeric = list(args = list(mu, a), mu = mu),
    lm = list(args = list(fit_dose), mu = mu),
    glm = list(args = list(glm_dose), mu = unname(fitted(glm_dose))),
    data_frame = list(args = list(data.frame(mu = mu), a), mu = mu),
    ps_trim = list(
      args = list(trimmed, a),
      args_sample = list(trimmed_sample, a),
      mu = as.numeric(trimmed),
      sigma = attr(trimmed, "ps_trim_meta")$sigma
    ),
    ps_trim_refit = list(
      args = list(refit, a),
      args_sample = list(refit_sample, a),
      mu = as.numeric(refit),
      sigma = attr(refit, "ps_trim_meta")$sigma
    )
  )

  list(
    s = s,
    z = z,
    a = a,
    binary = binary,
    categorical = categorical,
    continuous = continuous
  )
}

test_that("every route of every weight function multiplies by s", {
  routes <- sampling_routes()
  s <- routes$s

  # The ATE and censoring weights unstabilized, which have no population
  # quantity of their own, so the product is exactly the weights times s.
  binary_fns <- list(
    wt_ate = function(...) wt_ate(..., stabilize = FALSE),
    wt_att = wt_att,
    wt_atu = wt_atu,
    wt_atc = wt_atc,
    wt_atm = wt_atm,
    wt_ato = wt_ato,
    wt_entropy = wt_entropy,
    wt_cens = function(...) wt_cens(..., stabilize = FALSE)
  )

  check_route <- function(fn, args, label) {
    without <- muffle_no_refit(rlang::exec(fn, !!!args))
    with_s <- muffle_no_refit(rlang::exec(fn, !!!args, .sampling_weights = s))
    expect_equal(
      as.numeric(with_s),
      as.numeric(without) * s,
      tolerance = 1e-12,
      ignore_attr = "names",
      label = label
    )
    expect_true(is_sampling_weighted(with_s), label = label)
    expect_false(is_sampling_weighted(without), label = label)
    expect_identical(estimand(with_s), estimand(without), label = label)
  }

  # The censoring weights read `z` as the censoring indicator, so every
  # censored unit a route reports a weight for gets exactly zero, whatever its
  # sampling weight, and every uncensored unit a positive weight.
  for (route in names(routes$binary)) {
    with_s <- muffle_no_refit(rlang::exec(
      binary_fns$wt_cens,
      !!!routes$binary[[route]],
      .sampling_weights = s
    ))
    values <- as.numeric(with_s)
    reported <- !is.na(values)
    label <- paste("wt_cens on the binary", route, "route")
    expect_true(any(routes$z == 1 & reported), label = label)
    expect_true(all(values[routes$z == 1 & reported] == 0), label = label)
    expect_true(all(values[routes$z == 0 & reported] > 0), label = label)
  }

  for (route in names(routes$binary)) {
    for (fn in names(binary_fns)) {
      check_route(
        binary_fns[[fn]],
        routes$binary[[route]],
        paste(fn, "on the binary", route, "route")
      )
    }
  }

  # A continuous exposure's weights read the sampling weights in their
  # spreads and in the marginal numerator, so every route is held to the
  # weights written out by hand rather than to the unweighted ones times s. A
  # density trim's recorded spread is used as given.
  for (route in names(routes$continuous)) {
    entry <- routes$continuous[[route]]
    expected <- sw_marginal_normal(routes$a, entry$mu, s, sigma = entry$sigma)
    for (fn in c("wt_ate", "wt_cens")) {
      label <- paste(fn, "on the continuous", route, "route")
      args_sample <- entry$args_sample
      if (is.null(args_sample)) {
        args_sample <- entry$args
      }
      without <- muffle_no_refit(rlang::exec(fn, !!!args_sample))
      with_s <- muffle_no_refit(
        rlang::exec(fn, !!!entry$args, .sampling_weights = s)
      )
      expect_equal(
        as.numeric(with_s),
        expected,
        tolerance = 1e-10,
        ignore_attr = "names",
        label = label
      )
      expect_true(is_sampling_weighted(with_s), label = label)
      expect_false(is_sampling_weighted(without), label = label)
      expect_identical(estimand(with_s), estimand(without), label = label)
    }
  }

  skip_if_not_installed("nnet")

  categorical_fns <- list(
    wt_ate = function(...) wt_ate(..., stabilize = FALSE),
    wt_att = function(...) wt_att(..., .focal_level = "b"),
    wt_atu = function(...) wt_atu(..., .focal_level = "b"),
    wt_atc = function(...) wt_atc(..., .focal_level = "b"),
    wt_atm = wt_atm,
    wt_ato = wt_ato,
    wt_entropy = wt_entropy
  )

  for (route in names(routes$categorical)) {
    for (fn in names(categorical_fns)) {
      check_route(
        categorical_fns[[fn]],
        routes$categorical[[route]],
        paste(fn, "on the categorical", route, "route")
      )
    }
  }
})

test_that("a stabilization score is used as given with sampling weights", {
  e <- c(0.3, 0.6, 0.4, 0.7)
  z <- c(1, 0, 0, 1)
  s <- c(2, 1, 0.5, 3)
  score <- c(0.4, 0.8, 0.6, 0.5)

  w <- wt_ate(
    e,
    z,
    stabilize = TRUE,
    stabilization_score = score,
    .sampling_weights = s
  )
  expect_equal(
    as.numeric(w),
    s * score * (z / e + (1 - z) / (1 - e))
  )
  expect_identical(stabilization_score(w), score)
  expect_true(is_stabilized(w))
  expect_true(is_sampling_weighted(w))
})

test_that("zero sampling weights are allowed and give zero weights", {
  e <- fitted(sampling_glm())
  z <- sampling_data$z
  s <- sampling_data$s
  s[c(1, 5, 9)] <- 0

  w <- wt_ate(e, z, stabilize = TRUE, .sampling_weights = s)
  expect_identical(as.numeric(w[c(1, 5, 9)]), c(0, 0, 0))

  p1 <- sum(s[z == 1]) / sum(s)
  expect_equal(
    as.numeric(w),
    s * (z * p1 / e + (1 - z) * (1 - p1) / (1 - e)),
    ignore_attr = "names"
  )
})

# ---- validation -------------------------------------------------------------

test_that("sampling weights are validated", {
  e <- c(0.3, 0.6, 0.4, 0.7)
  z <- c(1, 0, 0, 1)

  expect_propensity_error(
    wt_ate(e, z, .sampling_weights = c(1, NA, 1, 1))
  )
  expect_propensity_error(
    wt_ate(e, z, .sampling_weights = c(1, -1, 1, 1))
  )
  expect_propensity_error(
    wt_ate(e, z, .sampling_weights = c(1, Inf, 1, 1))
  )
  expect_propensity_error(
    wt_ate(e, z, .sampling_weights = c("1", "1", "1", "1"))
  )
  expect_propensity_error(
    wt_ate(e, z, .sampling_weights = c(1, 1, 1))
  )
  expect_propensity_error(
    wt_ate(e, z, .sampling_weights = c(0, 0, 0, 0))
  )
  expect_propensity_error(
    wt_ate(e, z, .sampling_weights = matrix(1, nrow = 4, ncol = 2))
  )

  bad <- list(
    c(1, NA, 1, 1),
    c(1, NaN, 1, 1),
    c(1, -1, 1, 1),
    c(1, Inf, 1, 1),
    c("1", "1", "1", "1"),
    c(TRUE, TRUE, TRUE, TRUE),
    factor(c(1, 1, 1, 1)),
    c(1, 1, 1),
    c(0, 0, 0, 0),
    matrix(1, nrow = 4, ncol = 2),
    array(1, dim = c(4, 1, 1)),
    list(1, 1, 1, 1)
  )
  for (s in bad) {
    for (fn in sampling_binary_fns) {
      expect_error(
        fn(e, z, .sampling_weights = s),
        class = "propensity_sampling_weights_error"
      )
    }
  }

  # A single column is one value per unit, and integers are numbers.
  expect_equal(
    as.numeric(wt_ate(e, z, .sampling_weights = matrix(c(1, 2, 3, 4)))),
    as.numeric(wt_ate(e, z)) * c(1, 2, 3, 4)
  )
  expect_equal(
    as.numeric(wt_ate(e, z, .sampling_weights = 1:4)),
    as.numeric(wt_ate(e, z)) * 1:4
  )
  expect_equal(
    as.numeric(wt_ate(e, z, .sampling_weights = array(c(1, 2, 3, 4)))),
    as.numeric(wt_ate(e, z)) * c(1, 2, 3, 4)
  )
})

test_that("sampling weights held only by units with no exposure are refused", {
  e <- c(0.3, 0.6, 0.4, 0.7)
  z <- c(1, 0, NA, 1)
  s <- c(0, 0, 5, 0)

  # Every share a stabilized weight reads would be 0 / 0, so the weights would
  # describe no population whether or not they are stabilized.
  expect_propensity_error(
    wt_ate(e, z, stabilize = TRUE, .sampling_weights = s)
  )
  for (fn in sampling_binary_fns) {
    expect_error(
      fn(e, z, .sampling_weights = s),
      class = "propensity_sampling_weights_error"
    )
  }

  lv <- factor(c("a", "b", NA, "c"), levels = c("a", "b", "c"))
  ps <- matrix(
    c(0.2, 0.5, 0.3, 0.3, 0.3, 0.4, 0.4, 0.4, 0.2, 0.5, 0.2, 0.3),
    ncol = 3,
    byrow = TRUE,
    dimnames = list(NULL, c("a", "b", "c"))
  )
  expect_error(
    wt_ate(ps, lv, stabilize = TRUE, .sampling_weights = s),
    class = "propensity_sampling_weights_error"
  )
})

test_that("sampling weights do not change the case of no observed exposure", {
  e <- c(0.3, 0.6, 0.4, 0.7)
  z <- c(NA_real_, NA, NA, NA)
  s <- c(1, 2, 1, 1)

  # With no exposure observed there is no unit for the zero check to read, so
  # the weights behave as they do without sampling weights.
  expect_error(
    wt_ate(e, z, exposure_type = "binary"),
    class = "propensity_binary_transform_error"
  )
  expect_error(
    wt_ate(e, z, exposure_type = "binary", .sampling_weights = s),
    class = "propensity_binary_transform_error"
  )

  lv <- factor(rep(NA, 4), levels = c("a", "b", "c"))
  ps <- matrix(
    c(0.2, 0.5, 0.3, 0.3, 0.3, 0.4, 0.4, 0.4, 0.2, 0.5, 0.2, 0.3),
    ncol = 3,
    byrow = TRUE,
    dimnames = list(NULL, c("a", "b", "c"))
  )
  w <- wt_ate(ps, lv, exposure_type = "categorical", .sampling_weights = s)
  expect_identical(
    as.numeric(w),
    as.numeric(wt_ate(ps, lv, exposure_type = "categorical"))
  )
  expect_true(all(is.na(as.numeric(w))))
})

test_that("a sampling weight refusal names the function the user called", {
  e <- c(0.3, 0.6, 0.4, 0.7)
  z <- c(1, 0, 0, 1)

  expect_identical(
    condition_call_name(
      wt_att(e, z, .sampling_weights = c(1, -1, 1, 1)),
      classes = "propensity_sampling_weights_error"
    ),
    "wt_att"
  )
  expect_identical(
    condition_call_name(
      wt_cens(e, z, .sampling_weights = c(1, 1)),
      classes = "propensity_sampling_weights_error"
    ),
    "wt_cens"
  )
  expect_identical(
    condition_call_name(
      wt_ate(sampling_glm(), .sampling_weights = 1),
      classes = "propensity_sampling_weights_error"
    ),
    "wt_ate"
  )
})

test_that("a model fit with prior weights not proportional to s is refused", {
  s <- sampling_data$s
  other <- rev(s)

  expect_propensity_error(
    wt_ate(sampling_glm(weights = other), .sampling_weights = s)
  )
  for (fn in sampling_binary_fns) {
    expect_error(
      fn(sampling_glm(weights = other), .sampling_weights = s),
      class = "propensity_sampling_weights_model_error"
    )
  }

  skip_if_not_installed("nnet")
  expect_error(
    wt_ate(sampling_multinom(weights = other), .sampling_weights = s),
    class = "propensity_sampling_weights_model_error"
  )
})

test_that("a model fit without weights or with weights proportional to s is accepted", {
  s <- sampling_data$s
  z <- sampling_data$z

  unweighted <- stats::glm(
    z ~ x1 + x2 + x3,
    data = sampling_data,
    family = stats::binomial()
  )
  expect_equal(
    as.numeric(wt_ate(unweighted, .sampling_weights = s)),
    as.numeric(wt_ate(fitted(unweighted), z)) * s
  )

  proportional <- sampling_glm(weights = 4 * s)
  expect_equal(
    as.numeric(wt_ate(proportional, .sampling_weights = s)),
    as.numeric(wt_ate(fitted(proportional), z)) * s
  )

  # A model fit with weights is not read for sampling weights on its own.
  expect_false(is_sampling_weighted(wt_ate(sampling_glm())))

  skip_if_not_installed("nnet")
  multinom_unweighted <- nnet::multinom(
    zm ~ x1 + x2 + x3,
    data = sampling_data,
    trace = FALSE
  )
  expect_true(is_sampling_weighted(
    wt_ate(multinom_unweighted, .sampling_weights = s)
  ))
  expect_true(is_sampling_weighted(
    wt_ate(sampling_multinom(weights = s / 3), .sampling_weights = s)
  ))
})

test_that("a model that dropped rows is checked over the rows it kept", {
  data <- sampling_data
  data$x1[c(3, 10)] <- NA
  s <- data$s

  fit_exclude <- sampling_glm(
    weights = s,
    data = data,
    na.action = stats::na.exclude
  )

  w <- wt_ate(fit_exclude, .sampling_weights = s)
  expect_length(w, nrow(data))
  expect_true(all(is.na(w[c(3, 10)])))
  expect_equal(
    as.numeric(w),
    as.numeric(wt_ate(fitted(fit_exclude), data$z)) * s
  )

  fit_other <- sampling_glm(
    weights = rev(s),
    data = data,
    na.action = stats::na.exclude
  )
  expect_error(
    wt_ate(fit_other, .sampling_weights = s),
    class = "propensity_sampling_weights_model_error"
  )
})

test_that("a weighted model fit to other rows is reported as the wrong length", {
  s <- sampling_data$s
  z <- sampling_data$z
  data <- sampling_data[1:200, ]
  data$w_fit <- data$s

  # Its case weights cover other units than the sampling weights do, so the
  # scores are held against the exposure, by length, before they are compared.
  fit_sub <- stats::glm(
    z ~ x1 + x2 + x3,
    data = data,
    weights = w_fit,
    family = stats::quasibinomial()
  )
  expect_error(
    wt_ate(fit_sub, .exposure = z, .sampling_weights = s),
    class = "propensity_length_error"
  )

  skip_if_not_installed("nnet")
  multinom_sub <- nnet::multinom(
    zm ~ x1 + x2 + x3,
    data = data,
    weights = w_fit,
    trace = FALSE
  )
  expect_error(
    wt_ate(
      multinom_sub,
      .exposure = sampling_data$zm,
      .sampling_weights = s
    ),
    class = "propensity_matrix_dims_error"
  )
})

test_that("a numerator model may be unweighted or weighted by s", {
  s <- sampling_data$s
  fit <- sampling_glm()
  data <- sampling_data
  data$w_fit <- s

  num_weighted <- stats::glm(
    z ~ x2,
    data = data,
    weights = w_fit,
    family = stats::quasibinomial()
  )
  num_unweighted <- stats::glm(z ~ x2, data = data, family = stats::binomial())

  e <- fitted(fit)
  z <- data$z
  for (num in list(num_weighted, num_unweighted)) {
    p <- fitted(num)
    expected <- s * (z * p / e + (1 - z) * (1 - p) / (1 - e))
    w <- wt_ate(fit, stabilize = num, .sampling_weights = s)
    expect_equal(as.numeric(w), expected, ignore_attr = "names")
    expect_identical(numerator_model(w), num)
  }

  data$w_other <- rev(s)
  num_other <- stats::glm(
    z ~ x2,
    data = data,
    weights = w_other,
    family = stats::quasibinomial()
  )
  expect_propensity_error(
    wt_ate(fit, stabilize = num_other, .sampling_weights = s)
  )
  expect_error(
    wt_ate(fit, stabilize = num_other, .sampling_weights = s),
    class = "propensity_numerator_error"
  )

  # A numerator model fit to other rows is reported as the wrong length before
  # its case weights are read against the sampling weights.
  num_short <- stats::glm(
    z ~ x2,
    data = data[1:200, ],
    weights = w_fit,
    family = stats::quasibinomial()
  )
  expect_error(
    wt_ate(fit, stabilize = num_short, .sampling_weights = s),
    class = "propensity_length_error"
  )

  # Without sampling weights a weighted numerator model is refused as before.
  expect_error(
    wt_ate(fitted(fit), z, stabilize = num_weighted),
    class = "propensity_numerator_error"
  )
})

test_that("a categorical numerator model may be weighted by s", {
  skip_if_not_installed("nnet")
  s <- sampling_data$s
  data <- sampling_data
  data$w_fit <- s
  fit <- sampling_multinom()
  num <- nnet::multinom(zm ~ x2, data = data, weights = w_fit, trace = FALSE)

  w <- wt_ate(fit, stabilize = num, .sampling_weights = s)
  zm <- data$zm
  p_num <- fitted(num)[cbind(seq_along(zm), as.integer(zm))]
  p_den <- fitted(fit)[cbind(seq_along(zm), as.integer(zm))]
  expect_equal(as.numeric(w), s * p_num / p_den, ignore_attr = "names")

  data$w_other <- rev(s)
  num_other <- nnet::multinom(
    zm ~ x2,
    data = data,
    weights = w_other,
    trace = FALSE
  )
  expect_error(
    wt_ate(fit, stabilize = num_other, .sampling_weights = s),
    class = "propensity_sampling_weights_model_error"
  )
})

# ---- continuous exposures ---------------------------------------------------

test_that("continuous integrated weights equal WeightIt's weights times s", {
  skip_on_cran()
  skip_if_not_installed("WeightIt", "2.0.0")

  s <- sampling_data$s
  fit <- sampling_lm()

  # WeightIt standardizes by the sampling-weighted root mean square whatever
  # the family, so the parity is written at that estimator.
  families <- list(
    list(ours = "normal", theirs = "dnorm"),
    list(ours = dens_t(df = 4, sigma_method = "rms"), theirs = "dt_4"),
    list(ours = dens_laplace(sigma_method = "rms"), theirs = "dlaplace")
  )

  for (family in families) {
    theirs <- WeightIt::weightit(
      a ~ x1 + x2 + x3,
      data = sampling_data,
      method = "glm",
      density = family$theirs,
      s.weights = "s"
    )
    expected <- as.numeric(theirs$weights * theirs$s.weights)

    ours <- wt_ate(
      fit,
      stabilize = TRUE,
      .density = family$ours,
      numerator = "integrated",
      .sampling_weights = s
    )
    expect_equal(
      as.numeric(ours),
      expected,
      tolerance = 1e-6,
      ignore_attr = TRUE,
      label = family$theirs
    )
    expect_true(is_sampling_weighted(ours))

    # A dose model fit with `glm()` is the same route.
    glm_fit <- stats::glm(
      a ~ x1 + x2 + x3,
      data = sampling_data,
      weights = s,
      family = stats::gaussian()
    )
    expect_equal(
      as.numeric(wt_ate(
        glm_fit,
        stabilize = TRUE,
        .density = family$ours,
        numerator = "integrated",
        .sampling_weights = s
      )),
      expected,
      tolerance = 1e-6,
      ignore_attr = TRUE,
      label = family$theirs
    )
  }
})

test_that("the conditional spread is sampling-weighted under every family", {
  s <- sampling_data$s
  a <- sampling_data$a
  fit <- sampling_lm()
  mu <- unname(fitted(fit))
  r <- a - mu

  families <- list(
    list(
      input = "normal",
      g = stats::dnorm,
      sigma = sw_rms(r, s)
    ),
    list(
      input = dens_t(df = 4, sigma_method = "rms"),
      g = function(z) stats::dt(z, df = 4),
      sigma = sw_rms(r, s)
    ),
    list(
      input = dens_laplace(sigma_method = "rms"),
      g = function(z) exp(-abs(z)) / 2,
      sigma = sw_rms(r, s)
    ),
    list(
      input = dens_t(df = 4),
      g = function(z) stats::dt(z, df = 4),
      sigma = sw_t_scale_mle(r, s, df = 4)
    ),
    # The likelihood search settles to about the square root of the machine
    # epsilon, so the oracle is read to that; the closed form it confirms is
    # read exactly in the tests below.
    list(
      input = "laplace",
      g = function(z) exp(-abs(z)) / 2,
      sigma = sw_laplace_scale_mle(r, s),
      tolerance = 1e-6
    )
  )

  for (family in families) {
    # Unstabilized weights are the sampling weight over the conditional density
    # alone, so the spread is all they read.
    w <- wt_ate(
      fit,
      stabilize = FALSE,
      .density = family$input,
      .sampling_weights = s
    )
    expect_equal(
      as.numeric(w),
      s * family$sigma / family$g(r / family$sigma),
      tolerance = if (is.null(family$tolerance)) 1e-9 else family$tolerance,
      ignore_attr = TRUE
    )

    # The weighted spread is not the unweighted one, so the test can tell.
    unweighted <- wt_ate(fit, stabilize = FALSE, .density = family$input)
    expect_false(isTRUE(all.equal(
      as.numeric(w),
      as.numeric(unweighted) * s,
      tolerance = 1e-6
    )))
  }
})

test_that("the marginal numerator reads the sampling-weighted moments", {
  s <- sampling_data$s
  a <- sampling_data$a
  fit <- sampling_lm()
  mu <- unname(fitted(fit))
  r <- a - mu

  expect_equal(
    as.numeric(wt_ate(fit, .sampling_weights = s)),
    sw_marginal_normal(a, mu, s),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
  expect_equal(
    as.numeric(wt_cens(fit, .sampling_weights = s)),
    sw_marginal_normal(a, mu, s),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )

  # The families spread by their own estimator spread the marginal density by
  # it too, each read with the sampling weights.
  mu_a <- sw_mean(a, s)
  r_a <- a - mu_a
  g_t <- function(z) stats::dt(z, df = 4)
  sigma <- sw_t_scale_mle(r, s, df = 4)
  sigma_a <- sw_t_scale_mle(r_a, s, df = 4)
  expect_equal(
    as.numeric(wt_ate(fit, .density = dens_t(df = 4), .sampling_weights = s)),
    s * (g_t(r_a / sigma_a) / sigma_a) / (g_t(r / sigma) / sigma),
    tolerance = 1e-9,
    ignore_attr = TRUE
  )

  # The Laplace scale is the weighted mean absolute residual in closed form.
  g_l <- function(z) exp(-abs(z)) / 2
  sigma <- sw_mean_abs(r, s)
  sigma_a <- sw_mean_abs(r_a, s)
  expect_equal(sigma, sw_laplace_scale_mle(r, s), tolerance = 1e-6)
  expect_equal(
    as.numeric(wt_ate(fit, .density = "laplace", .sampling_weights = s)),
    s * (g_l(r_a / sigma_a) / sigma_a) / (g_l(r / sigma) / sigma),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
})

test_that("the integrated numerator averages the units with their sampling weights", {
  s <- sampling_data$s
  a <- sampling_data$a
  fit <- sampling_lm()
  mu <- unname(fitted(fit))
  r <- a - mu

  expect_equal(
    as.numeric(wt_ate(fit, numerator = "integrated", .sampling_weights = s)),
    sw_integrated(stats::dnorm, a, mu, s, sigma = sw_rms(r, s)),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )

  g_l <- function(z) exp(-abs(z)) / 2
  expect_equal(
    as.numeric(wt_ate(
      fit,
      .density = "laplace",
      numerator = "integrated",
      .sampling_weights = s
    )),
    sw_integrated(g_l, a, mu, s, sigma = sw_mean_abs(r, s)),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
})

test_that("each sampling-weighted spread is the root of its weighted row", {
  s <- sampling_data$s
  r <- sampling_data$a - unname(fitted(sampling_lm()))
  r[c(4, 17)] <- NA

  densities <- list(dens_normal(), dens_t(df = 4), dens_laplace())
  for (density in densities) {
    sigma <- density_scale_estimate(r, density, weights = s)
    row <- density_scale_row(r, sigma^2, density)
    expect_equal(
      sum(s * row, na.rm = TRUE) / sum(s),
      0,
      tolerance = 1e-10,
      label = density$family
    )

    # Without weights the estimator is the one every existing caller reads.
    expect_identical(
      density_scale_estimate(r, density, weights = NULL),
      density_scale_estimate(r, density)
    )
  }

  expect_identical(
    t_sigma_mle(r, df = 4, weights = NULL),
    t_sigma_mle(r, df = 4)
  )
  expect_identical(laplace_sigma_mle(r, weights = NULL), laplace_sigma_mle(r))

  # The marginal moments are the roots of the marginal rows times s.
  a <- sampling_data$a
  moments <- continuous_marginal_moments(a, dens_t(df = 4), weights = s)
  expect_equal(sum(s * (a - moments$mu)), 0, tolerance = 1e-10)
  expect_equal(
    sum(s * density_scale_row(a - moments$mu, moments$sigma^2, dens_t(df = 4))),
    0,
    tolerance = 1e-10
  )
})

test_that("the t scale reads its degenerate case in the sampling weights", {
  r <- c(0, 0, 0, 1, 2)

  # Unweighted, two of five residuals are not zero, which leaves the score
  # positive at a scale of nothing. Weighted so that the zeros hold most of the
  # population, the likelihood has no maximum at a positive scale.
  expect_gt(t_sigma_mle(r, df = 4), 0)
  expect_error(
    t_sigma_mle(r, df = 4, weights = c(5, 5, 5, 1, 1)),
    class = "propensity_density_error"
  )
  expect_snapshot(
    t_sigma_mle(r, df = 4, weights = c(5, 5, 5, 1, 1)),
    error = TRUE
  )

  # A unit of sampling weight zero counts for no one.
  expect_identical(
    t_sigma_mle(c(r, 50), df = 4, weights = c(1, 1, 1, 1, 1, 0)),
    t_sigma_mle(r, df = 4, weights = c(1, 1, 1, 1, 1))
  )

  # Nor is it counted among the residuals the degenerate case reports: the
  # message speaks of the five units that hold the sampling weight, not of six.
  cnd <- rlang::catch_cnd(
    t_sigma_mle(c(r, 50), df = 4, weights = c(5, 5, 5, 1, 1, 0)),
    classes = "propensity_density_error"
  )
  expect_s3_class(cnd, "propensity_density_error")
  message <- gsub("\\s+", " ", conditionMessage(cnd))
  expect_match(message, "3 of the 5 residuals", fixed = TRUE)
  expect_match(message, "hold 88% of the sampling weight", fixed = TRUE)
  expect_snapshot(
    t_sigma_mle(c(r, 50), df = 4, weights = c(5, 5, 5, 1, 1, 0)),
    error = TRUE
  )
})

test_that("a continuous numerator model may be unweighted or weighted by s", {
  s <- sampling_data$s
  a <- sampling_data$a
  fit <- sampling_lm()
  mu <- unname(fitted(fit))
  sigma <- sw_rms(a - mu, s)
  data <- sampling_data
  data$w_fit <- s

  num_weighted <- stats::lm(a ~ x2, data = data, weights = w_fit)
  num_unweighted <- stats::lm(a ~ x2, data = data)

  for (num in list(num_weighted, num_unweighted)) {
    mu_n <- unname(fitted(num))
    sigma_n <- sw_rms(a - mu_n, s)
    w <- wt_ate(fit, stabilize = num, .sampling_weights = s)
    expect_equal(
      as.numeric(w),
      s * stats::dnorm(a, mu_n, sigma_n) / stats::dnorm(a, mu, sigma),
      tolerance = 1e-12,
      ignore_attr = TRUE
    )
    expect_identical(numerator_model(w), num)
  }

  data$w_other <- rev(s)
  num_other <- stats::lm(a ~ x2, data = data, weights = w_other)
  expect_error(
    wt_ate(fit, stabilize = num_other, .sampling_weights = s),
    class = "propensity_sampling_weights_model_error"
  )
  expect_error(
    wt_cens(fit, stabilize = num_other, .sampling_weights = s),
    class = "propensity_numerator_error"
  )

  # Without sampling weights a weighted numerator model is refused as before.
  expect_error(
    wt_ate(mu, a, stabilize = num_weighted),
    class = "propensity_numerator_error"
  )
})

test_that("a supplied spread and a stabilization score are used as given", {
  s <- sampling_data$s
  a <- sampling_data$a
  mu <- unname(fitted(sampling_lm()))

  expect_equal(
    as.numeric(wt_ate(mu, a, .sigma = 1.3, .sampling_weights = s)),
    sw_marginal_normal(a, mu, s, sigma = 1.3),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )

  score <- seq(0.2, 0.4, length.out = length(a))
  sigma <- sw_rms(a - mu, s)
  w <- wt_ate(
    mu,
    a,
    stabilize = TRUE,
    stabilization_score = score,
    .sampling_weights = s
  )
  expect_equal(
    as.numeric(w),
    s * score / stats::dnorm(a, mu, sigma),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
  expect_identical(stabilization_score(w), score)
})

test_that("continuous sampling weights of one give the weights built without them", {
  fit <- sampling_lm(weights = rep(1, nrow(sampling_data)))
  mu <- unname(fitted(fit))
  a <- sampling_data$a
  ones <- rep(1, length(a))
  num <- stats::lm(a ~ x2, data = sampling_data)

  settings <- list(
    list(),
    list(stabilize = FALSE),
    list(numerator = "integrated"),
    list(.density = dens_t(df = 4)),
    list(.density = "laplace"),
    list(.density = "laplace", numerator = "integrated"),
    list(stabilize = num)
  )

  for (setting in settings) {
    with_s <- rlang::exec(wt_ate, mu, a, !!!setting, .sampling_weights = ones)
    without <- rlang::exec(wt_ate, mu, a, !!!setting)
    expect_equal(vec_data(with_s), vec_data(without), tolerance = 1e-12)
    expect_identical(
      without_sampling_flag(with_s),
      without_sampling_flag(without)
    )
    expect_true(is_sampling_weighted(with_s))

    const <- rep(2.5, length(a))
    expect_equal(
      as.numeric(rlang::exec(
        wt_ate,
        mu,
        a,
        !!!setting,
        .sampling_weights = const
      )),
      2.5 * as.numeric(without),
      tolerance = 1e-12
    )
  }

  expect_equal(
    as.numeric(wt_cens(fit, .sampling_weights = ones)),
    as.numeric(wt_cens(fit)),
    tolerance = 1e-12
  )
})

test_that("equal continuous sampling weights give exactly the unweighted moments", {
  skip_if_not_installed("MASS")
  fit <- sampling_lm(weights = rep(1, nrow(sampling_data)))
  mu <- unname(fitted(fit))
  a <- sampling_data$a
  num <- stats::lm(a ~ x2, data = sampling_data)

  settings <- list(
    list(),
    list(stabilize = FALSE),
    list(numerator = "integrated"),
    list(.density = dens_t(df = 4)),
    list(.density = dens_t(df = 4, sigma_method = "mle")),
    list(.density = "laplace"),
    list(.density = dens_laplace(sigma_method = "mle")),
    list(stabilize = num)
  )

  # Weights of three times the unweighted weights are exact, so any difference
  # is in the spreads, the location, or the numerator they were read at.
  three <- rep(3, length(a))
  for (setting in settings) {
    with_s <- rlang::exec(wt_ate, mu, a, !!!setting, .sampling_weights = three)
    without <- rlang::exec(wt_ate, mu, a, !!!setting)
    expect_identical(as.numeric(with_s), 3 * as.numeric(without))
  }

  # A unit of sampling weight zero is set aside, and the rest are read as the
  # unweighted units they then are.
  zeroed <- three
  zeroed[1:5] <- 0
  expect_identical(
    density_scale_estimate(a - mu, NULL, weights = zeroed),
    density_scale_estimate((a - mu)[-(1:5)], NULL)
  )
  expect_identical(
    density_scale_estimate(
      a - mu,
      dens_t(df = 4, sigma_method = "mle"),
      weights = zeroed
    ),
    density_scale_estimate(
      (a - mu)[-(1:5)],
      dens_t(df = 4, sigma_method = "mle")
    )
  )

  # The trims of a dose read the same spreads.
  for (method in c("density", "resid")) {
    for (density in list(
      list(),
      list(.density = dens_t(df = 4, sigma_method = "mle"))
    )) {
      args <- c(
        list(fit, method = method, upper = if (method == "resid") 2.5),
        density
      )
      with_s <- rlang::exec(ps_trim, !!!args, .sampling_weights = three)
      without <- rlang::exec(ps_trim, !!!args)
      expect_identical(ps_trim_meta(with_s)$sigma, ps_trim_meta(without)$sigma)
      expect_identical(
        ps_trim_meta(with_s)$threshold,
        ps_trim_meta(without)$threshold
      )
    }
  }
})

test_that("the continuous balancing part is unchanged when s is rescaled", {
  s <- sampling_data$s
  fit <- sampling_lm(weights = s)
  fit_10 <- sampling_lm(weights = 10 * s)

  settings <- list(
    list(),
    list(stabilize = FALSE),
    list(numerator = "integrated"),
    list(.density = dens_t(df = 4))
  )
  for (setting in settings) {
    w <- rlang::exec(wt_ate, fit, !!!setting, .sampling_weights = s)
    w_10 <- rlang::exec(wt_ate, fit_10, !!!setting, .sampling_weights = 10 * s)
    expect_equal(
      as.numeric(w_10) / (10 * s),
      as.numeric(w) / s,
      tolerance = 1e-7
    )
  }
})

test_that("a dose model fit without weights is accepted with sampling weights", {
  s <- sampling_data$s
  a <- sampling_data$a
  unweighted <- stats::lm(a ~ x1 + x2 + x3, data = sampling_data)
  mu <- unname(fitted(unweighted))

  expect_equal(
    as.numeric(wt_ate(unweighted, .sampling_weights = s)),
    sw_marginal_normal(a, mu, s),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
  expect_error(
    wt_ate(sampling_lm(weights = rev(s)), .sampling_weights = s),
    class = "propensity_sampling_weights_model_error"
  )
  expect_error(
    wt_cens(sampling_lm(weights = rev(s)), .sampling_weights = s),
    class = "propensity_sampling_weights_model_error"
  )
})

test_that("a kernel density refuses sampling weights", {
  s <- sampling_data$s
  a <- sampling_data$a
  fit <- sampling_lm()
  mu <- unname(fitted(fit))

  expect_propensity_error(
    wt_ate(fit, .density = "kernel", .sampling_weights = s)
  )
  expect_error(
    wt_ate(mu, a, .density = dens_kernel(), .sampling_weights = s),
    class = "propensity_sampling_weights_density_error"
  )
  expect_error(
    wt_cens(
      fit,
      .density = "kernel",
      numerator = "integrated",
      .sampling_weights = s
    ),
    class = "propensity_sampling_weights_density_error"
  )
  expect_error(
    wt_ate(
      mu,
      a,
      .density = "kernel",
      stabilize = FALSE,
      .sampling_weights = s
    ),
    class = "propensity_sampling_weights_density_error"
  )

  # A dose trimmed under a kernel carries it to the weights.
  trimmed <- ps_trim(
    stats::lm(a ~ x1 + x2 + x3, data = sampling_data),
    method = "density",
    lower = 0.05,
    .density = "kernel"
  )
  expect_error(
    muffle_no_refit(wt_ate(trimmed, a, .sampling_weights = s)),
    class = "propensity_sampling_weights_density_error"
  )

  # Without sampling weights a kernel is used as before.
  expect_s3_class(wt_ate(mu, a, .density = "kernel"), "psw")
})

test_that("a unit of sampling weight zero takes no part in a continuous moment", {
  s <- sampling_data$s
  a <- sampling_data$a
  mu <- unname(fitted(sampling_lm()))
  zero <- c(1, 5, 9)
  s[zero] <- 0

  for (setting in list(
    list(),
    list(stabilize = FALSE),
    list(.density = dens_t(df = 4))
  )) {
    w <- rlang::exec(wt_ate, mu, a, !!!setting, .sampling_weights = s)
    expect_identical(as.numeric(w[zero]), c(0, 0, 0))

    # The other units' weights are the ones built with the zero-weight units
    # left out altogether.
    rest <- rlang::exec(
      wt_ate,
      mu[-zero],
      a[-zero],
      !!!setting,
      .sampling_weights = s[-zero]
    )
    expect_equal(as.numeric(w[-zero]), as.numeric(rest), tolerance = 1e-12)
  }

  # The integrated numerator keeps them on the grid, which spans every
  # exposure, and gives them no part in the average.
  expect_equal(
    as.numeric(wt_ate(mu, a, numerator = "integrated", .sampling_weights = s)),
    sw_integrated(stats::dnorm, a, mu, s, sigma = sw_rms(a - mu, s)),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
})

test_that("a unit with no exposure or no fitted mean takes no part in a continuous moment", {
  s <- sampling_data$s
  a <- sampling_data$a
  mu <- unname(fitted(sampling_lm()))
  a[3] <- NA
  mu[7] <- NA

  for (setting in list(
    list(),
    list(numerator = "integrated"),
    list(.density = "laplace")
  )) {
    w <- rlang::exec(wt_ate, mu, a, !!!setting, .sampling_weights = s)
    expect_true(all(is.na(as.numeric(w[c(3, 7)]))))

    # The sampling weight of such a unit is read nowhere.
    s_moved <- s
    s_moved[c(3, 7)] <- c(100, 0)
    w_moved <- rlang::exec(
      wt_ate,
      mu,
      a,
      !!!setting,
      .sampling_weights = s_moved
    )
    expect_identical(as.numeric(w_moved), as.numeric(w))
  }

  expect_equal(
    as.numeric(wt_ate(mu, a, .sampling_weights = s)),
    sw_marginal_normal(a, mu, s),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
  kept <- -c(3, 7)
  expect_equal(
    as.numeric(wt_ate(mu, a, numerator = "integrated", .sampling_weights = s))[
      kept
    ],
    sw_integrated(
      stats::dnorm,
      a[kept],
      mu[kept],
      s[kept],
      sigma = sw_rms(a[kept] - mu[kept], s[kept])
    ),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )

  # A model that dropped rows under `na.exclude` reads its own rows.
  data <- sampling_data
  data$x1[c(2, 11)] <- NA
  fit <- sampling_lm(
    weights = data$s,
    data = data,
    na.action = stats::na.exclude
  )
  w <- wt_ate(fit, .sampling_weights = data$s)
  expect_length(w, nrow(data))
  expect_true(all(is.na(as.numeric(w[c(2, 11)]))))
  expect_equal(
    as.numeric(w),
    sw_marginal_normal(data$a, unname(fitted(fit)), data$s),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
})

test_that("sampling weights held only by units with no fitted mean are refused", {
  a <- c(1.2, 0.4, 2.1, 1.7, 0.9)
  mu <- c(1, NA, 1.8, 1.5, 1.1)
  s <- c(0, 4, 0, 0, 0)

  expect_propensity_error(wt_ate(mu, a, .sampling_weights = s))
  expect_error(
    wt_ate(mu, a, stabilize = FALSE, .sampling_weights = s),
    class = "propensity_sampling_weights_error"
  )
  expect_error(
    wt_cens(mu, a, exposure_type = "continuous", .sampling_weights = s),
    class = "propensity_sampling_weights_error"
  )
})

test_that("continuous sampling weights are validated", {
  a <- c(1.2, 0.4, 2.1, 1.7)
  mu <- c(1, 0.6, 1.8, 1.5)

  bad <- list(
    c(1, NA, 1, 1),
    c(1, -1, 1, 1),
    c(1, Inf, 1, 1),
    c("1", "1", "1", "1"),
    c(1, 1, 1),
    c(0, 0, 0, 0)
  )
  for (s in bad) {
    expect_error(
      wt_ate(mu, a, .sampling_weights = s),
      class = "propensity_sampling_weights_error"
    )
    expect_error(
      wt_cens(mu, a, exposure_type = "continuous", .sampling_weights = s),
      class = "propensity_sampling_weights_error"
    )
  }
})

# ---- units of sampling weight zero in a continuous exposure -----------------

# A dose confounded by three covariates, with twenty units of sampling weight
# zero moved 45 standard deviations out into the tail, where the normal
# conditional density underflows to exactly zero. Those units stand for no one,
# so nothing they hold may refuse the call or reach another unit's weight.
tail_data <- local({
  withr::local_seed(11)
  n <- 400
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rbinom(n, 1, 0.4))
  d$a <- 1 + 0.5 * d$x1 - 0.3 * d$x2 + 0.4 * d$x3 + rnorm(n)
  d$s <- rexp(n) + 0.1
  d$s[1:20] <- 0
  d$a[1:20] <- d$a[1:20] + 45
  d
})

test_that("units of sampling weight zero are not held to the density checks", {
  d <- tail_data
  out <- 1:20
  rest <- d[-out, ]
  fit <- stats::lm(a ~ x1 + x2 + x3, data = d, weights = s)
  fit_rest <- stats::lm(a ~ x1 + x2 + x3, data = rest, weights = s)
  num <- stats::lm(a ~ x2, data = d, weights = s)
  num_rest <- stats::lm(a ~ x2, data = rest, weights = s)
  score <- seq(0.2, 0.4, length.out = nrow(d))

  # Each setting is read with every unit and again with the zero-weight units
  # dropped, which is the population the weights describe either way.
  settings <- list(
    list(all = list(), rest = list()),
    list(all = list(stabilize = FALSE), rest = list(stabilize = FALSE)),
    list(
      all = list(.density = dens_t(df = 4)),
      rest = list(.density = dens_t(df = 4))
    ),
    list(all = list(.density = "laplace"), rest = list(.density = "laplace")),
    list(all = list(stabilize = num), rest = list(stabilize = num_rest)),
    list(
      all = list(stabilize = TRUE, stabilization_score = score),
      rest = list(stabilize = TRUE, stabilization_score = score[-out])
    )
  )

  for (setting in settings) {
    for (fn in list(wt_ate, wt_cens)) {
      w <- rlang::exec(fn, fit, !!!setting$all, .sampling_weights = d$s)
      expect_identical(as.numeric(w[out]), rep(0, length(out)))
      expect_true(all(is.finite(as.numeric(w))))

      w_rest <- rlang::exec(
        fn,
        fit_rest,
        !!!setting$rest,
        .sampling_weights = rest$s
      )
      expect_equal(
        as.numeric(w[-out]),
        as.numeric(w_rest),
        tolerance = 1e-10,
        ignore_attr = TRUE
      )
    }
  }

  # The numeric method reads the same units the model method does.
  mu <- unname(fitted(fit))
  expect_equal(
    as.numeric(wt_ate(mu, d$a, .sampling_weights = d$s)),
    as.numeric(wt_ate(fit, .sampling_weights = d$s)),
    tolerance = 1e-12
  )

  # Without sampling weights the same units read at the same spread are
  # refused as before, since there they stand for units of the sample.
  expect_error(
    wt_ate(mu, d$a, .sigma = sw_rms(d$a - mu, d$s), stabilize = FALSE),
    class = "propensity_density_error"
  )
})

test_that("the integrated numerator gives zero-weight units in the tail zero", {
  d <- tail_data
  out <- 1:20
  fit <- stats::lm(a ~ x1 + x2 + x3, data = d, weights = s)
  mu <- unname(fitted(fit))
  sigma <- sw_rms(d$a - mu, d$s)

  # The grid still spans every exposure with a fitted mean, the zero-weight
  # units' included, as WeightIt's does, so the weights are held to the
  # integrated numerator written out by hand over that grid rather than to the
  # call with those units dropped, whose grid ends 45 standard deviations
  # sooner. The hand computation divides zero by a density of zero at those
  # units, and the weight there is zero.
  expected <- sw_integrated(stats::dnorm, d$a, mu, d$s, sigma = sigma)
  expected[out] <- 0

  w <- wt_ate(fit, numerator = "integrated", .sampling_weights = d$s)
  expect_identical(as.numeric(w[out]), rep(0, length(out)))
  expect_equal(as.numeric(w), expected, tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(
    as.numeric(wt_cens(fit, numerator = "integrated", .sampling_weights = d$s)),
    expected,
    tolerance = 1e-12,
    ignore_attr = TRUE
  )

  skip_on_cran()
  skip_if_not_installed("WeightIt", "2.0.0")

  # WeightIt reaches the same zeros by setting the infinite weights it computes
  # at those units to zero, and says so in a warning about its own output.
  theirs <- suppressWarnings(WeightIt::weightit(
    a ~ x1 + x2 + x3,
    data = d,
    method = "glm",
    s.weights = "s"
  ))
  expect_equal(
    as.numeric(w),
    as.numeric(theirs$weights * theirs$s.weights),
    tolerance = 1e-6,
    ignore_attr = TRUE
  )
})

test_that("a spread of zero among the units with positive sampling weight is refused", {
  s <- c(1, 1, 1, 1, 0)

  # Every unit with a positive sampling weight is fit exactly, and only the
  # unit of sampling weight zero has a residual.
  mu <- c(1, 2, 3, 4, 5)
  a <- c(1, 2, 3, 4, 9)
  expect_propensity_error(wt_ate(mu, a, .sampling_weights = s))
  for (setting in list(
    list(stabilize = FALSE),
    list(numerator = "integrated"),
    list(.density = "laplace"),
    list(.density = dens_t(df = 4))
  )) {
    expect_error(
      rlang::exec(wt_ate, mu, a, !!!setting, .sampling_weights = s),
      class = "propensity_sampling_weights_error"
    )
  }
  expect_error(
    wt_cens(mu, a, exposure_type = "continuous", .sampling_weights = s),
    class = "propensity_density_error"
  )

  # Every unit with a positive sampling weight takes the same exposure, so the
  # marginal numerator has no spread among them.
  a_flat <- c(3, 3, 3, 3, 9)
  expect_propensity_error(
    wt_ate(mu, a_flat, exposure_type = "continuous", .sampling_weights = s)
  )

  # Every unit with a positive sampling weight is fit exactly by the numerator
  # model, which leaves the numerator no spread.
  d <- data.frame(x = 1:5, a = c(2, 2, 2, 2, 9), s = s)
  num <- stats::lm(a ~ x, data = d, weights = s)
  mu_off <- c(1.5, 1.8, 2.2, 2.6, 5)
  expect_propensity_error(
    wt_ate(
      mu_off,
      d$a,
      exposure_type = "continuous",
      stabilize = num,
      .sampling_weights = s
    )
  )

  # A spread supplied to `.sigma` is the caller's, and the units it spreads
  # are given weights as before.
  w <- wt_ate(mu, a, .sigma = 1, stabilize = FALSE, .sampling_weights = s)
  expect_identical(as.numeric(w[5]), 0)
  expect_true(all(is.finite(as.numeric(w))))
})

test_that("a numerator model with no residual at a positive sampling weight is refused", {
  d <- data.frame(
    x = c(NA, NA, NA, 1, 2, 3),
    a = c(1.2, 0.4, 2.1, 1.7, 0.9, 1.4),
    s = c(1, 2, 1, 0, 0, 0)
  )
  mu <- c(1, 0.6, 1.8, 1.5, 1.1, 1.3)
  num <- stats::lm(a ~ x, data = d, na.action = stats::na.exclude)

  expect_propensity_error(
    wt_ate(mu, d$a, stabilize = num, .sampling_weights = d$s)
  )
  expect_error(
    wt_cens(
      mu,
      d$a,
      exposure_type = "continuous",
      stabilize = num,
      .sampling_weights = d$s
    ),
    class = "propensity_sampling_weights_error"
  )
})

# ---- continuous routes with sampling weights --------------------------------

test_that("the integrated numerator reads the rows a model under na.exclude kept", {
  data <- sampling_data
  data$x1[c(2, 11)] <- NA
  fit <- sampling_lm(
    weights = data$s,
    data = data,
    na.action = stats::na.exclude
  )
  mu <- unname(fitted(fit))
  kept <- !is.na(mu)
  a <- data$a
  s <- data$s

  w <- wt_ate(fit, numerator = "integrated", .sampling_weights = s)
  expect_length(w, nrow(data))
  expect_true(all(is.na(as.numeric(w[!kept]))))
  expect_equal(
    as.numeric(w[kept]),
    sw_integrated(
      stats::dnorm,
      a[kept],
      mu[kept],
      s[kept],
      sigma = sw_rms(a[kept] - mu[kept], s[kept])
    ),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
})

test_that("the integrated numerator of a trimmed dose reads the units kept", {
  s <- sampling_data$s
  a <- sampling_data$a
  trimmed <- ps_trim(
    sampling_lm(),
    method = "density",
    lower = 0.05,
    .sampling_weights = s
  )
  mu <- as.numeric(trimmed)
  kept <- !is.na(mu)
  sigma <- attr(trimmed, "ps_trim_meta")$sigma
  expect_false(all(kept))

  w <- muffle_no_refit(
    wt_ate(trimmed, a, numerator = "integrated", .sampling_weights = s)
  )
  expect_true(all(is.na(as.numeric(w[!kept]))))
  expect_equal(
    as.numeric(w[kept]),
    sw_integrated(stats::dnorm, a[kept], mu[kept], s[kept], sigma = sigma),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
})

test_that("a residual trim reads the recorded spread and the kept units' moments", {
  s <- sampling_data$s
  a <- sampling_data$a
  trimmed <- ps_trim(
    sampling_lm(),
    method = "resid",
    upper = 2,
    .sampling_weights = s
  )
  mu <- as.numeric(trimmed)
  expect_true(anyNA(mu))

  w <- muffle_no_refit(wt_ate(trimmed, a, .sampling_weights = s))
  expect_equal(
    as.numeric(w),
    sw_marginal_normal(a, mu, s, sigma = attr(trimmed, "ps_trim_meta")$sigma),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
})

test_that("a gam dose model is read with the sampling weights", {
  skip_if_not_installed("mgcv")
  s <- sampling_data$s
  a <- sampling_data$a
  data <- sampling_data
  data$w_fit <- s
  fit <- mgcv::gam(a ~ s(x1) + x2 + x3, data = data, weights = w_fit)
  mu <- as.numeric(fitted(fit))

  expect_equal(
    as.numeric(wt_ate(fit, .sampling_weights = s)),
    sw_marginal_normal(a, mu, s),
    tolerance = 1e-10,
    ignore_attr = TRUE
  )
  expect_equal(
    as.numeric(wt_ate(fit, numerator = "integrated", .sampling_weights = s)),
    sw_integrated(stats::dnorm, a, mu, s, sigma = sw_rms(a - mu, s)),
    tolerance = 1e-10,
    ignore_attr = TRUE
  )

  data$w_other <- rev(s)
  other <- mgcv::gam(a ~ s(x1) + x2 + x3, data = data, weights = w_other)
  expect_error(
    wt_ate(other, .sampling_weights = s),
    class = "propensity_sampling_weights_model_error"
  )
})

test_that("a robust dose model is read with the sampling weights", {
  skip_if_not_installed("MASS")
  s <- sampling_data$s
  a <- sampling_data$a
  data <- sampling_data
  data$w_fit <- s
  fit <- MASS::rlm(
    a ~ x1 + x2 + x3,
    data = data,
    weights = w_fit,
    wt.method = "case"
  )
  mu <- as.numeric(fitted(fit))

  expect_equal(
    as.numeric(wt_ate(fit, .sampling_weights = s)),
    sw_marginal_normal(a, mu, s),
    tolerance = 1e-10,
    ignore_attr = TRUE
  )

  # An unweighted robust fit is accepted, and one weighted by something else
  # is refused.
  unweighted <- MASS::rlm(a ~ x1 + x2 + x3, data = data)
  expect_equal(
    as.numeric(wt_ate(unweighted, .sampling_weights = s)),
    sw_marginal_normal(a, as.numeric(fitted(unweighted)), s),
    tolerance = 1e-10,
    ignore_attr = TRUE
  )
  data$w_other <- rev(s)
  other <- MASS::rlm(
    a ~ x1 + x2 + x3,
    data = data,
    weights = w_other,
    wt.method = "case"
  )
  expect_error(
    wt_ate(other, .sampling_weights = s),
    class = "propensity_sampling_weights_model_error"
  )
})

test_that("a robust dose model reading its weights as inverse variances is refused", {
  skip_if_not_installed("MASS")
  s <- sampling_data$s
  data <- sampling_data
  data$w_fit <- s

  # Under its default `wt.method = "inv.var"`, `rlm` reads its weights as
  # inverse variances rather than as case weights, so its fit is not the one
  # the sampling weights describe even though the weights are theirs.
  fit <- MASS::rlm(a ~ x1 + x2 + x3, data = data, weights = w_fit)
  expect_propensity_error(wt_ate(fit, .sampling_weights = s))
  for (fn in list(wt_ate, wt_cens)) {
    expect_error(
      fn(fit, .sampling_weights = s),
      class = "propensity_sampling_weights_model_error"
    )
  }
  expect_identical(
    condition_call_name(wt_ate(fit, .sampling_weights = s)),
    "wt_ate"
  )
  named <- MASS::rlm(
    a ~ x1 + x2 + x3,
    data = data,
    weights = w_fit,
    wt.method = "inv.var"
  )
  expect_error(
    wt_ate(named, .sampling_weights = s),
    class = "propensity_sampling_weights_model_error"
  )

  # Weights of one are no weights at all, so the default reading of them is
  # the case reading, and without sampling weights the fit is read as before.
  data$w_one <- 1
  ones <- MASS::rlm(a ~ x1 + x2 + x3, data = data, weights = w_one)
  expect_equal(
    as.numeric(wt_ate(ones, .sampling_weights = s)),
    sw_marginal_normal(data$a, as.numeric(fitted(ones)), s),
    tolerance = 1e-10,
    ignore_attr = TRUE
  )
  expect_no_error(wt_ate(fit))
})

test_that("a robust numerator model reading its weights as inverse variances is refused", {
  skip_if_not_installed("MASS")
  s <- sampling_data$s
  a <- sampling_data$a
  fit <- sampling_lm()
  data <- sampling_data
  data$w_fit <- s

  # A numerator model supplied to `stabilize` is read with the sampling weights
  # the way the propensity score model is, so it is held to the same reading of
  # its case weights.
  num_mod <- MASS::rlm(a ~ x2, data = data, weights = w_fit)
  expect_propensity_error(
    wt_ate(fit, stabilize = num_mod, .sampling_weights = s)
  )
  for (fn in list(wt_ate, wt_cens)) {
    expect_error(
      fn(fit, stabilize = num_mod, .sampling_weights = s),
      class = "propensity_sampling_weights_model_error"
    )
    expect_error(
      fn(fit, stabilize = num_mod, .sampling_weights = s),
      class = "propensity_numerator_error"
    )
  }
  expect_error(
    wt_ate(
      as.numeric(fitted(fit)),
      a,
      stabilize = num_mod,
      .sampling_weights = s
    ),
    class = "propensity_sampling_weights_model_error"
  )
  expect_identical(
    condition_call_name(wt_ate(
      fit,
      stabilize = num_mod,
      .sampling_weights = s
    )),
    "wt_ate"
  )

  # The case reading of the same weights is accepted, and without sampling
  # weights a weighted numerator model is refused as before.
  case_mod <- MASS::rlm(
    a ~ x2,
    data = data,
    weights = w_fit,
    wt.method = "case"
  )
  w <- wt_ate(fit, stabilize = case_mod, .sampling_weights = s)
  expect_identical(numerator_model(w), case_mod)
  expect_error(
    wt_ate(as.numeric(fitted(fit)), a, stabilize = num_mod),
    class = "propensity_numerator_error"
  )
})

test_that("a robust fit whose weight reading cannot be read off its call is refused", {
  skip_if_not_installed("MASS")
  s <- sampling_data$s
  data <- sampling_data
  data$w_fit <- s
  fit <- MASS::rlm(
    a ~ x1 + x2 + x3,
    data = data,
    weights = w_fit,
    wt.method = "case"
  )

  # `rlm` records how it read its weights only in its call. A value that names
  # neither reading, or that cannot be evaluated, says nothing about which
  # equation the fit solved, so the fit is refused rather than read as either.
  unreadable <- list(
    unmatched = "bogus",
    unevaluable = quote(a_wt_method_that_does_not_exist)
  )
  for (wt_method in unreadable) {
    edited <- fit
    edited$call$wt.method <- wt_method
    expect_null(ipw_rlm_wt_method(edited))
    expect_error(
      wt_ate(edited, .sampling_weights = s),
      class = "propensity_sampling_weights_model_error"
    )
  }
  edited <- fit
  edited$call$wt.method <- "bogus"
  expect_propensity_error(wt_ate(edited, .sampling_weights = s))
})

test_that("a zero-weight unit whose squared residual overflows leaves the spread finite", {
  withr::local_seed(3)
  n <- 50
  mu <- 0.5 * rnorm(n)
  a <- mu + rnorm(n)
  s <- rexp(n) + 0.1
  s[1] <- 0
  a[1] <- 1e200

  # The square of that unit's residual is infinite, and a weight of zero times
  # an infinite value is undefined, so the unit is set aside before the
  # weighted mean rather than multiplied by its weight.
  expect_identical(sampling_weighted_mean(c(1, 4, Inf), c(1, 1, 0)), 2.5)
  expect_identical(
    sampling_weighted_mean(c(1, 4, NA), c(1, 1, 2)),
    stats::weighted.mean(c(1, 4), c(1, 1))
  )
  expect_identical(sampling_weighted_mean(c(1, 4, NA)), 2.5)

  for (setting in list(
    list(),
    list(stabilize = FALSE),
    list(.density = "laplace"),
    list(.density = dens_t(df = 4))
  )) {
    w <- rlang::exec(wt_ate, mu, a, !!!setting, .sampling_weights = s)
    rest <- rlang::exec(
      wt_ate,
      mu[-1],
      a[-1],
      !!!setting,
      .sampling_weights = s[-1]
    )
    expect_identical(as.numeric(w[[1]]), 0)
    expect_equal(as.numeric(w[-1]), as.numeric(rest), tolerance = 1e-12)
  }
})

test_that("a numerator model under na.exclude reads its own rows with s", {
  s <- sampling_data$s
  a <- sampling_data$a
  mu <- unname(fitted(sampling_lm()))
  sigma <- sw_rms(a - mu, s)
  data <- sampling_data
  data$x2[c(4, 8)] <- NA
  data$w_fit <- s
  num <- stats::lm(
    a ~ x2,
    data = data,
    weights = w_fit,
    na.action = stats::na.exclude
  )
  mu_n <- unname(fitted(num))
  expect_true(all(is.na(mu_n[c(4, 8)])))

  w <- wt_ate(mu, a, stabilize = num, .sampling_weights = s)
  expect_true(all(is.na(as.numeric(w[c(4, 8)]))))
  expect_equal(
    as.numeric(w),
    s *
      stats::dnorm(a, mu_n, sw_rms(a - mu_n, s)) /
      stats::dnorm(a, mu, sigma),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
})

# ---- modifiers that refuse sampling-weighted weights ------------------------

test_that("weight truncation refuses sampling-weighted weights", {
  e <- fitted(sampling_glm())
  z <- sampling_data$z
  w <- wt_ate(e, z, .sampling_weights = sampling_data$s)

  expect_propensity_error(wt_trunc(w, method = "wt", upper = 10))
  expect_error(
    wt_trunc(w),
    class = "propensity_sampling_weights_unsupported_error"
  )
  expect_propensity_error(wt_trunc_sensitivity(w))
  expect_error(
    wt_trunc_sensitivity(w, method = "wt", upper = c(10, 5)),
    class = "propensity_sampling_weights_unsupported_error"
  )
})

test_that("joint weights refuse sampling-weighted components", {
  s <- sampling_data$s
  dat <- sampling_data
  dat$e2 <- stats::rbinom(nrow(dat), 1, 0.5)
  mod_a <- stats::glm(z ~ x1, data = dat, family = stats::binomial())
  mod_e <- stats::glm(e2 ~ z * x1, data = dat, family = stats::binomial())

  w_a <- wt_ate(mod_a)
  w_e <- wt_ate(mod_e)
  w_a_s <- wt_ate(mod_a, .sampling_weights = s)
  w_e_s <- wt_ate(mod_e, .sampling_weights = s)

  expect_propensity_error(wt_joint(w_a_s, w_e))
  expect_error(
    wt_joint(w_a, w_e_s),
    class = "propensity_sampling_weights_unsupported_error"
  )
  expect_error(
    wt_joint(w_a_s, w_e_s),
    class = "propensity_sampling_weights_unsupported_error"
  )
})

test_that("every sampling weight refusal is a sampling weight error", {
  skip_if_not_installed("MASS")
  s <- sampling_data$s
  z <- sampling_data$z
  a <- sampling_data$a
  data <- sampling_data
  data$w_fit <- s
  data$w_other <- rev(s)
  fit <- sampling_lm()
  mu <- unname(fitted(fit))
  w <- wt_ate(fitted(sampling_glm()), z, .sampling_weights = s)
  num_other <- stats::lm(a ~ x2, data = data, weights = w_other)
  rlm_fit <- MASS::rlm(a ~ x1 + x2 + x3, data = data, weights = w_fit)

  refusals <- list(
    propensity_sampling_weights_model_error = list(
      function() wt_ate(sampling_glm(weights = rev(s)), .sampling_weights = s),
      function() wt_ate(fit, stabilize = num_other, .sampling_weights = s),
      function() wt_ate(rlm_fit, .sampling_weights = s)
    ),
    propensity_sampling_weights_density_error = list(
      function() wt_ate(mu, a, .density = dens_kernel(), .sampling_weights = s)
    ),
    propensity_sampling_weights_unsupported_error = list(
      function() wt_trunc(w),
      function() wt_joint(w, w),
      function() ps_calibrate(fitted(sampling_glm()), z, .sampling_weights = s)
    )
  )

  for (class in names(refusals)) {
    for (refusal in refusals[[class]]) {
      cnd <- rlang::catch_cnd(refusal(), classes = "error")
      expect_s3_class(cnd, class)
      expect_s3_class(cnd, "propensity_sampling_weights_error")
    }
  }
})

# ---- the psw record ---------------------------------------------------------

test_that("psw records whether the weights carry sampling weights", {
  w <- psw(c(1, 2, 3), estimand = "ate", sampling_weighted = TRUE)
  expect_true(is_sampling_weighted(w))
  expect_false(is_sampling_weighted(psw(c(1, 2, 3), estimand = "ate")))
  expect_false(is_sampling_weighted(c(1, 2, 3)))
  expect_identical(attr(psw(1), "sampling_weighted"), FALSE)
  expect_true(is_sampling_weighted(
    new_psw(c(1, 2), estimand = "ate", sampling_weighted = TRUE)
  ))
  expect_error(new_psw(c(1, 2), sampling_weighted = "yes"))
  expect_error(new_psw(c(1, 2), sampling_weighted = c(TRUE, FALSE)))
})

test_that("the printed type says the weights are sampling-weighted", {
  w <- psw(c(1, 2), estimand = "ate", sampling_weighted = TRUE)
  expect_identical(vec_ptype_full(w), "psw{estimand = ate; sampling-weighted}")

  w_stab <- psw(
    c(1, 2),
    estimand = "ate",
    stabilized = TRUE,
    sampling_weighted = TRUE
  )
  expect_identical(
    vec_ptype_full(w_stab),
    "psw{estimand = ate; stabilized; sampling-weighted}"
  )
  expect_identical(
    vec_ptype_full(psw(c(1, 2), estimand = "ate")),
    "psw{estimand = ate}"
  )
  expect_snapshot(print(w_stab))
})

test_that("the flag survives subsetting and arithmetic", {
  e <- fitted(sampling_glm())
  z <- sampling_data$z
  w <- wt_ate(e, z, stabilize = TRUE, .sampling_weights = sampling_data$s)

  expect_true(is_sampling_weighted(w[1:10]))
  expect_true(is_sampling_weighted(w[rev(seq_along(w))]))
  expect_true(is_sampling_weighted(w * 2))
  expect_true(is_sampling_weighted(2 * w))
  expect_true(is_sampling_weighted(w / sum(w)))
  expect_true(is_sampling_weighted(w + w))
  expect_true(is_sampling_weighted(-w))

  # Arithmetic with weights that carry no sampling weights describes a result
  # only half of which was, so the result is not marked, as with stabilization.
  unweighted <- wt_ate(e, z, stabilize = TRUE)
  expect_false(is_sampling_weighted(w * unweighted))
  expect_false(is_sampling_weighted(unweighted + w))
})

test_that("a product or ratio of sampling-weighted weights is not marked", {
  e <- fitted(sampling_glm())
  z <- sampling_data$z
  s <- sampling_data$s
  w <- wt_ate(e, z, stabilize = TRUE, .sampling_weights = s)

  # Each operand is its balancing weights times the sampling weights, so their
  # product carries the sampling weights twice and their ratio not at all.
  # Neither is a set of weights in the sampling-weighted population.
  expect_false(is_sampling_weighted(w * w))
  expect_false(is_sampling_weighted(w / w))
  expect_identical(as.numeric(w * w), as.numeric(w)^2)

  # A sum or difference still carries them once.
  expect_true(is_sampling_weighted(w + w))
  expect_true(is_sampling_weighted(w - w / 2))

  # Dropping the flag is not a disagreement between the operands.
  expect_no_warning(w * w)
})

test_that("arithmetic with a number keeps the flag only for a constant multiple", {
  e <- fitted(sampling_glm())
  z <- sampling_data$z
  s <- sampling_data$s
  w <- wt_ate(e, z, stabilize = TRUE, .sampling_weights = s)

  # Multiplying by a number, or dividing by one, leaves the weights a constant
  # multiple of the balancing weights times the sampling weights.
  kept <- list(2 * w, w * 2, w / 3, w * 2L, 2L * w, -w, +w)
  for (result in kept) {
    expect_s3_class(result, "psw")
    expect_true(is_sampling_weighted(result))
  }

  # Every other operation leaves weights that are no such multiple: a power
  # carries the sampling weights to that power, a number divided by the
  # weights carries their inverse, and a shift or a remainder carries no
  # multiple at all. The result is still a psw, with every other record kept.
  dropped <- list(
    w^2,
    w^2L,
    2^w,
    w %% 2,
    w %/% 2,
    3 / w,
    w + 1,
    1 - w,
    w - 1L
  )
  for (result in dropped) {
    expect_s3_class(result, "psw")
    expect_false(is_sampling_weighted(result))
    expect_true(is_stabilized(result))
    expect_identical(estimand(result), estimand(w))
  }
  expect_identical(as.numeric(w^2), as.numeric(w)^2)
  expect_no_warning(w^2)

  # A vector is a constant multiple only when it holds one value throughout.
  n <- length(w)
  expect_true(is_sampling_weighted(w * rep(2, n)))
  expect_true(is_sampling_weighted(rep(2, n) * w))
  expect_true(is_sampling_weighted(w / rep(2, n)))
  expect_true(is_sampling_weighted(w * rep(2L, n)))
  expect_false(is_sampling_weighted(w * seq_len(n)))
  expect_false(is_sampling_weighted(seq_len(n) * w))
  expect_false(is_sampling_weighted(w / seq_len(n)))
  expect_false(is_sampling_weighted(w * as.numeric(seq_len(n))))
  expect_s3_class(w * seq_len(n), "psw")
})

test_that("combining needs every input to agree on the flag", {
  w <- psw(c(1, 2), estimand = "ate", sampling_weighted = TRUE)
  w2 <- psw(c(3, 4), estimand = "ate", sampling_weighted = TRUE)
  plain <- psw(c(3, 4), estimand = "ate")

  both <- c(w, w2)
  expect_s3_class(both, "psw")
  expect_true(is_sampling_weighted(both))
  expect_identical(vec_data(both), c(1, 2, 3, 4))

  expect_warning(
    mixed <- c(w, plain),
    class = "propensity_coercion_warning"
  )
  expect_false(is_psw(mixed))
  expect_identical(mixed, c(1, 2, 3, 4))
  expect_propensity_warning(c(plain, w))
})

test_that("casts carry the flag and refuse a disagreement about it", {
  w <- psw(c(1, 2), estimand = "ate", sampling_weighted = TRUE)
  plain <- psw(c(3, 4), estimand = "ate")

  cast <- vec_cast(c(5, 6), w)
  expect_true(is_sampling_weighted(cast))
  expect_true(is_sampling_weighted(vec_cast(5:6, w)))
  expect_identical(vec_cast(w, double()), c(1, 2))
  expect_true(is_sampling_weighted(vec_cast(w, w)))

  expect_error(vec_cast(plain, w), class = "vctrs_error_incompatible_type")
  expect_error(vec_cast(w, plain), class = "vctrs_error_incompatible_type")

  # Subassignment casts the value to the target's type.
  w3 <- w
  w3[1] <- 10
  expect_true(is_sampling_weighted(w3))
  expect_error(w3[1] <- plain[1], class = "vctrs_error_incompatible_type")
})
