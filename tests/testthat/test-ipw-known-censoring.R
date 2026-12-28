# `ipw()` on weights labeled "<estimand>, uncensored": treatment weights times
# a `wt_cens()` factor, read with the censoring factor treated as known.
#
# The stacked system runs the treatment model and the marginal means over every
# unit the treatment model was fit to, censored units included, and weights the
# outcome model's equations by the treatment weights times the censoring
# factor, 0 for a censored unit. The tests below check that system against a
# stack written here by hand, with the censoring factor fixed.

skip_on_cran()

# ---- data -------------------------------------------------------------------

kc_data <- local({
  withr::local_seed(20261229)
  n <- 500
  x <- stats::rnorm(n)
  a <- stats::rbinom(n, 1, stats::plogis(0.2 + 0.7 * x))
  c <- stats::rbinom(n, 1, stats::plogis(-1.3 + 0.6 * x + 0.5 * a))
  y <- 1 + a + 0.8 * x + 0.6 * a * x + stats::rnorm(n)
  y[c == 1] <- NA
  s <- sample(1:3, n, replace = TRUE)

  # A three-level treatment, drawn from a multinomial logit in `x`.
  eta <- cbind(0, 0.3 + 0.6 * x, -0.2 - 0.5 * x)
  probs <- exp(eta) / rowSums(exp(eta))
  a3 <- factor(
    apply(probs, 1, function(p) sample(c("p", "q", "r"), 1, prob = p)),
    levels = c("p", "q", "r")
  )
  y3 <- as.integer(a3) + 0.7 * x + stats::rnorm(n)
  y3[c == 1] <- NA

  data.frame(x, a, c, y, s, a3, y3)
})

# Every `ipw()` call on this route warns that the censoring factor is treated
# as known. The warning is tested on its own below; elsewhere it is expected
# and the result returned.
kc_ipw <- function(...) {
  result <- NULL
  expect_warning(
    result <- ipw(...),
    class = "propensity_ipw_censoring_known_warning"
  )
  result
}

kc_ps <- function(d = kc_data, weights = NULL) {
  if (is.null(weights)) {
    glm(a ~ x, data = d, family = binomial())
  } else {
    glm(a ~ x, data = d, family = binomial(), weights = weights)
  }
}

kc_cens <- function(d = kc_data) {
  glm(c ~ x + a, data = d, family = binomial())
}

# ---- a stack written by hand --------------------------------------------------

# The stacked estimating equations of a binary treatment with the censoring
# factor fixed, written from the definitions rather than from the package:
# the treatment model's score, the stabilizer's row where the weights are
# stabilized, the outcome model's weighted least-squares score, the
# counterfactual means over every unit, and their difference. `f` is the
# censoring factor, 0 for a censored unit, and `s` the sampling weights.
kc_hand_stack <- function(
  d,
  out_formula,
  f,
  censored,
  estimand = "ate",
  stabilize = FALSE,
  s = rep(1, nrow(d)),
  init
) {
  n <- nrow(d)
  XA <- stats::model.matrix(~x, d)
  z <- d$a
  rhs <- stats::delete.response(stats::terms(out_formula))
  XY <- stats::model.matrix(rhs, d)
  d1 <- d
  d1$a <- 1
  d0 <- d
  d0$a <- 0
  X1 <- stats::model.matrix(rhs, d1)
  X0 <- stats::model.matrix(rhs, d0)
  y <- ifelse(censored, 0, d$y)
  p_a <- ncol(XA)
  p_y <- ncol(XY)

  psi <- function(theta) {
    b_a <- theta[seq_len(p_a)]
    k <- p_a
    if (stabilize) {
      pi1 <- theta[[k + 1]]
      k <- k + 1
    }
    b_y <- theta[k + seq_len(p_y)]
    k <- k + p_y
    mu1 <- theta[[k + 1]]
    mu0 <- theta[[k + 2]]
    delta <- theta[[k + 3]]

    e <- as.vector(stats::plogis(XA %*% b_a))
    w_a <- if (identical(estimand, "att")) {
      z + (1 - z) * e / (1 - e)
    } else if (stabilize) {
      z * pi1 / e + (1 - z) * (1 - pi1) / (1 - e)
    } else {
      z / e + (1 - z) / (1 - e)
    }
    w <- s * w_a * f
    tilt <- if (identical(estimand, "att")) s * e else s

    rbind(
      t(XA * (s * (z - e))),
      if (stabilize) matrix(s * (z - pi1), nrow = 1),
      t(XY * as.vector(w * (y - XY %*% b_y))),
      tilt * (as.vector(X1 %*% b_y) - mu1),
      tilt * (as.vector(X0 %*% b_y) - mu0),
      matrix(mu1 - mu0 - delta, nrow = 1, ncol = n)
    )
  }

  deli::estimate(deli::MEstimator(stacked_equations = psi, init = init))
}

# The seed for the hand stack: the fitted coefficients, the stabilizer, and
# the means of the counterfactual predictions.
kc_init <- function(ps, om, d, estimand = "ate", stabilize = FALSE, s = NULL) {
  rhs <- stats::delete.response(stats::terms(om))
  d1 <- d
  d1$a <- 1
  d0 <- d
  d0$a <- 0
  p1 <- as.vector(stats::model.matrix(rhs, d1) %*% stats::coef(om))
  p0 <- as.vector(stats::model.matrix(rhs, d0) %*% stats::coef(om))
  s <- if (is.null(s)) rep(1, nrow(d)) else s
  tilt <- if (identical(estimand, "att")) s * stats::fitted(ps) else s
  mu1 <- stats::weighted.mean(p1, tilt)
  mu0 <- stats::weighted.mean(p0, tilt)
  unname(c(
    stats::coef(ps),
    if (stabilize) stats::weighted.mean(d$a, s),
    stats::coef(om),
    mu1,
    mu0,
    mu1 - mu0
  ))
}

kc_expect_matches_hand <- function(result, hand, ps, om, stabilize = FALSE) {
  expect_equal(
    unname(stats::coef(result$fit)),
    unname(stats::coef(hand)),
    tolerance = 1e-6
  )
  expect_equal(
    unname(stats::vcov(result$fit)),
    unname(stats::vcov(hand)),
    tolerance = 1e-6
  )

  # The roots are the user's fits: the treatment block solves to the
  # treatment model's coefficients and the outcome block to the outcome
  # model's.
  theta <- unname(stats::coef(result$fit))
  p_a <- length(stats::coef(ps))
  p_y <- length(stats::coef(om))
  out_start <- p_a + stabilize
  expect_equal(theta[seq_len(p_a)], unname(stats::coef(ps)), tolerance = 1e-6)
  expect_equal(
    theta[out_start + seq_len(p_y)],
    unname(stats::coef(om)),
    tolerance = 1e-6
  )
}

# ---- estimates and standard errors -------------------------------------------

test_that("the point estimate is the Hajek IPCW estimate", {
  d <- kc_data
  ps <- kc_ps()
  cm <- kc_cens()
  w <- wt_ate(ps) * wt_cens(cm)
  om <- glm(y ~ a, data = d, weights = w)
  result <- kc_ipw(ps, om, .data = d)

  e <- stats::fitted(ps)
  p_c <- stats::fitted(cm)
  kept <- d$c == 0
  w_hand <- ifelse(d$a == 1, 1 / e, 1 / (1 - e)) / (1 - p_c)
  hajek <- function(arm) {
    rows <- kept & d$a == arm
    sum(w_hand[rows] * d$y[rows]) / sum(w_hand[rows])
  }

  est <- result$estimates
  expect_equal(est$estimate[est$contrast == "1"], hajek(1), tolerance = 1e-6)
  expect_equal(est$estimate[est$contrast == "0"], hajek(0), tolerance = 1e-6)
  expect_equal(
    est$estimate[est$effect == "diff"],
    hajek(1) - hajek(0),
    tolerance = 1e-6
  )
})

test_that("the stack matches one written by hand, with effect heterogeneity", {
  d <- kc_data
  ps <- kc_ps()
  cm <- kc_cens()
  w <- wt_ate(ps) * wt_cens(cm)
  om <- glm(y ~ a * x, data = d, weights = w)
  result <- kc_ipw(ps, om, .data = d)

  record <- censoring_meta(w)
  hand <- kc_hand_stack(
    d,
    y ~ a * x,
    f = record$factor,
    censored = record$censored,
    init = kc_init(ps, om, d)
  )
  kc_expect_matches_hand(result, hand, ps, om)
})

test_that("a stabilized treatment weight is stacked with its stabilizer", {
  d <- kc_data
  ps <- kc_ps()
  cm <- kc_cens()
  w <- wt_ate(ps, stabilize = TRUE) * wt_cens(cm)
  expect_true(is_stabilized(w))
  om <- glm(y ~ a * x, data = d, weights = w)
  result <- kc_ipw(ps, om, .data = d)

  record <- censoring_meta(w)
  hand <- kc_hand_stack(
    d,
    y ~ a * x,
    f = record$factor,
    censored = record$censored,
    stabilize = TRUE,
    init = kc_init(ps, om, d, stabilize = TRUE)
  )
  kc_expect_matches_hand(result, hand, ps, om, stabilize = TRUE)
})

test_that("the att is standardized to every treated unit", {
  d <- kc_data
  ps <- kc_ps()
  cm <- kc_cens()
  w <- wt_att(ps) * wt_cens(cm)
  om <- glm(y ~ a * x, data = d, weights = w)
  result <- kc_ipw(ps, om, .data = d)
  expect_identical(result$estimand, "att, uncensored")

  record <- censoring_meta(w)
  hand <- kc_hand_stack(
    d,
    y ~ a * x,
    f = record$factor,
    censored = record$censored,
    estimand = "att",
    init = kc_init(ps, om, d, estimand = "att")
  )
  kc_expect_matches_hand(result, hand, ps, om)
})

test_that("sampling weights enter once, through the treatment weights", {
  d <- kc_data
  ps <- kc_ps(weights = d$s)
  cm <- kc_cens()
  # The censoring factor is built without the sampling weights, so the product
  # carries them once.
  w <- wt_ate(ps, .sampling_weights = d$s) * wt_cens(cm)
  expect_true(is_sampling_weighted(w))
  om <- glm(y ~ a * x, data = d, weights = w)
  result <- kc_ipw(ps, om, .data = d)

  record <- censoring_meta(w)
  hand <- kc_hand_stack(
    d,
    y ~ a * x,
    f = record$factor,
    censored = record$censored,
    s = d$s,
    init = kc_init(ps, om, d, s = d$s)
  )
  kc_expect_matches_hand(result, hand, ps, om)
})

test_that("censored units kept at weight 0 give the result of dropping them", {
  d <- kc_data
  ps <- kc_ps()
  w <- wt_ate(ps) * wt_cens(kc_cens())
  dropped <- kc_ipw(ps, glm(y ~ a * x, data = d, weights = w), .data = d)

  filled <- d
  filled$y[filled$c == 1] <- 0
  kept <- glm(y ~ a * x, data = filled, weights = w)
  with_data <- kc_ipw(ps, kept, .data = filled)
  without_data <- kc_ipw(ps, kept)

  for (result in list(with_data, without_data)) {
    expect_equal(result$estimates, dropped$estimates, tolerance = 1e-8)
    expect_equal(
      stats::vcov(result$fit),
      stats::vcov(dropped$fit),
      tolerance = 1e-8
    )
  }
})

test_that("the robust diagnostic reads the censoring factor", {
  d <- kc_data
  ps <- kc_ps()
  w <- wt_ate(ps) * wt_cens(kc_cens())
  om <- glm(y ~ a, data = d, weights = w)
  robust <- kc_ipw(ps, om, .data = d, se_method = "robust")
  stacked <- kc_ipw(ps, om, .data = d)

  expect_identical(robust$estimand, "ate, uncensored")
  expect_equal(
    robust$estimates$estimate,
    stacked$estimates$estimate,
    tolerance = 1e-6
  )
  expect_true(all(is.finite(robust$estimates$std.err)))
})

test_that("a categorical treatment is read through the same route", {
  skip_if_not_installed("nnet")
  d <- kc_data
  mn <- nnet::multinom(a3 ~ x, data = d, trace = FALSE)
  cm <- kc_cens()
  w <- wt_ate(mn) * wt_cens(cm)
  om <- glm(y3 ~ a3 * x, data = d, weights = w)
  result <- kc_ipw(mn, om, .data = d)
  expect_identical(result$estimand, "ate, uncensored")

  # The hand stack: the multinomial score of each non-reference level, the
  # weighted outcome score, and one counterfactual mean per level over every
  # unit, followed by the differences from the reference level.
  record <- censoring_meta(w)
  f <- record$factor
  censored <- record$censored
  n <- nrow(d)
  XA <- stats::model.matrix(~x, d)
  Z <- stats::model.matrix(~ a3 - 1, d)
  rhs <- stats::delete.response(stats::terms(om))
  XY <- stats::model.matrix(rhs, d)
  levs <- levels(d$a3)
  X_level <- lapply(levs, function(l) {
    dl <- d
    dl$a3 <- factor(l, levels = levs)
    stats::model.matrix(rhs, dl)
  })
  y <- ifelse(censored, 0, d$y3)
  p_a <- ncol(XA)
  p_y <- ncol(XY)

  psi <- function(theta) {
    b <- matrix(theta[seq_len(2 * p_a)], nrow = p_a)
    eta <- cbind(0, XA %*% b)
    p <- exp(eta) / rowSums(exp(eta))
    b_y <- theta[2 * p_a + seq_len(p_y)]
    mu <- theta[2 * p_a + p_y + 1:3]
    delta <- theta[2 * p_a + p_y + 4:5]
    w_all <- f / rowSums(Z * p)
    rbind(
      t(XA * (Z[, 2] - p[, 2])),
      t(XA * (Z[, 3] - p[, 3])),
      t(XY * as.vector(w_all * (y - XY %*% b_y))),
      do.call(
        rbind,
        lapply(1:3, function(j) as.vector(X_level[[j]] %*% b_y) - mu[[j]])
      ),
      matrix(mu[2:3] - mu[[1]] - delta, nrow = 2, ncol = n)
    )
  }
  means <- vapply(
    X_level,
    function(X) mean(X %*% stats::coef(om)),
    numeric(1)
  )
  init <- unname(c(
    as.vector(t(stats::coef(mn))),
    stats::coef(om),
    means,
    means[2:3] - means[[1]]
  ))
  hand <- deli::estimate(deli::MEstimator(stacked_equations = psi, init = init))

  expect_equal(
    unname(stats::coef(result$fit)),
    unname(stats::coef(hand)),
    tolerance = 1e-5
  )
  expect_equal(
    unname(stats::vcov(result$fit)),
    unname(stats::vcov(hand)),
    tolerance = 1e-5
  )
  theta <- unname(stats::coef(result$fit))
  expect_equal(
    theta[2 * p_a + seq_len(p_y)],
    unname(stats::coef(om)),
    tolerance = 1e-6
  )
})

test_that("a continuous treatment is refused on this route", {
  d <- kc_data
  d$dose <- 1 + 0.5 * d$x + stats::rnorm(nrow(d))
  dose_mod <- lm(dose ~ x, data = d)
  w <- wt_ate(dose_mod) * wt_cens(kc_cens(d))
  om <- glm(y ~ dose, data = d, weights = w)

  expect_error(
    ipw(dose_mod, om, .data = d),
    class = "propensity_ipw_censoring_exposure_error"
  )
  expect_propensity_error(ipw(dose_mod, om, .data = d))
})

# ---- the result ----------------------------------------------------------------

test_that("the warning is given once per call", {
  d <- kc_data
  ps <- kc_ps()
  w <- wt_ate(ps) * wt_cens(kc_cens())
  om <- glm(y ~ a, data = d, weights = w)

  seen <- new.env()
  seen$warnings <- list()
  withCallingHandlers(
    ipw(ps, om, .data = d),
    warning = function(cnd) {
      seen$warnings <- c(seen$warnings, list(cnd))
      invokeRestart("muffleWarning")
    }
  )
  expect_length(seen$warnings, 1)
  expect_s3_class(
    seen$warnings[[1]],
    "propensity_ipw_censoring_known_warning"
  )
  expect_propensity_warning(ipw(ps, om, .data = d))
})

test_that("the result reports the estimand label and the counts", {
  d <- kc_data
  ps <- kc_ps()
  w <- wt_ate(ps) * wt_cens(kc_cens())
  om <- glm(y ~ a, data = d, weights = w)
  result <- kc_ipw(ps, om, .data = d)

  expect_identical(result$estimand, "ate, uncensored")
  expect_identical(estimand(result), "ate, uncensored")

  glanced <- glance(result)
  expect_named(
    glanced,
    c("estimand", "nobs", "df.residual", "n_units", "n_censored")
  )
  expect_identical(glanced$estimand, "ate, uncensored")
  expect_identical(glanced$nobs, sum(d$c == 0))
  expect_identical(glanced$n_units, nrow(d))
  expect_identical(glanced$n_censored, sum(d$c == 1))
  # The stacked system is solved over every unit.
  expect_identical(
    glanced$df.residual,
    nrow(d) - length(stats::coef(result$fit))
  )

  tidied <- tidy(result)
  expect_identical(tidied$estimate, result$estimates$estimate)

  # A fit with no censoring keeps its columns.
  complete <- d
  complete$y[complete$c == 1] <- 0
  plain_ps <- kc_ps(complete)
  plain <- ipw(
    plain_ps,
    glm(y ~ a, data = complete, weights = wt_ate(plain_ps)),
    .data = complete
  )
  expect_named(glance(plain), c("estimand", "nobs", "df.residual"))
})

test_that("an estimand argument names the treatment estimand or the label", {
  d <- kc_data
  ps <- kc_ps()
  w <- wt_ate(ps) * wt_cens(kc_cens())
  om <- glm(y ~ a, data = d, weights = w)

  bare <- kc_ipw(ps, om, .data = d, estimand = "ate")
  label <- kc_ipw(ps, om, .data = d, estimand = "ate, uncensored")
  expect_identical(bare$estimand, "ate, uncensored")
  expect_equal(bare$estimates, label$estimates)

  expect_error(
    ipw(ps, om, .data = d, estimand = "att"),
    class = "propensity_ipw_estimand_error"
  )
  expect_propensity_error(ipw(ps, om, .data = d, estimand = "att"))
})

test_that("augment() returns the outcome model's rows", {
  d <- kc_data
  ps <- kc_ps()
  w <- wt_ate(ps) * wt_cens(kc_cens())
  om <- glm(y ~ a, data = d, weights = w)
  result <- kc_ipw(ps, om, .data = d)

  augmented <- augment(result)
  kept <- d$c == 0
  expect_identical(nrow(augmented), sum(kept))
  expect_equal(augmented$.propensity, unname(stats::fitted(ps)[kept]))
  expect_equal(augmented$.fitted, unname(stats::fitted(om)))
})

# ---- the reading rule -----------------------------------------------------------

test_that("an uncensored unit with a missing outcome is refused", {
  d <- kc_data
  d$y[which(d$c == 0)[1:2]] <- NA
  ps <- kc_ps(d)
  w <- wt_ate(ps) * wt_cens(kc_cens(d))
  om <- glm(y ~ a, data = d, weights = w)

  expect_error(
    ipw(ps, om, .data = d),
    class = "propensity_ipw_censoring_rows_error"
  )
  expect_propensity_error(ipw(ps, om, .data = d))
})

test_that("a covariate of the outcome model missing for a unit is refused", {
  d <- kc_data
  d$z <- stats::rnorm(nrow(d))
  # Missing for a censored unit, which the outcome model drops anyway, but whose
  # counterfactual predictions the means need.
  d$z[which(d$c == 1)[1]] <- NA
  ps <- kc_ps(d)
  w <- wt_ate(ps) * wt_cens(kc_cens(d))
  om <- glm(y ~ a + z, data = d, weights = w)

  expect_error(
    ipw(ps, om, .data = d),
    class = "propensity_ipw_censoring_rows_error"
  )
  expect_propensity_error(ipw(ps, om, .data = d))
})

test_that("a record shortened by [ is refused", {
  d <- kc_data
  ps <- kc_ps()
  w <- wt_ate(ps) * wt_cens(kc_cens())
  shortened <- w[-1]
  expect_length(censoring_meta(shortened)$censored, nrow(d) - 1)
  om <- glm(y ~ a, data = d[-1, ], weights = shortened)

  expect_error(
    ipw(ps, om, .data = d),
    class = "propensity_ipw_censoring_record_error"
  )
  expect_propensity_error(ipw(ps, om, .data = d))
})

test_that("an outcome model fit with subset = is refused", {
  d <- kc_data
  d$y[d$c == 1] <- 0
  ps <- kc_ps(d)
  w <- wt_ate(ps) * wt_cens(kc_cens(d))
  om <- glm(y ~ a, data = d, weights = w, subset = c == 0)

  expect_error(
    ipw(ps, om, .data = d),
    class = "propensity_ipw_censoring_record_error"
  )
  expect_propensity_error(ipw(ps, om, .data = d))
})

test_that("weights labeled uncensored with no record are refused", {
  d <- kc_data
  ps <- kc_ps()
  w <- wt_ate(ps) * wt_cens(kc_cens())
  bare <- psw(vec_data(w), estimand = "ate, uncensored")
  expect_null(censoring_meta(bare))
  om <- glm(y ~ a, data = d, weights = bare)

  expect_error(
    ipw(ps, om, .data = d),
    class = "propensity_ipw_censoring_record_error"
  )
  expect_propensity_error(ipw(ps, om, .data = d))
})

test_that("a censored unit kept with a weight other than 0 is refused", {
  d <- kc_data
  d$y[d$c == 1] <- 0
  ps <- kc_ps(d)
  # Treatment weights given a record that lists units as censored, whose
  # weights were never set to 0.
  w <- wt_ate(ps)
  attr(w, "psw_censoring_meta") <- censoring_meta(wt_cens(kc_cens(d)))
  estimand(w) <- "ate, uncensored"
  om <- glm(y ~ a, data = d, weights = w)

  expect_error(
    ipw(ps, om, .data = d),
    class = "propensity_ipw_censoring_record_error"
  )
  expect_error(ipw(ps, om), class = "propensity_ipw_censoring_record_error")
  expect_propensity_error(ipw(ps, om, .data = d))
})

test_that(".data is required when the outcome model dropped the censored units", {
  d <- kc_data
  ps <- kc_ps()
  w <- wt_ate(ps) * wt_cens(kc_cens())
  om <- glm(y ~ a, data = d, weights = w)

  expect_error(ipw(ps, om), class = "propensity_ipw_data_error")
  expect_propensity_error(ipw(ps, om))
})

test_that("the linearization is refused for censoring weights", {
  d <- kc_data
  ps <- kc_ps()
  w <- wt_ate(ps) * wt_cens(kc_cens())
  om <- glm(y ~ a, data = d, weights = w)

  expect_error(
    ipw(ps, om, .data = d, se_method = "linearization"),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_propensity_error(ipw(ps, om, .data = d, se_method = "linearization"))
})

test_that("an outcome model that dropped an uncensored unit is refused", {
  d <- kc_data
  ps <- kc_ps()
  w <- wt_ate(ps) * wt_cens(kc_cens())
  # A missing weight drops the unit from the fit, though its outcome is known.
  w[which(d$c == 0)[3]] <- NA
  expect_false(is.null(censoring_meta(w)))
  om <- glm(y ~ a, data = d, weights = w)

  expect_error(
    ipw(ps, om, .data = d),
    class = "propensity_ipw_censoring_record_error"
  )
  expect_propensity_error(ipw(ps, om, .data = d))
})

test_that("an outcome model that kept some censored units and dropped others is refused", {
  d <- kc_data
  ps <- kc_ps()
  w <- wt_ate(ps) * wt_cens(kc_cens())
  # Five censored units with an outcome are kept at weight 0, and the others
  # are dropped for their missing outcome.
  d$y[which(d$c == 1)[1:5]] <- 0
  om <- glm(y ~ a, data = d, weights = w)

  expect_error(
    ipw(ps, om, .data = d),
    class = "propensity_ipw_censoring_record_error"
  )
  expect_propensity_error(ipw(ps, om, .data = d))
})

test_that("the outcome design rebuilt from .data has to be the fitted one", {
  fitted <- cbind(1, c(0, 1, 0))
  expect_true(check_ipw_censoring_design(NULL))
  expect_true(check_ipw_censoring_design(list(
    rebuilt = fitted,
    fitted = fitted
  )))
  expect_error(
    check_ipw_censoring_design(list(
      rebuilt = cbind(1, c(0, 1, 1)),
      fitted = fitted
    )),
    class = "propensity_ipw_data_mismatch_error"
  )
})

# ---- the rows of .data ----------------------------------------------------------

test_that("the rows of censored units in .data are checked against the treatment model", {
  d <- kc_data
  ps <- kc_ps()
  w <- wt_ate(ps) * wt_cens(kc_cens())
  om <- glm(y ~ a * x, data = d, weights = w)
  censored <- which(d$c == 1)

  # The outcome model never reads these rows, so only the treatment model can
  # tell that they are not the ones it was fit to.
  shifted <- d
  shifted$x[censored] <- shifted$x[censored] + 2
  expect_error(
    ipw(ps, om, .data = shifted),
    class = "propensity_ipw_data_mismatch_error"
  )
  expect_propensity_error(ipw(ps, om, .data = shifted))

  flipped <- d
  flipped$a[censored[1:20]] <- 1 - flipped$a[censored[1:20]]
  expect_error(
    ipw(ps, om, .data = flipped),
    class = "propensity_ipw_data_mismatch_error"
  )

  # The same refusal on the robust route, which reads an outcome model of the
  # exposure alone.
  om_exposure <- glm(y ~ a, data = d, weights = w)
  expect_error(
    ipw(ps, om_exposure, .data = shifted, se_method = "robust"),
    class = "propensity_ipw_data_mismatch_error"
  )
})

test_that("an aliased treatment model is refused by its rank with .data", {
  d <- kc_data
  d$x2 <- 2 * d$x
  ps <- glm(a ~ x + x2, data = d, family = binomial())
  expect_true(anyNA(stats::coef(ps)))
  w <- wt_ate(ps) * wt_cens(kc_cens())
  om <- glm(y ~ a, data = d, weights = w)

  expect_error(ipw(ps, om, .data = d), class = "propensity_ipw_rank_error")
  expect_error(
    ipw(ps, om, .data = d, se_method = "robust"),
    class = "propensity_ipw_rank_error"
  )
})

test_that("a treatment model that dropped rows of .data is read over its own rows", {
  d <- kc_data
  d$x[c(3, 40, 77)] <- NA
  ps <- kc_ps(d)
  w <- wt_ate(ps) * wt_cens(kc_cens(d))
  complete <- d[!is.na(d$x), ]
  om <- glm(y ~ a, data = complete, weights = w)

  from_all <- kc_ipw(ps, om, .data = d)
  from_complete <- kc_ipw(ps, om, .data = complete)
  expect_equal(from_all$estimates, from_complete$estimates)
  expect_identical(from_all$censoring$n_units, nrow(complete))
})

test_that("rows renumbered after the treatment model dropped rows are placed by their outcome", {
  d <- kc_data
  n <- nrow(d)
  # The last two units are censored, so the renumbered row names of the outcome
  # model's frame all name rows of `.data`, though not the right ones.
  d$c[(n - 1):n] <- 1
  d$y[(n - 1):n] <- NA
  d$x[c(3, 40)] <- NA
  ps <- kc_ps(d)
  w <- wt_ate(ps) * wt_cens(kc_cens(d))
  complete <- d[!is.na(d$x), ]
  om <- glm(y ~ a, data = complete, weights = w)

  from_tibble <- kc_ipw(ps, om, .data = tibble::as_tibble(d))
  from_complete <- kc_ipw(ps, om, .data = complete)
  expect_equal(from_tibble$estimates, from_complete$estimates)
})

test_that("a degenerate exposure arm is read over the uncensored units", {
  d <- kc_data
  withr::local_seed(1)
  d$yb <- stats::rbinom(nrow(d), 1, 0.5)
  # Every uncensored exposed unit is an event; the placeholder of a censored
  # unit is not part of the arm.
  d$yb[d$a == 1] <- 1L
  d$yb[d$c == 1] <- NA
  ps <- kc_ps()
  w <- wt_ate(ps) * wt_cens(kc_cens())
  om <- suppressWarnings(
    glm(yb ~ a, data = d, family = quasibinomial(), weights = w)
  )

  # The odds ratio is undefined at a mean of 1, which is reported on the way
  # to the refusal.
  expect_warning(
    err <- expect_error(
      ipw(ps, om, .data = d),
      class = "propensity_ipw_variance_error"
    ),
    class = "propensity_ipw_contrast_warning"
  )
  msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
  expect_match(msg, "exposed group", fixed = TRUE)
  expect_match(msg, "nothing but events", fixed = TRUE)
})

test_that("att weights for the first level are refused as a focal mismatch", {
  d <- kc_data
  ps <- kc_ps()
  w <- wt_att(ps, .focal_level = 0) * wt_cens(kc_cens())
  expect_identical(estimand(w), "att, uncensored")
  om <- glm(y ~ a, data = d, weights = w)

  expect_error(ipw(ps, om, .data = d), class = "propensity_focal_level_error")
})

test_that("a censored unit's weight is 0 whatever its treatment weight", {
  spec <- list(
    censoring = list(censored = c(TRUE, FALSE, FALSE), factor = c(0, 2, 1))
  )
  expect_identical(
    ipw_censoring_factor(spec, NULL, c(Inf, 1.5, 2)),
    c(0, 3, 2)
  )
  expect_identical(ipw_censoring_factor(list(), NULL, c(1, 2)), c(1, 2))
})

# ---- modified scores -------------------------------------------------------------

test_that("a truncated censoring score is a known factor", {
  d <- kc_data
  ps <- kc_ps()
  truncated <- ps_trunc(kc_cens(), method = "ps", lower = 0.1, upper = 0.6)
  w <- wt_ate(ps) * wt_cens(truncated, .exposure = d$c)
  expect_identical(estimand(w), "ate, uncensored; truncated")
  expect_false(is_ps_truncated(w))
  om <- glm(y ~ a, data = d, weights = w)

  result <- kc_ipw(ps, om, .data = d)
  expect_identical(result$estimand, "ate, uncensored; truncated")

  record <- censoring_meta(w)
  hand <- kc_hand_stack(
    d,
    y ~ a,
    f = record$factor,
    censored = record$censored,
    init = kc_init(ps, om, d)
  )
  kc_expect_matches_hand(result, hand, ps, om)
})

test_that("a truncated treatment score is still refused", {
  d <- kc_data
  ps <- kc_ps()
  truncated <- ps_trunc(ps, method = "ps", lower = 0.1, upper = 0.9)
  w <- wt_ate(truncated, .exposure = d$a) * wt_cens(kc_cens())
  expect_true(is_ps_truncated(w))
  om <- glm(y ~ a, data = d, weights = w)

  expect_error(
    ipw(ps, om, .data = d),
    class = "propensity_ipw_truncated_error"
  )
})

test_that("a trimmed censoring score is refused by name", {
  d <- kc_data
  ps <- kc_ps()
  trimmed <- ps_trim(kc_cens(), method = "ps", lower = 0.1, upper = 0.6)
  w <- wt_ate(ps) *
    wt_cens(ps_refit(trimmed, kc_cens()), .exposure = d$c)
  expect_false(is_ps_trimmed(w))
  expect_identical(censoring_meta(w)$modified, "trimmed")
  om <- glm(y ~ a, data = d, weights = w)

  expect_error(
    ipw(ps, om, .data = d),
    class = "propensity_ipw_censoring_record_error"
  )
  expect_propensity_error(ipw(ps, om, .data = d))
})

test_that("a trim that sets aside only censored units is accepted", {
  d <- kc_data
  ps <- kc_ps()
  cens_mod <- kc_cens()
  p <- stats::fitted(cens_mod)
  upper <- max(p[d$c == 0]) + 1e-6
  expect_gt(sum(p > upper), 0)
  trimmed <- ps_trim(cens_mod, method = "ps", lower = 0, upper = upper)
  w <- wt_ate(ps) * wt_cens(ps_refit(trimmed, cens_mod), .exposure = d$c)
  expect_identical(censoring_meta(w)$modified, "trimmed")
  # Every unit the trim set aside is censored, so every uncensored unit keeps
  # its censoring factor.
  expect_true(all(d$c[is.na(as.double(w))] == 1))

  # Censored units dropped, as a missing outcome drops them.
  dropped <- kc_ipw(ps, glm(y ~ a, data = d, weights = w), .data = d)
  expect_identical(dropped$estimand, "ate, uncensored; trimmed")

  # Censored units kept at weight 0, apart from those the trim set aside, whose
  # missing weight drops them from the fit.
  filled <- d
  filled$y[filled$c == 1] <- 0
  kept <- kc_ipw(ps, glm(y ~ a, data = filled, weights = w), .data = filled)
  expect_equal(kept$estimates, dropped$estimates)
})
