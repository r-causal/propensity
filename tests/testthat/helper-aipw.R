# A confounded sample for the augmented estimator. The confounders reach both
# models through a numeric covariate, its square, an indicator, and a
# three-level factor, so the designs carry the factor and `I()` terms that
# expansion through a model frame has to reproduce. The exposure effect on the
# continuous outcome varies with `x1`, which is what separates a common-effect
# outcome model from an arm-specific one.
aipw_sim_data <- function(n = 400, seed = 2026) {
  withr::with_seed(seed, {
    x1 <- stats::rnorm(n)
    x2 <- stats::rbinom(n, 1, 0.4)
    x3 <- factor(sample(c("a", "b", "c"), n, replace = TRUE))
    z <- stats::rbinom(
      n,
      1,
      stats::plogis(-0.3 + 0.7 * x1 - 0.5 * x2 + 0.4 * (x3 == "b"))
    )
    y <- 1 +
      2 * z +
      0.8 * x1 -
      0.2 * x1^2 +
      0.5 * x2 -
      0.3 * (x3 == "c") +
      0.5 * z * x1 +
      stats::rnorm(n)
    yb <- stats::rbinom(
      n,
      1,
      stats::plogis(-0.5 + 0.6 * z + 0.5 * x1 - 0.4 * x2 + 0.3 * (x3 == "a"))
    )
    data.frame(x1 = x1, x2 = x2, x3 = x3, z = z, y = y, yb = yb)
  })
}

# The tilt each estimand standardizes the outcome model's predictions over and
# the weights each arm's residuals are averaged with, written out from their
# definitions rather than read from the package. `e` is the propensity score and
# `z` the 0/1 exposure. The att and atu take their sample form, in which the
# focal arm is its own target population.
aipw_arm_weights <- function(e, z, estimand) {
  if (estimand %in% c("ato", "atm", "entropy")) {
    h <- switch(
      estimand,
      ato = e * (1 - e),
      atm = pmin(e, 1 - e),
      entropy = -(e * log(e) + (1 - e) * log(1 - e))
    )
    return(list(h = h, w1 = z * h / e, w0 = (1 - z) * h / (1 - e)))
  }

  switch(
    estimand,
    ate = list(h = rep(1, length(e)), w1 = z / e, w0 = (1 - z) / (1 - e)),
    att = list(h = z, w1 = z, w0 = (1 - z) * e / (1 - e)),
    atu = list(h = 1 - z, w1 = z * (1 - e) / e, w0 = 1 - z)
  )
}

# The derivatives of the tilt and the arm weights with respect to the
# propensity score, for the influence function below. The atm tilt has a kink
# at 0.5, where either side's derivative serves: no score sits exactly there.
aipw_arm_derivatives <- function(e, z, estimand) {
  switch(
    estimand,
    ate = list(h = 0 * e, w1 = -z / e^2, w0 = (1 - z) / (1 - e)^2),
    att = list(h = 0 * e, w1 = 0 * e, w0 = (1 - z) / (1 - e)^2),
    atu = list(h = 0 * e, w1 = -z / e^2, w0 = 0 * e),
    ato = list(h = 1 - 2 * e, w1 = -z, w0 = 1 - z),
    atm = list(
      h = ifelse(e < 0.5, 1, -1),
      w1 = ifelse(e < 0.5, 0, -z / e^2),
      w0 = ifelse(e < 0.5, (1 - z) / (1 - e)^2, 0)
    ),
    entropy = {
      h <- -(e * log(e) + (1 - e) * log(1 - e))
      dh <- log((1 - e) / e)
      list(
        h = dh,
        w1 = z * (dh * e - h) / e^2,
        w0 = (1 - z) * (dh * (1 - e) + h) / (1 - e)^2
      )
    }
  )
}

# The outcome model's design with the exposure set to `value` in every row,
# rebuilt from `data` through the model's own terms.
aipw_design_at <- function(out_mod, data, exposure, value) {
  out_terms <- stats::delete.response(stats::terms(out_mod))
  d <- data
  d[[exposure]] <- value
  frame <- stats::model.frame(out_terms, d, xlev = out_mod$xlevels)
  stats::model.matrix(out_terms, frame, contrasts.arg = out_mod$contrasts)
}

# The augmented means written out from the fitted models alone, with no
# estimating equations: the outcome model's prediction under each arm averaged
# over the estimand's tilt, plus the weighted mean of its residuals within the
# arm, normalized by the sum of the weights,
#
#   mu_a = sum(h m_a) / sum(h) + sum(w_a (y - m_a)) / sum(w_a).
#
# This is the point estimate the normalized augmented estimator defines.
aipw_plugin_means <- function(
  ps_mod,
  out_mod,
  data,
  exposure = "z",
  estimand = "ate"
) {
  e <- unname(stats::fitted(ps_mod))
  z <- as.numeric(data[[exposure]] == sort(unique(data[[exposure]]))[[2]])
  y <- stats::model.response(stats::model.frame(out_mod))
  y <- if (is.factor(y)) as.numeric(y != levels(y)[[1]]) else as.numeric(y)

  levels <- sort(unique(data[[exposure]]))
  predict_at <- function(level) {
    d <- data
    d[[exposure]] <- level
    unname(stats::predict(out_mod, newdata = d, type = "response"))
  }
  m1 <- predict_at(levels[[2]])
  m0 <- predict_at(levels[[1]])
  arms <- aipw_arm_weights(e, z, estimand)

  c(
    mu1 = sum(arms$h * m1) /
      sum(arms$h) +
      sum(arms$w1 * (y - m1)) / sum(arms$w1),
    mu0 = sum(arms$h * m0) /
      sum(arms$h) +
      sum(arms$w0 * (y - m0)) / sum(arms$w0)
  )
}

# The standard errors of the augmented means and their difference from the
# influence function, written with stats alone for a logistic propensity score
# model and a linear outcome model. Each arm's mean is
#
#   mu_a = sum(h m_a) / sum(h) + sum(w_a (y - m_a)) / sum(w_a),
#
# and its influence function adds to the two normalized terms the effect of
# estimating each model: the gradient of the mean in that model's coefficients
# times the coefficients' own influence function. The variance is the mean
# square of the influence function over n, which is what the empirical sandwich
# of the stacked equations computes numerically.
aipw_influence_se <- function(
  ps_mod,
  out_mod,
  data,
  exposure = "z",
  estimand = "ate"
) {
  z <- as.numeric(data[[exposure]])
  y <- as.numeric(stats::model.response(stats::model.frame(out_mod)))
  n <- length(y)

  x_ps <- stats::model.matrix(ps_mod)
  e <- as.vector(stats::plogis(x_ps %*% stats::coef(ps_mod)))
  ve <- e * (1 - e)
  if_alpha <- (x_ps * (z - e)) %*% solve(crossprod(x_ps, x_ps * ve) / n)

  x_out <- stats::model.matrix(out_mod)
  beta <- stats::coef(out_mod)
  resid <- as.vector(y - x_out %*% beta)
  if_beta <- (x_out * resid) %*% solve(crossprod(x_out) / n)

  arms <- aipw_arm_weights(e, z, estimand)
  slopes <- aipw_arm_derivatives(e, z, estimand)
  h <- arms$h

  arm_influence <- function(x_a, w, dw) {
    m <- as.vector(x_a %*% beta)
    nu <- sum(h * m) / sum(h)
    d <- sum(w * (y - m)) / sum(w)
    h_bar <- mean(h)
    w_bar <- mean(w)

    direct <- h * (m - nu) / h_bar + w * (y - m - d) / w_bar
    grad_alpha <- colMeans(x_ps * (slopes$h * ve * (m - nu))) /
      h_bar +
      colMeans(x_ps * (dw * ve * (y - m - d))) / w_bar
    grad_beta <- colMeans(x_a * h) / h_bar - colMeans(x_a * w) / w_bar

    as.vector(direct + if_alpha %*% grad_alpha + if_beta %*% grad_beta)
  }

  if1 <- arm_influence(
    aipw_design_at(out_mod, data, exposure, 1),
    arms$w1,
    slopes$w1
  )
  if0 <- arm_influence(
    aipw_design_at(out_mod, data, exposure, 0),
    arms$w0,
    slopes$w0
  )

  se <- function(phi) sqrt(sum(phi^2)) / n
  c(mean0 = se(if0), mean1 = se(if1), diff = se(if1 - if0))
}

# An augmented stack written from deli's own estimating functions, separately
# from the package's. `form = "ht"` is the Horvitz-Thompson form that
# `deli::ee_aipw()` solves, in which each arm's residual mean is divided by the
# sample size; `form = "hajek"` is the normalized form, in which it is divided by
# the sum of the arm's weights. Both forms share every other row, so agreement of
# the first with `ee_aipw()` vouches for the rows the second is built from.
#
# The exposure is a 0/1 numeric column of `data`, and the outcome model a linear
# model or a logistic one. The propensity score model may use any of the three
# binary links, which the score block reads off the fit. Every estimand is
# written in the normalized form, with its tilt and arm weights from
# `aipw_arm_weights()`; the Horvitz-Thompson form is the ate's alone.
aipw_oracle <- function(
  ps_mod,
  out_mod,
  data,
  exposure = "z",
  form = c("hajek", "ht"),
  estimand = "ate"
) {
  form <- match.arg(form)
  stopifnot(form == "hajek" || estimand == "ate")
  z <- as.numeric(data[[exposure]])
  y <- stats::model.response(stats::model.frame(out_mod))
  y <- if (is.factor(y)) as.numeric(y != levels(y)[[1]]) else as.numeric(y)
  n <- length(y)

  w_design <- stats::model.matrix(ps_mod)
  ps_family <- stats::family(ps_mod)
  x <- stats::model.matrix(out_mod)
  x1 <- aipw_design_at(out_mod, data, exposure, 1)
  x0 <- aipw_design_at(out_mod, data, exposure, 0)

  binary <- inherits(out_mod, "glm") &&
    identical(stats::family(out_mod)$family, "binomial")
  inv_out <- if (binary) stats::plogis else identity
  contrasts <- if (binary) c("rd", "log(rr)", "log(or)") else "diff"
  n_con <- length(contrasts)
  b <- ncol(w_design)
  k <- ncol(x)

  psi <- function(theta) {
    con <- theta[seq_len(n_con)]
    mu <- theta[n_con + 1:2]
    nu <- theta[n_con + 3:4]
    d <- theta[n_con + 5:6]
    alpha <- theta[n_con + 6 + seq_len(b)]
    beta <- theta[n_con + 6 + b + seq_len(k)]

    ps_rows <- deli::ee_glm(
      alpha,
      X = w_design,
      y = z,
      distribution = "binomial",
      link = ps_family$link
    )
    e <- ps_family$linkinv(as.vector(w_design %*% alpha))
    out_rows <- deli::ee_regression(
      beta,
      X = x,
      y = y,
      model = if (binary) "logistic" else "linear"
    )
    m1 <- inv_out(as.vector(x1 %*% beta))
    m0 <- inv_out(as.vector(x0 %*% beta))
    arms <- aipw_arm_weights(e, z, estimand)
    w1 <- arms$w1
    w0 <- arms$w0

    mean_rows <- if (form == "hajek") {
      rbind(
        rep(nu[[1]] + d[[1]] - mu[[1]], n),
        rep(nu[[2]] + d[[2]] - mu[[2]], n),
        arms$h * (m1 - nu[[1]]),
        arms$h * (m0 - nu[[2]]),
        w1 * (y - m1 - d[[1]]),
        w0 * (y - m0 - d[[2]])
      )
    } else {
      rbind(
        rep(nu[[1]] - mu[[1]], n),
        rep(nu[[2]] - mu[[2]], n),
        m1 + w1 * (y - m1) - nu[[1]],
        m0 + w0 * (y - m0) - nu[[2]],
        rep(d[[1]], n),
        rep(d[[2]], n)
      )
    }

    con_rows <- rbind(rep(mu[[1]] - mu[[2]] - con[[1]], n))
    if (binary) {
      con_rows <- rbind(
        con_rows,
        rep(log(mu[[1]]) - log(mu[[2]]) - con[[2]], n),
        rep(stats::qlogis(mu[[1]]) - stats::qlogis(mu[[2]]) - con[[3]], n)
      )
    }

    rbind(con_rows, mean_rows, ps_rows, out_rows)
  }

  e0 <- unname(stats::fitted(ps_mod))
  beta0 <- stats::coef(out_mod)
  m1 <- inv_out(as.vector(x1 %*% beta0))
  m0 <- inv_out(as.vector(x0 %*% beta0))
  arms0 <- aipw_arm_weights(e0, z, estimand)
  w1 <- arms0$w1
  w0 <- arms0$w0
  if (form == "hajek") {
    nu0 <- c(sum(arms0$h * m1), sum(arms0$h * m0)) / sum(arms0$h)
    d0 <- c(sum(w1 * (y - m1)) / sum(w1), sum(w0 * (y - m0)) / sum(w0))
  } else {
    nu0 <- c(mean(m1 + w1 * (y - m1)), mean(m0 + w0 * (y - m0)))
    d0 <- c(0, 0)
  }
  mu0 <- nu0 + d0
  con0 <- mu0[[1]] - mu0[[2]]
  if (binary) {
    con0 <- c(
      con0,
      log(mu0[[1]] / mu0[[2]]),
      stats::qlogis(mu0[[1]]) - stats::qlogis(mu0[[2]])
    )
  }

  fit <- deli::m_estimate(
    stacked_equations = psi,
    init = unname(c(con0, mu0, nu0, d0, stats::coef(ps_mod), beta0))
  )
  keep <- c(n_con + 2L, n_con + 1L, seq_len(n_con))

  data.frame(
    term = c("mean 0", "mean 1", contrasts),
    estimate = unname(stats::coef(fit)[keep]),
    std.err = unname(sqrt(diag(stats::vcov(fit)))[keep])
  )
}

# The rows of an augmented result in the order and under the names the oracle
# reports them: the mean at each level, then the contrasts.
aipw_result_rows <- function(res) {
  est <- res$estimates
  term <- ifelse(est$effect == "mean", paste("mean", est$contrast), est$effect)
  data.frame(term = term, estimate = est$estimate, std.err = est$std.err)
}
