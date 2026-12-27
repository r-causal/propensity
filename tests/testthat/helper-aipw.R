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

# The augmented means written out from the fitted models alone, with no
# estimating equations: the outcome model's prediction under each arm averaged
# over the sample, plus the inverse probability weighted mean of its residuals
# within the arm, normalized by the sum of the weights. This is the point
# estimate the normalized augmented estimator defines for the ate.
aipw_plugin_means <- function(ps_mod, out_mod, data, exposure = "z") {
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
  w1 <- z / e
  w0 <- (1 - z) / (1 - e)

  c(
    mu1 = mean(m1) + sum(w1 * (y - m1)) / sum(w1),
    mu0 = mean(m0) + sum(w0 * (y - m0)) / sum(w0)
  )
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
# binary links, which the score block reads off the fit.
aipw_oracle <- function(
  ps_mod,
  out_mod,
  data,
  exposure = "z",
  form = c("hajek", "ht")
) {
  form <- match.arg(form)
  z <- as.numeric(data[[exposure]])
  y <- stats::model.response(stats::model.frame(out_mod))
  y <- if (is.factor(y)) as.numeric(y != levels(y)[[1]]) else as.numeric(y)
  n <- length(y)

  w_design <- stats::model.matrix(ps_mod)
  ps_family <- stats::family(ps_mod)
  x <- stats::model.matrix(out_mod)
  out_terms <- stats::delete.response(stats::terms(out_mod))
  design_at <- function(value) {
    d <- data
    d[[exposure]] <- value
    frame <- stats::model.frame(out_terms, d, xlev = out_mod$xlevels)
    stats::model.matrix(out_terms, frame, contrasts.arg = out_mod$contrasts)
  }
  x1 <- design_at(1)
  x0 <- design_at(0)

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
    w1 <- z / e
    w0 <- (1 - z) / (1 - e)

    mean_rows <- if (form == "hajek") {
      rbind(
        rep(nu[[1]] + d[[1]] - mu[[1]], n),
        rep(nu[[2]] + d[[2]] - mu[[2]], n),
        m1 - nu[[1]],
        m0 - nu[[2]],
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
  w1 <- z / e0
  w0 <- (1 - z) / (1 - e0)
  if (form == "hajek") {
    nu0 <- c(mean(m1), mean(m0))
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
