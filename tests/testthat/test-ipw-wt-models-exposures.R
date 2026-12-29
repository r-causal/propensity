# `ipw()` on a `wt_models()` record of a categorical or a continuous treatment,
# and on weights labeled "<estimand>, uncensored" for those treatments with the
# censoring factor treated as known.
#
# The stacked system runs the treatment model, its stabilizer or numerator
# model, and the counterfactual means over every unit the treatment model was
# fit to, censored units included, weights the outcome model's equations by the
# treatment weights times the censoring factor, 0 for a censored unit, and adds
# the score of each censoring model over its risk set. The tests below check it
# against a sandwich written here from the definitions, without deli: the root
# is found by Newton steps on a numerical Jacobian, and the variance is the
# inverse Jacobian around an explicit outer product of the estimating functions.

skip_on_cran()
skip_if_not_installed("nnet")

# ---- data -------------------------------------------------------------------

ix_data <- local({
  withr::local_seed(20261228)
  n <- 600
  x <- stats::rnorm(n)
  z <- stats::rnorm(n)
  v <- factor(sample(c("lo", "hi"), n, replace = TRUE), levels = c("lo", "hi"))

  eta <- cbind(0, 0.3 + 0.6 * x - 0.2 * z, -0.2 - 0.5 * x + 0.3 * z)
  probs <- exp(eta) / rowSums(exp(eta))
  a3 <- factor(
    apply(probs, 1, function(p) sample(c("p", "q", "r"), 1, prob = p)),
    levels = c("p", "q", "r")
  )
  dose <- 1 + 0.5 * x - 0.3 * z + stats::rnorm(n)

  c1 <- stats::rbinom(
    n,
    1,
    stats::plogis(-1.8 + 0.6 * x + 0.4 * (a3 == "q") + 0.3 * dose)
  )
  l2 <- x + stats::rnorm(n)
  c2 <- stats::rbinom(
    n,
    1,
    stats::plogis(-1.9 + 0.5 * l2 - 0.4 * (a3 == "r") - 0.2 * dose)
  )
  c2[c1 == 1] <- NA
  l3 <- l2 + stats::rnorm(n)
  c3 <- stats::rbinom(n, 1, stats::plogis(-2 + 0.4 * l3 + 0.3 * z))
  c3[c1 == 1 | c2 %in% 1] <- NA

  ycat <- 1 +
    (a3 == "q") +
    0.5 * (a3 == "r") +
    0.8 * x +
    0.6 * (a3 == "q") * x +
    0.4 * (v == "hi") * (a3 == "r") +
    stats::rnorm(n)
  ydose <- 1 + 0.7 * dose + 0.8 * x + 0.3 * (v == "hi") + stats::rnorm(n)

  # The outcomes as they are observed: missing for a unit censored in the one
  # interval of the `1` columns, or in any of the three of the `3` columns.
  cens1 <- c1 == 1
  cens3 <- c1 == 1 | c2 %in% 1 | c3 %in% 1
  s <- sample(1:3, n, replace = TRUE)

  data.frame(
    x,
    z,
    v,
    a3,
    dose,
    c1,
    l2,
    c2,
    l3,
    c3,
    s,
    ycat,
    ydose,
    ycat1 = ifelse(cens1, NA, ycat),
    ycat3 = ifelse(cens3, NA, ycat),
    ydose1 = ifelse(cens1, NA, ydose),
    ydose3 = ifelse(cens3, NA, ydose)
  )
})

ix_cens_formulas <- list(
  categorical = list(c1 ~ x + a3, c2 ~ l2 + a3, c3 ~ l3 + z),
  continuous = list(c1 ~ x + dose, c2 ~ l2 + dose, c3 ~ l3 + z)
)

# Fits to `d`, with the case weights named by a column when `weights` is given,
# so that each fit records `weights = s` as a call written out by hand would.
ix_fit <- function(call, d, weights) {
  if (!is.null(weights)) {
    call$weights <- as.name(weights)
  }
  call$data <- quote(d)
  eval(call)
}

ix_multinom <- function(d = ix_data, weights = NULL) {
  ix_fit(
    quote(nnet::multinom(
      a3 ~ x + z,
      trace = FALSE,
      reltol = 1e-14,
      maxit = 1000
    )),
    d,
    weights
  )
}

ix_lm <- function(d = ix_data, weights = NULL) {
  ix_fit(quote(stats::lm(dose ~ x + z)), d, weights)
}

ix_cens <- function(type, k, d = ix_data, weights = NULL) {
  lapply(ix_cens_formulas[[type]][seq_len(k)], function(formula) {
    ix_fit(
      bquote(stats::glm(
        .(formula),
        family = stats::binomial(),
        control = stats::glm.control(epsilon = 1e-14, maxit = 100)
      )),
      d,
      weights
    )
  })
}

# The units at risk at the start of each interval, and those censored in any of
# the first `k`.
ix_risk_sets <- function(d) {
  list(rep(TRUE, nrow(d)), d$c1 == 0, d$c1 == 0 & d$c2 %in% 0)
}

ix_censored <- function(k, d = ix_data) {
  if (k == 0) {
    return(rep(FALSE, nrow(d)))
  }
  risk <- ix_risk_sets(d)
  indicators <- list(d$c1, d$c2, d$c3)
  Reduce(
    `|`,
    lapply(seq_len(k), function(j) risk[[j]] & indicators[[j]] %in% 1)
  )
}

# ---- a sandwich written without deli ------------------------------------------

# The derivative of the summed estimating functions, by a fourth-order central
# difference in each coordinate.
ix_jacobian <- function(psi, theta) {
  f <- function(t) rowSums(psi(t))
  out <- matrix(0, nrow = length(f(theta)), ncol = length(theta))
  for (j in seq_along(theta)) {
    h <- 1e-4 * max(1, abs(theta[[j]]))
    e <- replace(numeric(length(theta)), j, h)
    out[, j] <- (-f(theta + 2 * e) +
      8 * f(theta + e) -
      8 * f(theta - e) +
      f(theta - 2 * e)) /
      (12 * h)
  }
  out
}

# The root of the summed estimating functions, by Newton steps from `theta`,
# and the sandwich at the root: the inverse Jacobian around the outer product
# of the estimating functions.
ix_sandwich <- function(psi, theta) {
  for (i in seq_len(50)) {
    g <- rowSums(psi(theta))
    if (max(abs(g)) < 1e-10) {
      break
    }
    theta <- theta - solve(ix_jacobian(psi, theta), g)
  }
  stopifnot(max(abs(rowSums(psi(theta)))) < 1e-8)

  G <- psi(theta)
  bread <- solve(ix_jacobian(psi, theta))
  list(theta = theta, vcov = bread %*% tcrossprod(G) %*% t(bread))
}

# The positions of named blocks of sizes `sizes` in theta.
ix_blocks <- function(sizes) {
  ends <- cumsum(sizes)
  idx <- lapply(seq_along(sizes), function(j) {
    seq_len(sizes[[j]]) + ends[[j]] - sizes[[j]]
  })
  names(idx) <- names(sizes)
  idx
}

# The censoring factor and the score of each censoring model over its risk set,
# 0 for a unit not at risk, at the censoring coefficients `gammas`. Each score
# is multiplied by the sampling weights `s` once.
ix_censoring <- function(d, formulas, k, s) {
  risk <- ix_risk_sets(d)[seq_len(k)]
  indicators <- list(d$c1, d$c2, d$c3)[seq_len(k)]
  X <- lapply(seq_len(k), function(j) {
    rhs <- stats::delete.response(stats::terms(formulas[[j]]))
    stats::model.matrix(rhs, d[risk[[j]], , drop = FALSE])
  })
  censored <- ix_censored(k, d)
  n <- nrow(d)

  list(
    widths = vapply(X, ncol, integer(1)),
    at = function(gammas) {
      f <- rep(1, n)
      rows <- vector("list", k)
      for (j in seq_len(k)) {
        at_risk <- risk[[j]]
        p <- stats::plogis(as.vector(X[[j]] %*% gammas[[j]]))
        f[at_risk] <- f[at_risk] / (1 - p)
        block <- matrix(0, nrow = ncol(X[[j]]), ncol = n)
        block[, at_risk] <- t(
          X[[j]] * (s[at_risk] * (indicators[[j]][at_risk] - p))
        )
        rows[[j]] <- block
      }
      f[censored] <- 0
      list(factor = f, rows = do.call(rbind, rows))
    }
  )
}

# The stacked system of a categorical treatment with `k` censoring models:
# the multinomial score of the treatment model, the marginal probabilities of
# the levels where the weights are stabilized, the outcome model's weighted
# least-squares score with the censoring factor rebuilt from the censoring
# coefficients, the counterfactual mean at each level over every unit, and the
# score of each censoring model. With `known = TRUE` the censoring
# coefficients are held at their fits and their scores are left out, which is
# the system of the route with the censoring factor treated as known. `focal`
# names the focal level of the att.
ix_hand_categorical <- function(
  d,
  out_formula,
  k,
  ps,
  om,
  cms,
  estimand = "ate",
  focal = NULL,
  stabilize = FALSE,
  s = rep(1, nrow(d)),
  known = FALSE
) {
  n <- nrow(d)
  levs <- levels(d$a3)
  ind <- outer(as.character(d$a3), levs, "==") * 1
  XA <- stats::model.matrix(~ x + z, d)
  rhs <- stats::delete.response(stats::terms(out_formula))
  XY <- stats::model.matrix(rhs, d)
  X_cf <- lapply(levs, function(l) {
    d_l <- d
    d_l$a3 <- factor(rep(l, n), levels = levs)
    stats::model.matrix(rhs, d_l)
  })
  censored <- ix_censored(k, d)
  y <- ifelse(censored, 0, d[[all.vars(out_formula)[[1]]]])
  cens <- ix_censoring(d, ix_cens_formulas$categorical, k, s)
  gammas_fit <- lapply(cms, stats::coef)

  probs <- function(beta) {
    eta <- XA %*% matrix(beta, nrow = ncol(XA))
    cbind(1, exp(eta)) / (1 + rowSums(exp(eta)))
  }
  tilt <- function(P) {
    if (identical(estimand, "att")) P[, focal] else rep(1, n)
  }

  idx <- ix_blocks(c(
    ps = ncol(XA) * (length(levs) - 1),
    stab = if (stabilize) length(levs) - 1 else 0,
    out = ncol(XY),
    mu = length(levs),
    cens = if (known) 0 else sum(cens$widths)
  ))

  psi <- function(theta) {
    P <- probs(theta[idx$ps])
    gammas <- if (known) {
      gammas_fit
    } else {
      split(theta[idx$cens], rep(seq_len(k), cens$widths))
    }
    censoring <- cens$at(gammas)

    p_own <- rowSums(ind * P)
    w <- if (identical(estimand, "att")) {
      P[, focal] / p_own
    } else if (stabilize) {
      pi <- theta[idx$stab]
      as.vector(ind %*% c(1 - sum(pi), pi)) / p_own
    } else {
      1 / p_own
    }
    w <- s * w * censoring$factor
    b_y <- theta[idx$out]
    h <- s * tilt(P)

    rbind(
      do.call(
        rbind,
        lapply(seq_along(levs)[-1], function(l) {
          t(XA * (s * (ind[, l] - P[, l])))
        })
      ),
      if (stabilize) {
        t(sweep(ind[, -1, drop = FALSE], 2, theta[idx$stab]) * s)
      },
      t(XY * as.vector(w * (y - XY %*% b_y))),
      do.call(
        rbind,
        lapply(seq_along(levs), function(l) {
          h * (as.vector(X_cf[[l]] %*% b_y) - theta[idx$mu][[l]])
        })
      ),
      if (!known) censoring$rows
    )
  }

  P_fit <- probs(as.vector(t(stats::coef(ps))))
  init <- c(
    as.vector(t(stats::coef(ps))),
    if (stabilize) {
      vapply(levs[-1], function(l) stats::weighted.mean(d$a3 == l, s), 1)
    },
    stats::coef(om),
    vapply(
      X_cf,
      function(X) {
        stats::weighted.mean(X %*% stats::coef(om), s * tilt(P_fit))
      },
      1
    ),
    if (!known) unlist(gammas_fit)
  )

  out <- ix_sandwich(psi, unname(init))
  out$idx <- idx
  out$levels <- levs
  out
}

# The stacked system of a continuous treatment with `k` censoring models: the
# least-squares score of the treatment model and the second moment of its
# residuals, the same two blocks for the numerator model whose design is
# `numerator` (an intercept alone is the marginal density, and `NULL` leaves
# the weights unstabilized), the outcome model's weighted least-squares score
# with the censoring factor rebuilt from the censoring coefficients, and the
# score of each censoring model. `known` is as for the categorical system.
ix_hand_continuous <- function(
  d,
  out_formula,
  k,
  ps,
  om,
  cms,
  numerator = ~1,
  s = rep(1, nrow(d)),
  known = FALSE
) {
  n <- nrow(d)
  a <- d$dose
  XA <- stats::model.matrix(~ x + z, d)
  N <- if (!is.null(numerator)) stats::model.matrix(numerator, d)
  rhs <- stats::delete.response(stats::terms(out_formula))
  XY <- stats::model.matrix(rhs, d)
  censored <- ix_censored(k, d)
  y <- ifelse(censored, 0, d[[all.vars(out_formula)[[1]]]])
  cens <- ix_censoring(d, ix_cens_formulas$continuous, k, s)
  gammas_fit <- lapply(cms, stats::coef)

  idx <- ix_blocks(c(
    alpha = ncol(XA),
    sigma2_d = 1,
    num = if (!is.null(N)) ncol(N) else 0,
    sigma2_n = if (!is.null(N)) 1 else 0,
    out = ncol(XY),
    cens = if (known) 0 else sum(cens$widths)
  ))

  psi <- function(theta) {
    gammas <- if (known) {
      gammas_fit
    } else {
      split(theta[idx$cens], rep(seq_len(k), cens$widths))
    }
    censoring <- cens$at(gammas)

    r_d <- a - as.vector(XA %*% theta[idx$alpha])
    w <- 1 / stats::dnorm(r_d, sd = sqrt(theta[idx$sigma2_d]))
    if (!is.null(N)) {
      r_n <- a - as.vector(N %*% theta[idx$num])
      w <- w * stats::dnorm(r_n, sd = sqrt(theta[idx$sigma2_n]))
    }
    w <- s * w * censoring$factor
    b_y <- theta[idx$out]

    rbind(
      t(XA * (s * r_d)),
      s * (r_d^2 - theta[idx$sigma2_d]),
      if (!is.null(N)) t(N * (s * r_n)),
      if (!is.null(N)) s * (r_n^2 - theta[idx$sigma2_n]),
      t(XY * as.vector(w * (y - XY %*% b_y))),
      if (!known) censoring$rows
    )
  }

  num_fit <- if (!is.null(N)) stats::lm.wfit(N, a, s)
  init <- c(
    stats::coef(ps),
    stats::weighted.mean(stats::residuals(ps)^2, s),
    if (!is.null(N)) {
      c(num_fit$coefficients, stats::weighted.mean(num_fit$residuals^2, s))
    },
    stats::coef(om),
    if (!known) unlist(gammas_fit)
  )

  out <- ix_sandwich(psi, unname(init))
  out$idx <- idx
  out
}

# The result's counterfactual means and their differences from the reference
# level, with their standard errors, against the hand system's; and each
# model's block of the stacked covariance against the hand system's.
ix_expect_categorical <- function(result, hand, ps, om, cms, tolerance = 1e-6) {
  theta <- hand$theta
  V <- hand$vcov
  idx <- hand$idx
  est <- result$estimates

  means <- est[est$effect == "mean", ]
  expect_identical(means$contrast, hand$levels)
  expect_equal(means$estimate, theta[idx$mu], tolerance = tolerance)
  expect_equal(
    means$std.err,
    sqrt(diag(V)[idx$mu]),
    tolerance = tolerance
  )

  diffs <- est[est$effect == "diff", ]
  for (l in seq_along(hand$levels)[-1]) {
    g <- numeric(length(theta))
    g[idx$mu[[l]]] <- 1
    g[idx$mu[[1]]] <- -1
    row <- diffs[diffs$contrast == paste(hand$levels[[l]], "vs p"), ]
    expect_equal(row$estimate, sum(g * theta), tolerance = tolerance)
    expect_equal(
      row$std.err,
      sqrt(drop(t(g) %*% V %*% g)),
      tolerance = tolerance
    )
  }

  ix_expect_blocks(result, hand, idx$ps, ps, om, cms, tolerance)
}

ix_expect_continuous <- function(result, hand, ps, om, cms, tolerance = 1e-6) {
  theta <- hand$theta
  V <- hand$vcov
  idx <- hand$idx
  slope <- idx$out[[which(names(stats::coef(om)) == "dose")]]

  expect_identical(result$estimates$effect, "slope")
  expect_equal(result$estimates$estimate, theta[[slope]], tolerance = tolerance)
  expect_equal(
    result$estimates$std.err,
    sqrt(V[slope, slope]),
    tolerance = tolerance
  )

  ix_expect_blocks(
    result,
    hand,
    c(idx$alpha, idx$sigma2_d),
    ps,
    om,
    cms,
    tolerance
  )
}

# The treatment model's, the outcome model's, and each censoring model's block
# of the covariance, and the roots of the outcome and censoring blocks, which
# are the user's fits.
ix_expect_blocks <- function(result, hand, ps_idx, ps, om, cms, tolerance) {
  theta <- hand$theta
  V <- hand$vcov
  idx <- hand$idx

  expect_equal(
    unname(stats::vcov(result$wt_mod)),
    V[ps_idx, ps_idx],
    tolerance = tolerance
  )
  expect_equal(
    unname(stats::vcov(result$outcome_mod)),
    V[idx$out, idx$out],
    tolerance = tolerance
  )
  expect_equal(theta[idx$out], unname(stats::coef(om)), tolerance = 1e-6)

  if (length(idx$cens) == 0) {
    expect_null(result$censoring_mods)
    return(invisible())
  }
  expect_length(result$censoring_mods, length(cms))
  pos <- min(idx$cens) - 1
  for (j in seq_along(cms)) {
    block <- pos + seq_along(stats::coef(cms[[j]]))
    pos <- max(block)
    expect_equal(theta[block], unname(stats::coef(cms[[j]])), tolerance = 1e-6)
    expect_equal(
      unname(stats::vcov(result$censoring_mods[[j]])),
      V[block, block],
      tolerance = tolerance
    )
  }
}

# ---- weights ------------------------------------------------------------------

# A regression check on the weights themselves, which the stacked system below
# builds on.
test_that("the weights are the treatment weights times the censoring factor", {
  d <- ix_data
  for (type in c("categorical", "continuous")) {
    ps <- if (identical(type, "categorical")) ix_multinom() else ix_lm()
    cms <- ix_cens(type, 3)
    mods <- wt_models(ps, cms, .data = d)
    hand <- ix_censoring(d, ix_cens_formulas[[type]], 3, rep(1, nrow(d)))
    factor <- hand$at(lapply(cms, stats::coef))$factor

    expect_equal(
      vctrs::vec_data(wt_ate(mods)),
      vctrs::vec_data(wt_ate(ps)) * factor
    )
    expect_identical(estimand(wt_ate(mods)), "ate, uncensored")
  }
})

# ---- a categorical treatment: estimates and standard errors -------------------

test_that("a categorical treatment stacks with the hand system for one and three intervals", {
  d <- ix_data
  ps <- ix_multinom()
  for (k in c(1, 3)) {
    cms <- ix_cens("categorical", k)
    mods <- wt_models(ps, cms, .data = d)
    out_formula <- if (k == 1) ycat1 ~ a3 * x else ycat3 ~ a3 * x
    om <- glm(out_formula, data = d, weights = wt_ate(mods))
    result <- ipw(mods, om)
    expect_identical(result$estimand, "ate, uncensored")

    hand <- ix_hand_categorical(d, out_formula, k, ps, om, cms)
    ix_expect_categorical(result, hand, ps, om, cms)

    # The censoring factor treated as known gives the same estimates and
    # different standard errors, by more than the tolerance above allows.
    known <- ix_hand_categorical(d, out_formula, k, ps, om, cms, known = TRUE)
    expect_equal(known$theta[known$idx$mu], hand$theta[hand$idx$mu])
    ratio <- sqrt(diag(known$vcov)[known$idx$mu] / diag(hand$vcov)[hand$idx$mu])
    expect_true(all(abs(ratio - 1) > 1e-4))
  }
})

test_that("a stabilized categorical treatment and the att stack with the hand system", {
  d <- ix_data
  ps <- ix_multinom()
  cms <- ix_cens("categorical", 3)
  mods <- wt_models(ps, cms, .data = d)

  om <- glm(ycat3 ~ a3 * x, data = d, weights = wt_ate(mods, stabilize = TRUE))
  result <- ipw(mods, om)
  hand <- ix_hand_categorical(
    d,
    ycat3 ~ a3 * x,
    3,
    ps,
    om,
    cms,
    stabilize = TRUE
  )
  ix_expect_categorical(result, hand, ps, om, cms)

  om <- glm(
    ycat3 ~ a3 * x,
    data = d,
    weights = wt_att(mods, .focal_level = "q")
  )
  result <- ipw(mods, om)
  expect_identical(result$estimand, "att, uncensored")
  hand <- ix_hand_categorical(
    d,
    ycat3 ~ a3 * x,
    3,
    ps,
    om,
    cms,
    estimand = "att",
    focal = 2
  )
  ix_expect_categorical(result, hand, ps, om, cms)

  # Plain numeric weights record no focal level, so it is supplied.
  d$w <- vctrs::vec_data(wt_att(mods, .focal_level = "q"))
  plain <- ipw(
    mods,
    glm(ycat3 ~ a3 * x, data = d, weights = w),
    estimand = "att",
    .focal_level = "q"
  )
  expect_equal(plain$estimates, result$estimates)
})

test_that("a stabilized categorical treatment with sampling weights applies them once", {
  d <- ix_data
  ps <- ix_multinom(weights = "s")
  cms <- ix_cens("categorical", 3, weights = "s")
  mods <- wt_models(ps, cms, .data = d, .sampling_weights = s)
  om <- glm(ycat3 ~ a3 * x, data = d, weights = wt_ate(mods, stabilize = TRUE))
  result <- ipw(mods, om)

  hand <- ix_hand_categorical(
    d,
    ycat3 ~ a3 * x,
    3,
    ps,
    om,
    cms,
    stabilize = TRUE,
    s = d$s
  )
  ix_expect_categorical(result, hand, ps, om, cms)
})

test_that("the effects of a categorical treatment within the strata of .by are read over every unit", {
  d <- ix_data
  ps <- ix_multinom()
  cms <- ix_cens("categorical", 3)
  mods <- wt_models(ps, cms, .data = d)
  om <- glm(ycat3 ~ a3 * v + x, data = d, weights = wt_ate(mods))
  result <- ipw(mods, om, .by = v)

  # Within a stratum, the effect is the mean over its units, censored units
  # included, of the difference of the counterfactual predictions.
  predict_at <- function(level) {
    d_l <- d
    d_l$a3 <- factor(level, levels = levels(d$a3))
    stats::predict(om, newdata = d_l)
  }
  effect <- predict_at("r") - predict_at("p")
  by_rows <- result$estimates[result$estimates$group == "v = hi", ]
  expect_equal(
    by_rows$estimate[by_rows$effect == "diff" & by_rows$contrast == "r vs p"],
    mean(effect[d$v == "hi"]),
    tolerance = 1e-6
  )

  # The strata are those of the route with the censoring factor known, whose
  # point estimates are the same.
  known <- suppressWarnings(
    ipw(
      ps,
      glm(ycat3 ~ a3 * v + x, data = d, weights = wt_ate(mods)),
      .data = d,
      .by = v
    )
  )
  expect_equal(result$estimates$estimate, known$estimates$estimate)
  expect_identical(result$estimates$group, known$estimates$group)
})

# ---- a continuous treatment: estimates and standard errors --------------------

test_that("a continuous treatment stacks with the hand system for one and three intervals", {
  d <- ix_data
  ps <- ix_lm()
  for (k in c(1, 3)) {
    cms <- ix_cens("continuous", k)
    mods <- wt_models(ps, cms, .data = d)
    out_formula <- if (k == 1) ydose1 ~ dose else ydose3 ~ dose
    om <- glm(out_formula, data = d, weights = wt_ate(mods))
    result <- ipw(mods, om)
    expect_identical(result$estimand, "ate, uncensored")

    hand <- ix_hand_continuous(d, out_formula, k, ps, om, cms)
    ix_expect_continuous(result, hand, ps, om, cms)

    # The censoring factor treated as known gives the same estimate and a
    # different standard error, by more than the tolerance above allows.
    known <- ix_hand_continuous(d, out_formula, k, ps, om, cms, known = TRUE)
    slope <- function(h) h$idx$out[[2]]
    expect_equal(known$theta[[slope(known)]], hand$theta[[slope(hand)]])
    ratio <- sqrt(
      known$vcov[slope(known), slope(known)] /
        hand$vcov[slope(hand), slope(hand)]
    )
    expect_gt(abs(ratio - 1), 1e-4)
  }
})

test_that("unstabilized and numerator-model weights of a continuous treatment stack with the hand system", {
  d <- ix_data
  ps <- ix_lm()
  cms <- ix_cens("continuous", 3)
  mods <- wt_models(ps, cms, .data = d)

  om <- glm(ydose3 ~ dose, data = d, weights = wt_ate(mods, stabilize = FALSE))
  result <- ipw(mods, om)
  hand <- ix_hand_continuous(d, ydose3 ~ dose, 3, ps, om, cms, numerator = NULL)
  ix_expect_continuous(result, hand, ps, om, cms)

  numerator <- lm(dose ~ v, data = d)
  om <- glm(
    ydose3 ~ dose + v,
    data = d,
    weights = wt_ate(mods, stabilize = numerator)
  )
  result <- ipw(mods, om)
  hand <- ix_hand_continuous(
    d,
    ydose3 ~ dose + v,
    3,
    ps,
    om,
    cms,
    numerator = ~v
  )
  ix_expect_continuous(result, hand, ps, om, cms)
})

test_that("a stabilized continuous treatment with sampling weights applies them once", {
  d <- ix_data
  ps <- ix_lm(weights = "s")
  for (k in c(1, 3)) {
    cms <- ix_cens("continuous", k, weights = "s")
    mods <- wt_models(ps, cms, .data = d, .sampling_weights = s)
    out_formula <- if (k == 1) ydose1 ~ dose else ydose3 ~ dose
    om <- glm(out_formula, data = d, weights = wt_ate(mods))
    result <- ipw(mods, om)

    hand <- ix_hand_continuous(d, out_formula, k, ps, om, cms, s = d$s)
    ix_expect_continuous(result, hand, ps, om, cms)
  }
})

# ---- a dose-response outcome model ----------------------------------------------

# What a call returns, and whether it announced the conditional reading of a
# dose-response fit.
ix_announce <- function(expr) {
  value <- NULL
  messages <- testthat::capture_messages({
    value <- withr::with_options(list(propensity.quiet = FALSE), expr)
  })
  list(
    value = value,
    announced = sum(grepl(
      "only the conditional reading",
      messages,
      fixed = TRUE
    ))
  )
}

# The coefficients of a dose-response fit, the conditional reading, against the
# hand system's outcome block. With no censoring models, the hand system starts
# at the outcome model's own coefficients, which are already its root, so the
# coefficient comparison holds by construction there, and the covariance
# comparisons carry the test.
ix_expect_dose_response <- function(result, hand) {
  idx <- hand$idx
  expect_identical(result$effects, "conditional")
  expect_equal(
    unname(stats::coef(result)),
    hand$theta[idx$out],
    tolerance = 1e-6
  )
  expect_equal(
    unname(stats::vcov(result)),
    hand$vcov[idx$out, idx$out],
    tolerance = 1e-6
  )
  expect_equal(
    result$estimates$std.err,
    unname(sqrt(diag(hand$vcov)[idx$out])[-1]),
    tolerance = 1e-6
  )
}

test_that("a dose-response outcome model of a record with censoring models is read as conditional", {
  d <- ix_data
  ps <- ix_lm()
  cms <- ix_cens("continuous", 3)
  mods <- wt_models(ps, cms, .data = d)
  out_formula <- ydose3 ~ dose + I(dose^2)
  om <- glm(out_formula, data = d, weights = wt_ate(mods))
  hand <- ix_hand_continuous(d, out_formula, 3, ps, om, cms)

  # No reading named announces the conditional one once.
  once <- ix_announce(ipw(mods, om))
  expect_identical(once$announced, 1L)
  result <- once$value
  ix_expect_dose_response(result, hand)

  # Naming it is silent and gives the same result.
  silent <- ix_announce(ipw(mods, om, effects = "conditional"))
  expect_identical(silent$announced, 0L)
  named <- silent$value
  ix_expect_dose_response(named, hand)
  expect_equal(named$estimates, result$estimates)

  # The marginal reading is not available for a curve.
  expect_error(
    ipw(mods, om, effects = "marginal"),
    class = "propensity_ipw_effects_error"
  )
  expect_propensity_error(ipw(mods, om, effects = "marginal"))
})

test_that("a dose-response outcome model of a record with no censoring models is read as conditional", {
  d <- ix_data
  ps <- ix_lm()
  mods <- wt_models(ps, .data = d)
  om <- glm(ydose ~ dose + I(dose^2), data = d, weights = wt_ate(mods))
  plain <- ipw(ps, om)
  hand <- ix_hand_continuous(d, ydose ~ dose + I(dose^2), 0, ps, om, list())

  once <- ix_announce(ipw(mods, om))
  expect_identical(once$announced, 1L)
  result <- once$value
  ix_expect_dose_response(result, hand)
  expect_equal(result$estimates, plain$estimates)
  expect_equal(stats::vcov(result), stats::vcov(plain))

  silent <- ix_announce(ipw(mods, om, effects = "conditional"))
  expect_identical(silent$announced, 0L)
  named <- silent$value
  ix_expect_dose_response(named, hand)
  expect_equal(named$estimates, plain$estimates)

  expect_error(
    ipw(mods, om, effects = "marginal"),
    class = "propensity_ipw_effects_error"
  )
  expect_propensity_error(ipw(mods, om, effects = "marginal"))
})

# ---- sampling weights -----------------------------------------------------------

ix_treatment <- function(type, d = ix_data, weights = NULL) {
  if (identical(type, "categorical")) {
    ix_multinom(d, weights)
  } else {
    ix_lm(d, weights)
  }
}

ix_outcome <- function(type, mods, d, k = 3) {
  d$w <- wt_ate(mods, stabilize = TRUE)
  formula <- if (identical(type, "categorical")) {
    ycat3 ~ a3 * x
  } else {
    ydose3 ~ dose
  }
  if (k == 1) {
    formula <- if (identical(type, "categorical")) {
      ycat1 ~ a3 * x
    } else {
      ydose1 ~ dose
    }
  }
  eval(bquote(stats::glm(.(formula), data = d, weights = w)))
}

test_that("sampling weights proportional to the case weights give the same stack", {
  d <- ix_data
  d$s2 <- 2 * d$s
  for (type in c("categorical", "continuous")) {
    ps <- ix_treatment(type, d, "s")
    cms <- ix_cens(type, 3, d, "s")
    equal <- wt_models(ps, cms, .data = d, .sampling_weights = s)
    doubled <- wt_models(ps, cms, .data = d, .sampling_weights = s2)

    result <- ipw(doubled, ix_outcome(type, doubled, d))
    reference <- ipw(equal, ix_outcome(type, equal, d))
    expect_equal(result$estimates, reference$estimates, tolerance = 1e-6)
    expect_equal(
      stats::vcov(result$fit),
      stats::vcov(reference$fit),
      tolerance = 1e-6
    )
  }
})

test_that("a unit of sampling weight zero adds nothing to the stack", {
  d <- ix_data
  censored <- ix_censored(3)
  zero <- c(which(censored)[1:2], which(!censored)[1:3])
  d$s0 <- d$s
  d$s0[zero] <- 0
  kept <- d[-zero, ]
  rownames(kept) <- NULL

  for (type in c("categorical", "continuous")) {
    ps <- ix_treatment(type, d, "s0")
    cms <- ix_cens(type, 3, d, "s0")
    mods <- wt_models(ps, cms, .data = d, .sampling_weights = s0)
    result <- ipw(mods, ix_outcome(type, mods, d))

    # The same record with those units left out of the data.
    ps <- ix_treatment(type, kept, "s")
    cms <- ix_cens(type, 3, kept, "s")
    mods <- wt_models(ps, cms, .data = kept, .sampling_weights = s)
    reference <- ipw(mods, ix_outcome(type, mods, kept))

    expect_equal(result$estimates, reference$estimates, tolerance = 1e-5)
    expect_equal(
      stats::vcov(result$fit),
      stats::vcov(reference$fit),
      tolerance = 1e-5
    )
  }
})

test_that("sampling weights of 1 reproduce the record without them", {
  d <- ix_data
  for (type in c("categorical", "continuous")) {
    ps <- ix_treatment(type)
    cms <- ix_cens(type, 3)
    mods <- wt_models(ps, cms, .data = d)
    ones <- wt_models(ps, cms, .data = d, .sampling_weights = rep(1, nrow(d)))

    result <- ipw(mods, ix_outcome(type, mods, d))
    weighted <- ipw(ones, ix_outcome(type, ones, d))
    expect_equal(weighted$estimates, result$estimates)
    expect_equal(stats::vcov(weighted$fit), stats::vcov(result$fit))
  }
})

# ---- agreement with WeightIt ----------------------------------------------------

test_that("a categorical treatment agrees with WeightIt's censoring weights", {
  skip_if_not_installed("WeightIt", "2.2.0")
  d <- ix_data
  ps <- ix_multinom()
  for (k in c(1, 3)) {
    cms <- ix_cens("categorical", k)
    mods <- wt_models(ps, cms, .data = d)
    out_formula <- if (k == 1) ycat1 ~ a3 else ycat3 ~ a3
    om <- glm(out_formula, data = d, weights = wt_ate(mods))
    result <- ipw(mods, om)

    W <- WeightIt::weightitMSM(
      c(
        list(a3 ~ x + z),
        list(
          WeightIt::.cens(c1) ~ x + a3,
          WeightIt::.cens(c2) ~ l2 + a3,
          WeightIt::.cens(c3) ~ l3 + z
        )[seq_len(k)]
      ),
      data = d,
      method = "glm",
      stabilize = FALSE
    )
    expect_equal(
      W$weights,
      vctrs::vec_data(wt_ate(mods)),
      tolerance = 1e-6,
      ignore_attr = TRUE
    )

    fit <- WeightIt::lm_weightit(
      out_formula,
      data = d,
      weightit = W,
      vcov = "asympt"
    )
    diffs <- result$estimates[result$estimates$effect == "diff", ]
    expect_equal(
      diffs$estimate,
      unname(stats::coef(fit)[c("a3q", "a3r")]),
      tolerance = 1e-6
    )
    expect_equal(
      diffs$std.err,
      unname(sqrt(diag(stats::vcov(fit))[c("a3q", "a3r")])),
      tolerance = 1e-6
    )
  }
})

test_that("a continuous treatment agrees with WeightIt's censoring weights", {
  skip_if_not_installed("WeightIt", "2.2.0")
  d <- ix_data
  ps <- lm(dose ~ x + z, data = d)
  for (k in c(1, 3)) {
    cms <- ix_cens("continuous", k)
    mods <- wt_models(ps, cms, .data = d)
    out_formula <- if (k == 1) ydose1 ~ dose else ydose3 ~ dose
    # WeightIt stabilizes a continuous treatment on the conditional density
    # averaged over the units.
    w <- wt_ate(mods, numerator = "integrated")
    d$w <- w
    om <- eval(bquote(glm(.(out_formula), data = d, weights = w)))
    result <- ipw(mods, om)

    W <- WeightIt::weightitMSM(
      c(
        list(dose ~ x + z),
        list(
          WeightIt::.cens(c1) ~ x + dose,
          WeightIt::.cens(c2) ~ l2 + dose,
          WeightIt::.cens(c3) ~ l3 + z
        )[seq_len(k)]
      ),
      data = d,
      method = "glm",
      stabilize = FALSE
    )
    expect_equal(W$weights, vctrs::vec_data(w), ignore_attr = TRUE)

    fit <- WeightIt::lm_weightit(
      out_formula,
      data = d,
      weightit = W,
      vcov = "asympt"
    )
    expect_equal(
      result$estimates$estimate,
      unname(stats::coef(fit)[["dose"]]),
      tolerance = 1e-8
    )
    expect_equal(
      result$estimates$std.err,
      unname(sqrt(stats::vcov(fit)["dose", "dose"])),
      tolerance = 1e-6
    )
  }
})

# ---- the known-censoring route ------------------------------------------------

test_that("a continuous treatment is read with the censoring factor known", {
  d <- ix_data
  ps <- ix_lm()
  cm <- ix_cens("continuous", 1)

  # One interval, from the product of the two weight functions.
  w <- wt_ate(ps) * wt_cens(cm[[1]])
  om <- glm(ydose1 ~ dose, data = d, weights = w)
  result <- NULL
  expect_warning(
    result <- ipw(ps, om, .data = d),
    class = "propensity_ipw_censoring_known_warning"
  )
  expect_identical(result$estimand, "ate, uncensored")
  hand <- ix_hand_continuous(d, ydose1 ~ dose, 1, ps, om, cm, known = TRUE)
  ix_expect_continuous(result, hand, ps, om, cm)

  # The stacked route shares its estimate and not its standard error.
  mods <- wt_models(ps, cm, .data = d)
  stacked <- ipw(mods, om)
  expect_equal(stacked$estimates$estimate, result$estimates$estimate)
  expect_gt(abs(stacked$estimates$std.err / result$estimates$std.err - 1), 1e-4)

  # Three intervals, from the record's weights, with sampling weights.
  ps <- ix_lm(weights = "s")
  cms <- ix_cens("continuous", 3, weights = "s")
  mods <- wt_models(ps, cms, .data = d, .sampling_weights = s)
  om <- glm(ydose3 ~ dose, data = d, weights = wt_ate(mods))
  result <- suppressWarnings(ipw(ps, om, .data = d))
  hand <- ix_hand_continuous(
    d,
    ydose3 ~ dose,
    3,
    ps,
    om,
    cms,
    s = d$s,
    known = TRUE
  )
  ix_expect_continuous(result, hand, ps, om, cms)
})

test_that("a continuous treatment's estimand is the same bare or as the whole label", {
  d <- ix_data
  ps <- ix_lm()
  cm <- ix_cens("continuous", 1)

  # The known route.
  om <- glm(ydose1 ~ dose, data = d, weights = wt_ate(ps) * wt_cens(cm[[1]]))
  known <- function(...) suppressWarnings(ipw(ps, om, .data = d, ...))
  unnamed <- known()
  for (estimand in c("ate", "ate, uncensored")) {
    result <- known(estimand = estimand)
    expect_identical(result$estimand, "ate, uncensored")
    expect_equal(result$estimates, unnamed$estimates)
  }

  # The record route.
  mods <- wt_models(ps, cm, .data = d)
  om <- glm(ydose1 ~ dose, data = d, weights = wt_ate(mods))
  unnamed <- ipw(mods, om)
  for (estimand in c("ate", "ate, uncensored")) {
    result <- ipw(mods, om, estimand = estimand)
    expect_identical(result$estimand, "ate, uncensored")
    expect_equal(result$estimates, unnamed$estimates)
  }
})

test_that("the standard errors other than M-estimation are refused on the known route", {
  d <- ix_data
  d$b <- as.integer(d$dose > 1)
  cm <- ix_cens("continuous", 1)

  # A binary exposure has the robust diagnostic and no linearization with
  # censoring weights.
  ps <- stats::glm(b ~ x + z, data = d, family = stats::binomial())
  om <- glm(ydose1 ~ b, data = d, weights = wt_ate(ps) * wt_cens(cm[[1]]))
  expect_error(
    ipw(ps, om, .data = d, se_method = "linearization"),
    class = "propensity_ipw_se_method_unavailable_error"
  )

  # A categorical or a continuous exposure has neither, as without censoring
  # weights.
  for (type in c("categorical", "continuous")) {
    ps <- ix_treatment(type)
    cms <- ix_cens(type, 1)
    om <- glm(
      if (identical(type, "categorical")) ycat1 ~ a3 else ydose1 ~ dose,
      data = d,
      weights = wt_ate(ps) * wt_cens(cms[[1]])
    )
    for (se_method in c("linearization", "robust")) {
      expect_error(
        ipw(ps, om, .data = d, se_method = se_method),
        class = "propensity_method_error"
      )
      expect_propensity_error(ipw(ps, om, .data = d, se_method = se_method))
    }
  }
})

# A regression check: the known route read a categorical treatment before the
# record route stacked one.
test_that("a categorical treatment is read with the censoring factor known", {
  d <- ix_data
  ps <- ix_multinom()
  for (k in c(1, 3)) {
    cms <- ix_cens("categorical", k)
    mods <- wt_models(ps, cms, .data = d)
    out_formula <- if (k == 1) ycat1 ~ a3 * x else ycat3 ~ a3 * x
    om <- glm(out_formula, data = d, weights = wt_ate(mods))
    result <- suppressWarnings(ipw(ps, om, .data = d))

    hand <- ix_hand_categorical(d, out_formula, k, ps, om, cms, known = TRUE)
    ix_expect_categorical(result, hand, ps, om, cms)
  }
})

test_that("censored rows dropped or kept at weight 0 agree on both routes", {
  d <- ix_data
  ps <- ix_lm()
  cms <- ix_cens("continuous", 3)
  mods <- wt_models(ps, cms, .data = d)
  d$w <- wt_ate(mods)

  dropped <- ipw(mods, glm(ydose3 ~ dose, data = d, weights = w))
  zero <- ipw(mods, glm(ydose ~ dose, data = d, weights = w))
  expect_equal(zero$estimates, dropped$estimates)
  expect_equal(stats::vcov(zero$fit), stats::vcov(dropped$fit))

  dropped <- suppressWarnings(
    ipw(ps, glm(ydose3 ~ dose, data = d, weights = w), .data = d)
  )
  zero <- suppressWarnings(
    ipw(ps, glm(ydose ~ dose, data = d, weights = w), .data = d)
  )
  expect_equal(zero$estimates, dropped$estimates)
  expect_equal(stats::vcov(zero$fit), stats::vcov(dropped$fit))
})

# ---- the result -------------------------------------------------------------

test_that("the result reports the censoring models and the counts for both types", {
  d <- ix_data
  censored <- ix_censored(3)
  for (type in c("categorical", "continuous")) {
    ps <- ix_treatment(type)
    cms <- ix_cens(type, 3)
    mods <- wt_models(ps, cms, .data = d)
    om <- ix_outcome(type, mods, d)
    result <- expect_no_warning(ipw(mods, om))

    expect_named(result$censoring_mods, c("1", "2", "3"))
    glanced <- glance(result)
    expect_identical(glanced$nobs, sum(!censored))
    expect_identical(glanced$n_units, nrow(d))
    expect_identical(glanced$n_censored, sum(censored))
    expect_identical(nrow(augment(result)), sum(!censored))
  }
})

test_that("a record with no censoring reproduces ipw() on the treatment model", {
  d <- ix_data
  for (type in c("categorical", "continuous")) {
    ps <- ix_treatment(type)
    mods <- wt_models(ps, .data = d)
    d$w <- wt_ate(mods)
    om <- if (identical(type, "categorical")) {
      glm(ycat ~ a3 * x, data = d, weights = w)
    } else {
      glm(ydose ~ dose, data = d, weights = w)
    }

    result <- ipw(mods, om)
    plain <- ipw(ps, om)
    expect_identical(result$estimand, "ate")
    expect_equal(result$estimates, plain$estimates)
    expect_equal(stats::vcov(result$fit), stats::vcov(plain$fit))
  }

  # Plain numeric att weights record no focal level, so it is supplied, and
  # reaches the treatment model's method.
  ps <- ix_multinom()
  mods <- wt_models(ps, .data = d)
  d$w_att <- vctrs::vec_data(wt_att(mods, .focal_level = "q"))
  om <- glm(ycat ~ a3 * x, data = d, weights = w_att)
  result <- ipw(mods, om, estimand = "att", .focal_level = "q")
  plain <- ipw(ps, om, estimand = "att", .focal_level = "q")
  expect_identical(result$estimand, "att")
  expect_equal(result$estimates, plain$estimates)
  expect_equal(stats::vcov(result$fit), stats::vcov(plain$fit))
})

# ---- refusals -----------------------------------------------------------------

test_that("a continuous treatment refuses .by and estimands other than the ate", {
  d <- ix_data
  mods <- wt_models(ix_lm(), ix_cens("continuous", 1), .data = d)
  om <- glm(ydose1 ~ dose + v, data = d, weights = wt_ate(mods))

  expect_error(
    ipw(mods, om, .by = v),
    class = "propensity_ipw_by_exposure_error"
  )
  expect_error(
    ipw(mods, om, estimand = "att"),
    class = "propensity_ipw_estimand_error"
  )
})

test_that("ps_link is refused for a categorical or continuous record", {
  d <- ix_data
  for (type in c("categorical", "continuous")) {
    mods <- wt_models(ix_treatment(type), ix_cens(type, 1), .data = d)
    om <- ix_outcome(type, mods, d, k = 1)
    expect_error(
      ipw(mods, om, ps_link = "logit"),
      class = "propensity_ipw_link_error"
    )
  }
})

test_that(".focal_level is refused for a record of a binary or continuous treatment", {
  d <- ix_data
  d$b <- as.integer(d$dose > 1)
  cms <- ix_cens("continuous", 1)

  mods <- wt_models(ix_lm(), cms, .data = d)
  om <- ix_outcome("continuous", mods, d, k = 1)
  expect_error(
    ipw(mods, om, .focal_level = "q"),
    class = "propensity_focal_level_error"
  )
  expect_propensity_error(ipw(mods, om, .focal_level = "q"))

  ps <- stats::glm(b ~ x + z, data = d, family = stats::binomial())
  mods <- wt_models(ps, cms, .data = d)
  om <- glm(ydose1 ~ b, data = d, weights = wt_ate(mods))
  expect_error(
    ipw(mods, om, .focal_level = 1),
    class = "propensity_focal_level_error"
  )
  expect_propensity_error(ipw(mods, om, .focal_level = 1))
})

test_that("a covariate the outcome model reads, missing for a unit, is refused for a continuous treatment", {
  d <- ix_data
  # Missing for a censored unit, which the outcome model drops anyway.
  d$v[which(ix_censored(1, d))[1]] <- NA
  mods <- wt_models(ix_lm(), ix_cens("continuous", 1, d), .data = d)
  om <- glm(ydose1 ~ dose + v, data = d, weights = wt_ate(mods))

  expect_error(
    ipw(mods, om),
    class = "propensity_ipw_censoring_rows_error"
  )
  expect_propensity_error(ipw(mods, om))
})

test_that("weights with a censoring factor are refused for a joint treatment", {
  withr::local_seed(4)
  n <- 300
  x1 <- stats::rnorm(n)
  a <- stats::rbinom(n, 1, stats::plogis(0.3 * x1))
  e <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.5 * x1 - 0.8 * a))
  c1 <- stats::rbinom(n, 1, stats::plogis(-1.5 + 0.4 * x1))
  y <- ifelse(c1 == 1, NA, a + e + x1 + stats::rnorm(n))
  d <- data.frame(x1, a, e, c1, y)

  mod_a <- glm(a ~ x1, data = d, family = binomial())
  mod_e <- glm(e ~ a * x1, data = d, family = binomial())
  models <- joint_wt_models(a = mod_a, e = mod_e)
  d$w <- wt_joint(wt_ate(mod_a), wt_ate(mod_e)) *
    wt_cens(glm(c1 ~ x1, data = d, family = binomial()))
  om <- glm(y ~ a * e, data = d, weights = w)

  expect_error(
    ipw(models, om, .data = d),
    class = "propensity_ipw_censoring_exposure_error"
  )
  expect_propensity_error(ipw(models, om, .data = d))
})
