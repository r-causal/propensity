# `ipw()` on a `wt_models()` record of a binary treatment: the treatment model
# and one censoring model per follow-up interval, stacked with the outcome
# model in one system.
#
# The stacked system runs the treatment model and the marginal means over every
# unit the treatment model was fit to, censored units included, weights the
# outcome model's equations by the treatment weights times the censoring
# factor, 0 for a censored unit, and adds the score of each censoring model over
# its risk set. The censoring factor is rebuilt from the censoring models'
# coefficients wherever it is read, so the standard errors account for having
# estimated them. The tests below check that system against a stack written
# here by hand.

skip_on_cran()

# ---- data -------------------------------------------------------------------

iw_data <- local({
  withr::local_seed(20261230)
  n <- 600
  x <- stats::rnorm(n)
  z <- stats::rnorm(n)
  v <- factor(sample(c("lo", "hi"), n, replace = TRUE), levels = c("lo", "hi"))
  a <- stats::rbinom(n, 1, stats::plogis(0.2 + 0.6 * x - 0.3 * z))

  c1 <- stats::rbinom(n, 1, stats::plogis(-1.8 + 0.6 * x + 0.5 * a))
  l2 <- x + stats::rnorm(n)
  c2 <- stats::rbinom(n, 1, stats::plogis(-1.9 + 0.5 * l2 - 0.4 * a))
  c2[c1 == 1] <- NA
  l3 <- l2 + stats::rnorm(n)
  c3 <- stats::rbinom(n, 1, stats::plogis(-2 + 0.4 * l3 + 0.3 * z))
  c3[c1 == 1 | c2 %in% 1] <- NA

  yfull <- 1 +
    a +
    0.8 * x +
    0.6 * a * x +
    0.4 * (v == "hi") * a +
    stats::rnorm(n)
  # The outcome as it is observed: missing for a unit censored in the one
  # interval of `y1`, or in any of the three of `y3`.
  y1 <- ifelse(c1 == 1, NA, yfull)
  y3 <- ifelse(c1 == 1 | c2 %in% 1 | c3 %in% 1, NA, yfull)

  s <- sample(1:3, n, replace = TRUE)
  dose <- 1 + 0.5 * x + stats::rnorm(n)
  eta <- cbind(0, 0.3 + 0.6 * x, -0.2 - 0.5 * x)
  probs <- exp(eta) / rowSums(exp(eta))
  a3 <- factor(
    apply(probs, 1, function(p) sample(c("p", "q", "r"), 1, prob = p)),
    levels = c("p", "q", "r")
  )

  data.frame(x, z, v, a, c1, l2, c2, l3, c3, yfull, y1, y3, s, dose, a3)
})

iw_cens_formulas <- list(c1 ~ x + a, c2 ~ l2 + a, c3 ~ l3 + z)

# A binomial fit to the fixture, with the case weights named by a column when
# `weights` is given, so that the fit records `weights = s` as a call written
# out by hand would.
iw_glm <- function(formula, weights = NULL, data = quote(iw_data)) {
  call <- if (is.null(weights)) {
    bquote(stats::glm(.(formula), data = .(data), family = stats::binomial()))
  } else {
    bquote(stats::glm(
      .(formula),
      data = .(data),
      family = stats::binomial(),
      weights = .(as.name(weights))
    ))
  }
  eval(call)
}

iw_ps <- function(weights = NULL) {
  iw_glm(a ~ x + z, weights)
}

iw_cens <- function(k, weights = NULL) {
  lapply(iw_cens_formulas[seq_len(k)], iw_glm, weights = weights)
}

# The units at risk at the start of each interval, and those censored in any of
# the first `k`.
iw_risk_sets <- function(d = iw_data) {
  list(
    rep(TRUE, nrow(d)),
    d$c1 == 0,
    d$c1 == 0 & d$c2 %in% 0
  )
}

iw_censored <- function(k, d = iw_data) {
  risk <- iw_risk_sets(d)
  indicators <- list(d$c1, d$c2, d$c3)
  Reduce(
    `|`,
    lapply(seq_len(k), function(j) risk[[j]] & indicators[[j]] %in% 1)
  )
}

# ---- a stack written by hand ---------------------------------------------------

# The stacked estimating equations of a binary treatment with `k` censoring
# models, written from the definitions rather than from the package: the
# treatment model's score, the stabilizer's row where the weights are
# stabilized, the outcome model's weighted least-squares score with the
# censoring factor rebuilt from the censoring coefficients, the counterfactual
# means over every unit, their difference, and the score of each censoring
# model over its risk set, 0 for a unit not at risk. `s` is the sampling
# weights, and each row is multiplied by them once. `link` is the censoring
# models' link, whose binomial score is the residual times the derivative of
# the inverse link over the variance.
iw_hand_stack <- function(
  d,
  out_formula,
  k,
  estimand = "ate",
  stabilize = FALSE,
  s = rep(1, nrow(d)),
  link = "logit",
  init
) {
  censoring_family <- stats::binomial(link)
  n <- nrow(d)
  XA <- stats::model.matrix(~ x + z, d)
  z_a <- d$a
  rhs <- stats::delete.response(stats::terms(out_formula))
  XY <- stats::model.matrix(rhs, d)
  d1 <- d
  d1$a <- 1
  d0 <- d
  d0$a <- 0
  X1 <- stats::model.matrix(rhs, d1)
  X0 <- stats::model.matrix(rhs, d0)
  censored <- iw_censored(k, d)
  y <- ifelse(censored, 0, d[[all.vars(out_formula)[[1]]]])

  risk <- iw_risk_sets(d)[seq_len(k)]
  indicators <- list(d$c1, d$c2, d$c3)[seq_len(k)]
  XC <- lapply(seq_len(k), function(j) {
    rhs_c <- stats::delete.response(stats::terms(iw_cens_formulas[[j]]))
    stats::model.matrix(rhs_c, d[risk[[j]], , drop = FALSE])
  })

  p_a <- ncol(XA)
  p_y <- ncol(XY)

  psi <- function(theta) {
    b_a <- theta[seq_len(p_a)]
    pos <- p_a
    if (stabilize) {
      pi1 <- theta[[pos + 1]]
      pos <- pos + 1
    }
    b_y <- theta[pos + seq_len(p_y)]
    pos <- pos + p_y
    mu1 <- theta[[pos + 1]]
    mu0 <- theta[[pos + 2]]
    delta <- theta[[pos + 3]]
    pos <- pos + 3

    f <- rep(1, n)
    cens_rows <- vector("list", k)
    for (j in seq_len(k)) {
      g <- theta[pos + seq_len(ncol(XC[[j]]))]
      pos <- pos + ncol(XC[[j]])
      at_risk <- risk[[j]]
      eta <- as.vector(XC[[j]] %*% g)
      p <- censoring_family$linkinv(eta)
      f[at_risk] <- f[at_risk] / (1 - p)
      score <- (indicators[[j]][at_risk] - p) *
        censoring_family$mu.eta(eta) /
        censoring_family$variance(p)
      rows <- matrix(0, nrow = ncol(XC[[j]]), ncol = n)
      rows[, at_risk] <- t(XC[[j]] * (s[at_risk] * score))
      cens_rows[[j]] <- rows
    }
    f[censored] <- 0

    e <- as.vector(stats::plogis(XA %*% b_a))
    w_a <- if (identical(estimand, "att")) {
      z_a + (1 - z_a) * e / (1 - e)
    } else if (stabilize) {
      z_a * pi1 / e + (1 - z_a) * (1 - pi1) / (1 - e)
    } else {
      z_a / e + (1 - z_a) / (1 - e)
    }
    w <- s * w_a * f
    tilt <- if (identical(estimand, "att")) s * e else s

    rbind(
      t(XA * (s * (z_a - e))),
      if (stabilize) matrix(s * (z_a - pi1), nrow = 1),
      t(XY * as.vector(w * (y - XY %*% b_y))),
      tilt * (as.vector(X1 %*% b_y) - mu1),
      tilt * (as.vector(X0 %*% b_y) - mu0),
      matrix(mu1 - mu0 - delta, nrow = 1, ncol = n),
      do.call(rbind, cens_rows)
    )
  }

  deli::estimate(deli::MEstimator(stacked_equations = psi, init = init))
}

# The seed for the hand stack: the fitted coefficients, the stabilizer, the
# means of the counterfactual predictions, and the censoring coefficients.
iw_init <- function(
  ps,
  om,
  cms,
  d = iw_data,
  estimand = "ate",
  stabilize = FALSE,
  s = NULL
) {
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
    mu1 - mu0,
    unlist(lapply(cms, stats::coef))
  ))
}

# The stacked system equals the hand stack, and its roots are the user's fits:
# the treatment block solves to the treatment model's coefficients, the outcome
# block to the outcome model's, and each censoring block to its censoring
# model's. Each censoring model is reported with its block of the covariance.
iw_expect_matches_hand <- function(
  result,
  hand,
  ps,
  om,
  cms,
  stabilize = FALSE
) {
  expect_equal(
    unname(stats::coef(result$fit)),
    unname(stats::coef(hand)),
    tolerance = 1e-6
  )
  vc <- unname(stats::vcov(hand))
  expect_equal(unname(stats::vcov(result$fit)), vc, tolerance = 1e-6)

  theta <- unname(stats::coef(result$fit))
  p_a <- length(stats::coef(ps))
  p_y <- length(stats::coef(om))
  expect_equal(theta[seq_len(p_a)], unname(stats::coef(ps)), tolerance = 1e-6)
  expect_equal(
    theta[p_a + stabilize + seq_len(p_y)],
    unname(stats::coef(om)),
    tolerance = 1e-6
  )

  pos <- length(theta) - length(unlist(lapply(cms, stats::coef)))
  expect_length(result$censoring_mods, length(cms))
  for (j in seq_along(cms)) {
    idx <- pos + seq_along(stats::coef(cms[[j]]))
    pos <- max(idx)
    expect_equal(theta[idx], unname(stats::coef(cms[[j]])), tolerance = 1e-6)
    expect_equal(
      unname(stats::vcov(result$censoring_mods[[j]])),
      vc[idx, idx, drop = FALSE],
      tolerance = 1e-6
    )
  }
}

# ---- estimates and standard errors -----------------------------------------------

test_that("one interval stacks with the hand system, with effect heterogeneity", {
  d <- iw_data
  ps <- iw_ps()
  cms <- iw_cens(1)
  mods <- wt_models(ps, cms, .data = d)
  w <- wt_ate(mods)
  om <- glm(y1 ~ a * x, data = d, weights = w)
  result <- ipw(mods, om)

  hand <- iw_hand_stack(
    d,
    y1 ~ a * x,
    k = 1,
    init = iw_init(ps, om, cms)
  )
  iw_expect_matches_hand(result, hand, ps, om, cms)
  expect_identical(result$estimand, "ate, uncensored")
})

test_that("three intervals stack with the hand system, with effect heterogeneity", {
  d <- iw_data
  ps <- iw_ps()
  cms <- iw_cens(3)
  mods <- wt_models(ps, cms, .data = d)
  om <- glm(y3 ~ a * x, data = d, weights = wt_ate(mods))
  result <- ipw(mods, om)

  hand <- iw_hand_stack(d, y3 ~ a * x, k = 3, init = iw_init(ps, om, cms))
  iw_expect_matches_hand(result, hand, ps, om, cms)
})

test_that("the att is stacked with the hand system for one and three intervals", {
  d <- iw_data
  ps <- iw_ps()
  for (k in c(1, 3)) {
    cms <- iw_cens(k)
    mods <- wt_models(ps, cms, .data = d)
    out_formula <- if (k == 1) y1 ~ a * x else y3 ~ a * x
    om <- glm(out_formula, data = d, weights = wt_att(mods))
    result <- ipw(mods, om)
    expect_identical(result$estimand, "att, uncensored")

    hand <- iw_hand_stack(
      d,
      out_formula,
      k = k,
      estimand = "att",
      init = iw_init(ps, om, cms, estimand = "att")
    )
    iw_expect_matches_hand(result, hand, ps, om, cms)
  }
})

test_that("a stabilized treatment weight is stacked with its stabilizer", {
  d <- iw_data
  ps <- iw_ps()
  cms <- iw_cens(3)
  mods <- wt_models(ps, cms, .data = d)
  om <- glm(y3 ~ a * x, data = d, weights = wt_ate(mods, stabilize = TRUE))
  result <- ipw(mods, om)

  hand <- iw_hand_stack(
    d,
    y3 ~ a * x,
    k = 3,
    stabilize = TRUE,
    init = iw_init(ps, om, cms, stabilize = TRUE)
  )
  iw_expect_matches_hand(result, hand, ps, om, cms, stabilize = TRUE)
})

test_that("sampling weights enter every block once", {
  d <- iw_data
  ps <- iw_ps("s")

  # One interval, unstabilized.
  cms <- iw_cens(1, "s")
  mods <- wt_models(ps, cms, .data = d, .sampling_weights = s)
  om <- glm(y1 ~ a * x, data = d, weights = wt_ate(mods))
  result <- ipw(mods, om)
  hand <- iw_hand_stack(
    d,
    y1 ~ a * x,
    k = 1,
    s = d$s,
    init = iw_init(ps, om, cms, s = d$s)
  )
  iw_expect_matches_hand(result, hand, ps, om, cms)

  # Three intervals, stabilized, with the stabilizer weighted by `s`.
  cms <- iw_cens(3, "s")
  mods <- wt_models(ps, cms, .data = d, .sampling_weights = s)
  om <- glm(y3 ~ a * x, data = d, weights = wt_ate(mods, stabilize = TRUE))
  result <- ipw(mods, om)
  hand <- iw_hand_stack(
    d,
    y3 ~ a * x,
    k = 3,
    stabilize = TRUE,
    s = d$s,
    init = iw_init(ps, om, cms, stabilize = TRUE, s = d$s)
  )
  iw_expect_matches_hand(result, hand, ps, om, cms, stabilize = TRUE)

  # Three intervals, the att.
  om <- glm(y3 ~ a * x, data = d, weights = wt_att(mods))
  result <- ipw(mods, om)
  hand <- iw_hand_stack(
    d,
    y3 ~ a * x,
    k = 3,
    estimand = "att",
    s = d$s,
    init = iw_init(ps, om, cms, estimand = "att", s = d$s)
  )
  iw_expect_matches_hand(result, hand, ps, om, cms)
})

test_that("sampling weights proportional to the case weights give the same stack", {
  d <- iw_data
  d$s2 <- 2 * d$s
  ps <- iw_ps("s")
  cms <- iw_cens(3, "s")
  equal <- wt_models(ps, cms, .data = d, .sampling_weights = s)
  doubled <- wt_models(ps, cms, .data = d, .sampling_weights = s2)

  result <- ipw(
    doubled,
    glm(y3 ~ a * x, data = d, weights = wt_ate(doubled, stabilize = TRUE))
  )
  reference <- ipw(
    equal,
    glm(y3 ~ a * x, data = d, weights = wt_ate(equal, stabilize = TRUE))
  )
  expect_equal(result$estimates, reference$estimates, tolerance = 1e-6)
  expect_equal(
    stats::vcov(result$fit),
    stats::vcov(reference$fit),
    tolerance = 1e-6
  )
})

test_that("a unit of sampling weight zero adds nothing to the stack", {
  d <- iw_data
  censored <- iw_censored(3)
  zero <- c(which(censored)[[1]], which(!censored)[[1]])
  d$s0 <- d$s
  d$s0[zero] <- 0
  ps <- glm(a ~ x + z, data = d, family = binomial(), weights = s0)
  cms <- list(
    glm(c1 ~ x + a, data = d, family = binomial(), weights = s0),
    glm(c2 ~ l2 + a, data = d, family = binomial(), weights = s0),
    glm(c3 ~ l3 + z, data = d, family = binomial(), weights = s0)
  )
  mods <- wt_models(ps, cms, .data = d, .sampling_weights = s0)
  d$w <- wt_ate(mods)
  result <- ipw(mods, glm(y3 ~ a * x, data = d, weights = w))

  # The same record with those units left out of the data.
  kept <- d[-zero, ]
  rownames(kept) <- NULL
  ps <- glm(a ~ x + z, data = kept, family = binomial(), weights = s)
  cms <- list(
    glm(c1 ~ x + a, data = kept, family = binomial(), weights = s),
    glm(c2 ~ l2 + a, data = kept, family = binomial(), weights = s),
    glm(c3 ~ l3 + z, data = kept, family = binomial(), weights = s)
  )
  mods <- wt_models(ps, cms, .data = kept, .sampling_weights = s)
  kept$w <- wt_ate(mods)
  reference <- ipw(mods, glm(y3 ~ a * x, data = kept, weights = w))

  expect_equal(result$estimates, reference$estimates, tolerance = 1e-6)
  expect_equal(
    stats::vcov(result$fit),
    stats::vcov(reference$fit),
    tolerance = 1e-6
  )
})

test_that("probit and cloglog censoring models stack with the hand system", {
  d <- iw_data
  ps <- iw_ps()
  for (link in c("probit", "cloglog")) {
    # Fit to a tight tolerance, since the default leaves a non-canonical fit's
    # coefficients further from the root of its score than the comparison
    # below allows.
    cms <- lapply(iw_cens_formulas, function(formula) {
      eval(bquote(stats::glm(
        .(formula),
        data = iw_data,
        family = stats::binomial(.(link)),
        control = stats::glm.control(epsilon = 1e-12, maxit = 100)
      )))
    })
    mods <- wt_models(ps, cms, .data = d)
    om <- glm(y3 ~ a * x, data = d, weights = wt_ate(mods))
    result <- ipw(mods, om)

    hand <- iw_hand_stack(
      d,
      y3 ~ a * x,
      k = 3,
      link = link,
      init = iw_init(ps, om, cms)
    )
    iw_expect_matches_hand(result, hand, ps, om, cms)
  }
})

test_that("the effects within the strata of .by are read over every unit", {
  d <- iw_data
  ps <- iw_ps()
  cms <- iw_cens(3)
  mods <- wt_models(ps, cms, .data = d)
  om <- glm(y3 ~ a * v + x, data = d, weights = wt_ate(mods))
  result <- ipw(mods, om, .by = v)

  # Within a stratum, the effect is the mean over its units, censored units
  # included, of the difference of the counterfactual predictions.
  d1 <- d
  d1$a <- 1
  d0 <- d
  d0$a <- 0
  effect <- stats::predict(om, newdata = d1) - stats::predict(om, newdata = d0)
  by_rows <- result$estimates[result$estimates$group == "v = hi", ]
  expect_equal(
    by_rows$estimate[by_rows$effect == "diff"],
    mean(effect[d$v == "hi"]),
    tolerance = 1e-6
  )

  # The strata are those of the route with the censoring factor known, whose
  # point estimates are the same.
  known <- suppressWarnings(
    ipw(
      ps,
      glm(y3 ~ a * v + x, data = d, weights = wt_ate(mods)),
      .data = d,
      .by = v
    )
  )
  expect_equal(result$estimates$estimate, known$estimates$estimate)
  expect_identical(result$estimates$group, known$estimates$group)
})

# ---- agreement with WeightIt --------------------------------------------------

test_that("the estimate agrees with WeightIt's censoring weights", {
  skip_if_not_installed("WeightIt", "2.2.0")
  d <- iw_data
  ps <- iw_ps()
  cms <- iw_cens(1)
  mods <- wt_models(ps, cms, .data = d)
  om <- glm(y1 ~ a, data = d, weights = wt_ate(mods))
  result <- ipw(mods, om)

  # WeightIt fits the treatment model, then the censoring model among the
  # units at risk, and multiplies the weights. Its outcome model's sandwich
  # stacks the scores of both.
  W <- WeightIt::weightitMSM(
    list(a ~ x + z, WeightIt::.cens(c1) ~ x + a),
    data = d,
    method = "glm",
    stabilize = FALSE
  )
  expect_equal(W$weights, vec_data(wt_ate(mods)), ignore_attr = TRUE)

  fit <- WeightIt::lm_weightit(y1 ~ a, data = d, weightit = W, vcov = "asympt")
  diff <- result$estimates[result$estimates$effect == "diff", ]
  expect_equal(diff$estimate, unname(stats::coef(fit)[["a"]]), tolerance = 1e-8)
  expect_equal(
    diff$std.err,
    unname(sqrt(stats::vcov(fit)["a", "a"])),
    tolerance = 1e-6
  )
})

# ---- reductions -------------------------------------------------------------

test_that("a record with no censoring reproduces ipw() on the treatment model", {
  d <- iw_data
  ps <- iw_ps()
  mods <- wt_models(ps, .data = d)
  om <- glm(yfull ~ a * x, data = d, weights = wt_ate(mods))

  result <- ipw(mods, om)
  plain <- ipw(ps, om)
  expect_identical(result$estimand, "ate")
  expect_equal(result$estimates, plain$estimates)
  expect_equal(stats::vcov(result$fit), stats::vcov(plain$fit))
  expect_null(result$censoring_mods)
})

test_that("a record with no censoring forwards every argument", {
  d <- iw_data
  ps <- iw_ps()
  mods <- wt_models(ps, .data = d)
  om <- glm(yfull ~ a * v + x, data = d, weights = wt_ate(mods))

  result <- ipw(mods, om, .by = v, conf_level = 0.9, effects = "conditional")
  plain <- ipw(ps, om, .by = v, conf_level = 0.9, effects = "conditional")
  expect_equal(result$estimates, plain$estimates)
  expect_identical(result$effects, "conditional")
  expect_true(all(c("v = lo", "v = hi") %in% result$estimates$group))

  expect_error(
    ipw(mods, om, estimand = "att"),
    class = "propensity_ipw_estimand_error"
  )
})

test_that("a treatment model that drops rows agrees with the complete-case record", {
  d <- iw_data
  d$z[c(4, 50, 222, 301)] <- NA
  complete <- d[!is.na(d$z), ]
  rownames(complete) <- NULL

  # The censoring models of the first two intervals read no `z`, so they are
  # fit to the rows the treatment model kept with `subset =`.
  record <- function(data, ps) {
    cms <- list(
      glm(
        c1 ~ x + a,
        data = data,
        family = binomial(),
        weights = s,
        subset = !is.na(z)
      ),
      glm(
        c2 ~ l2 + a,
        data = data,
        family = binomial(),
        weights = s,
        subset = !is.na(z)
      ),
      glm(c3 ~ l3 + z, data = data, family = binomial(), weights = s)
    )
    wt_models(ps, cms, .data = data, .sampling_weights = s)
  }

  ps <- glm(a ~ x + z, data = complete, family = binomial(), weights = s)
  mods <- record(complete, ps)
  complete$w <- wt_ate(mods, stabilize = TRUE)
  reference <- ipw(mods, glm(y3 ~ a * x, data = complete, weights = w))

  omitted <- glm(a ~ x + z, data = d, family = binomial(), weights = s)
  excluded <- glm(
    a ~ x + z,
    data = d,
    family = binomial(),
    weights = s,
    na.action = na.exclude
  )
  uncensored <- !iw_censored(3, complete)
  for (ps in list(omitted, excluded)) {
    mods <- record(d, ps)
    d$w <- wt_ate(mods, stabilize = TRUE)
    result <- ipw(mods, glm(y3 ~ a * x, data = d, weights = w))

    expect_equal(result$estimates, reference$estimates, tolerance = 1e-6)
    expect_equal(
      stats::vcov(result$fit),
      stats::vcov(reference$fit),
      tolerance = 1e-6
    )

    # Each row `augment()` returns carries its own unit's propensity score.
    augmented <- augment(result)
    expect_identical(nrow(augmented), sum(uncensored))
    expect_equal(
      augmented$.propensity,
      unname(ps$fitted.values)[uncensored]
    )
    expect_equal(augmented$.propensity, augment(reference)$.propensity)
  }
})

test_that("sampling weights of 1 reproduce the record without them", {
  d <- iw_data
  ps <- iw_ps()
  cms <- iw_cens(3)
  mods <- wt_models(ps, cms, .data = d)
  ones <- wt_models(ps, cms, .data = d, .sampling_weights = rep(1, nrow(d)))

  result <- ipw(mods, glm(y3 ~ a * x, data = d, weights = wt_ate(mods)))
  weighted <- ipw(ones, glm(y3 ~ a * x, data = d, weights = wt_ate(ones)))
  expect_equal(weighted$estimates, result$estimates)
  expect_equal(stats::vcov(weighted$fit), stats::vcov(result$fit))
})

test_that("case weights the same for every row reproduce the record without them", {
  d <- iw_data
  d$two <- 2
  ps <- glm(a ~ x + z, data = d, family = binomial(), weights = two)
  cms <- list(
    glm(c1 ~ x + a, data = d, family = binomial(), weights = two),
    glm(c2 ~ l2 + a, data = d, family = binomial()),
    glm(c3 ~ l3 + z, data = d, family = binomial(), weights = two)
  )
  constant <- wt_models(ps, cms, .data = d)
  plain <- wt_models(iw_ps(), iw_cens(3), .data = d)

  result <- ipw(
    constant,
    glm(y3 ~ a * x, data = d, weights = wt_ate(constant))
  )
  reference <- ipw(plain, glm(y3 ~ a * x, data = d, weights = wt_ate(plain)))
  # The weighted fits converge to the unweighted coefficients only to the
  # tolerance of their iterations.
  expect_equal(result$estimates, reference$estimates, tolerance = 1e-6)
  expect_equal(
    stats::vcov(result$fit),
    stats::vcov(reference$fit),
    tolerance = 1e-6
  )
})

test_that("censored rows dropped, kept at weight 0, or left out by subset agree", {
  d <- iw_data
  ps <- iw_ps()
  cms <- iw_cens(3)
  mods <- wt_models(ps, cms, .data = d)
  w <- wt_ate(mods)
  d$w <- w
  uncensored <- !iw_censored(3)

  dropped <- ipw(mods, glm(y3 ~ a * x, data = d, weights = w))
  zero <- ipw(mods, glm(yfull ~ a * x, data = d, weights = w))
  subset <- ipw(
    mods,
    glm(yfull ~ a * x, data = d, weights = w, subset = uncensored)
  )

  expect_equal(zero$estimates, dropped$estimates)
  expect_equal(stats::vcov(zero$fit), stats::vcov(dropped$fit))
  expect_equal(subset$estimates, dropped$estimates)
  expect_equal(stats::vcov(subset$fit), stats::vcov(dropped$fit))

  # The same three fits when the treatment model dropped rows, from a data
  # frame and from a tibble, which numbers its rows afresh when rows are taken
  # out of it.
  fits <- function(data) {
    ps <- glm(a ~ x + z, data = data, family = binomial())
    cms <- list(
      glm(c1 ~ x + a, data = data, family = binomial(), subset = !is.na(z)),
      glm(c2 ~ l2 + a, data = data, family = binomial(), subset = !is.na(z)),
      glm(c3 ~ l3 + z, data = data, family = binomial())
    )
    mods <- wt_models(ps, cms, .data = data)
    data$w <- wt_ate(mods)
    kept <- !iw_censored(3, data) & !is.na(data$z)
    list(
      dropped = ipw(mods, glm(y3 ~ a * x, data = data, weights = w)),
      zero = ipw(mods, glm(yfull ~ a * x, data = data, weights = w)),
      subset = ipw(
        mods,
        glm(yfull ~ a * x, data = data, weights = w, subset = kept)
      )
    )
  }

  d <- iw_data
  d$z[c(4, 50, 222)] <- NA
  reference <- fits(d)$dropped
  for (data in list(d, tibble::as_tibble(d))) {
    for (result in fits(data)) {
      expect_equal(result$estimates, reference$estimates)
      expect_equal(stats::vcov(result$fit), stats::vcov(reference$fit))
    }
  }
})

test_that("the stacked and the known censoring factor share an estimate and not an SE", {
  d <- iw_data
  ps <- iw_ps()
  cm <- iw_cens(1)[[1]]
  mods <- wt_models(ps, cm, .data = d)
  # An outcome model that does not adjust for the covariates censoring depends
  # on, so that estimating the censoring model moves the standard errors.
  stacked <- ipw(mods, glm(y1 ~ a, data = d, weights = wt_ate(mods)))

  w <- wt_ate(ps) * wt_cens(cm)
  known <- NULL
  expect_warning(
    known <- ipw(ps, glm(y1 ~ a, data = d, weights = w), .data = d),
    class = "propensity_ipw_censoring_known_warning"
  )

  expect_equal(stacked$estimates$estimate, known$estimates$estimate)
  ratio <- stacked$estimates$std.err / known$estimates$std.err
  expect_true(all(abs(ratio - 1) > 1e-3))
})

test_that("an aliased censoring coefficient is left out of the stack", {
  d <- iw_data
  d$x2 <- 2 * d$x
  ps <- iw_ps()
  cm <- glm(c1 ~ x + x2 + a, data = d, family = binomial())
  expect_true(anyNA(stats::coef(cm)))
  mods <- wt_models(ps, cm, .data = d)
  result <- ipw(mods, glm(y1 ~ a * x, data = d, weights = wt_ate(mods)))

  reference_cm <- glm(c1 ~ x + a, data = d, family = binomial())
  reference_mods <- wt_models(ps, reference_cm, .data = d)
  reference <- ipw(
    reference_mods,
    glm(y1 ~ a * x, data = d, weights = wt_ate(reference_mods))
  )
  expect_equal(result$estimates, reference$estimates)
  expect_equal(
    unname(stats::vcov(result$censoring_mods[[1]])),
    unname(stats::vcov(reference$censoring_mods[[1]]))
  )
})

# ---- the result -------------------------------------------------------------

test_that("the result reports the censoring models, the label, and the counts", {
  d <- iw_data
  ps <- iw_ps()
  cms <- iw_cens(3)
  names(cms) <- c("baseline", "month 6", "month 12")
  mods <- wt_models(ps, cms, .data = d)
  om <- glm(y3 ~ a * x, data = d, weights = wt_ate(mods))
  result <- expect_no_warning(ipw(mods, om))

  expect_identical(estimand(result), "ate, uncensored")
  expect_named(result$censoring_mods, c("baseline", "month 6", "month 12"))
  for (j in seq_along(cms)) {
    wrapped <- result$censoring_mods[[j]]
    expect_s3_class(wrapped, "ipw_model")
    expect_equal(stats::coef(wrapped), stats::coef(cms[[j]]))
    expect_identical(
      dimnames(stats::vcov(wrapped)),
      list(names(stats::coef(cms[[j]])), names(stats::coef(cms[[j]])))
    )
  }
  expect_s3_class(result$wt_mod, "ipw_model")
  expect_s3_class(result$outcome_mod, "ipw_model")

  censored <- iw_censored(3)
  glanced <- glance(result)
  expect_named(
    glanced,
    c("estimand", "nobs", "df.residual", "n_units", "n_censored")
  )
  expect_identical(glanced$nobs, sum(!censored))
  expect_identical(glanced$n_units, nrow(d))
  expect_identical(glanced$n_censored, sum(censored))
  expect_identical(
    glanced$df.residual,
    nrow(d) - length(stats::coef(result$fit))
  )

  augmented <- augment(result)
  expect_identical(nrow(augmented), sum(!censored))
  expect_equal(augmented$.propensity, unname(stats::fitted(ps)[!censored]))
  expect_equal(augmented$.fitted, unname(stats::fitted(om)))
})

test_that("augment() reads an outcome model fit under na.exclude", {
  d <- iw_data
  mods <- wt_models(iw_ps(), iw_cens(3), .data = d)
  d$w <- wt_ate(mods)
  omitted <- ipw(mods, glm(y3 ~ a * x, data = d, weights = w))
  excluded <- ipw(
    mods,
    glm(y3 ~ a * x, data = d, weights = w, na.action = na.exclude)
  )

  expect_equal(excluded$estimates, omitted$estimates)
  augmented <- augment(excluded)
  expect_identical(nrow(augmented), sum(!iw_censored(3)))
  expect_equal(augmented, augment(omitted))
})

# A treatment model fit with `model = FALSE` keeps no frame, so `model.frame()`
# reads its data again. A change to the data after the fit must not move the
# propensity scores `augment()` reports onto other units.
iw_augment_after_change <- function(d, na_action, change) {
  ps <- glm(
    a ~ x + z,
    data = d,
    family = binomial(),
    model = FALSE,
    na.action = na_action
  )
  cm <- glm(
    c1 ~ x + a + z,
    data = d,
    family = binomial(),
    na.action = na_action
  )
  mods <- wt_models(ps, cm, .data = d)
  d$w <- wt_ate(mods)
  om <- glm(y1 ~ a, data = d, weights = w)
  res <- ipw(mods, om)

  # The propensity score of each unit the outcome model was fit to.
  expected <- unname(stats::fitted(ps)[rownames(stats::model.frame(om))])
  expect_false(anyNA(expected))
  expect_equal(augment(res)$.propensity, expected)

  d <- change(d)
  augmented <- augment(res)
  expect_identical(nrow(augmented), length(expected))
  expect_equal(augmented$.propensity, expected)
}

test_that("augment() reads a frameless treatment model under na.exclude after the data changes", {
  d <- iw_data
  d$z[c(3, 50, 77)] <- NA

  # The rows the treatment model omitted are dropped from the data.
  iw_augment_after_change(d, na.exclude, function(d) d[-c(3, 50, 77), ])
  # The values the treatment model was missing are filled in.
  iw_augment_after_change(d, na.exclude, function(d) {
    d$z[c(3, 50, 77)] <- 0
    d
  })
})

test_that("augment() reads a frameless treatment model after rows are added to the data", {
  iw_augment_after_change(iw_data, na.omit, function(d) rbind(d, d[1:5, ]))
  d <- iw_data
  d$z[c(3, 50, 77)] <- NA
  iw_augment_after_change(d, na.exclude, function(d) rbind(d, d[1:5, ]))
})

test_that("an estimand argument names the treatment estimand or the label", {
  d <- iw_data
  ps <- iw_ps()
  mods <- wt_models(ps, iw_cens(1), .data = d)
  om <- glm(y1 ~ a, data = d, weights = wt_ate(mods))

  bare <- ipw(mods, om, estimand = "ate")
  label <- ipw(mods, om, estimand = "ate, uncensored")
  expect_equal(bare$estimates, label$estimates)
  expect_error(
    ipw(mods, om, estimand = "att"),
    class = "propensity_ipw_estimand_error"
  )
})

test_that("plain numeric weights are read with the estimand argument", {
  d <- iw_data
  mods <- wt_models(iw_ps(), iw_cens(1), .data = d)
  d$w <- wt_ate(mods)
  d$w_numeric <- vec_data(d$w)
  reference <- ipw(mods, glm(y1 ~ a, data = d, weights = w))
  om <- glm(y1 ~ a, data = d, weights = w_numeric)

  bare <- ipw(mods, om, estimand = "ate")
  expect_identical(bare$estimand, "ate, uncensored")
  expect_equal(bare$estimates, reference$estimates)
  expect_equal(stats::vcov(bare$fit), stats::vcov(reference$fit))
  label <- ipw(mods, om, estimand = "ate, uncensored")
  expect_equal(label$estimates, reference$estimates)

  # Plain weights record no estimand, so one has to be named.
  expect_error(ipw(mods, om), class = "propensity_ipw_estimand_error")
  expect_propensity_error(ipw(mods, om))
  expect_error(
    ipw(mods, om, estimand = "uncensored"),
    class = "propensity_ipw_estimand_error"
  )
  expect_propensity_error(ipw(mods, om, estimand = "uncensored"))

  # An estimand the package does not know is refused, alone or in a label.
  expect_error(
    ipw(mods, om, estimand = "foo"),
    class = "propensity_ipw_estimand_error"
  )
  expect_error(
    ipw(mods, om, estimand = "foo, uncensored"),
    class = "propensity_ipw_estimand_error"
  )
})

test_that("plain numeric weights for the att give the result of their psw", {
  d <- iw_data
  mods <- wt_models(iw_ps(), iw_cens(3), .data = d)
  d$w <- wt_att(mods)
  d$w_numeric <- vec_data(d$w)
  reference <- ipw(mods, glm(y3 ~ a * x, data = d, weights = w))
  om <- glm(y3 ~ a * x, data = d, weights = w_numeric)

  result <- ipw(mods, om, estimand = "att")
  expect_identical(result$estimand, "att, uncensored")
  expect_identical(result$estimand, reference$estimand)
  expect_equal(result$estimates, reference$estimates)
  expect_equal(stats::vcov(result$fit), stats::vcov(reference$fit))

  # The att weights read as some other estimand's are not the weights the
  # record builds for it.
  expect_error(
    ipw(mods, om, estimand = "ate"),
    class = "propensity_ipw_weights_mismatch_error"
  )
})

test_that("conf_level and effects reach the stacked result", {
  d <- iw_data
  mods <- wt_models(iw_ps(), iw_cens(1), .data = d)
  om <- glm(y1 ~ a, data = d, weights = wt_ate(mods))

  default <- ipw(mods, om)
  result <- ipw(mods, om, conf_level = 0.9, effects = "conditional")
  expect_identical(result$effects, "conditional")
  expect_equal(result$estimates$estimate, default$estimates$estimate)
  expect_equal(result$estimates$std.err, default$estimates$std.err)

  diff <- result$estimates[result$estimates$effect == "diff", ]
  expect_equal(
    diff$ci.upper - diff$ci.lower,
    2 * stats::qnorm(0.95) * diff$std.err
  )
})

test_that("ps_link is deprecated on a wt_models() record", {
  d <- iw_data
  mods <- wt_models(iw_ps(), iw_cens(1), .data = d)
  om <- glm(y1 ~ a, data = d, weights = wt_ate(mods))

  result <- NULL
  with_always_deprecated(
    expect_warning(
      result <- ipw(mods, om, ps_link = "logit"),
      class = "lifecycle_warning_deprecated"
    )
  )
  expect_equal(result$estimates, ipw(mods, om)$estimates)
})

# ---- refusals ---------------------------------------------------------------

test_that("the linearization and the robust diagnostic are refused", {
  d <- iw_data
  mods <- wt_models(iw_ps(), iw_cens(1), .data = d)
  om <- glm(y1 ~ a, data = d, weights = wt_ate(mods))

  expect_error(
    ipw(mods, om, se_method = "linearization"),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_propensity_error(ipw(mods, om, se_method = "linearization"))
  expect_propensity_error(ipw(mods, om, se_method = "robust"))
})

test_that("a mixed treatment or censoring model is refused", {
  skip_if_not_installed("lme4")
  withr::local_seed(41)
  n <- 300
  g <- factor(sample(seq_len(15), n, replace = TRUE))
  u <- stats::rnorm(15, sd = 0.6)[g]
  x <- stats::rnorm(n)
  a <- stats::rbinom(n, 1, stats::plogis(0.2 + 0.6 * x + u))
  c1 <- stats::rbinom(n, 1, stats::plogis(-1.5 + 0.4 * x + u))
  y_full <- 1 + a + x + stats::rnorm(n)
  y <- ifelse(c1 == 1, NA, y_full)
  d <- data.frame(g, x, a, c1, y, y_full)

  mixed_ps <- lme4::glmer(a ~ x + (1 | g), data = d, family = binomial())
  mixed_cm <- lme4::glmer(c1 ~ x + (1 | g), data = d, family = binomial())
  ps <- glm(a ~ x, data = d, family = binomial())
  cm <- glm(c1 ~ x, data = d, family = binomial())

  mods <- wt_models(mixed_ps, cm, .data = d)
  om <- glm(y ~ a, data = d, weights = wt_ate(mods))
  expect_error(
    ipw(mods, om),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_propensity_error(ipw(mods, om))

  mods <- wt_models(ps, mixed_cm, .data = d)
  om <- glm(y ~ a, data = d, weights = wt_ate(mods))
  expect_propensity_error(ipw(mods, om))

  # With no censoring models, only the treatment model is named.
  mods <- wt_models(mixed_ps, .data = d)
  om <- glm(y_full ~ a, data = d, weights = wt_ate(mods))
  expect_error(
    ipw(mods, om),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_propensity_error(ipw(mods, om))
})

test_that("a categorical or continuous treatment is refused for now", {
  skip_if_not_installed("nnet")
  d <- iw_data
  cms <- iw_cens(1)

  categorical <- wt_models(
    nnet::multinom(a3 ~ x, data = d, trace = FALSE),
    cms,
    .data = d
  )
  om <- glm(y1 ~ a3, data = d, weights = wt_ate(categorical))
  expect_error(
    ipw(categorical, om),
    class = "propensity_ipw_censoring_exposure_error"
  )
  expect_propensity_error(ipw(categorical, om))

  continuous <- wt_models(lm(dose ~ x, data = d), cms, .data = d)
  om <- glm(y1 ~ dose, data = d, weights = wt_ate(continuous))
  expect_propensity_error(ipw(continuous, om))
})

test_that("a .data other than the record's is refused", {
  d <- iw_data
  mods <- wt_models(iw_ps(), iw_cens(1), .data = d)
  om <- glm(y1 ~ a, data = d, weights = wt_ate(mods))

  expect_no_error(ipw(mods, om, .data = d))
  expect_error(
    ipw(mods, om, .data = d[-1, ]),
    class = "propensity_ipw_data_error"
  )
  expect_propensity_error(ipw(mods, om, .data = d[-1, ]))
})

test_that("weights from another record are refused", {
  d <- iw_data
  ps <- iw_ps()
  mods <- wt_models(ps, iw_cens(1), .data = d)
  other <- wt_models(
    ps,
    glm(c1 ~ x, data = d, family = binomial()),
    .data = d
  )
  om <- glm(y1 ~ a, data = d, weights = wt_ate(other))

  expect_error(ipw(mods, om), class = "propensity_ipw_weights_mismatch_error")
  expect_propensity_error(ipw(mods, om))
})

test_that("a censoring probability of 1 for an uncensored unit is refused", {
  d <- iw_data
  ps <- iw_ps()
  cm <- iw_cens(1)[[1]]

  # A censoring model whose linear predictor puts a few uncensored units past
  # the point where the inverse link rounds to exactly 1.
  cm$coefficients[["x"]] <- 20
  cm$linear.predictors <- as.vector(stats::model.matrix(cm) %*% cm$coefficients)
  cm$fitted.values <- cm$family$linkinv(cm$linear.predictors)
  saturated <- stats::plogis(cm$linear.predictors) == 1 & d$c1 == 0
  expect_gt(sum(saturated), 0)

  mods <- wt_models(ps, cm, .data = d)
  om <- glm(y1 ~ a, data = d, weights = wt_ate(mods))
  expect_error(
    ipw(mods, om),
    class = "propensity_ipw_censoring_separation_error"
  )
  expect_propensity_error(ipw(mods, om))
})

test_that("a censoring model with an offset is refused, naming the offset", {
  d <- iw_data
  d$o <- 0.3 * d$z
  ps <- iw_ps()
  in_formula <- glm(c1 ~ x + a + offset(o), data = d, family = binomial())
  as_argument <- glm(c1 ~ x + a, offset = o, data = d, family = binomial())

  for (cm in list(in_formula, as_argument)) {
    mods <- wt_models(ps, cm, .data = d)
    om <- glm(y1 ~ a, data = d, weights = wt_ate(mods))
    expect_error(ipw(mods, om), class = "propensity_ipw_offset_error")
  }
  expect_propensity_error(ipw(mods, om))

  # Two censoring models fit with an offset are named together.
  second <- glm(c2 ~ l2 + a, offset = o, data = d, family = binomial())
  mods <- wt_models(
    ps,
    list(first = in_formula, second = second),
    .data = d
  )
  om <- glm(y1 ~ a, data = d, weights = wt_ate(mods))
  expect_error(
    ipw(mods, om),
    regexp = "models for intervals",
    class = "propensity_ipw_offset_error"
  )
  expect_propensity_error(ipw(mods, om))
})

test_that("an outcome model reading a column the record's data lacks is refused", {
  d <- iw_data
  ps <- iw_ps()
  other <- d
  other$q <- seq_len(nrow(d)) %% 3

  mods <- wt_models(ps, iw_cens(1), .data = d)
  other$w <- wt_ate(mods)
  om <- glm(y1 ~ a + q, data = other, weights = w)
  expect_error(
    ipw(mods, om),
    regexp = "wt_models",
    class = "propensity_columns_exist_error"
  )
  expect_propensity_error(ipw(mods, om))

  # The outcome itself is a column the record's data must hold.
  other$yq <- other$y1 + 1
  om <- glm(yq ~ a, data = other, weights = w)
  expect_error(
    ipw(mods, om),
    regexp = "yq",
    class = "propensity_columns_exist_error"
  )
  expect_propensity_error(ipw(mods, om))

  # The same on a record with no censoring models.
  mods <- wt_models(ps, .data = d)
  other$w <- wt_ate(mods)
  om <- glm(yfull ~ a + q, data = other, weights = w)
  expect_error(
    ipw(mods, om),
    regexp = "wt_models",
    class = "propensity_columns_exist_error"
  )
  expect_propensity_error(ipw(mods, om))
})

test_that("a model fit with case weights that vary is refused without sampling weights", {
  d <- iw_data
  cms <- iw_cens(3)
  cms[[2]] <- iw_glm(c2 ~ l2 + a, "s")
  mods <- wt_models(iw_ps(), cms, .data = d)
  om <- glm(y3 ~ a * x, data = d, weights = wt_ate(mods))
  expect_error(
    ipw(mods, om),
    class = "propensity_sampling_weights_model_error"
  )
  expect_error(ipw(mods, om), class = "propensity_sampling_weights_error")
  expect_error(ipw(mods, om), class = "propensity_wt_models_error")
  expect_propensity_error(ipw(mods, om))

  # Every such model is named.
  mods <- wt_models(iw_ps("s"), cms, .data = d)
  om <- glm(y3 ~ a * x, data = d, weights = wt_ate(mods))
  expect_propensity_error(ipw(mods, om))

  # The same on a record with no censoring models.
  mods <- wt_models(iw_ps("s"), .data = d)
  om <- glm(yfull ~ a * x, data = d, weights = wt_ate(mods))
  expect_error(
    ipw(mods, om),
    class = "propensity_sampling_weights_model_error"
  )
  expect_propensity_error(ipw(mods, om))
})
