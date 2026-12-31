skip_on_cran()

# The delete-one-cluster variance of a continuous exposure
#
# For a single continuous exposure `ipw()` reports the delete-one-cluster
# (jackknife) variance of the stacked system: one Newton step from the
# estimate to the estimate without each cluster, `d_j = (A - A_j)^-1 psi_j`,
# and `V = (G - 1) / G sum_j d_j d_j'`, with each unit its own cluster when
# there are no clusters. A cluster, or a unit, that alone identifies a
# coefficient leaves `A - A_j` singular; that coefficient has no delete-one
# estimate, its standard error is missing, and the others are computed with
# a generalized inverse. These tests compare every variance with one computed
# from the models and the data alone (see `helper-jackknife.R`).

# ---- fits ---------------------------------------------------------------------

# `ipw()` on the models of `fit_jk_models()`, clustered on `g` unless
# `clustered` is false.
jk_ipw <- function(fits, clustered = TRUE, ...) {
  if (clustered) {
    ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g, ...)
  } else {
    ipw(fits$ps, fits$out, .data = fits$dat, ...)
  }
}

# The same with the solve in balanced coordinates refused, so that the system
# is solved directly, as it is when the balanced matrix cannot be inverted.
jk_ipw_direct <- function(fits, clustered = TRUE, ...) {
  with_mocked_bindings(
    jk_ipw(fits, clustered, ...),
    ipw_solve_balanced = function(...) NULL
  )
}

# Runs `code` and records the arguments of every call to
# `ipw_jackknife_variance()` it makes, in order, beside the value of the call.
jk_capture <- function(code) {
  real <- ipw_jackknife_variance
  seen <- new.env(parent = emptyenv())
  seen$calls <- list()
  seen$values <- list()
  result <- with_mocked_bindings(
    code,
    ipw_jackknife_variance = function(...) {
      value <- real(...)
      seen$calls[[length(seen$calls) + 1L]] <- list(...)
      seen$values[[length(seen$values) + 1L]] <- value
      value
    }
  )
  list(result = result, calls = seen$calls, values = seen$values)
}

# The smallest eigenvalue modulus of `B_j` for every cluster at the step a
# captured fit settled on, computed for every cluster rather than only for
# those the Frobenius bound does not clear.
jk_moduli <- function(captured) {
  args <- captured$calls[[length(captured$calls)]]
  args$shortcut <- FALSE
  do.call(ipw_jackknife_variance, args)$modulus
}

# The position of each outcome coefficient in the stacked parameters of a
# result fit by M-estimation.
jk_outcome_positions <- function(result, fits) {
  q <- length(result$fit@theta)
  k <- length(stats::coef(fits$out))
  q - k + seq_len(k)
}

# ---- the variance (test 53) ---------------------------------------------------

test_that("a continuous exposure reports the delete-one-cluster variance", {
  for (outcome in c("linear", "logistic")) {
    dat <- sim_jk_dose("near", outcome)
    fits <- fit_jk_models(dat, out_formula = y ~ a + x, outcome = outcome)

    for (clustered in c(TRUE, FALSE)) {
      label <- paste(outcome, if (clustered) "clustered" else "unclustered")
      result <- jk_ipw(fits, clustered)
      hand <- jk_hand_stack(
        fits,
        cluster = if (clustered) dat$g,
        outcome = outcome
      )
      reference <- hand_jackknife(hand$contributions, hand$theta)

      expect_equal(
        unname(result$fit@theta),
        hand$theta,
        tolerance = 1e-8,
        label = label
      )
      expect_equal(
        unname(sqrt(diag(result$fit@variance))),
        reference$se,
        tolerance = 1e-6,
        label = label
      )
      a <- which(hand$names == "a")
      expect_equal(
        result$estimates$std.err,
        reference$se[[a]],
        tolerance = 1e-6,
        label = label
      )
      if (clustered) {
        expect_identical(df.residual(result), 19L)
        expect_s3_class(result, "ipw_clustered")
      } else {
        expect_false(inherits(result, "ipw_clustered"))
      }
    }
  }
})

test_that("the delete-one variance of a fixed effect per cluster holds the dummies fixed", {
  dat <- sim_jk_dose("near", n_clusters = 8)
  fits <- fit_jk_models(dat, ps_formula = a ~ x + factor(g), y ~ a + x)

  seen <- jk_conditions(jk_ipw(fits))
  result <- seen$value
  expect_identical(seen$classes, "propensity_ipw_jackknife_singular_message")

  # Each cluster's dummy is estimated from that cluster alone, and without the
  # first cluster the intercept and every dummy move together.
  hand <- jk_hand_stack(fits, cluster = dat$g)
  q <- length(hand$theta)
  intercept <- which(hand$names == "(Intercept)")[[1]]
  dummies <- grep("^factor\\(g\\)", hand$names)
  null <- function(j) {
    if (j == 1L) {
      direction <- numeric(q)
      direction[intercept] <- 1
      direction[dummies] <- -1
      return(matrix(direction))
    }
    hand_basis(q, dummies[[j - 1L]])
  }
  reference <- hand_jackknife(hand$contributions, hand$theta, null)
  free <- setdiff(seq_len(q), c(intercept, dummies))

  expect_equal(
    unname(sqrt(diag(result$fit@variance)))[free],
    reference$se[free],
    tolerance = 1e-6
  )
  expect_equal(
    result$estimates$std.err,
    reference$se[[which(hand$names == "a")]],
    tolerance = 1e-6
  )
  expect_setequal(
    jk_missing(stats::vcov(result$wt_mod)),
    c("(Intercept)", paste0("factor(g)", 2:8))
  )
  expect_identical(df.residual(result), 7L)

  withr::local_options(propensity.quiet = FALSE)
  expect_snapshot(invisible(jk_ipw(fits)))
})

test_that("a random-intercept dose model reports the delete-one-cluster variance", {
  skip_if_not_installed("mgcv")
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(dose ~ x + s(g, bs = "re"), data = dat, method = "REML")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  result <- re_ipw(ps_mod, outcome_mod)
  hand <- re_hand_dose_fit(ps_mod, outcome_mod, dat, "REML")
  reference <- hand_jackknife(hand$contributions, hand$theta)

  expect_equal(
    result$estimates$std.err[[1]],
    reference$se[[length(reference$se)]],
    tolerance = 1e-6
  )
  expect_identical(df.residual(result), 19L)
})

test_that("the one-step variance is close to refitting without each cluster", {
  dat <- sim_jk_dose("near")
  fits <- fit_jk_models(dat, out_formula = y ~ a + x)
  result <- jk_ipw(fits)

  refit <- brute_jackknife(dat, dat$g, function(d, j) {
    again <- fit_jk_models(d, out_formula = y ~ a + x)
    unname(stats::coef(again$out)[["a"]])
  })

  # One Newton step and a full solve differ by the curvature of the weights
  # in the dose model's parameters.
  expect_equal(result$estimates$std.err, refit$se, tolerance = 0.05)
})

test_that("the delete-one variance of a mean is the squared standard error of the mean", {
  x <- c(2.1, -0.4, 3.3, 0.8, 1.7, -1.2, 0.5)
  G <- length(x)
  theta <- mean(x)

  # The estimating equation of a mean, `x_j - theta`, has derivative -1 in
  # every cluster.
  out <- ipw_jackknife_variance(
    array(-1, c(G, 1, 1)),
    matrix(x - theta, nrow = 1),
    theta = theta
  )
  expect_equal(
    drop(out$variance),
    stats::var(x) / G,
    tolerance = 1e-12
  )
  expect_false(any(out$flagged))
})

# ---- binary exposures keep CR1 (test 54) -------------------------------------

test_that("a binary exposure keeps the CR1 standard errors", {
  dat <- sim_jk_dose("nuisance")
  dat$z <- as.numeric(dat$a > 0)
  ps <- glm(z ~ x, data = dat, family = binomial())
  dat$w <- wt_ate(ps)
  out <- lm(y ~ z, data = dat, weights = w)

  # Recorded before the delete-one variance was added.
  pinned <- list(
    mestimation = c(0.213705173727, 0.190731828293, 0.256749079512),
    robust = c(0.209052420827, 0.192461530436, 0.261424474005)
  )
  for (method in names(pinned)) {
    result <- ipw(ps, out, .data = dat, .cluster = g, se_method = method)
    expect_equal(
      result$estimates$std.err,
      pinned[[method]],
      tolerance = 1e-8,
      label = method
    )
    expect_identical(df.residual(result), 19L)
  }
})

# ---- the robust form (test 55) -------------------------------------------------

test_that("robust standard errors for a dose are the delete-one form of the outcome model", {
  for (outcome in c("linear", "logistic")) {
    dat <- sim_jk_dose("near", outcome)
    fits <- fit_jk_models(dat, out_formula = y ~ a + x, outcome = outcome)

    clustered <- jk_ipw(fits, se_method = "robust")
    V <- hand_robust_jackknife(fits$out, dat$g)
    expect_equal(
      clustered$estimates$std.err,
      sqrt(V[["a", "a"]]),
      tolerance = 1e-8,
      label = outcome
    )
    expect_identical(df.residual(clustered), 19L)
    expect_identical(clustered$se_method, "robust")

    unclustered <- jk_ipw(fits, clustered = FALSE, se_method = "robust")
    V <- hand_robust_jackknife(fits$out)
    expect_equal(
      unclustered$estimates$std.err,
      sqrt(V[["a", "a"]]),
      tolerance = 1e-8,
      label = outcome
    )
  }
})

test_that("robust standard errors for a dose are exact delete-one refits with the weights held", {
  dat <- sim_jk_dose("near")
  fits <- fit_jk_models(dat, out_formula = y ~ a + x)

  # With the weights held, the outcome model's equations are linear in its
  # coefficients, so one Newton step is the refit.
  refit <- brute_jackknife(fits$dat, dat$g, function(d, j) {
    unname(stats::coef(stats::lm(y ~ a + x, data = d, weights = w))[["a"]])
  })
  result <- jk_ipw(fits, se_method = "robust")
  expect_equal(result$estimates$std.err, refit$se, tolerance = 1e-8)
})

test_that("unclustered robust standard errors for a dose are (n - 1) / n times HC3", {
  skip_if_not_installed("sandwich")
  dat <- sim_jk_dose("near")
  n <- nrow(dat)
  fits <- fit_jk_models(dat, out_formula = y ~ a + x)
  result <- jk_ipw(fits, clustered = FALSE, se_method = "robust")
  hc3 <- sandwich::vcovHC(fits$out, type = "HC3")
  expect_equal(
    result$estimates$std.err,
    sqrt((n - 1) / n * hc3[["a", "a"]]),
    tolerance = 1e-8
  )
})

test_that("robust standard errors for a dose refuse a curve and a random intercept", {
  dat <- sim_jk_dose("near")
  fits <- fit_jk_models(dat, out_formula = y ~ a + I(a^2) + x)
  expect_error(
    jk_ipw(fits, se_method = "robust"),
    class = "propensity_method_error"
  )
  expect_propensity_error(jk_ipw(fits, se_method = "robust"))

  fits <- fit_jk_models(dat, out_formula = y ~ a + x)
  expect_error(
    jk_ipw(fits, se_method = "linearization"),
    class = "propensity_method_error"
  )

  skip_if_not_installed("mgcv")
  re_dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(
    dose ~ x + s(g, bs = "re"),
    data = re_dat,
    method = "REML"
  )
  outcome_mod <- re_outcome_model(ps_mod, re_dat)
  expect_error(
    re_ipw(ps_mod, outcome_mod, se_method = "robust"),
    class = "propensity_method_error"
  )
  expect_propensity_error(re_ipw(ps_mod, outcome_mod, se_method = "robust"))
})

# ---- the per-cluster derivatives (test 56) ------------------------------------

test_that("the per-cluster derivatives sum to the summed derivative", {
  dat <- sim_jk_dose("near")
  fits <- fit_jk_models(dat, out_formula = y ~ a + x)
  hand <- jk_hand_stack(fits, cluster = dat$g)
  psi <- function(theta) t(hand$contributions(theta))
  step <- 1e-6 * pmax(abs(hand$theta), 1)

  per_cluster <- ipw_cluster_jacobians(psi, hand$theta, step)
  expect_identical(dim(per_cluster), c(20L, 8L, 8L))
  summed <- ipw_summed_jacobian(
    function(theta) rowSums(psi(theta)),
    hand$theta,
    step
  )
  expect_equal(
    apply(per_cluster, c(2, 3), sum),
    summed,
    tolerance = 1e-10
  )

  # A block of clusters is the same clusters' slices of the whole array.
  block <- ipw_cluster_jacobians(psi, hand$theta, step, clusters = 5:9)
  expect_equal(block, per_cluster[5:9, , , drop = FALSE], ignore_attr = TRUE)
})

test_that("the derivatives are taken block by block above the memory limit", {
  dat <- sim_jk_dose("nuisance")
  fits <- fit_jk_models(dat)
  whole <- jk_ipw(fits)

  # Six clusters' derivatives of nine parameters each fit in the lowered
  # limit, so the twenty clusters are taken in four blocks.
  blocked <- with_mocked_bindings(
    jk_conditions(jk_ipw(fits)),
    ipw_jackknife_limit = function() 500
  )
  expect_true(
    "propensity_ipw_jackknife_blocks_message" %in% blocked$classes
  )
  expect_equal(
    blocked$value$fit@variance,
    whole$fit@variance,
    tolerance = 1e-10
  )

  withr::local_options(propensity.quiet = FALSE)
  expect_snapshot(
    with_mocked_bindings(
      invisible(jk_ipw(fits, effects = "conditional")),
      ipw_jackknife_limit = function() 500
    )
  )
})

test_that("the robust form takes its derivatives block by block above the memory limit", {
  dat <- sim_jk_dose("nuisance")
  fits <- fit_jk_models(dat)
  whole <- jk_ipw(fits, se_method = "robust")

  # Six clusters' derivatives of the four outcome coefficients fit in the
  # lowered limit, so the twenty clusters are taken in four blocks.
  blocked <- with_mocked_bindings(
    jk_conditions(jk_ipw(fits, se_method = "robust")),
    ipw_jackknife_limit = function() 100
  )
  expect_true(
    "propensity_ipw_jackknife_blocks_message" %in% blocked$classes
  )
  expect_equal(
    blocked$value$estimates$std.err,
    whole$estimates$std.err,
    tolerance = 1e-12
  )

  withr::local_options(propensity.quiet = FALSE)
  expect_snapshot(
    with_mocked_bindings(
      invisible(jk_ipw(fits, clustered = FALSE, se_method = "robust")),
      ipw_jackknife_limit = function() 100
    )
  )
})

# ---- the ladder (test 57) ------------------------------------------------------

test_that("the ladder compares delete-one standard errors and reports the longer step", {
  withr::local_seed(5)
  n <- 600
  d <- data.frame(x = rnorm(n), v = rbinom(n, 1, 0.5))
  d$a <- 0.5 * d$x + rnorm(n)
  d$yc <- rnorm(n, 0.5 * d$a + d$x)
  d$x <- d$x + 1e4
  ps <- lm(a ~ x + v, data = d)
  d$w <- wt_ate(ps, stabilize = TRUE)

  captured <- jk_capture(ipw(ps, lm(yc ~ a, data = d, weights = w)))
  steps <- length(captured$values)
  expect_gte(steps, 2L)

  se_at <- function(i) sqrt(diag(captured$values[[i]]$variance))
  longer <- se_at(steps)
  shorter <- se_at(steps - 1L)
  expect_lte(max(abs(longer - shorter) / longer), 5e-3)
  expect_equal(
    unname(sqrt(diag(captured$result$fit@variance))),
    unname(longer),
    tolerance = 1e-12
  )
})

# ---- a cluster that alone identifies a coefficient (test 59) ------------------

# The standard error of the dose slope when each cluster is deleted and the
# models are refit, with the level's coefficient left out of the outcome model
# where no unit of the level remains.
jk_brute_slope <- function(dat, ps_formula, keep_level = "lev") {
  brute_jackknife(dat, dat$g, function(d, j) {
    ps_terms <- ps_formula
    out_terms <- y ~ a + x + lev
    if (all(d$lev == 0)) {
      out_terms <- y ~ a + x
      if (identical(keep_level, "both")) {
        ps_terms <- a ~ x
      }
    }
    again <- fit_jk_models(d, ps_formula = ps_terms, out_formula = out_terms)
    unname(stats::coef(again$out)[["a"]])
  })
}

test_that("a level held by one cluster is held fixed with a message", {
  dat <- sim_jk_dose("nuisance")
  fits <- fit_jk_models(dat)

  seen <- jk_conditions(jk_ipw(fits))
  result <- seen$value
  expect_identical(seen$classes, "propensity_ipw_jackknife_singular_message")

  # The level's coefficient is estimated from cluster 7 alone, and its
  # equation and its column are zero outside it.
  hand <- jk_hand_stack(fits, cluster = dat$g)
  q <- length(hand$theta)
  lev <- q
  reference <- hand_jackknife(
    hand$contributions,
    hand$theta,
    function(j) if (j == 7L) hand_basis(q, lev)
  )
  expect_equal(
    unname(sqrt(diag(result$fit@variance)))[-lev],
    reference$se[-lev],
    tolerance = 1e-6
  )
  expect_true(is.finite(result$estimates$std.err))
  # One Newton step and a full solve differ by the curvature of the weights:
  # the rule is 1.017 times the refits here, as the cases of test 53 are.
  expect_equal(
    result$estimates$std.err,
    jk_brute_slope(dat, a ~ x)$se,
    tolerance = 0.05
  )

  # The conditional table of the same result shows the row as missing and
  # raises nothing.
  tidied <- expect_no_condition(tidy(result, effects = "conditional"))
  expect_true(is.na(tidied$std.error[tidied$term == "lev"]))
  expect_true(all(is.finite(tidied$std.error[tidied$term != "lev"])))

  withr::local_options(propensity.quiet = FALSE)
  expect_snapshot(invisible(jk_ipw(fits)))
})

test_that("a level held by one cluster in a reported row has a missing standard error", {
  dat <- sim_jk_dose("nuisance")
  fits <- fit_jk_models(dat)
  marginal <- jk_ipw(fits)

  seen <- jk_conditions(jk_ipw(fits, effects = "conditional"))
  result <- seen$value
  expect_identical(
    seen$classes,
    "propensity_ipw_jackknife_unidentified_warning"
  )

  table <- tidy(result, conf.int = TRUE)
  row <- table$term == "lev"
  expect_true(is.finite(table$estimate[row]))
  for (column in c(
    "std.error",
    "statistic",
    "p.value",
    "conf.low",
    "conf.high"
  )) {
    expect_true(is.na(table[[column]][row]), label = column)
    expect_true(all(is.finite(table[[column]][!row])), label = column)
  }
  expect_equal(
    table$std.error[table$term == "a"],
    marginal$estimates$std.err,
    tolerance = 1e-10
  )

  expect_snapshot(invisible(jk_ipw(fits, effects = "conditional")))
})

test_that("a level held by one cluster in the dose model is held fixed with a message", {
  dat <- sim_jk_dose("nuisance")
  fits <- fit_jk_models(dat, ps_formula = a ~ x + lev, out_formula = y ~ a + x)

  seen <- jk_conditions(jk_ipw(fits))
  result <- seen$value
  expect_identical(seen$classes, "propensity_ipw_jackknife_singular_message")
  expect_identical(jk_missing(stats::vcov(result$wt_mod)), "lev")

  hand <- jk_hand_stack(fits, cluster = dat$g)
  lev <- which(hand$names == "lev")
  reference <- hand_jackknife(
    hand$contributions,
    hand$theta,
    function(j) if (j == 7L) hand_basis(length(hand$theta), lev)
  )
  expect_equal(
    result$estimates$std.err,
    reference$se[[which(hand$names == "a")]],
    tolerance = 1e-6
  )

  # The rule is 1.019 times the refits here.
  expect_equal(
    result$estimates$std.err,
    brute_jackknife(dat, dat$g, function(d, j) {
      ps_terms <- if (all(d$lev == 0)) a ~ x else a ~ x + lev
      again <- fit_jk_models(d, ps_formula = ps_terms, out_formula = y ~ a + x)
      unname(stats::coef(again$out)[["a"]])
    })$se,
    tolerance = 0.05
  )
})

test_that("a level held by one cluster in both models raises both conditions when reported", {
  dat <- sim_jk_dose("nuisance")
  fits <- fit_jk_models(dat, ps_formula = a ~ x + lev)

  seen <- jk_conditions(jk_ipw(fits))
  marginal <- seen$value
  expect_identical(seen$classes, "propensity_ipw_jackknife_singular_message")
  hand <- jk_hand_stack(fits, cluster = dat$g)
  levels_held <- which(hand$names == "lev")
  reference <- hand_jackknife(
    hand$contributions,
    hand$theta,
    function(j) if (j == 7L) hand_basis(length(hand$theta), levels_held)
  )
  expect_equal(
    marginal$estimates$std.err,
    reference$se[[which(hand$names == "a")]],
    tolerance = 1e-6
  )
  # The rule is 1.014 times the refits here.
  expect_equal(
    marginal$estimates$std.err,
    jk_brute_slope(dat, a ~ x + lev, keep_level = "both")$se,
    tolerance = 0.05
  )

  seen <- jk_conditions(jk_ipw(fits, effects = "conditional"))
  expect_setequal(
    seen$classes,
    c(
      "propensity_ipw_jackknife_unidentified_warning",
      "propensity_ipw_jackknife_singular_message"
    )
  )

  withr::local_options(propensity.quiet = FALSE)
  expect_snapshot(invisible(jk_ipw(fits, effects = "conditional")))
})

test_that("a dose term only one cluster reaches has a missing standard error", {
  dat <- sim_jk_dose("near")
  withr::with_seed(5, {
    dat$a[dat$g == 7] <- dat$a[dat$g == 7] + 1.5
  })
  knot <- round(max(dat$a[dat$g != 7]), 3) + 0.001
  dat$y <- dat$y + 0.8 * pmax(dat$a - knot, 0)
  hinge <- eval(bquote(y ~ a + I(pmax(a - .(knot), 0)) + x))
  fits <- fit_jk_models(dat, out_formula = hinge)

  seen <- jk_conditions(jk_ipw(fits, effects = "conditional"))
  result <- seen$value
  expect_identical(
    seen$classes,
    "propensity_ipw_jackknife_unidentified_warning"
  )

  table <- tidy(result)
  term <- grepl("pmax", table$term)
  expect_true(is.na(table$std.error[term]))

  # Without cluster 7 no dose reaches the knot, so the refit has no hinge term.
  dat$h <- pmax(dat$a - knot, 0)
  refit <- brute_jackknife(dat, dat$g, function(d, j) {
    form <- if (j == 7L) y ~ a + x else y ~ a + h + x
    again <- fit_jk_models(d, out_formula = form)
    unname(stats::coef(again$out)[c("(Intercept)", "a", "x")])
  })
  # One Newton step and a full solve differ by the curvature of the weights.
  expect_equal(
    table$std.error[!term],
    refit$se,
    tolerance = 0.05
  )
})

# ---- a unit that alone identifies a coefficient (test 60) ---------------------

test_that("a level held by one unit is held fixed with a message on both methods", {
  dat <- sim_jk_dose("unit")
  fits <- fit_jk_models(dat)

  for (method in c("mestimation", "robust")) {
    seen <- jk_conditions(
      jk_ipw(fits, clustered = FALSE, se_method = method)
    )
    result <- seen$value
    expect_identical(
      seen$classes,
      "propensity_ipw_jackknife_singular_message",
      label = method
    )
    expect_true(is.finite(result$estimates$std.err), label = method)
  }

  # Under the robust method the variance is the outcome model's own, with the
  # unit's row of the delete-one changes zero: deleting it moves no
  # coefficient but the level's.
  robust <- jk_ipw(fits, clustered = FALSE, se_method = "robust")
  X <- stats::model.matrix(fits$out)
  W <- stats::weights(fits$out, type = "working")
  r <- stats::residuals(fits$out, type = "working")
  A <- crossprod(X, W * X)
  h <- W * rowSums((X %*% solve(A)) * X)
  d <- (X * (W * r / (1 - h))) %*% solve(A)
  d[65, ] <- 0
  n <- nrow(X)
  expect_equal(
    robust$estimates$std.err,
    sqrt((n - 1) / n * sum(d[, "a"]^2)),
    tolerance = 1e-8
  )

  mest <- jk_ipw(fits, clustered = FALSE)
  hand <- jk_hand_stack(fits)
  q <- length(hand$theta)
  reference <- hand_jackknife(
    hand$contributions,
    hand$theta,
    function(j) if (j == 65L) hand_basis(q, q)
  )
  expect_equal(
    mest$estimates$std.err,
    reference$se[[which(hand$names == "a")]],
    tolerance = 1e-6
  )

  withr::local_options(propensity.quiet = FALSE)
  expect_snapshot(invisible(jk_ipw(fits, clustered = FALSE)))
  expect_snapshot(
    invisible(jk_ipw(fits, clustered = FALSE, se_method = "robust"))
  )
})

test_that("a level with one unit outside its cluster raises nothing and has a larger standard error", {
  # The CR1 sandwich of the hand-built stack, for comparison.
  hand_cr1 <- function(hand, n) {
    psi <- hand$contributions(hand$theta)
    A <- re_hand_jacobian(
      function(theta) colSums(hand$contributions(theta)),
      hand$theta
    )
    G <- nrow(psi)
    q <- length(hand$theta)
    correction <- if (G < n) G / (G - 1) * (n - 1) / (n - q) else 1
    inverse <- solve(A)
    sqrt(diag(inverse %*% crossprod(psi) %*% t(inverse)) * correction)
  }

  for (case in c("near", "unitnear")) {
    clustered <- identical(case, "near")
    dat <- sim_jk_dose(case)
    fits <- fit_jk_models(dat)

    for (method in c("mestimation", "robust")) {
      seen <- jk_conditions(
        jk_ipw(fits, clustered, se_method = method)
      )
      result <- seen$value
      expect_identical(seen$classes, character(), label = paste(case, method))
      expect_true(is.finite(result$estimates$std.err))
    }

    result <- jk_ipw(fits, clustered, effects = "conditional")
    hand <- jk_hand_stack(fits, cluster = if (clustered) dat$g)
    reference <- hand_jackknife(hand$contributions, hand$theta)
    se <- sqrt(diag(stats::vcov(result, effects = "conditional")))
    expect_true(is.finite(se[["lev"]]))
    expect_gt(se[["lev"]], hand_cr1(hand, nrow(dat))[[length(hand$theta)]])
    expect_equal(
      unname(se[["lev"]]),
      reference$se[[length(hand$theta)]],
      tolerance = 1e-5,
      label = case
    )
  }
})

# ---- units (test 63) -------------------------------------------------------------

# The unit systems: the outcome, the covariate (which is in both models), and
# the dose multiplied as named.
jk_systems <- list(
  base = c(sy = 1, sx = 1, sa = 1),
  outcome_1e3 = c(sy = 1e3, sx = 1, sa = 1),
  outcome_1e6 = c(sy = 1e6, sx = 1, sa = 1),
  outcome_1e9 = c(sy = 1e9, sx = 1, sa = 1),
  covariate_1e5 = c(sy = 1, sx = 1e5, sa = 1),
  both = c(sy = 1e6, sx = 1e5, sa = 1),
  dose_1e3 = c(sy = 1, sx = 1, sa = 1e3)
)

# The factor each coefficient of the outcome model `y ~ a + x + lev` and of
# the dose model `a ~ x` is multiplied by in a unit system.
jk_out_factor <- function(s) {
  c(s[["sy"]], s[["sy"]] / s[["sa"]], s[["sy"]] / s[["sx"]], s[["sy"]])
}
jk_ps_factor <- function(s) c(s[["sa"]], s[["sa"]] / s[["sx"]])

# One fit of a model in a unit system on a path, with what test 63 compares:
# the conditions, the flagged coefficients of both models, the standard errors
# in the original units, and the eigenvalue moduli at the accepted step.
jk_units_run <- function(case, s, path, shx = 0) {
  dat <- sim_jk_dose(
    case,
    sy = s[["sy"]],
    sx = s[["sx"]],
    sa = s[["sa"]],
    shx = shx
  )
  fits <- fit_jk_models(dat)
  clustered <- case %in% c("nuisance", "near")
  call <- switch(
    path,
    balanced = function() jk_ipw(fits, clustered, effects = "conditional"),
    direct = function() jk_ipw_direct(fits, clustered, effects = "conditional"),
    robust = function() jk_ipw(fits, clustered, se_method = "robust")
  )
  captured <- jk_capture(jk_conditions(call()))
  seen <- captured$result
  result <- seen$value
  if (identical(path, "robust")) {
    return(list(
      classes = seen$classes,
      se = result$estimates$std.err * s[["sa"]] / s[["sy"]]
    ))
  }
  out_vcov <- stats::vcov(result, effects = "conditional")
  ps_vcov <- stats::vcov(result$wt_mod)
  list(
    classes = seen$classes,
    flagged = c(jk_missing(ps_vcov), jk_missing(out_vcov)),
    se = c(
      sqrt(diag(ps_vcov))[1:2] / jk_ps_factor(s),
      sqrt(diag(out_vcov)) / jk_out_factor(s)
    ),
    moduli = jk_moduli(captured)
  )
}

# The unit systems the direct solve itself cannot finish. deli judges the
# convergence of its root finder on the scale of the equations, so with the
# outcome times 1e9, or times 1e6 beside the covariate times 1e5, it reports
# the equations unsolved before any variance is taken, as it does on every
# route that reaches it; the solve in balanced coordinates exists for these
# systems.
jk_direct_unsolved <- c("outcome_1e9", "both")

# The classes of the conditions the direct solve raises in a unit system.
jk_direct_classes <- function(case, s) {
  dat <- sim_jk_dose(case, sy = s[["sy"]], sx = s[["sx"]], sa = s[["sa"]])
  fits <- fit_jk_models(dat)
  clustered <- case %in% c("nuisance", "near")
  jk_conditions(
    jk_ipw_direct(fits, clustered, effects = "conditional")
  )$classes
}

test_that("the flags and standard errors do not depend on the units on any path", {
  tolerance <- c(balanced = 5e-4, direct = 1e-6, robust = 1e-6)
  modulus_tolerance <- c(balanced = 1e-4, direct = 1e-6)
  singular <- c(nuisance = 7L, unit = 65L)

  for (case in c("nuisance", "near", "unit", "unitnear")) {
    for (path in names(tolerance)) {
      base <- jk_units_run(case, jk_systems$base, path)
      if (case %in% c("near", "unitnear")) {
        expect_identical(base$classes, character())
      } else {
        expect_true(length(base$classes) > 0)
      }
      for (system in names(jk_systems)[-1]) {
        label <- paste(case, path, system)
        if (identical(path, "direct") && system %in% jk_direct_unsolved) {
          expect_true(
            "propensity_ipw_solver_warning" %in%
              jk_direct_classes(case, jk_systems[[system]]),
            label = label
          )
          next
        }
        run <- jk_units_run(case, jk_systems[[system]], path)
        expect_identical(run$classes, base$classes, label = label)
        expect_equal(
          run$se,
          base$se,
          tolerance = tolerance[[path]],
          label = label
        )
        if (identical(path, "robust")) {
          next
        }
        expect_identical(run$flagged, base$flagged, label = label)
        expect_false("a" %in% run$flagged, label = label)
        identified <- setdiff(seq_along(base$moduli), singular[case])
        expect_equal(
          run$moduli[identified],
          base$moduli[identified],
          tolerance = modulus_tolerance[[path]],
          label = label
        )
      }

      # A shift of the covariate is not a change of units: the same clusters
      # are found, and the same coefficients flagged.
      if (!identical(path, "robust")) {
        shifted <- jk_units_run(case, jk_systems$base, path, shx = 100)
        label <- paste(case, path, "shifted")
        expect_identical(shifted$classes, base$classes, label = label)
        expect_identical(shifted$flagged, base$flagged, label = label)
        expect_identical(
          which(shifted$moduli <= 3e-4),
          which(base$moduli <= 3e-4),
          label = label
        )
      }
    }
  }
})

# ---- sum-to-zero contrasts (test 64) --------------------------------------------

test_that("sum-to-zero contrasts flag the intercept and every contrast of the factor", {
  dat <- sim_jk_dose("sumzero")
  summed <- fit_jk_models(
    dat,
    out_formula = y ~ a + x + f3,
    contrasts = list(f3 = "contr.sum")
  )
  treatment <- fit_jk_models(dat, out_formula = y ~ a + x + f3)

  seen <- jk_conditions(jk_ipw(summed))
  result <- seen$value
  expect_identical(seen$classes, "propensity_ipw_jackknife_singular_message")
  seen <- jk_conditions(jk_ipw(summed, effects = "conditional"))
  conditional <- seen$value
  expect_identical(
    seen$classes,
    "propensity_ipw_jackknife_unidentified_warning"
  )
  expect_setequal(
    jk_missing(stats::vcov(conditional, effects = "conditional")),
    c("(Intercept)", "f31", "f32")
  )

  seen <- jk_conditions(jk_ipw(treatment, effects = "conditional"))
  reference <- seen$value
  expect_identical(
    seen$classes,
    "propensity_ipw_jackknife_unidentified_warning"
  )
  expect_identical(
    jk_missing(stats::vcov(reference, effects = "conditional")),
    "f33"
  )
  expect_equal(
    result$estimates$std.err,
    jk_ipw(treatment)$estimates$std.err,
    tolerance = 1e-6
  )
  se <- sqrt(diag(stats::vcov(conditional, effects = "conditional")))
  se_reference <- sqrt(diag(stats::vcov(reference, effects = "conditional")))
  expect_equal(se[c("a", "x")], se_reference[c("a", "x")], tolerance = 1e-6)
  expect_equal(
    stats::vcov(conditional$wt_mod),
    stats::vcov(reference$wt_mod),
    tolerance = 1e-6
  )

  withr::local_options(propensity.quiet = FALSE)
  expect_snapshot(invisible(jk_ipw(summed)))
  expect_snapshot(invisible(jk_ipw(summed, effects = "conditional")))
})

# ---- how a missing standard error is shown (tests 65 to 68) -------------------

# The conditional reading of a fit whose level is held by cluster 7, with the
# warning that says so muffled.
jk_flagged_result <- function(outcome = "linear") {
  dat <- sim_jk_dose("nuisance", outcome)
  fits <- fit_jk_models(dat, outcome = outcome)
  result <- suppressWarnings(
    jk_ipw(fits, effects = "conditional"),
    classes = "propensity_ipw_jackknife_unidentified_warning"
  )
  list(result = result, fits = fits)
}

test_that("print() shows a missing standard error as NA", {
  flagged <- jk_flagged_result()$result
  expect_snapshot(print(flagged))
})

test_that("tidy() and as.data.frame() keep the row with a missing standard error", {
  flagged <- jk_flagged_result()$result

  for (table in list(
    tidy(flagged, conf.int = TRUE),
    as.data.frame(flagged, effects = "conditional")
  )) {
    names(table) <- sub("std.err$", "std.error", names(table))
    row <- (if ("term" %in% names(table)) table$term else rownames(table)) ==
      "lev"
    expect_true(is.finite(table$estimate[row]))
    expect_true(is.na(table$std.error[row]))
    expect_true(all(is.finite(table$std.error[!row])))
  }

  logistic <- jk_flagged_result("logistic")$result
  plain <- tidy(logistic, conf.int = TRUE)
  exponentiated <- tidy(logistic, conf.int = TRUE, exponentiate = TRUE)
  row <- exponentiated$term == "lev"
  expect_equal(exponentiated$estimate[row], exp(plain$estimate[row]))
  expect_true(is.na(exponentiated$conf.low[row]))
  expect_true(is.na(exponentiated$conf.high[row]))
})

test_that("confint() gives missing bounds for a row with no standard error", {
  flagged <- jk_flagged_result()$result
  for (level in c(0.95, 0.90)) {
    bounds <- confint(flagged, level = level)
    expect_true(all(is.na(bounds["lev", ])), label = format(level))
    expect_true(
      all(is.finite(bounds[rownames(bounds) != "lev", ])),
      label = format(level)
    )
  }
})

test_that("vcov() holds a flagged row and column as missing under each reading", {
  flagged <- jk_flagged_result()
  result <- flagged$result
  fits <- flagged$fits

  hand <- jk_hand_stack(fits, cluster = fits$dat$g)
  q <- length(hand$theta)
  reference <- hand_jackknife(
    hand$contributions,
    hand$theta,
    function(j) if (j == 7L) hand_basis(q, q)
  )
  out <- jk_outcome_positions(result, fits)

  conditional <- stats::vcov(result, effects = "conditional")
  expect_true(all(is.na(conditional["lev", ])))
  expect_true(all(is.na(conditional[, "lev"])))
  keep <- rownames(conditional) != "lev"
  expect_equal(
    unname(conditional[keep, keep]),
    reference$V[out, out][keep, keep],
    tolerance = 1e-6
  )

  marginal <- stats::vcov(result, effects = "marginal")
  a <- out[[2]]
  expect_equal(unname(marginal[1, 1]), reference$V[a, a], tolerance = 1e-6)

  expect_equal(
    unname(stats::coef(result, effects = "conditional")),
    unname(stats::coef(fits$out))
  )
  expect_identical(df.residual(result), 19L)
  expect_identical(as.integer(generics::glance(result)$n_clusters), 20L)
})

# ---- pooling (test 69) ----------------------------------------------------------

test_that("pool_ipw() pools a row with a missing standard error to a missing one", {
  fit_one <- function(case, seed) {
    dat <- sim_jk_dose(case, seed = seed)
    suppressWarnings(
      jk_ipw(fit_jk_models(dat), effects = "conditional"),
      classes = "propensity_ipw_jackknife_unidentified_warning"
    )
  }
  rubin <- function(fits, term) {
    estimate <- vapply(fits, function(f) coef(f$outcome_mod)[[term]], 1)
    within <- vapply(
      fits,
      function(f) stats::vcov(f, effects = "conditional")[term, term],
      1
    )
    sqrt(mean(within) + (1 + 1 / length(fits)) * stats::var(estimate))
  }

  for (cases in list(
    c("nuisance", "near", "near"),
    c("nuisance", "nuisance", "nuisance")
  )) {
    fits <- Map(fit_one, cases, c(11, 12, 13))
    pooled <- pool_ipw(unname(fits), effects = "conditional")$estimates
    row <- pooled$effect == "lev"
    for (column in c("std.err", "t", "df", "ci.lower", "ci.upper", "p.value")) {
      expect_true(is.na(pooled[[column]][row]), label = column)
      expect_true(all(is.finite(pooled[[column]][!row])), label = column)
    }
    expect_true(is.finite(pooled$estimate[row]))
    expect_equal(
      pooled$std.err[pooled$effect == "a"],
      rubin(unname(fits), "a"),
      tolerance = 1e-10
    )
  }
})

# ---- the ladder and the flags (tests 70 and 71) ------------------------------

test_that("the ladder accepts only steps whose flags agree, and they are the right ones", {
  dat <- sim_jk_dose("sumzero", "logistic")
  fits <- fit_jk_models(
    dat,
    out_formula = y ~ a + x + f3,
    outcome = "logistic",
    contrasts = list(f3 = "contr.sum")
  )
  right <- c("(Intercept)", "f31", "f32")
  flagged_names <- function(value, result) {
    names(result$fit@theta)[value$flagged]
  }

  captured <- jk_capture(jk_conditions(jk_ipw(fits, effects = "conditional")))
  result <- captured$result$value
  steps <- length(captured$values)
  accepted <- captured$values[[steps]]
  expect_setequal(
    jk_missing(stats::vcov(result, effects = "conditional")),
    right
  )
  expect_setequal(flagged_names(accepted, result), right)
  expect_identical(captured$values[[steps - 1L]]$flagged, accepted$flagged)

  # The step after the accepted one flags the same parameters.
  after <- jk_capture(with_mocked_bindings(
    jk_conditions(jk_ipw(fits, effects = "conditional")),
    ipw_solve_ladder = function() 10^(steps:(steps + 8))
  ))
  expect_identical(after$values[[1]]$flagged, accepted$flagged)

  # With the first step a decade shorter, any pair of neighbors the ladder
  # passes over may disagree, but the pair it accepts agrees and is right.
  shorter <- jk_capture(with_mocked_bindings(
    jk_conditions(jk_ipw(fits, effects = "conditional")),
    ipw_solve_ladder = function() 10^(-1:7)
  ))
  n_short <- length(shorter$values)
  expect_identical(
    shorter$values[[n_short]]$flagged,
    shorter$values[[n_short - 1L]]$flagged
  )
  expect_setequal(
    flagged_names(shorter$values[[n_short]], shorter$result$value),
    right
  )
  expect_setequal(
    jk_missing(stats::vcov(shorter$result$value, effects = "conditional")),
    right
  )
})

test_that("a ladder whose flags never settle stops with the precision error", {
  dat <- sim_jk_dose("nuisance")
  fits <- fit_jk_models(dat)
  real_variance <- ipw_jackknife_variance
  real_solve <- ipw_solve_variance
  seen <- new.env(parent = emptyenv())
  seen$calls <- 0L
  seen$returned <- list()

  alternating <- function(code) {
    with_mocked_bindings(
      code,
      ipw_jackknife_variance = function(...) {
        out <- real_variance(...)
        seen$calls <- seen$calls + 1L
        out$flagged[[1]] <- seen$calls %% 2L == 1L
        out
      },
      ipw_solve_variance = function(...) {
        value <- real_solve(...)
        seen$returned[[length(seen$returned) + 1L]] <- value
        value
      }
    )
  }

  err <- expect_error(
    alternating(jk_ipw(fits)),
    class = "propensity_ipw_precision_error"
  )
  expect_true(all(vapply(seen$returned, is.null, logical(1))))
  expect_match(
    gsub("[[:space:]]+", " ", conditionMessage(err)),
    "could not tell which coefficients are estimated from a single cluster",
    fixed = TRUE
  )
  expect_snapshot(alternating(jk_ipw(fits)), error = TRUE)
})

# ---- the joint route keeps CR1 (test 72) -------------------------------------

test_that("a joint fit with a dose keeps the CR1 standard errors", {
  withr::local_seed(7201)
  G <- 30
  m <- 8
  n <- G * m
  cl <- rep(seq_len(G), each = m)
  u <- rnorm(G)[cl]
  x <- rnorm(n)
  z <- rbinom(n, 1, plogis(0.3 * x + 0.3 * u))
  dose <- 0.4 + 0.5 * x - 0.6 * z + 0.3 * u + rnorm(n)
  y <- 1 + 0.6 * z + 0.4 * dose + 0.3 * z * dose + 0.5 * x + u + rnorm(n)
  dat <- data.frame(cl, x, z, dose, y)

  ps_z <- glm(z ~ x, data = dat, family = binomial())
  dose_mod <- lm(dose ~ z + x, data = dat)
  wts <- wt_joint(
    wt_ate(ps_z),
    wt_ate(dose_mod, stabilize = TRUE),
    exposure_type = c("binary", "continuous")
  )
  out <- lm(y ~ z * dose, data = dat, weights = wts)
  result <- ipw(
    joint_wt_models(z = ps_z, dose = dose_mod),
    out,
    .data = dat,
    .cluster = cl
  )

  # Recorded before the delete-one variance was added.
  expect_equal(
    result$estimates$std.err,
    c(0.184409404494, 0.116117936432, 0.144266234958),
    tolerance = 1e-6
  )
})
