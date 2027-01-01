# Weights from a within-cluster propensity score model, and `ipw()` for it.
#
# The within-cluster model compares each unit only with the others of its
# cluster, so a cluster in which every unit, or no unit, is treated has no
# score. Its units get missing weights, and `ipw()` leaves them out. The stack
# is compared with `within_hand_stack()`, which builds the same system with no
# code of the package's.

within_fit <- function(dat, formula = z ~ x + x2, ...) {
  within_logit(formula, cluster = g, data = dat, ...)
}

within_effect_row <- function(result) {
  est <- result$estimates
  est[est$effect == "diff", , drop = FALSE][1, ]
}

# ---- weights ------------------------------------------------------------------

test_that("weights from a within_logit fit are those of its conditional probabilities", {
  dat <- sim_within_clusters()
  fit <- within_fit(dat)
  pi <- unname(stats::fitted(fit))
  z <- dat$z

  expect_s3_class(wt_ate(fit), "psw")
  expect_equal(
    as.numeric(wt_ate(fit)),
    ifelse(z == 1, 1 / pi, 1 / (1 - pi))
  )
  # A unit with no propensity score has no weight, whatever its exposure.
  expect_equal(
    as.numeric(wt_att(fit)),
    ifelse(is.na(pi), NA, ifelse(z == 1, 1, pi / (1 - pi)))
  )
  expect_equal(
    as.numeric(wt_atu(fit)),
    ifelse(is.na(pi), NA, ifelse(z == 1, (1 - pi) / pi, 1))
  )
  expect_equal(as.numeric(wt_atc(fit)), as.numeric(wt_atu(fit)))
  expect_equal(
    as.numeric(wt_ato(fit)),
    ifelse(z == 1, 1 - pi, pi)
  )
  expect_equal(
    as.numeric(wt_atm(fit)),
    pmin(pi, 1 - pi) / ifelse(z == 1, pi, 1 - pi)
  )
  informative <- within_informative(dat)
  expect_equal(
    as.numeric(wt_entropy(fit))[informative],
    as.numeric(wt_entropy(
      pi[informative],
      z[informative],
      exposure_type = "binary"
    ))
  )

  # The units of a cluster with one exposure level have no weight.
  expect_true(all(is.na(as.numeric(wt_ate(fit))[!informative])))
  expect_true(!anyNA(as.numeric(wt_ate(fit))[informative]))
  expect_identical(estimand(wt_att(fit)), "att")
})

test_that("weights from a within_logit fit say which units have no weight", {
  dat <- sim_within_clusters()
  fit <- within_fit(dat)
  withr::local_options(propensity.quiet = FALSE)

  expect_message(
    wt_ate(fit, .exposure = dat$z, exposure_type = "binary"),
    class = "propensity_wt_within_dropped_message"
  )
  expect_snapshot(invisible(wt_ate(fit, exposure_type = "binary")))
})

test_that("weights from a within_logit fit under na.exclude are padded to the data", {
  dat <- sim_within_clusters()
  dat$x[c(3, 40)] <- NA
  fit <- within_fit(dat, na.action = stats::na.exclude)

  weights <- as.numeric(wt_ate(fit))
  expect_length(weights, nrow(dat))
  expect_true(all(is.na(weights[c(3, 40)])))
})

# ---- the stack ----------------------------------------------------------------

test_that("ipw() on a within_logit fit matches the hand stack for the ATE and the ATT", {
  dat <- sim_within_clusters()
  fit <- within_fit(dat)
  used <- dat[within_informative(dat), ]

  for (estimand in c("ate", "att")) {
    weight_fn <- switch(estimand, ate = wt_ate, att = wt_att)
    outcome <- within_outcome_model(fit, dat, weight_fn)
    result <- ipw(fit, outcome)

    hand <- within_hand_stack(
      used,
      beta = unname(stats::coef(fit)),
      gamma = unname(stats::coef(outcome)),
      estimand = estimand
    )
    effect <- within_effect_row(result)
    expect_equal(effect$estimate, hand$effect, tolerance = 1e-6)
    expect_equal(effect$std.err, hand$effect_se, tolerance = 1e-6)
    expect_s3_class(result, "ipw_clustered")
    expect_identical(result$n_clusters, hand$n_clusters)

    # The stack is solved at the weights the outcome model was fit with.
    expect_equal(
      effect$estimate,
      unname(stats::coef(outcome)[["z"]]),
      tolerance = 1e-8
    )
  }
})

test_that("ipw() on a within_logit fit clusters on the model's clusters", {
  dat <- sim_within_clusters()
  fit <- within_fit(dat)
  outcome <- within_outcome_model(fit, dat)

  inferred <- ipw(fit, outcome)
  named <- ipw(fit, outcome, .data = dat, .cluster = g)
  expect_equal(inferred$estimates, named$estimates)
  expect_identical(inferred$n_clusters, named$n_clusters)

  withr::local_options(propensity.quiet = FALSE)
  expect_message(
    suppressMessages(
      ipw(fit, outcome),
      classes = "propensity_ipw_within_dropped_message"
    ),
    class = "propensity_ipw_re_cluster_message"
  )
  expect_no_message(
    suppressMessages(
      ipw(fit, outcome, .data = dat, .cluster = g),
      classes = "propensity_ipw_within_dropped_message"
    ),
    class = "propensity_ipw_re_cluster_message"
  )
})

test_that("ipw() on a within_logit fit accepts a coarser .cluster and refuses one that splits a cluster", {
  dat <- sim_within_clusters()
  dat$region <- factor((as.integer(dat$g) + 1L) %/% 2L)
  fit <- within_fit(dat)
  outcome <- within_outcome_model(fit, dat)
  informative <- within_informative(dat)
  used <- dat[informative, ]

  result <- ipw(fit, outcome, .data = dat, .cluster = region)
  hand <- within_hand_stack(
    used,
    beta = unname(stats::coef(fit)),
    gamma = unname(stats::coef(outcome)),
    cluster = used$region
  )
  effect <- within_effect_row(result)
  expect_equal(effect$estimate, hand$effect, tolerance = 1e-6)
  expect_equal(effect$std.err, hand$effect_se, tolerance = 1e-6)
  expect_identical(result$n_clusters, hand$n_clusters)

  # A vector over the rows of the data the fit read.
  by_vector <- ipw(fit, outcome, .cluster = dat$region)
  expect_equal(by_vector$estimates, result$estimates)

  # Finer than the clusters of the model.
  dat$ward <- paste(dat$g, seq_len(nrow(dat)) %% 2L)
  expect_error(
    ipw(fit, outcome, .data = dat, .cluster = ward),
    class = "propensity_ipw_re_cluster_error"
  )
})

test_that("ipw() on a within_logit fit reads the offset of the model", {
  dat <- sim_within_clusters()
  dat$off <- 0.3 * dat$x^2
  fit <- within_fit(dat, z ~ x + x2 + offset(off))
  outcome <- within_outcome_model(fit, dat)

  result <- ipw(fit, outcome)
  expect_equal(
    within_effect_row(result)$estimate,
    unname(stats::coef(outcome)[["z"]]),
    tolerance = 1e-8
  )
})

test_that("ipw() on a within_logit fit with no covariate weights by each cluster's share treated", {
  dat <- sim_within_clusters()
  fit <- within_fit(dat, z ~ 1)
  outcome <- within_outcome_model(fit, dat)

  result <- ipw(fit, outcome)
  expect_equal(
    within_effect_row(result)$estimate,
    unname(stats::coef(outcome)[["z"]]),
    tolerance = 1e-8
  )
  expect_true(is.finite(within_effect_row(result)$std.err))
})

# ---- clusters with one exposure level -----------------------------------------

test_that("ipw() leaves out the clusters with one exposure level and says so", {
  dat <- sim_within_clusters()
  fit <- within_fit(dat)
  outcome <- within_outcome_model(fit, dat)
  informative <- within_informative(dat)

  withr::local_options(propensity.quiet = FALSE)
  expect_message(
    ipw(fit, outcome, .data = dat, .cluster = g),
    class = "propensity_ipw_within_dropped_message"
  )
  expect_snapshot(invisible(ipw(fit, outcome, .data = dat, .cluster = g)))
  withr::local_options(propensity.quiet = TRUE)

  # The result is the one from the data without those clusters.
  used <- dat[informative, ]
  fit_used <- within_fit(used)
  outcome_used <- within_outcome_model(fit_used, used)
  result <- ipw(fit, outcome)
  result_used <- ipw(fit_used, outcome_used)
  expect_equal(result$estimates, result_used$estimates, tolerance = 1e-8)
  expect_identical(result$n_clusters, result_used$n_clusters)
  expect_identical(
    result$within_cluster$n_clusters_used,
    length(unique(used$g))
  )
  expect_identical(result$within_cluster$n_clusters, nlevels(dat$g))
})

test_that("the result of ipw() on a within_logit fit reports the clusters it used", {
  dat <- sim_within_clusters()
  fit <- within_fit(dat)
  outcome <- within_outcome_model(fit, dat)
  result <- ipw(fit, outcome)

  n_used <- length(unique(dat$g[within_informative(dat)]))
  expect_match(
    utils::capture.output(print(result)),
    paste0(
      "Within-cluster propensity score: ",
      n_used,
      " of 30 clusters of g have treated and untreated units"
    ),
    all = FALSE,
    fixed = TRUE
  )
  expect_snapshot(print(result))
})

test_that("ipw() on a within_logit fit refuses an outcome model that drops a unit with a score", {
  dat <- sim_within_clusters()
  informative <- within_informative(dat)
  fit <- within_fit(dat)

  # A missing outcome in a cluster with both exposure levels.
  missing_used <- dat
  missing_used$y[which(informative)[[1]]] <- NA
  outcome <- within_outcome_model(fit, missing_used)
  expect_error(
    ipw(fit, outcome),
    class = "propensity_ipw_rows_mismatch_error"
  )

  # A missing outcome in a cluster with one exposure level drops a unit that
  # is left out in any case.
  missing_dropped <- dat
  missing_dropped$y[which(!informative)[[1]]] <- NA
  outcome_dropped <- within_outcome_model(fit, missing_dropped)
  expect_equal(
    ipw(fit, outcome_dropped)$estimates,
    ipw(fit, within_outcome_model(fit, dat))$estimates
  )
})

# ---- standard error methods ---------------------------------------------------

test_that("ipw() on a within_logit fit refuses linearization and runs the robust diagnostic", {
  dat <- sim_within_clusters()
  fit <- within_fit(dat)
  outcome <- within_outcome_model(fit, dat)

  err <- expect_error(
    ipw(fit, outcome, se_method = "linearization"),
    class = "propensity_ipw_se_method_unavailable_error"
  )
  expect_s3_class(err, "propensity_method_error")
  expect_match(conditionMessage(err), "mestimation", fixed = TRUE)

  robust <- ipw(fit, outcome, se_method = "robust")
  stacked <- ipw(fit, outcome)
  expect_equal(
    within_effect_row(robust)$estimate,
    within_effect_row(stacked)$estimate,
    tolerance = 1e-8
  )
  expect_true(is.finite(within_effect_row(robust)$std.err))
})

test_that("the robust diagnostic on a within_logit fit refuses dose_overlap for the exposure", {
  # The stacked system refuses the estimand for a binary exposure too, so the
  # refusal names the estimand rather than sending the caller there.
  dat <- sim_within_clusters()
  fit <- within_fit(dat)
  outcome <- within_outcome_model(
    fit,
    dat,
    weight_fn = function(fit) as.double(wt_ate(fit))
  )

  err <- expect_error(
    ipw(fit, outcome, estimand = "dose_overlap", se_method = "robust"),
    class = "propensity_ipw_estimand_error"
  )
  expect_no_match(conditionMessage(err), "mestimation", fixed = TRUE)
  expect_propensity_error(
    ipw(fit, outcome, estimand = "dose_overlap", se_method = "robust")
  )
})

test_that("ipw() on a within_logit fit raises no shrinkage warning", {
  dat <- sim_within_clusters()
  fit <- within_fit(dat)
  outcome <- within_outcome_model(fit, dat)

  expect_no_warning(ipw(fit, outcome))
})

test_that("the robust diagnostic on a within_logit fit is vcovCL over the clusters of the model", {
  skip_if_not_installed("sandwich")
  dat <- sim_within_clusters()
  fit <- within_fit(dat)
  outcome <- within_outcome_model(fit, dat)
  informative <- within_informative(dat)

  robust <- ipw(fit, outcome, se_method = "robust")
  vc <- unname(sandwich::vcovCL(
    outcome,
    cluster = droplevels(dat$g[informative]),
    type = "HC1"
  ))
  jacobian <- rbind(c(1, 0), c(1, 1), c(0, 1))
  oracle <- jacobian %*% vc %*% t(jacobian)
  expect_equal(robust$estimates$std.err, sqrt(diag(oracle)), tolerance = 1e-8)
})

# ---- stabilized weights -------------------------------------------------------

test_that("stabilized weights from a within_logit fit are those of the clusters used", {
  dat <- sim_within_clusters()
  informative <- within_informative(dat)
  fit <- within_fit(dat)
  dat$w <- wt_ate(fit, stabilize = TRUE)
  outcome <- stats::lm(y ~ z, data = dat, weights = w)

  used <- dat[informative, ]
  fit_used <- within_fit(used)
  used$w <- wt_ate(fit_used, stabilize = TRUE)
  outcome_used <- stats::lm(y ~ z, data = used, weights = w)

  # The stabilizer is the share treated among the units with a score.
  expect_equal(
    as.numeric(dat$w)[informative],
    as.numeric(used$w),
    tolerance = 1e-8
  )

  for (se_method in c("mestimation", "robust")) {
    expect_equal(
      ipw(fit, outcome, se_method = se_method)$estimates,
      ipw(fit_used, outcome_used, se_method = se_method)$estimates,
      tolerance = 1e-8
    )
  }
})

# ---- augment() ----------------------------------------------------------------

test_that("augment() on ipw() of a within_logit fit reads the scores of the units used", {
  dat <- sim_within_clusters()
  informative <- within_informative(dat)
  fit <- within_fit(dat)
  outcome <- within_outcome_model(fit, dat)

  for (se_method in c("mestimation", "robust")) {
    augmented <- augment(ipw(fit, outcome, se_method = se_method))
    expect_identical(nrow(augmented), sum(informative))
    expect_equal(
      augmented$.propensity,
      unname(stats::fitted(fit))[informative]
    )
    expect_equal(
      as.numeric(augmented$.weights),
      as.numeric(wt_ate(fit))[informative]
    )
    expect_equal(augmented$y, dat$y[informative])
  }
})

# ---- .data --------------------------------------------------------------------

test_that("ipw() on a within_logit fit rebuilds a factor covariate and an offset from .data", {
  dat <- sim_within_clusters()
  dat$x3 <- withr::with_seed(
    11,
    factor(sample(c("a", "b", "c"), nrow(dat), replace = TRUE))
  )
  dat$off <- 0.3 * dat$x^2
  fit <- within_fit(dat, z ~ x + x3 + offset(off))
  outcome <- within_outcome_model(fit, dat)

  for (se_method in c("mestimation", "robust")) {
    from_fit <- ipw(fit, outcome, .cluster = dat$g, se_method = se_method)
    from_data <- ipw(
      fit,
      outcome,
      .data = dat,
      .cluster = g,
      se_method = se_method
    )
    expect_equal(from_data$estimates, from_fit$estimates, tolerance = 1e-8)
  }
})

test_that("ipw() on a within_logit fit realigns a .cluster vector over the rows of .data", {
  dat <- sim_within_clusters()
  dat$region <- factor((as.integer(dat$g) + 1L) %/% 2L)
  informative <- within_informative(dat)
  fit <- within_fit(dat)

  # An outcome model fit to the units with a score alone.
  used <- dat[informative, ]
  used$w <- wt_ate(fit)[informative]
  outcome <- stats::lm(y ~ z, data = used, weights = w)

  named <- ipw(fit, outcome, .data = dat, .cluster = region)
  by_vector <- ipw(fit, outcome, .data = dat, .cluster = dat$region)
  expect_equal(by_vector$estimates, named$estimates)
  expect_identical(by_vector$n_clusters, named$n_clusters)
})

test_that("ipw() on a within_logit fit reports the rows of .data as given", {
  dat <- sim_within_clusters()
  keep <- dat$x > -1
  fit <- within_logit(z ~ x + x2, cluster = g, data = dat, subset = x > -1)
  kept <- dat[keep, ]
  kept$w <- wt_ate(fit)
  outcome <- stats::lm(y ~ z, data = kept, weights = w)

  err <- expect_error(
    ipw(fit, outcome, .data = dat, .cluster = g),
    class = "propensity_ipw_data_error"
  )
  expect_match(
    cli::ansi_strip(conditionMessage(err)),
    paste0("has ", nrow(dat), " rows"),
    fixed = TRUE
  )
})

expect_within_shift <- function(
  dat,
  shift,
  formula = z ~ x + x2,
  coef_tol = 1e-8,
  fit_tol = 1e-10
) {
  dat$x <- dat$x + shift
  centered <- dat
  centered$x <- dat$x - stats::ave(dat$x, dat$g)

  fit <- expect_no_warning(within_fit(dat, formula))
  ref <- within_fit(centered, formula)
  expect_lt(max(abs(stats::coef(fit) / stats::coef(ref) - 1)), coef_tol)
  expect_lt(max(abs(stats::vcov(fit) / stats::vcov(ref) - 1)), 1e-8)

  stabilized <- function(model) wt_ate(model, stabilize = TRUE)
  for (weight_fn in list(wt_ate, stabilized)) {
    outcome <- within_outcome_model(fit, dat, weight_fn)
    reference <- within_outcome_model(ref, centered, weight_fn)
    expect_lt(max(abs(outcome$weights / reference$weights - 1)), fit_tol)

    for (method in c("mestimation", "robust")) {
      effect <- expect_no_warning(ipw(fit, outcome, se_method = method))
      hand <- ipw(ref, reference, se_method = method)
      # The stacked equations use numerical derivatives for the SE.
      se_tol <- if (method == "mestimation") 1e-6 else fit_tol
      expect_lt(
        max(abs(effect$estimates$estimate / hand$estimates$estimate - 1)),
        fit_tol
      )
      expect_lt(
        max(abs(effect$estimates$std.err / hand$estimates$std.err - 1)),
        se_tol
      )
    }
  }
}

test_that("within_logit() and ipw() agree with hand centering after a shift", {
  dat <- sim_within_clusters()
  for (shift in c(0, 1e5, 1e7, 3e7, 1e8, 1.5e8)) {
    expect_within_shift(dat, shift)
  }
})

test_that("a shifted covariate works with a factor, an offset, and an interaction", {
  dat <- sim_within_clusters()
  dat$f <- factor(dat$x2)
  dat$off <- 0.1 * dat$x^2
  # size is constant within each cluster, so centering x also centers x:size.
  # At seed 7, rounding in x:size changes a small coefficient by 5e-7
  # relative to the hand-centered fit.
  expect_within_shift(
    dat,
    1e7,
    z ~ x + f + x:size + offset(off),
    coef_tol = 1e-6,
    fit_tol = 1e-8
  )
})

# ---- the dose arm -------------------------------------------------------------

# The within-cluster model of a dose is a least-squares fit with a fixed effect
# per cluster, `lm(a ~ x + factor(g))`. With `.cluster` holding whole clusters
# of the factor, `ipw()` profiles the dummies out of the stack: the dose
# model's parameters are its within-cluster coefficients and residual
# variance, and the variance is the delete-one-cluster one. The stack is
# compared with `within_dose_hand_stack()`, which builds the same system with
# no code of the package's.

# The models of a within-cluster dose fit: the dose model `ps_formula` fit by
# `fit_fn`, its weights with any further arguments in `weight_args`, and the
# outcome model `out_formula` weighted by them. The data are returned with the
# weights as the column `w`.
within_dose_fits <- function(
  dat,
  ps_formula = a ~ x + factor(g),
  out_formula = y ~ a,
  stabilize = TRUE,
  fit_fn = stats::lm,
  weight_args = list()
) {
  ps <- fit_fn(ps_formula, data = dat)
  dat$w <- do.call(wt_ate, c(list(ps, stabilize = stabilize), weight_args))
  out <- stats::lm(out_formula, data = dat, weights = w)
  list(ps = ps, out = out, dat = dat)
}

# The hand stack of a within-cluster dose fit whose covariate is `x`, over the
# units with a weight, which are those of groups of two units or more. `group`
# and `cluster` name the columns of the groups and the clusters.
within_dose_hand <- function(
  fits,
  group = "g",
  cluster = group,
  stabilize = TRUE,
  out_formula = y ~ a
) {
  used <- fits$dat[!is.na(fits$dat$w), , drop = FALSE]
  within_dose_hand_stack(
    used,
    X = stats::model.matrix(~x, used)[, "x", drop = FALSE],
    beta = stats::coef(fits$ps)[["x"]],
    gamma = unname(stats::coef(fits$out)),
    out_formula = out_formula,
    group = used[[group]],
    cluster = used[[cluster]],
    stabilize = stabilize
  )
}

# The units of the clusters of one unit in `sim_within_dose()` data.
within_dose_alone <- function(dat) {
  dat$g %in% names(which(table(dat$g) == 1L))
}

# Compares the estimates of two results of `ipw()`: the estimates to within
# rounding, and the standard errors to within the precision of the
# differences the delete-one variance is read from.
expect_dose_estimates <- function(actual, expected, label = NULL) {
  expect_equal(
    actual$estimates$estimate,
    expected$estimates$estimate,
    tolerance = 1e-8,
    label = label
  )
  expect_equal(
    actual$estimates$std.err,
    expected$estimates$std.err,
    tolerance = 1e-6,
    label = label
  )
}

test_that("ipw() on a fixed effect per cluster profiles the dummies out of the stack", {
  # The clusters have three to seven units.
  fits <- within_dose_fits(sim_within_dose())

  # Each dummy is estimated from its own cluster alone, so with the dummies in
  # the stack every cluster left one without an estimate. Profiled out, none
  # does.
  seen <- jk_conditions(
    ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g)
  )
  result <- seen$value
  expect_identical(seen$classes, character())

  hand <- within_dose_hand(fits)
  reference <- hand_jackknife(hand$contributions, hand$theta)
  expect_equal(unname(result$fit@theta), hand$theta, tolerance = 1e-8)
  expect_equal(
    unname(sqrt(diag(result$fit@variance))),
    reference$se,
    tolerance = 1e-6
  )
  expect_equal(
    result$estimates$std.err,
    reference$se[[which(hand$names == "a")]],
    tolerance = 1e-6
  )

  # The bread has a column for the within-cluster coefficient and none for the
  # intercept or a dummy.
  expect_identical(dim(result$fit@bread), rep(length(hand$theta), 2))
  expect_identical(rownames(stats::vcov(result$wt_mod)), c("x", "sigma2_d"))

  # The estimate is the one the stack with the dummies in it gives, which is
  # the outcome model's coefficient.
  unprofiled <- ipw(fits$ps, fits$out, .data = fits$dat)
  expect_equal(
    result$estimates$estimate,
    unprofiled$estimates$estimate,
    tolerance = 1e-8
  )
  expect_equal(
    result$estimates$estimate,
    unname(stats::coef(fits$out)[["a"]]),
    tolerance = 1e-8
  )
  expect_s3_class(result, "ipw_clustered")
  expect_identical(df.residual(result), 29L)
})

test_that("the profiled delete-one variance is close to refitting without each cluster", {
  dat <- sim_within_dose()
  fits <- within_dose_fits(dat)
  result <- ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g)

  refit <- brute_jackknife(dat, dat$g, function(d, j) {
    again <- within_dose_fits(droplevels(d))
    unname(stats::coef(again$out)[["a"]])
  })

  # One Newton step and a full solve differ by the curvature of the weights in
  # the dose model's parameters: 2.6% here, and from -0.5% to 5.6% over ten
  # draws of this simulation.
  expect_equal(result$estimates$std.err, refit$se, tolerance = 0.05)
})

test_that("the profiled delete-one variance is within 2% of refits for clusters of twenty", {
  skip_on_cran()
  dat <- sim_within_dose(sizes = 20)
  fits <- within_dose_fits(dat)
  result <- ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g)

  refit <- brute_jackknife(dat, dat$g, function(d, j) {
    again <- within_dose_fits(droplevels(d))
    unname(stats::coef(again$out)[["a"]])
  })

  # Each of the thirty clusters moves the dose model less than a cluster of
  # three to seven units does, and with it the weights: the one Newton step is
  # 0.9% from the full solve here, and from -0.9% to 3.3% over ten draws of
  # this simulation, nine of them within 2%.
  expect_equal(result$estimates$std.err, refit$se, tolerance = 0.02)
})

test_that("unstabilized weights from a fixed effect per cluster match the hand stack", {
  fits <- within_dose_fits(sim_within_dose(), stabilize = FALSE)
  result <- ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g)

  hand <- within_dose_hand(fits, stabilize = FALSE)
  reference <- hand_jackknife(hand$contributions, hand$theta)
  expect_equal(unname(result$fit@theta), hand$theta, tolerance = 1e-8)
  expect_equal(
    result$estimates$std.err,
    reference$se[[which(hand$names == "a")]],
    tolerance = 1e-6
  )
  expect_identical(rownames(stats::vcov(result$wt_mod)), c("x", "sigma2_d"))
})

test_that("a fixed effect per ward is profiled out within clusters of wards", {
  dat <- sim_within_dose()
  fits <- within_dose_fits(dat, a ~ x + factor(ward))

  seen <- jk_conditions(
    ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g)
  )
  result <- seen$value
  expect_identical(seen$classes, character())
  hand <- within_dose_hand(fits, group = "ward", cluster = "g")
  reference <- hand_jackknife(hand$contributions, hand$theta)
  expect_equal(unname(result$fit@theta), hand$theta, tolerance = 1e-8)
  expect_equal(
    result$estimates$std.err,
    reference$se[[which(hand$names == "a")]],
    tolerance = 1e-6
  )
  expect_identical(rownames(stats::vcov(result$wt_mod)), c("x", "sigma2_d"))
  expect_identical(df.residual(result), 29L)

  # Clusters that split a ward leave the dummies in the stack.
  fits$dat$half <- paste(fits$dat$g, seq_len(nrow(fits$dat)) %% 2)
  split <- ipw(fits$ps, fits$out, .data = fits$dat, .cluster = half)
  expect_identical(
    rownames(stats::vcov(split$wt_mod)),
    c(names(stats::coef(fits$ps)), "sigma2_d")
  )
  expect_equal(
    split$estimates$estimate,
    result$estimates$estimate,
    tolerance = 1e-8
  )
})

test_that("robust standard errors for a fixed effect per cluster read the weights as known", {
  fits <- within_dose_fits(sim_within_dose())
  result <- ipw(
    fits$ps,
    fits$out,
    .data = fits$dat,
    .cluster = g,
    se_method = "robust"
  )

  V <- hand_robust_jackknife(fits$out, fits$dat$g)
  expect_equal(result$estimates$std.err, sqrt(V[["a", "a"]]), tolerance = 1e-8)
  expect_equal(
    result$estimates$estimate,
    unname(stats::coef(fits$out)[["a"]]),
    tolerance = 1e-8
  )
  expect_identical(result$se_method, "robust")
  expect_identical(df.residual(result), 29L)
})

test_that("units alone in their cluster have no weight from a fixed effect per cluster", {
  dat <- sim_within_dose(singles = 3)
  alone <- within_dose_alone(dat)
  ps <- stats::lm(a ~ x + factor(g), data = dat)
  rest <- stats::lm(a ~ x + factor(g), data = droplevels(dat[!alone, ]))

  # The dose model fits a unit alone in its cluster exactly, so its residual
  # says nothing about the conditional density, and the weights of the other
  # units are those from the data without it.
  settings <- list(
    marginal = list(stabilize = TRUE),
    integrated = list(stabilize = TRUE, numerator = "integrated"),
    unstabilized = list(stabilize = FALSE)
  )
  for (label in names(settings)) {
    weight_of <- function(model) {
      as.numeric(do.call(wt_ate, c(list(model), settings[[label]])))
    }
    weights <- weight_of(ps)
    expect_true(all(is.na(weights[alone])), label = label)
    expect_false(anyNA(weights[!alone]), label = label)
    expect_equal(
      weights[!alone],
      weight_of(rest),
      tolerance = 1e-10,
      label = label
    )
  }

  seen <- jk_conditions(wt_ate(ps, .exposure = dat$a, stabilize = TRUE))
  expect_true("propensity_wt_within_dropped_message" %in% seen$classes)
  withr::local_options(propensity.quiet = FALSE)
  expect_snapshot(invisible(wt_ate(ps, .exposure = dat$a, stabilize = TRUE)))
})

test_that("ipw() leaves out the units alone in their cluster and counts them", {
  dat <- sim_within_dose(singles = 3)
  alone <- within_dose_alone(dat)
  fits <- within_dose_fits(dat)
  rest <- within_dose_fits(droplevels(dat[!alone, ]))

  result <- ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g)
  reference <- ipw(rest$ps, rest$out, .data = rest$dat, .cluster = g)
  expect_equal(result$estimates, reference$estimates, tolerance = 1e-8)

  hand <- within_dose_hand(fits)
  expect_equal(
    result$estimates$std.err,
    hand_jackknife(hand$contributions, hand$theta)$se[[
      which(hand$names == "a")
    ]],
    tolerance = 1e-6
  )
  expect_identical(result$within_cluster$group, "factor(g)")
  expect_identical(result$within_cluster$n_clusters, 33L)
  expect_identical(result$within_cluster$n_clusters_used, 30L)
  expect_identical(result$within_cluster$n_units_dropped, 3L)
  expect_identical(df.residual(result), 29L)

  # A `.cluster` vector with one value per row of `.data`, or with no `.data`,
  # is read over the units that remain.
  vector <- ipw(fits$ps, fits$out, .data = fits$dat, .cluster = fits$dat$g)
  expect_equal(vector$estimates, result$estimates)
  bare <- ipw(fits$ps, fits$out, .cluster = fits$dat$g)
  expect_equal(bare$estimates, result$estimates)

  robust <- ipw(
    fits$ps,
    fits$out,
    .data = fits$dat,
    .cluster = g,
    se_method = "robust"
  )
  V <- hand_robust_jackknife(fits$out, fits$dat$g[!alone])
  expect_equal(robust$estimates$std.err, sqrt(V[["a", "a"]]), tolerance = 1e-8)
  expect_identical(robust$within_cluster, result$within_cluster)

  withr::local_options(propensity.quiet = FALSE)
  expect_message(
    ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g),
    class = "propensity_ipw_within_dropped_message"
  )
  expect_snapshot(
    invisible(ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g))
  )
  expect_snapshot(print(result))
})

test_that("ipw() leaves out units alone in their cluster without clusters that hold them", {
  dat <- sim_within_dose(singles = 3)
  alone <- within_dose_alone(dat)
  fits <- within_dose_fits(dat)
  rest <- within_dose_fits(droplevels(dat[!alone, ]))
  fits$dat$half <- paste(fits$dat$g, seq_len(nrow(fits$dat)) %% 2)
  rest$dat$half <- fits$dat$half[!alone]

  # With no clusters, or clusters that split a cluster of the model, the
  # dummies stay in the stack, and the analysis is the one of the data
  # without the units alone in their cluster.
  for (se_method in c("mestimation", "robust")) {
    seen <- jk_conditions(
      ipw(fits$ps, fits$out, .data = fits$dat, se_method = se_method)
    )
    expect_identical(seen$classes, character(), label = se_method)
    reference <- ipw(rest$ps, rest$out, .data = rest$dat, se_method = se_method)
    expect_dose_estimates(seen$value, reference, label = se_method)
    expect_null(seen$value$within_cluster)

    split <- ipw(
      fits$ps,
      fits$out,
      .data = fits$dat,
      .cluster = half,
      se_method = se_method
    )
    reference <- ipw(
      rest$ps,
      rest$out,
      .data = rest$dat,
      .cluster = half,
      se_method = se_method
    )
    expect_dose_estimates(split, reference, label = se_method)
  }

  result <- ipw(fits$ps, fits$out, .data = fits$dat)
  reference <- ipw(rest$ps, rest$out, .data = rest$dat)
  expect_identical(
    rownames(stats::vcov(result$wt_mod)),
    rownames(stats::vcov(reference$wt_mod))
  )
})

# ---- levels of one unit -------------------------------------------------------

# A unit alone in its level of a factor of a dose model is fit exactly, so it
# has no weight and the outcome model leaves it out. `ipw()` reads the
# analysis over the other units: the result is the one from the data without
# those units, whatever factor holds them and whatever the clusters are.

test_that("ipw() leaves out a unit alone in its level of a covariate factor", {
  dat <- sim_dose_lone_level()
  alone <- seq_len(nrow(dat)) == 7L
  settings <- list(
    marginal = list(),
    integrated = list(numerator = "integrated")
  )
  for (setting in names(settings)) {
    fits <- within_dose_fits(
      dat,
      a ~ x + race,
      weight_args = settings[[setting]]
    )
    rest <- within_dose_fits(
      dat[!alone, ],
      a ~ x + race,
      weight_args = settings[[setting]]
    )
    expect_identical(which(is.na(fits$dat$w)), 7L)

    for (se_method in c("mestimation", "robust")) {
      label <- paste(setting, se_method)
      seen <- jk_conditions(
        ipw(fits$ps, fits$out, .data = fits$dat, se_method = se_method)
      )
      expect_identical(seen$classes, character(), label = label)
      reference <- ipw(
        rest$ps,
        rest$out,
        .data = rest$dat,
        se_method = se_method
      )
      expect_dose_estimates(seen$value, reference, label = label)

      clustered <- ipw(
        fits$ps,
        fits$out,
        .data = fits$dat,
        .cluster = site,
        se_method = se_method
      )
      reference <- ipw(
        rest$ps,
        rest$out,
        .data = rest$dat,
        .cluster = site,
        se_method = se_method
      )
      expect_dose_estimates(clustered, reference, label = label)
      expect_null(clustered$within_cluster)
    }

    # The stack has no column for the level of one unit, and the model is read
    # the same way with no `.data`.
    result <- ipw(fits$ps, fits$out, .data = fits$dat)
    reference <- ipw(rest$ps, rest$out, .data = rest$dat)
    expect_identical(
      rownames(stats::vcov(result$wt_mod)),
      rownames(stats::vcov(reference$wt_mod)),
      label = setting
    )
    bare <- ipw(fits$ps, fits$out)
    expect_dose_estimates(bare, reference, label = setting)
  }
})

test_that("ipw() leaves out a unit alone in the reference level of a factor", {
  dat <- sim_dose_lone_level(lead = TRUE)
  alone <- seq_len(nrow(dat)) == 7L
  fits <- within_dose_fits(dat, a ~ x + race)
  rest <- within_dose_fits(droplevels(dat[!alone, ]), a ~ x + race)

  # Without the unit, the intercept is the sum of the other levels'
  # indicators, so one of them is left out and the coefficients are read
  # again from the fitted values, which the unit does not move.
  for (se_method in c("mestimation", "robust")) {
    seen <- jk_conditions(
      ipw(fits$ps, fits$out, .data = fits$dat, se_method = se_method)
    )
    expect_identical(seen$classes, character(), label = se_method)
    reference <- ipw(rest$ps, rest$out, .data = rest$dat, se_method = se_method)
    expect_dose_estimates(seen$value, reference, label = se_method)
  }
})

test_that("ipw() leaves out units alone in their levels of two factors", {
  dat <- sim_dose_lone_level()
  alone <- seq_len(nrow(dat)) %in% c(7L, 11L)
  fits <- within_dose_fits(dat, a ~ x + race + shift)
  rest <- within_dose_fits(dat[!alone, ], a ~ x + race + shift)
  expect_identical(which(is.na(fits$dat$w)), c(7L, 11L))

  for (se_method in c("mestimation", "robust")) {
    seen <- jk_conditions(
      ipw(
        fits$ps,
        fits$out,
        .data = fits$dat,
        .cluster = site,
        se_method = se_method
      )
    )
    expect_identical(seen$classes, character(), label = se_method)
    reference <- ipw(
      rest$ps,
      rest$out,
      .data = rest$dat,
      .cluster = site,
      se_method = se_method
    )
    expect_dose_estimates(seen$value, reference, label = se_method)
  }
})

test_that("ipw() profiles a fixed effect per cluster beside a unit alone in another factor", {
  dat <- sim_within_dose()
  dat$shift <- withr::with_seed(
    5301,
    sample(c("day", "night"), nrow(dat), replace = TRUE)
  )
  dat$shift[[5]] <- "swing"
  fits <- within_dose_fits(dat, a ~ x + factor(g) + shift)
  rest <- within_dose_fits(dat[-5, ], a ~ x + factor(g) + shift)
  expect_identical(which(is.na(fits$dat$w)), 5L)

  for (se_method in c("mestimation", "robust")) {
    seen <- jk_conditions(
      ipw(
        fits$ps,
        fits$out,
        .data = fits$dat,
        .cluster = g,
        se_method = se_method
      )
    )
    expect_identical(
      seen$classes,
      "propensity_ipw_within_dropped_message",
      label = se_method
    )
    result <- seen$value
    reference <- ipw(
      rest$ps,
      rest$out,
      .data = rest$dat,
      .cluster = g,
      se_method = se_method
    )
    expect_dose_estimates(result, reference, label = se_method)

    # The unit's cluster keeps its other units, so every cluster is used.
    expect_identical(result$within_cluster$group, "factor(g)")
    expect_identical(result$within_cluster$n_clusters, 30L)
    expect_identical(result$within_cluster$n_clusters_used, 30L)
    expect_identical(result$within_cluster$n_units_dropped, 1L)
  }
  result <- ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g)
  expect_identical(
    rownames(stats::vcov(result$wt_mod)),
    c("x", "shiftnight", "sigma2_d")
  )

  withr::local_options(propensity.quiet = FALSE)
  expect_snapshot(
    invisible(ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g))
  )
})

test_that("the joint route refuses a dose model with a unit alone in its level", {
  dat <- sim_dose_lone_level(n = 400)
  dat$z <- withr::with_seed(
    5401,
    stats::rbinom(400, 1, stats::plogis(0.3 * dat$x))
  )
  ps_z <- stats::glm(z ~ x, data = dat, family = stats::binomial())
  ps_a <- stats::lm(a ~ z * x + race, data = dat)
  dat$w <- wt_joint(
    wt_ate(ps_z),
    wt_ate(ps_a),
    exposure_type = c("binary", "continuous")
  )
  out <- stats::lm(y ~ z + a, data = dat, weights = w)

  expect_error(
    ipw(joint_wt_models(z = ps_z, a = ps_a), out),
    class = "propensity_ipw_within_dose_alone_error"
  )
  expect_snapshot(
    ipw(joint_wt_models(z = ps_z, a = ps_a), out),
    error = TRUE
  )

  # With two factors that each leave a unit alone, both are named.
  ps_two <- stats::lm(a ~ z * x + race + shift, data = dat)
  dat$w <- wt_joint(
    wt_ate(ps_z),
    wt_ate(ps_two),
    exposure_type = c("binary", "continuous")
  )
  out <- stats::lm(y ~ z + a, data = dat, weights = w)
  expect_snapshot(
    ipw(joint_wt_models(z = ps_z, a = ps_two), out),
    error = TRUE
  )
})

# Weights built from the fitted values of a dose model give a unit alone in
# its level a weight, so the outcome model keeps it, and `ipw()` keeps it too.
# The analysis is then the one of the same fit with the factor written as
# indicator columns, which leave no unit alone in a level of a factor.

test_that("ipw() keeps a unit alone in its level of a covariate factor when it has a weight", {
  coded <- within_dose_indicators(sim_dose_lone_level(), "race")
  fits <- within_dose_fitted_fits(coded$dat, a ~ x + race)
  indicators <- stats::lm(
    stats::reformulate(c("x", coded$labels), response = "a"),
    data = fits$dat
  )
  expect_false(anyNA(fits$dat$w))
  expect_identical(stats::nobs(fits$out), 200L)

  calls <- list(
    none = list(),
    site = list(.cluster = quote(site)),
    robust = list(se_method = "robust")
  )
  results <- list()
  for (label in names(calls)) {
    seen <- jk_conditions(
      do.call(ipw, c(list(fits$ps, fits$out, .data = fits$dat), calls[[label]]))
    )
    reference <- jk_conditions(
      do.call(
        ipw,
        c(list(indicators, fits$out, .data = fits$dat), calls[[label]])
      )
    )
    expect_identical(seen$classes, reference$classes, label = label)
    expect_dose_estimates(seen$value, reference$value, label = label)
    expect_null(seen$value$within_cluster)
    results[[label]] <- seen$value
  }
  bare <- jk_conditions(ipw(fits$ps, fits$out))
  expect_dose_estimates(bare$value, results$none)

  # The estimate and standard errors the route gave before it read units alone
  # in a level.
  expect_equal(results$none$estimates$estimate, 1.0371078, tolerance = 1e-7)
  expect_equal(results$none$estimates$std.err, 0.0886440, tolerance = 1e-6)
  expect_equal(results$site$estimates$std.err, 0.1056777, tolerance = 1e-6)
  expect_equal(results$robust$estimates$std.err, 0.1012555, tolerance = 1e-6)
})

test_that("ipw() keeps units alone in their cluster when they have a weight", {
  coded <- within_dose_indicators(sim_within_dose(singles = 3), "g")
  fits <- within_dose_fitted_fits(coded$dat, a ~ x + factor(g))
  indicators <- stats::lm(
    stats::reformulate(c("x", coded$labels), response = "a"),
    data = fits$dat
  )
  expect_false(anyNA(fits$dat$w))

  calls <- list(
    none = list(),
    cluster = list(.cluster = quote(g)),
    robust = list(se_method = "robust"),
    robust_cluster = list(.cluster = quote(g), se_method = "robust")
  )
  for (label in names(calls)) {
    seen <- jk_conditions(
      do.call(ipw, c(list(fits$ps, fits$out, .data = fits$dat), calls[[label]]))
    )
    reference <- jk_conditions(
      do.call(
        ipw,
        c(list(indicators, fits$out, .data = fits$dat), calls[[label]])
      )
    )
    expect_identical(seen$classes, reference$classes, label = label)
    expect_dose_estimates(seen$value, reference$value, label = label)
    expect_null(seen$value$within_cluster)
  }
  bare <- ipw(fits$ps, fits$out, .cluster = fits$dat$g)
  reference <- ipw(indicators, fits$out, .cluster = fits$dat$g)
  expect_dose_estimates(bare, reference)
})

test_that("ipw() reads which units alone in their level have a weight from the outcome model", {
  dat <- sim_dose_lone_level()
  ps <- stats::lm(a ~ x + race, data = dat)

  # A unit alone in its level that has a weight but no outcome is left out by
  # the outcome model for its outcome, which the refusal of the rows names.
  fitted_weights <- wt_ate(
    stats::fitted(ps),
    .exposure = dat$a,
    exposure_type = "continuous"
  )
  missing_y <- dat
  missing_y$w <- fitted_weights
  missing_y$y[[7]] <- NA
  out <- stats::lm(y ~ a, data = missing_y, weights = w)
  for (se_method in c("mestimation", "robust")) {
    expect_error(
      ipw(ps, out, .data = missing_y, se_method = se_method),
      class = "propensity_ipw_rows_mismatch_error",
      label = se_method
    )
  }
  expect_error(ipw(ps, out), class = "propensity_ipw_rows_mismatch_error")

  # Weights written in the call as an expression are not read again, and the
  # units the outcome model left out are taken to have no weight.
  dat$w <- wt_ate(ps)
  column <- stats::lm(y ~ a, data = dat, weights = w)
  inline <- stats::lm(y ~ a, data = dat, weights = wt_ate(ps))
  reference <- ipw(ps, column, .data = dat)
  expect_dose_estimates(ipw(ps, inline, .data = dat), reference)
  expect_dose_estimates(ipw(ps, inline), reference)

  # An outcome model given other rows than the dose model pairs no unit of
  # one with a row of the other, and the rows are refused.
  short <- stats::lm(y ~ a, data = dat[-1, ], weights = w)
  expect_error(ipw(ps, short), class = "propensity_ipw_rows_mismatch_error")
})

# An outcome model fit to the data without the rows whose weight is missing,
# or with those rows left out by its `subset`, was given every unit of the
# dose model but those alone in their level. `ipw()` reads those units as left
# out, as it does where the outcome model left them out for their missing
# weight, and the result is the same.

test_that("ipw() reads units alone as left out of an outcome model fit without them", {
  dat <- sim_dose_lone_level()
  ps <- stats::lm(a ~ x + race, data = dat)
  dat$w <- wt_ate(ps)
  kept <- dat[!is.na(dat$w), ]
  column <- stats::lm(y ~ a, data = dat, weights = w)
  outcomes <- list(
    filtered = stats::lm(y ~ a, data = kept, weights = w),
    subset = stats::lm(y ~ a, data = dat, weights = w, subset = !is.na(w))
  )
  datas <- list(filtered = kept, full = dat)

  for (form in names(outcomes)) {
    out <- outcomes[[form]]
    expect_identical(stats::nobs(out), 199L)
    expect_null(out$na.action)
    for (se_method in c("mestimation", "robust")) {
      reference <- jk_conditions(
        ipw(ps, column, .data = dat, se_method = se_method)
      )
      clustered_reference <- ipw(
        ps,
        column,
        .data = dat,
        .cluster = site,
        se_method = se_method
      )
      for (data_form in names(datas)) {
        label <- paste(form, se_method, data_form)
        seen <- jk_conditions(
          ipw(ps, out, .data = datas[[data_form]], se_method = se_method)
        )
        expect_identical(seen$classes, reference$classes, label = label)
        expect_dose_estimates(seen$value, reference$value, label = label)
        expect_equal(
          seen$value$estimates$estimate,
          stats::coef(out)[["a"]],
          tolerance = 1e-10,
          label = label
        )
        clustered <- ipw(
          ps,
          out,
          .data = datas[[data_form]],
          .cluster = site,
          se_method = se_method
        )
        expect_dose_estimates(clustered, clustered_reference, label = label)
      }
      bare <- jk_conditions(ipw(ps, out, se_method = se_method))
      label <- paste(form, se_method, "no .data")
      expect_identical(bare$classes, reference$classes, label = label)
      expect_dose_estimates(bare$value, reference$value, label = label)
    }
  }

  # The estimate and standard errors of the outcome model fit to every row,
  # which leaves out the unit alone for its missing weight.
  out <- outcomes$filtered
  result <- ipw(ps, out, .data = kept)
  expect_equal(result$estimates$estimate, 1.04122837, tolerance = 1e-8)
  expect_equal(result$estimates$std.err, 0.08863131, tolerance = 1e-6)
  clustered <- ipw(ps, out, .data = kept, .cluster = site)
  expect_equal(clustered$estimates$std.err, 0.10649305, tolerance = 1e-6)
  robust <- ipw(ps, out, .data = kept, se_method = "robust")
  expect_equal(robust$estimates$std.err, 0.10146458, tolerance = 1e-6)
  expect_identical(
    rownames(stats::vcov(result$wt_mod)),
    rownames(stats::vcov(ipw(ps, column, .data = dat)$wt_mod))
  )
})

test_that("ipw() reads units alone in their cluster as left out of an outcome model fit without them", {
  dat <- sim_within_dose(singles = 3)
  ps <- stats::lm(a ~ x + factor(g), data = dat)
  dat$w <- wt_ate(ps)
  kept <- dat[!is.na(dat$w), ]
  column <- stats::lm(y ~ a, data = dat, weights = w)
  outcomes <- list(
    filtered = stats::lm(y ~ a, data = kept, weights = w),
    subset = stats::lm(y ~ a, data = dat, weights = w, subset = !is.na(w))
  )
  datas <- list(filtered = kept, full = dat)

  for (form in names(outcomes)) {
    out <- outcomes[[form]]
    expect_identical(stats::nobs(out), 150L)
    for (se_method in c("mestimation", "robust")) {
      reference <- jk_conditions(
        ipw(ps, column, .data = dat, .cluster = g, se_method = se_method)
      )
      unprofiled_reference <- ipw(
        ps,
        column,
        .data = dat,
        se_method = se_method
      )
      for (data_form in names(datas)) {
        label <- paste(form, se_method, data_form)
        seen <- jk_conditions(
          ipw(
            ps,
            out,
            .data = datas[[data_form]],
            .cluster = g,
            se_method = se_method
          )
        )
        expect_identical(seen$classes, reference$classes, label = label)
        expect_dose_estimates(seen$value, reference$value, label = label)
        expect_identical(
          seen$value$within_cluster,
          reference$value$within_cluster,
          label = label
        )
        unprofiled <- ipw(
          ps,
          out,
          .data = datas[[data_form]],
          se_method = se_method
        )
        expect_dose_estimates(unprofiled, unprofiled_reference, label = label)
      }
      label <- paste(form, se_method, "no .data")
      bare <- jk_conditions(
        ipw(ps, out, .cluster = kept$g, se_method = se_method)
      )
      expect_identical(bare$classes, reference$classes, label = label)
      expect_dose_estimates(bare$value, reference$value, label = label)
      bare <- ipw(ps, out, se_method = se_method)
      expect_dose_estimates(bare, unprofiled_reference, label = label)
    }
  }

  result <- ipw(ps, outcomes$filtered, .data = kept, .cluster = g)
  expect_equal(result$estimates$estimate, 0.87805865, tolerance = 1e-8)
  expect_equal(result$estimates$std.err, 0.08004523, tolerance = 1e-6)
  expect_identical(result$within_cluster$n_units_dropped, 3L)
  robust <- ipw(
    ps,
    outcomes$filtered,
    .data = kept,
    .cluster = g,
    se_method = "robust"
  )
  expect_equal(robust$estimates$std.err, 0.06641985, tolerance = 1e-6)
})

test_that("an outcome model fit without units alone still has to hold the other units", {
  dat <- sim_dose_lone_level()
  ps <- stats::lm(a ~ x + race, data = dat)

  # Weights from the fitted values give the unit alone a weight. An outcome
  # model fit without another unit has as many rows as the units less the
  # unit alone, and the rows it holds are refused for the doses that differ.
  dat$w <- wt_ate(
    stats::fitted(ps),
    .exposure = dat$a,
    exposure_type = "continuous"
  )
  short <- dat[-1, ]
  out <- stats::lm(y ~ a, data = short, weights = w)
  for (se_method in c("mestimation", "robust")) {
    expect_error(
      ipw(ps, out, se_method = se_method),
      "differs between them in 6 of those rows",
      class = "propensity_ipw_rows_mismatch_error",
      label = se_method
    )
    expect_error(
      ipw(ps, out, .data = short, se_method = se_method),
      "differs between them in 6 of those rows",
      class = "propensity_ipw_rows_mismatch_error",
      label = se_method
    )
  }

  # Any other number of rows is refused as before.
  dat$w <- wt_ate(ps)
  kept <- dat[!is.na(dat$w), ]
  fewer <- stats::lm(y ~ a, data = kept[-1, ], weights = w)
  for (se_method in c("mestimation", "robust")) {
    expect_error(
      ipw(ps, fewer, se_method = se_method),
      class = "propensity_ipw_rows_mismatch_error",
      label = se_method
    )
  }

  # So is a missing outcome among the rows the outcome model was given.
  missing_y <- kept
  missing_y$y[[20]] <- NA
  for (na_action in list(stats::na.omit, stats::na.exclude)) {
    out <- stats::lm(
      y ~ a,
      data = missing_y,
      weights = w,
      na.action = na_action
    )
    expect_error(
      ipw(ps, out),
      "fit to 200 observations and `outcome_mod` to 198",
      class = "propensity_ipw_rows_mismatch_error"
    )
    expect_error(
      ipw(ps, out, .data = missing_y, se_method = "robust"),
      class = "propensity_ipw_rows_mismatch_error"
    )
  }
})

test_that("an outcome model fit without units alone is refused where units left out are", {
  # The numerator model was fit to the unit left out.
  dat <- sim_dose_lone_level()
  ps <- stats::lm(a ~ x + race, data = dat)
  dat$w <- wt_ate(ps, stabilize = stats::lm(a ~ 1, data = dat))
  kept <- dat[!is.na(dat$w), ]
  out <- stats::lm(y ~ a, data = kept, weights = w)
  expect_error(
    ipw(ps, out, .data = kept),
    class = "propensity_ipw_within_dose_numerator_error"
  )
  expect_error(
    ipw(ps, out, .data = dat),
    class = "propensity_ipw_within_dose_numerator_error"
  )
  expect_error(
    ipw(ps, out),
    class = "propensity_ipw_within_dose_numerator_error"
  )
  robust <- ipw(ps, out, .data = kept, se_method = "robust")
  expect_equal(
    robust$estimates$estimate,
    stats::coef(out)[["a"]],
    tolerance = 1e-10
  )

  # The other treatment model of the joint route was fit to the unit left out.
  dat <- sim_dose_lone_level(n = 400)
  dat$z <- withr::with_seed(
    5401,
    stats::rbinom(400, 1, stats::plogis(0.3 * dat$x))
  )
  ps_z <- stats::glm(z ~ x, data = dat, family = stats::binomial())
  ps_a <- stats::lm(a ~ z * x + race, data = dat)
  dat$w <- wt_joint(
    wt_ate(ps_z),
    wt_ate(ps_a),
    exposure_type = c("binary", "continuous")
  )
  kept <- dat[!is.na(dat$w), ]
  outcomes <- list(
    filtered = stats::lm(y ~ z + a, data = kept, weights = w),
    subset = stats::lm(y ~ z + a, data = dat, weights = w, subset = !is.na(w))
  )
  for (form in names(outcomes)) {
    expect_error(
      ipw(joint_wt_models(z = ps_z, a = ps_a), outcomes[[form]]),
      "alone in its level",
      class = "propensity_ipw_within_dose_alone_error",
      label = form
    )
    expect_error(
      ipw(joint_wt_models(z = ps_z, a = ps_a), outcomes[[form]], .data = kept),
      class = "propensity_ipw_within_dose_alone_error",
      label = form
    )
  }
})

# A dose model fit with the default `na.omit` to data with a missing
# covariate analyzes fewer rows than it was given, and the weights built from
# it can only be attached to the rows it analyzed. The outcome model is then
# given as many rows as the dose model analyzed, or those less the units
# alone, or, from an `na.exclude` fit, every row the dose model was given.
# Each is read as the same dose model fit to the rows it analyzed.

test_that("ipw() reads a unit alone as left out where the dose model left out a row itself", {
  dat <- sim_dose_lone_level()
  dat$x[[50]] <- NA
  analyzed <- dat[!is.na(dat$x), ]
  ps <- stats::lm(a ~ x + race, data = dat)
  expect_identical(stats::nobs(ps), 199L)
  reference_ps <- stats::lm(a ~ x + race, data = analyzed)
  analyzed$w <- wt_ate(ps)
  expect_identical(which(is.na(analyzed$w)), 7L)
  column <- stats::lm(y ~ a, data = analyzed, weights = w)
  kept <- analyzed[!is.na(analyzed$w), ]
  exclude <- stats::lm(a ~ x + race, data = dat, na.action = stats::na.exclude)
  padded <- dat
  padded$w <- wt_ate(exclude)
  expect_identical(which(is.na(padded$w)), c(7L, 50L))
  missing_y <- analyzed
  missing_y$y[[7]] <- NA

  cases <- list(
    "the rows analyzed" = list(
      ps = ps,
      out = column,
      datas = list(analyzed = analyzed, full = dat)
    ),
    filtered = list(
      ps = ps,
      out = stats::lm(y ~ a, data = kept, weights = w),
      datas = list(filtered = kept, analyzed = analyzed, full = dat)
    ),
    subset = list(
      ps = ps,
      out = stats::lm(y ~ a, data = analyzed, weights = w, subset = !is.na(w)),
      datas = list(analyzed = analyzed, full = dat)
    ),
    inline = list(
      ps = ps,
      out = stats::lm(y ~ a, data = analyzed, weights = wt_ate(ps)),
      datas = list(analyzed = analyzed, full = dat)
    ),
    "missing outcome, na.omit" = list(
      ps = ps,
      out = stats::lm(y ~ a, data = missing_y, weights = w),
      datas = list(analyzed = missing_y)
    ),
    "missing outcome, na.exclude" = list(
      ps = ps,
      out = stats::lm(
        y ~ a,
        data = missing_y,
        weights = w,
        na.action = stats::na.exclude
      ),
      datas = list(analyzed = missing_y)
    ),
    "missing outcome, filtered" = list(
      ps = ps,
      out = stats::lm(
        y ~ a,
        data = missing_y[!is.na(missing_y$y), ],
        weights = w
      ),
      datas = list(analyzed = missing_y)
    ),
    "na.exclude, padded" = list(
      ps = exclude,
      out = stats::lm(y ~ a, data = padded, weights = w),
      datas = list(full = padded)
    ),
    "na.exclude, the rows analyzed" = list(
      ps = exclude,
      out = column,
      datas = list(analyzed = analyzed, full = padded)
    )
  )

  for (se_method in c("mestimation", "robust")) {
    reference <- jk_conditions(
      ipw(reference_ps, column, .data = analyzed, se_method = se_method)
    )
    clustered_reference <- ipw(
      reference_ps,
      column,
      .data = analyzed,
      .cluster = site,
      se_method = se_method
    )
    for (form in names(cases)) {
      case <- cases[[form]]
      for (data_form in names(case$datas)) {
        label <- paste(form, se_method, data_form)
        seen <- jk_conditions(
          ipw(
            case$ps,
            case$out,
            .data = case$datas[[data_form]],
            se_method = se_method
          )
        )
        expect_identical(seen$classes, reference$classes, label = label)
        expect_dose_estimates(seen$value, reference$value, label = label)
        expect_equal(
          seen$value$estimates$estimate,
          stats::coef(case$out)[["a"]],
          tolerance = 1e-10,
          label = label
        )
        clustered <- ipw(
          case$ps,
          case$out,
          .data = case$datas[[data_form]],
          .cluster = site,
          se_method = se_method
        )
        expect_dose_estimates(clustered, clustered_reference, label = label)
      }
      label <- paste(form, se_method, "no .data")
      bare <- jk_conditions(ipw(case$ps, case$out, se_method = se_method))
      expect_identical(bare$classes, reference$classes, label = label)
      expect_dose_estimates(bare$value, reference$value, label = label)
    }
  }

  # The estimate and standard errors of the outcome model refit without the
  # row the dose model left out and without the unit alone.
  result <- ipw(ps, column, .data = analyzed)
  expect_equal(result$estimates$estimate, 1.04241399, tolerance = 1e-8)
  expect_equal(result$estimates$std.err, 0.09162302, tolerance = 1e-6)
  clustered <- ipw(ps, column, .data = analyzed, .cluster = site)
  expect_equal(clustered$estimates$std.err, 0.10885477, tolerance = 1e-6)
  robust <- ipw(ps, column, .data = analyzed, se_method = "robust")
  expect_equal(robust$estimates$std.err, 0.10457812, tolerance = 1e-6)

  # Weights from the fitted values give the unit alone a weight, and the
  # analysis keeps it.
  analyzed$w <- wt_ate(
    stats::fitted(ps),
    .exposure = analyzed$a,
    exposure_type = "continuous"
  )
  out <- stats::lm(y ~ a, data = analyzed, weights = w)
  for (se_method in c("mestimation", "robust")) {
    reference <- jk_conditions(
      ipw(reference_ps, out, .data = analyzed, se_method = se_method)
    )
    for (data_form in c("analyzed", "full", "none")) {
      label <- paste("fitted values", se_method, data_form)
      seen <- jk_conditions(switch(
        data_form,
        analyzed = ipw(ps, out, .data = analyzed, se_method = se_method),
        full = ipw(ps, out, .data = dat, se_method = se_method),
        none = ipw(ps, out, se_method = se_method)
      ))
      expect_identical(seen$classes, reference$classes, label = label)
      expect_dose_estimates(seen$value, reference$value, label = label)
    }
  }
})

test_that("ipw() reads units alone in their cluster as left out where the dose model left out a row itself", {
  dat <- sim_within_dose(singles = 3)
  dat$x[[10]] <- NA
  analyzed <- dat[!is.na(dat$x), ]
  ps <- stats::lm(a ~ x + factor(g), data = dat)
  expect_identical(stats::nobs(ps), 152L)
  reference_ps <- stats::lm(a ~ x + factor(g), data = analyzed)
  analyzed$w <- wt_ate(ps)
  expect_identical(which(is.na(analyzed$w)), 150:152)
  column <- stats::lm(y ~ a, data = analyzed, weights = w)
  kept <- analyzed[!is.na(analyzed$w), ]
  exclude <- stats::lm(
    a ~ x + factor(g),
    data = dat,
    na.action = stats::na.exclude
  )
  padded <- dat
  padded$w <- wt_ate(exclude)
  missing_y <- analyzed
  missing_y$y[[151]] <- NA

  cases <- list(
    "the rows analyzed" = list(
      ps = ps,
      out = column,
      datas = list(analyzed = analyzed, full = dat)
    ),
    filtered = list(
      ps = ps,
      out = stats::lm(y ~ a, data = kept, weights = w),
      datas = list(filtered = kept, analyzed = analyzed, full = dat)
    ),
    subset = list(
      ps = ps,
      out = stats::lm(y ~ a, data = analyzed, weights = w, subset = !is.na(w)),
      datas = list(analyzed = analyzed, full = dat)
    ),
    inline = list(
      ps = ps,
      out = stats::lm(y ~ a, data = analyzed, weights = wt_ate(ps)),
      datas = list(analyzed = analyzed, full = dat)
    ),
    "missing outcome, na.omit" = list(
      ps = ps,
      out = stats::lm(y ~ a, data = missing_y, weights = w),
      datas = list(analyzed = missing_y)
    ),
    "missing outcome, na.exclude" = list(
      ps = ps,
      out = stats::lm(
        y ~ a,
        data = missing_y,
        weights = w,
        na.action = stats::na.exclude
      ),
      datas = list(analyzed = missing_y)
    ),
    "na.exclude, padded" = list(
      ps = exclude,
      out = stats::lm(y ~ a, data = padded, weights = w),
      datas = list(full = padded)
    ),
    "na.exclude, the rows analyzed" = list(
      ps = exclude,
      out = column,
      datas = list(analyzed = analyzed, full = padded)
    )
  )

  for (se_method in c("mestimation", "robust")) {
    reference <- jk_conditions(
      ipw(
        reference_ps,
        column,
        .data = analyzed,
        .cluster = g,
        se_method = se_method
      )
    )
    unprofiled_reference <- ipw(
      reference_ps,
      column,
      .data = analyzed,
      se_method = se_method
    )
    for (form in names(cases)) {
      case <- cases[[form]]
      for (data_form in names(case$datas)) {
        label <- paste(form, se_method, data_form)
        seen <- jk_conditions(
          ipw(
            case$ps,
            case$out,
            .data = case$datas[[data_form]],
            .cluster = g,
            se_method = se_method
          )
        )
        expect_identical(seen$classes, reference$classes, label = label)
        expect_dose_estimates(seen$value, reference$value, label = label)
        expect_identical(
          seen$value$within_cluster,
          reference$value$within_cluster,
          label = label
        )
        expect_equal(
          seen$value$estimates$estimate,
          stats::coef(case$out)[["a"]],
          tolerance = 1e-10,
          label = label
        )
        unprofiled <- ipw(
          case$ps,
          case$out,
          .data = case$datas[[data_form]],
          se_method = se_method
        )
        expect_dose_estimates(unprofiled, unprofiled_reference, label = label)
      }
      label <- paste(form, se_method, "no .data")
      bare <- jk_conditions(
        ipw(case$ps, case$out, .cluster = kept$g, se_method = se_method)
      )
      expect_identical(bare$classes, reference$classes, label = label)
      expect_dose_estimates(bare$value, reference$value, label = label)
      bare <- ipw(case$ps, case$out, se_method = se_method)
      expect_dose_estimates(bare, unprofiled_reference, label = label)
    }
  }

  result <- ipw(ps, column, .data = analyzed, .cluster = g)
  expect_equal(result$estimates$estimate, 0.87826970, tolerance = 1e-8)
  expect_equal(result$estimates$std.err, 0.08168505, tolerance = 1e-6)
  expect_identical(result$within_cluster$n_units_dropped, 3L)
  unprofiled <- ipw(ps, column, .data = analyzed)
  expect_equal(unprofiled$estimates$std.err, 0.12850224, tolerance = 1e-6)

  # Weights from the fitted values give the units alone a weight, and the
  # analysis keeps them.
  analyzed$w <- wt_ate(
    stats::fitted(ps),
    .exposure = analyzed$a,
    exposure_type = "continuous"
  )
  out <- stats::lm(y ~ a, data = analyzed, weights = w)
  for (se_method in c("mestimation", "robust")) {
    reference <- jk_conditions(
      ipw(reference_ps, out, .data = analyzed, se_method = se_method)
    )
    for (data_form in c("analyzed", "full", "none")) {
      label <- paste("fitted values", se_method, data_form)
      seen <- jk_conditions(switch(
        data_form,
        analyzed = ipw(ps, out, .data = analyzed, se_method = se_method),
        full = ipw(ps, out, .data = dat, se_method = se_method),
        none = ipw(ps, out, se_method = se_method)
      ))
      expect_identical(seen$classes, reference$classes, label = label)
      expect_dose_estimates(seen$value, reference$value, label = label)
    }
  }
})

test_that("a gam dose model that left out a row itself is read as lm is", {
  skip_if_not_installed("mgcv")
  dat <- sim_dose_lone_level()
  dat$race <- factor(dat$race)
  dat$x[[50]] <- NA
  analyzed <- dat[!is.na(dat$x), ]
  ps_lm <- stats::lm(a ~ x + race, data = dat)
  ps_gam <- mgcv::gam(a ~ x + race, data = dat)
  analyzed$w <- wt_ate(ps_gam)
  expect_equal(as.numeric(analyzed$w), as.numeric(wt_ate(ps_lm)))
  expect_identical(which(is.na(analyzed$w)), 7L)
  kept <- analyzed[!is.na(analyzed$w), ]
  outcomes <- list(
    "the rows analyzed" = stats::lm(y ~ a, data = analyzed, weights = w),
    filtered = stats::lm(y ~ a, data = kept, weights = w)
  )
  for (form in names(outcomes)) {
    out <- outcomes[[form]]
    for (se_method in c("mestimation", "robust")) {
      label <- paste(form, se_method)
      expect_dose_estimates(
        ipw(ps_gam, out, .data = analyzed, se_method = se_method),
        ipw(ps_lm, out, .data = analyzed, se_method = se_method),
        label = label
      )
      expect_dose_estimates(
        ipw(ps_gam, out, .data = dat, .cluster = site, se_method = se_method),
        ipw(ps_lm, out, .data = dat, .cluster = site, se_method = se_method),
        label = label
      )
      expect_dose_estimates(
        ipw(ps_gam, out, se_method = se_method),
        ipw(ps_lm, out, se_method = se_method),
        label = label
      )
    }
  }
  result <- ipw(ps_gam, outcomes[[1]], .data = analyzed)
  expect_equal(result$estimates$estimate, 1.04241399, tolerance = 1e-8)
  expect_equal(result$estimates$std.err, 0.09162302, tolerance = 1e-6)
})

test_that("a dose model that left out a row itself still needs the outcome of every other unit", {
  dat <- sim_dose_lone_level()
  dat$x[[50]] <- NA
  analyzed <- dat[!is.na(dat$x), ]
  ps <- stats::lm(a ~ x + race, data = dat)
  analyzed$w <- wt_ate(ps)

  # A missing outcome on a unit that is not alone, left out by the outcome
  # model, with the weights in a column or written inline.
  missing_y <- analyzed
  missing_y$y[[20]] <- NA
  outcomes <- list(
    na.omit = stats::lm(y ~ a, data = missing_y, weights = w),
    na.exclude = stats::lm(
      y ~ a,
      data = missing_y,
      weights = w,
      na.action = stats::na.exclude
    ),
    inline = stats::lm(y ~ a, data = missing_y, weights = wt_ate(ps))
  )
  for (form in names(outcomes)) {
    out <- outcomes[[form]]
    expect_error(
      ipw(ps, out),
      "fit to 199 observations and `outcome_mod` to 197",
      class = "propensity_ipw_rows_mismatch_error",
      label = form
    )
    for (se_method in c("mestimation", "robust")) {
      expect_error(
        ipw(ps, out, .data = missing_y, se_method = se_method),
        class = "propensity_ipw_rows_mismatch_error",
        label = paste(form, se_method)
      )
    }
  }

  # The same for units alone in their cluster.
  dat <- sim_within_dose(singles = 3)
  dat$x[[10]] <- NA
  analyzed <- dat[!is.na(dat$x), ]
  ps <- stats::lm(a ~ x + factor(g), data = dat)
  analyzed$w <- wt_ate(ps)
  missing_y <- analyzed
  missing_y$y[[20]] <- NA
  out <- stats::lm(y ~ a, data = missing_y, weights = w)
  expect_error(
    ipw(ps, out),
    "fit to 152 observations and `outcome_mod` to 148",
    class = "propensity_ipw_rows_mismatch_error"
  )
  for (se_method in c("mestimation", "robust")) {
    expect_error(
      ipw(ps, out, .data = missing_y, .cluster = g, se_method = se_method),
      class = "propensity_ipw_rows_mismatch_error",
      label = se_method
    )
  }

  # Weights from the fitted values give the units alone a weight, so an
  # outcome model fit without another unit holds the units in other rows,
  # and the doses that differ are reported.
  analyzed$w <- wt_ate(
    stats::fitted(ps),
    .exposure = analyzed$a,
    exposure_type = "continuous"
  )
  short <- analyzed[-1, ]
  out <- stats::lm(y ~ a, data = short, weights = w)
  for (se_method in c("mestimation", "robust")) {
    expect_error(
      ipw(ps, out, se_method = se_method),
      class = "propensity_ipw_rows_mismatch_error",
      label = se_method
    )
    expect_error(
      ipw(ps, out, .data = short, .cluster = g, se_method = se_method),
      class = "propensity_ipw_rows_mismatch_error",
      label = se_method
    )
  }
})

test_that("the rows refusal beside units left out counts the units the dose model was fit to", {
  # Weights from the fitted values give the units alone a weight, so an
  # outcome model fit without as many other units holds the units in other
  # rows. The refusal counts the units of the dose model with those alone.
  dat <- sim_dose_lone_level()
  ps <- stats::lm(a ~ x + race, data = dat)
  dat$w <- wt_ate(
    stats::fitted(ps),
    .exposure = dat$a,
    exposure_type = "continuous"
  )
  short <- dat[-1, ]
  out <- stats::lm(y ~ a, data = short, weights = w)
  for (se_method in c("mestimation", "robust")) {
    expect_error(
      ipw(ps, out, se_method = se_method),
      "fit to 200 observations, 199 without the unit alone",
      class = "propensity_ipw_rows_mismatch_error",
      label = se_method
    )
    expect_error(
      ipw(ps, out, .data = short, se_method = se_method),
      "fit to 200 observations, 199 without the unit alone",
      class = "propensity_ipw_rows_mismatch_error",
      label = se_method
    )
  }
  expect_snapshot(ipw(ps, out), error = TRUE)

  # The dose model left out a row itself.
  dat <- sim_dose_lone_level()
  dat$x[[50]] <- NA
  analyzed <- dat[!is.na(dat$x), ]
  ps <- stats::lm(a ~ x + race, data = dat)
  analyzed$w <- wt_ate(
    stats::fitted(ps),
    .exposure = analyzed$a,
    exposure_type = "continuous"
  )
  short <- analyzed[-1, ]
  out <- stats::lm(y ~ a, data = short, weights = w)
  expect_error(
    ipw(ps, out),
    "fit to 199 observations, 198 without the unit alone",
    class = "propensity_ipw_rows_mismatch_error"
  )

  # Three units alone in their cluster.
  dat <- sim_within_dose(singles = 3)
  ps <- stats::lm(a ~ x + factor(g), data = dat)
  dat$w <- wt_ate(
    stats::fitted(ps),
    .exposure = dat$a,
    exposure_type = "continuous"
  )
  short <- dat[-(1:3), ]
  out <- stats::lm(y ~ a, data = short, weights = w)
  expect_error(
    ipw(ps, out, .data = short, .cluster = g),
    "fit to 153 observations, 150 without the units alone",
    class = "propensity_ipw_rows_mismatch_error"
  )
  expect_snapshot(ipw(ps, out, .data = short, .cluster = g), error = TRUE)
})

test_that("a dose model that left out a row itself is refused where units left out are", {
  # The numerator model was fit to the unit left out.
  dat <- sim_dose_lone_level()
  dat$x[[50]] <- NA
  analyzed <- dat[!is.na(dat$x), ]
  ps <- stats::lm(a ~ x + race, data = dat)
  analyzed$w <- wt_ate(ps, stabilize = stats::lm(a ~ 1, data = analyzed))
  kept <- analyzed[!is.na(analyzed$w), ]
  outcomes <- list(
    "the rows analyzed" = stats::lm(y ~ a, data = analyzed, weights = w),
    filtered = stats::lm(y ~ a, data = kept, weights = w)
  )
  for (form in names(outcomes)) {
    out <- outcomes[[form]]
    expect_error(
      ipw(ps, out, .data = analyzed),
      class = "propensity_ipw_within_dose_numerator_error",
      label = form
    )
    expect_error(
      ipw(ps, out, .data = dat),
      class = "propensity_ipw_within_dose_numerator_error",
      label = form
    )
    expect_error(
      ipw(ps, out),
      class = "propensity_ipw_within_dose_numerator_error",
      label = form
    )
    robust <- ipw(ps, out, .data = analyzed, se_method = "robust")
    expect_equal(
      robust$estimates$estimate,
      stats::coef(out)[["a"]],
      tolerance = 1e-10,
      label = form
    )
  }

  dat <- sim_within_dose(singles = 3)
  dat$x[[10]] <- NA
  analyzed <- dat[!is.na(dat$x), ]
  ps <- stats::lm(a ~ x + factor(g), data = dat)
  analyzed$w <- wt_ate(ps, stabilize = stats::lm(a ~ 1, data = analyzed))
  out <- stats::lm(y ~ a, data = analyzed, weights = w)
  expect_error(
    ipw(ps, out, .data = analyzed, .cluster = g),
    class = "propensity_ipw_within_dose_numerator_error"
  )
  expect_error(
    ipw(ps, out, .data = dat, .cluster = g),
    class = "propensity_ipw_within_dose_numerator_error"
  )
  expect_error(
    ipw(ps, out),
    class = "propensity_ipw_within_dose_numerator_error"
  )
  robust <- ipw(ps, out, .data = analyzed, .cluster = g, se_method = "robust")
  expect_equal(
    robust$estimates$estimate,
    stats::coef(out)[["a"]],
    tolerance = 1e-10
  )

  # The other treatment model of the joint route was fit to the unit left
  # out. Both treatment models leave out the row with the missing covariate.
  sims <- list(
    level = list(dat = sim_dose_lone_level(n = 400), fixed = "race"),
    cluster = list(dat = sim_within_dose(singles = 3), fixed = "factor(g)")
  )
  for (sim in names(sims)) {
    dat <- sims[[sim]]$dat
    dat$z <- withr::with_seed(
      5401,
      stats::rbinom(nrow(dat), 1, stats::plogis(0.3 * dat$x))
    )
    dat$x[[10]] <- NA
    analyzed <- dat[!is.na(dat$x), ]
    ps_z <- stats::glm(z ~ x, data = dat, family = stats::binomial())
    ps_a <- stats::lm(
      stats::reformulate(c("z * x", sims[[sim]]$fixed), response = "a"),
      data = dat
    )
    analyzed$w <- wt_joint(
      wt_ate(ps_z),
      wt_ate(ps_a),
      exposure_type = c("binary", "continuous")
    )
    kept <- analyzed[!is.na(analyzed$w), ]
    outcomes <- list(
      "the rows analyzed" = stats::lm(y ~ z + a, data = analyzed, weights = w),
      filtered = stats::lm(y ~ z + a, data = kept, weights = w)
    )
    for (form in names(outcomes)) {
      label <- paste(sim, form)
      expect_error(
        ipw(joint_wt_models(z = ps_z, a = ps_a), outcomes[[form]]),
        "alone in",
        class = "propensity_ipw_within_dose_alone_error",
        label = label
      )
      expect_error(
        ipw(
          joint_wt_models(z = ps_z, a = ps_a),
          outcomes[[form]],
          .data = analyzed
        ),
        class = "propensity_ipw_within_dose_alone_error",
        label = label
      )
    }
  }
})

# Checks `ipw()` on the dose model `ps` and the outcome model `out` against
# `ref`, the dose model, outcome model, and data refit without the units
# alone: with no `.data` and with each data frame of `datas`, under both
# standard errors. `clustered(ps, out, data, se_method)` calls `ipw()` with
# the clusters, so that the reference and each form are clustered alike.
expect_dose_forms <- function(ps, out, datas, ref, clustered, label) {
  for (se_method in c("mestimation", "robust")) {
    reference <- jk_conditions(
      ipw(ref$ps, ref$out, .data = ref$data, se_method = se_method)
    )
    clustered_reference <- clustered(ref$ps, ref$out, ref$data, se_method)
    form <- paste(label, se_method, "no .data")
    bare <- jk_conditions(ipw(ps, out, se_method = se_method))
    expect_identical(bare$classes, reference$classes, label = form)
    expect_dose_estimates(bare$value, reference$value, label = form)
    expect_equal(
      bare$value$estimates$estimate,
      stats::coef(out)[["a"]],
      tolerance = 1e-10,
      label = form
    )
    for (data_form in names(datas)) {
      form <- paste(label, se_method, data_form)
      seen <- jk_conditions(
        ipw(ps, out, .data = datas[[data_form]], se_method = se_method)
      )
      expect_identical(seen$classes, reference$classes, label = form)
      expect_dose_estimates(seen$value, reference$value, label = form)
      expect_dose_estimates(
        clustered(ps, out, datas[[data_form]], se_method),
        clustered_reference,
        label = form
      )
    }
  }
}

test_that("ipw() reads a unit alone as left out of an outcome model given weights joined onto more rows", {
  dat <- sim_dose_lone_level()
  dat$id <- seq_len(nrow(dat))
  part <- dat[dat$site <= 15, ]
  ps <- stats::lm(a ~ x + race, data = part)
  part$w <- wt_ate(ps)
  expect_identical(which(is.na(part$w)), 7L)

  # The weights joined back onto every row by an id: the outcome model is
  # given 200 rows and analyzes the 149 units of the dose model with a weight.
  joined <- merge(dat, part[c("id", "w")], by = "id", all.x = TRUE)
  out <- stats::lm(y ~ a, data = joined, weights = w)
  expect_identical(stats::nobs(out), 149L)
  fits <- list(
    data = ps,
    subset = stats::lm(a ~ x + race, data = dat, subset = site <= 15)
  )

  refit <- part[-7, ]
  ref_ps <- stats::lm(a ~ x + race, data = refit)
  refit$w <- wt_ate(ref_ps)
  ref <- list(
    ps = ref_ps,
    out = stats::lm(y ~ a, data = refit, weights = w),
    data = refit
  )
  clustered <- function(ps, out, data, se_method) {
    ipw(ps, out, .data = data, .cluster = site, se_method = se_method)
  }
  for (fit in names(fits)) {
    expect_dose_forms(
      fits[[fit]],
      out,
      list(part = part),
      ref,
      clustered,
      label = fit
    )
  }

  # The estimate and standard errors of the outcome model refit to the part
  # without the unit alone.
  result <- ipw(ps, out)
  expect_equal(result$estimates$estimate, 1.02386412, tolerance = 1e-8)
  expect_equal(result$estimates$std.err, 0.10388320, tolerance = 1e-6)
  clustered <- ipw(ps, out, .data = part, .cluster = site)
  expect_equal(clustered$estimates$std.err, 0.12966493, tolerance = 1e-6)
  robust <- ipw(ps, out, se_method = "robust")
  expect_equal(robust$estimates$std.err, 0.11431935, tolerance = 1e-6)
})

test_that("ipw() reads units alone in their cluster as left out of an outcome model given weights joined onto more rows", {
  dat <- sim_within_dose(singles = 3)
  dat$id <- seq_len(nrow(dat))
  part <- dat[!dat$g %in% levels(dat$g)[1:5], ]
  part$g <- droplevels(part$g)
  ps <- stats::lm(a ~ x + factor(g), data = part)
  part$w <- wt_ate(ps)
  expect_identical(sum(is.na(part$w)), 3L)

  joined <- merge(dat, part[c("id", "w")], by = "id", all.x = TRUE)
  out <- stats::lm(y ~ a, data = joined, weights = w)
  expect_identical(stats::nobs(out), 125L)

  refit <- part[!is.na(part$w), ]
  refit$g <- droplevels(refit$g)
  ref_ps <- stats::lm(a ~ x + factor(g), data = refit)
  refit$w <- wt_ate(ref_ps)
  ref <- list(
    ps = ref_ps,
    out = stats::lm(y ~ a, data = refit, weights = w),
    data = refit
  )
  clustered <- function(ps, out, data, se_method) {
    ipw(ps, out, .data = data, .cluster = g, se_method = se_method)
  }
  expect_dose_forms(ps, out, list(part = part), ref, clustered, label = "g")

  result <- ipw(ps, out)
  expect_equal(result$estimates$estimate, 0.81436787, tolerance = 1e-8)
  expect_equal(result$estimates$std.err, 0.16360266, tolerance = 1e-6)
  clustered <- ipw(ps, out, .data = part, .cluster = g)
  expect_equal(clustered$estimates$std.err, 0.10942016, tolerance = 1e-6)
  robust <- ipw(ps, out, se_method = "robust")
  expect_equal(robust$estimates$std.err, 0.09861683, tolerance = 1e-6)
})

test_that("ipw() reads a unit alone as left out of outcome data filtered on its level beside a dose model that left out rows", {
  # With one row left out by the dose model, the outcome model is given as
  # many rows as the dose model analyzed; with two, a count of its own.
  for (missing in list(50L, c(50L, 60L))) {
    dat <- sim_dose_lone_level()
    dat$x[missing] <- NA
    ps <- stats::lm(a ~ x + race, data = dat, na.action = stats::na.exclude)
    dat$w <- wt_ate(ps)
    expect_identical(which(is.na(dat$w)), c(7L, missing))
    filtered <- dat[dat$race != "other", ]
    outcomes <- list(
      filtered = stats::lm(y ~ a, data = filtered, weights = w),
      subset = stats::lm(
        y ~ a,
        data = dat,
        weights = w,
        subset = race != "other"
      )
    )

    refit <- dat[-c(7L, missing), ]
    ref_ps <- stats::lm(a ~ x + race, data = refit)
    refit$w <- wt_ate(ref_ps)
    ref <- list(
      ps = ref_ps,
      out = stats::lm(y ~ a, data = refit, weights = w),
      data = refit
    )
    clustered <- function(ps, out, data, se_method) {
      ipw(ps, out, .data = data, .cluster = site, se_method = se_method)
    }
    for (form in names(outcomes)) {
      expect_dose_forms(
        ps,
        outcomes[[form]],
        list(filtered = filtered, full = dat),
        ref,
        clustered,
        label = paste(form, length(missing))
      )
    }
    if (length(missing) == 1L) {
      result <- ipw(ps, outcomes$filtered)
      expect_equal(result$estimates$estimate, 1.04241399, tolerance = 1e-8)
      expect_equal(result$estimates$std.err, 0.09162302, tolerance = 1e-6)
    }
  }
})

test_that("ipw() reads units alone in their cluster as left out of outcome data filtered on their levels beside a dose model that left out rows", {
  for (missing in list(10L, c(10L, 20L))) {
    dat <- sim_within_dose(singles = 3)
    dat$x[missing] <- NA
    ps <- stats::lm(
      a ~ x + factor(g),
      data = dat,
      na.action = stats::na.exclude
    )
    dat$w <- wt_ate(ps)
    expect_identical(which(is.na(dat$w)), c(missing, 151:153))
    singles <- dat$g[151:153]
    filtered <- dat[!dat$g %in% singles, ]

    refit <- dat[-c(missing, 151:153), ]
    refit$g <- droplevels(refit$g)
    ref_ps <- stats::lm(a ~ x + factor(g), data = refit)
    refit$w <- wt_ate(ref_ps)
    ref <- list(
      ps = ref_ps,
      out = stats::lm(y ~ a, data = refit, weights = w),
      data = refit
    )
    clustered <- function(ps, out, data, se_method) {
      ipw(ps, out, .data = data, .cluster = g, se_method = se_method)
    }
    expect_dose_forms(
      ps,
      stats::lm(y ~ a, data = filtered, weights = w),
      list(filtered = filtered, full = dat),
      ref,
      clustered,
      label = length(missing)
    )
  }
})

test_that("ipw() reads several units alone as left out of outcome data without one of them", {
  # Three units alone in their cluster, and outcome data without the first of
  # them, as filtering out a missing outcome on it gives.
  dat <- sim_within_dose(singles = 3)
  ps <- stats::lm(a ~ x + factor(g), data = dat)
  dat$w <- wt_ate(ps)
  expect_identical(which(is.na(dat$w)), 151:153)
  short <- dat[-151, ]
  out <- stats::lm(y ~ a, data = short, weights = w)
  expect_identical(stats::nobs(out), 150L)

  refit <- dat[-(151:153), ]
  refit$g <- droplevels(refit$g)
  ref_ps <- stats::lm(a ~ x + factor(g), data = refit)
  refit$w <- wt_ate(ref_ps)
  ref <- list(
    ps = ref_ps,
    out = stats::lm(y ~ a, data = refit, weights = w),
    data = refit
  )
  clustered <- function(ps, out, data, se_method) {
    ipw(ps, out, .data = data, .cluster = g, se_method = se_method)
  }
  expect_dose_forms(
    ps,
    out,
    list(short = short, full = dat),
    ref,
    clustered,
    label = "g"
  )
  result <- ipw(ps, out)
  expect_equal(result$estimates$estimate, 0.87805865, tolerance = 1e-8)
  expect_equal(result$estimates$std.err, 0.12652070, tolerance = 1e-6)
  clustered <- ipw(ps, out, .data = short, .cluster = g)
  expect_equal(clustered$estimates$std.err, 0.08004523, tolerance = 1e-6)
  robust <- ipw(ps, out, se_method = "robust")
  expect_equal(robust$estimates$std.err, 0.07878701, tolerance = 1e-6)

  # Two units alone, each in its level of another factor.
  dat <- sim_dose_lone_level()
  ps <- stats::lm(a ~ x + race + shift, data = dat)
  dat$w <- wt_ate(ps)
  expect_identical(which(is.na(dat$w)), c(7L, 11L))
  short <- dat[-11, ]
  out <- stats::lm(y ~ a, data = short, weights = w)
  expect_identical(stats::nobs(out), 198L)

  refit <- dat[-c(7, 11), ]
  ref_ps <- stats::lm(a ~ x + race + shift, data = refit)
  refit$w <- wt_ate(ref_ps)
  ref <- list(
    ps = ref_ps,
    out = stats::lm(y ~ a, data = refit, weights = w),
    data = refit
  )
  clustered <- function(ps, out, data, se_method) {
    ipw(ps, out, .data = data, .cluster = site, se_method = se_method)
  }
  expect_dose_forms(
    ps,
    out,
    list(short = short, full = dat),
    ref,
    clustered,
    label = "race and shift"
  )
})

test_that("the dose route compares the doses before reading units alone as left out", {
  # The outcome model was given as many rows as the dose model analyzed, with
  # units 7 and 8 exchanged and the missing weight moved to the row of unit
  # 8, so that the row of unit 7 has a weight. The doses differ in that row.
  dat <- sim_dose_lone_level()
  dat$x[[50]] <- NA
  ps <- stats::lm(a ~ x + race, data = dat)
  analyzed <- dat[!is.na(dat$x), ]
  analyzed$w <- wt_ate(ps)
  swapped <- analyzed[c(1:6, 8, 7, 9:199), ]
  swapped$w[[7]] <- NA
  swapped$w[[8]] <- analyzed$w[[8]]
  out <- stats::lm(y ~ a, data = swapped, weights = w)
  for (se_method in c("mestimation", "robust")) {
    expect_error(
      ipw(ps, out, se_method = se_method),
      "\"a\" differs between them in 1 of those rows",
      class = "propensity_ipw_rows_mismatch_error",
      label = se_method
    )
    expect_error(
      ipw(ps, out, .data = swapped, se_method = se_method),
      "\"a\" differs between them in 1 of those rows",
      class = "propensity_ipw_rows_mismatch_error",
      label = se_method
    )
  }

  # The same for a unit alone in its cluster.
  dat <- sim_within_dose(singles = 3)
  dat$x[[10]] <- NA
  ps <- stats::lm(a ~ x + factor(g), data = dat)
  analyzed <- dat[!is.na(dat$x), ]
  analyzed$w <- wt_ate(ps)
  swapped <- analyzed[c(1:148, 150, 149, 151:152), ]
  swapped$w[[150]] <- NA
  swapped$w[[149]] <- analyzed$w[[149]]
  out <- stats::lm(y ~ a, data = swapped, weights = w)
  for (se_method in c("mestimation", "robust")) {
    expect_error(
      ipw(ps, out, .data = swapped, .cluster = g, se_method = se_method),
      "\"a\" differs between them in 1 of those rows",
      class = "propensity_ipw_rows_mismatch_error",
      label = se_method
    )
  }

  # Weights from the fitted values give the unit alone a weight, so an
  # outcome model given the weights joined onto more rows, with a missing
  # outcome on another unit, analyzes as many rows as the units of the dose
  # model less the unit alone, but not those units. The refusal names the
  # missing outcome.
  dat <- sim_dose_lone_level()
  dat$id <- seq_len(nrow(dat))
  dat$y[[30]] <- NA
  part <- dat[dat$site <= 15, ]
  ps <- stats::lm(a ~ x + race, data = part)
  part$w <- wt_ate(
    stats::fitted(ps),
    .exposure = part$a,
    exposure_type = "continuous"
  )
  joined <- merge(dat, part[c("id", "w")], by = "id", all.x = TRUE)
  out <- stats::lm(y ~ a, data = joined, weights = w)
  expect_identical(stats::nobs(out), 149L)
  for (se_method in c("mestimation", "robust")) {
    expect_error(
      ipw(ps, out, se_method = se_method),
      "A missing outcome is the usual cause",
      class = "propensity_ipw_rows_mismatch_error",
      label = se_method
    )
    expect_error(
      ipw(ps, out, .data = part, se_method = se_method),
      "A missing outcome is the usual cause",
      class = "propensity_ipw_rows_mismatch_error",
      label = se_method
    )
  }

  # The same where the outcome model was given as many rows as the dose
  # model analyzed.
  dat <- sim_dose_lone_level()
  dat$x[[50]] <- NA
  ps <- stats::lm(a ~ x + race, data = dat)
  analyzed <- dat[!is.na(dat$x), ]
  weights <- wt_ate(
    stats::fitted(ps),
    .exposure = analyzed$a,
    exposure_type = "continuous"
  )
  rows <- rep(NA_integer_, nrow(dat))
  rows[!is.na(dat$x)] <- seq_along(weights)
  dat$w <- weights[rows]
  short <- dat[-30, ]
  out <- stats::lm(y ~ a, data = short, weights = w)
  expect_identical(stats::nobs(out), 198L)
  expect_error(
    ipw(ps, out, .data = short),
    "A missing outcome is the usual cause",
    class = "propensity_ipw_rows_mismatch_error"
  )

  # And for units alone in their cluster, with missing outcomes on as many
  # other units.
  dat <- sim_within_dose(singles = 3)
  dat$id <- seq_len(nrow(dat))
  part <- dat[!dat$g %in% levels(dat$g)[1:5], ]
  part$g <- droplevels(part$g)
  ps <- stats::lm(a ~ x + factor(g), data = part)
  part$w <- wt_ate(
    stats::fitted(ps),
    .exposure = part$a,
    exposure_type = "continuous"
  )
  dat$y[dat$id %in% part$id[1:3]] <- NA
  joined <- merge(dat, part[c("id", "w")], by = "id", all.x = TRUE)
  out <- stats::lm(y ~ a, data = joined, weights = w)
  expect_identical(stats::nobs(out), 125L)
  expect_error(
    ipw(ps, out),
    "A missing outcome is the usual cause",
    class = "propensity_ipw_rows_mismatch_error"
  )
})

test_that("the routes of units alone in a level keep their estimates and standard errors", {
  # Weights from the fitted values keep the units alone in their cluster.
  dat <- sim_within_dose(singles = 3)
  fits <- within_dose_fitted_fits(dat, a ~ x + factor(g))
  clustered <- ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g)
  expect_equal(clustered$estimates$estimate, 0.87227350, tolerance = 1e-8)
  expect_equal(clustered$estimates$std.err, 0.08200104, tolerance = 1e-6)
  unclustered <- ipw(fits$ps, fits$out, .data = fits$dat)
  expect_equal(unclustered$estimates$std.err, 0.12976200, tolerance = 1e-6)

  # The joint route with dose weights from the fitted values keeps the unit
  # alone in its level.
  dat <- withr::with_seed(11, {
    n <- 400
    dat <- data.frame(
      x1 = stats::rnorm(n),
      race = sample(c("p", "q", "r"), n, TRUE)
    )
    dat$race[9] <- "solo"
    dat$z <- stats::rbinom(n, 1, stats::plogis(0.3 * dat$x1))
    dat$d <- 0.5 +
      0.6 * dat$x1 -
      0.7 * dat$z +
      (dat$race == "q") * 0.4 +
      stats::rnorm(n)
    dat$y <- dat$z + 0.5 * dat$d + 0.5 * dat$x1 + stats::rnorm(n)
    dat
  })
  ps_z <- stats::glm(z ~ x1, data = dat, family = stats::binomial())
  ps_d <- stats::lm(d ~ z * x1 + race, data = dat)
  dat$w <- wt_joint(
    wt_ate(ps_z),
    wt_ate(
      stats::fitted(ps_d),
      .exposure = dat$d,
      exposure_type = "continuous"
    ),
    exposure_type = c("binary", "continuous")
  )
  out <- stats::lm(y ~ z + d, data = dat, weights = w)
  joint <- ipw(joint_wt_models(z = ps_z, d = ps_d), out)
  expect_equal(
    joint$estimates$estimate,
    c(0.9818457201, 0.5386960758),
    tolerance = 1e-8
  )
  expect_equal(
    joint$estimates$std.err,
    c(0.11923836324, 0.05713515639),
    tolerance = 1e-6
  )

  # A row the dose model drops after the units alone in their cluster.
  dat <- sim_within_dose(singles = 3)
  dat <- dat[order(within_dose_alone(dat)), ]
  dat <- rbind(dat, dat[1, ])
  rownames(dat) <- NULL
  dat$x[[nrow(dat)]] <- NA
  excluding <- function(formula, data) {
    stats::lm(formula, data = data, na.action = stats::na.exclude)
  }
  fits <- within_dose_fits(dat, fit_fn = excluding)
  result <- ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g)
  expect_equal(result$estimates$estimate, 0.878058648, tolerance = 1e-8)
  expect_equal(result$estimates$std.err, 0.080045227, tolerance = 1e-6)
  unclustered <- ipw(fits$ps, fits$out, .data = fits$dat)
  expect_equal(unclustered$estimates$std.err, 0.126520718, tolerance = 1e-6)

  # The variances of the coefficients kept after a unit alone in the
  # reference level is left out.
  dat <- sim_dose_lone_level(lead = TRUE)
  fits <- within_dose_fits(dat, a ~ x + race)
  se <- sqrt(diag(stats::vcov(ipw(fits$ps, fits$out, .data = fits$dat)$wt_mod)))
  expect_equal(se[["x"]], 0.07424830426, tolerance = 1e-6)
  expect_equal(se[["sigma2_d"]], 0.07966653680, tolerance = 1e-6)

  dat <- sim_within_dose()
  shift <- withr::with_seed(
    5301,
    sample(c("day", "night"), nrow(dat), replace = TRUE)
  )
  shift[[5]] <- "early"
  dat$shift <- factor(shift, levels = c("early", "day", "night"))
  fits <- within_dose_fits(dat, a ~ x + factor(g) + shift)
  result <- ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g)
  se <- sqrt(diag(stats::vcov(result$wt_mod)))
  expect_equal(se[["x"]], 0.10234456243, tolerance = 1e-6)
  expect_equal(se[["sigma2_d"]], 0.09632281275, tolerance = 1e-6)
})

test_that("the joint route keeps a unit alone in its level when it has a weight", {
  cases <- list(
    race = list(
      dat = sim_dose_lone_level(n = 400),
      var = "race",
      formula = "a ~ z * x + race"
    ),
    cluster = list(
      dat = sim_within_dose(singles = 3),
      var = "g",
      formula = "a ~ z * x + factor(g)"
    )
  )
  for (label in names(cases)) {
    case <- cases[[label]]
    coded <- within_dose_indicators(case$dat, case$var)
    dat <- coded$dat
    dat$z <- withr::with_seed(
      5401,
      stats::rbinom(nrow(dat), 1, stats::plogis(0.3 * dat$x))
    )
    ps_z <- stats::glm(z ~ x, data = dat, family = stats::binomial())
    ps_a <- stats::lm(stats::as.formula(case$formula), data = dat)
    indicators <- stats::lm(
      stats::reformulate(c("z * x", coded$labels), response = "a"),
      data = dat
    )
    dat$w <- wt_joint(
      wt_ate(ps_z),
      wt_ate(
        stats::fitted(ps_a),
        .exposure = dat$a,
        exposure_type = "continuous"
      ),
      exposure_type = c("binary", "continuous")
    )
    out <- stats::lm(y ~ z + a, data = dat, weights = w)
    expect_false(anyNA(dat$w), label = label)

    seen <- jk_conditions(ipw(joint_wt_models(z = ps_z, a = ps_a), out))
    reference <- jk_conditions(
      ipw(joint_wt_models(z = ps_z, a = indicators), out)
    )
    expect_identical(seen$classes, reference$classes, label = label)
    expect_dose_estimates(seen$value, reference$value, label = label)
  }
})

test_that("ipw() refuses a numerator model beside units it leaves out", {
  dat <- sim_dose_lone_level()
  ps <- stats::lm(a ~ x + race, data = dat)
  dat$w <- wt_ate(ps, stabilize = stats::lm(a ~ 1, data = dat))
  out <- stats::lm(y ~ a, data = dat, weights = w)

  # The numerator model was fit to every unit, the one left out included, so
  # its equations read over the other units would move it and the weights.
  expect_error(
    ipw(ps, out, .data = dat),
    class = "propensity_ipw_within_dose_numerator_error"
  )
  expect_error(
    ipw(ps, out),
    class = "propensity_ipw_within_dose_numerator_error"
  )
  expect_error(
    ipw(ps, out, .data = dat, .cluster = site),
    class = "propensity_ipw_within_dose_numerator_error"
  )
  expect_snapshot(ipw(ps, out, .data = dat), error = TRUE)

  # The robust standard errors read the weights as known, and the estimate is
  # the outcome model's coefficient.
  robust <- list(
    ipw(ps, out, .data = dat, se_method = "robust"),
    ipw(ps, out, .data = dat, .cluster = site, se_method = "robust")
  )
  for (result in robust) {
    expect_equal(
      result$estimates$estimate,
      stats::coef(out)[["a"]],
      tolerance = 1e-10
    )
  }

  # The same holds where the fixed effect per cluster is profiled.
  dat <- sim_within_dose(singles = 3)
  alone <- within_dose_alone(dat)
  dat$a[alone] <- dat$a[alone] + 5
  ps <- stats::lm(a ~ x + factor(g), data = dat)
  dat$w <- wt_ate(ps, stabilize = stats::lm(a ~ 1, data = dat))
  out <- stats::lm(y ~ a, data = dat, weights = w)
  expect_error(
    ipw(ps, out, .data = dat, .cluster = g),
    class = "propensity_ipw_within_dose_numerator_error"
  )
  expect_error(
    ipw(ps, out, .cluster = dat$g),
    class = "propensity_ipw_within_dose_numerator_error"
  )
  expect_error(
    ipw(ps, out, .data = dat),
    class = "propensity_ipw_within_dose_numerator_error"
  )
  expect_snapshot(ipw(ps, out, .data = dat, .cluster = g), error = TRUE)
  robust <- list(
    ipw(ps, out, .data = dat, se_method = "robust"),
    ipw(ps, out, .data = dat, .cluster = g, se_method = "robust")
  )
  for (result in robust) {
    expect_equal(
      result$estimates$estimate,
      stats::coef(out)[["a"]],
      tolerance = 1e-10
    )
  }
})

test_that("the covariance of a dose model leaves out the coefficients read again", {
  # Without the unit alone in the reference level, the intercept is the sum
  # of the other levels' indicators, and the coefficients the stack reads
  # again from the fitted values are not the fit's. Each has a missing
  # variance; the slope of `x` keeps its own.
  dat <- sim_dose_lone_level(lead = TRUE)
  fits <- within_dose_fits(dat, a ~ x + race)
  result <- ipw(fits$ps, fits$out, .data = fits$dat)
  missing <- expect_dose_coefficients(result, fits$ps)
  expect_true("x" %in% rownames(stats::vcov(result$wt_mod)))
  expect_false("x" %in% missing)
  expect_true(length(missing) > 0L)
  bare <- ipw(fits$ps, fits$out)
  expect_identical(expect_dose_coefficients(bare, fits$ps), missing)

  # The same where the fixed effect per cluster is profiled and the unit is
  # alone in the reference level of another factor.
  dat <- sim_within_dose()
  shift <- withr::with_seed(
    5301,
    sample(c("day", "night"), nrow(dat), replace = TRUE)
  )
  shift[[5]] <- "early"
  dat$shift <- factor(shift, levels = c("early", "day", "night"))
  fits <- within_dose_fits(dat, a ~ x + factor(g) + shift)
  expect_identical(which(is.na(fits$dat$w)), 5L)
  result <- ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g)
  missing <- expect_dose_coefficients(result, fits$ps)
  expect_identical(missing, "shiftday")
  expect_true(is.finite(stats::vcov(result$wt_mod)[["x", "x"]]))
})

test_that("the rows refusal counts the units the dose model was fit to", {
  dat <- sim_within_dose(singles = 3)
  dat$y[[1]] <- NA
  fits <- within_dose_fits(dat)
  expect_error(
    ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g),
    "fit to 153 observations",
    class = "propensity_ipw_rows_mismatch_error"
  )
  expect_error(
    ipw(fits$ps, fits$out),
    "fit to 153 observations",
    class = "propensity_ipw_rows_mismatch_error"
  )
})

test_that("a parametric fixed effect per cluster in a gam leaves units alone without a weight", {
  skip_if_not_installed("mgcv")
  dat <- sim_within_dose(singles = 3)
  from_lm <- within_dose_fits(dat)
  from_gam <- within_dose_fits(dat, fit_fn = mgcv::gam)
  expect_identical(is.na(from_gam$dat$w), is.na(from_lm$dat$w))
  expect_equal(
    as.numeric(from_gam$dat$w),
    as.numeric(from_lm$dat$w),
    tolerance = 1e-8
  )

  calls <- list(none = list(), cluster = list(.cluster = quote(g)))
  for (label in names(calls)) {
    seen <- jk_conditions(
      do.call(
        ipw,
        c(list(from_gam$ps, from_gam$out, .data = from_gam$dat), calls[[label]])
      )
    )
    reference <- jk_conditions(
      do.call(
        ipw,
        c(list(from_lm$ps, from_lm$out, .data = from_lm$dat), calls[[label]])
      )
    )
    expect_identical(seen$classes, reference$classes, label = label)
    expect_dose_estimates(seen$value, reference$value, label = label)
  }
})

test_that("a gam factor with a penalty leaves a unit alone in its level its weight", {
  skip_if_not_installed("mgcv")
  dat <- sim_dose_lone_level()
  dat$race <- factor(dat$race)
  fits <- list(
    para_pen = mgcv::gam(
      a ~ x + race,
      data = dat,
      paraPen = list(race = list(diag(3)))
    ),
    scaled_h = mgcv::gam(a ~ x + race, data = dat, H = diag(5) * 5)
  )

  # The penalty draws the coefficient of the level of one unit toward zero, so
  # the unit is not fit exactly, and its weight is read from its residual as
  # every other unit's is: a normal density at the marginal moments of the
  # dose over one at the fitted value with the residual variance.
  marginal <- stats::dnorm(
    dat$a,
    mean(dat$a),
    sqrt(mean((dat$a - mean(dat$a))^2))
  )
  for (label in names(fits)) {
    fit <- fits[[label]]
    expect_length(within_dose_terms(fit), 0L)
    expect_gt(abs(stats::residuals(fit)[[7]]), 0.5)
    seen <- jk_conditions(wt_ate(fit, .exposure = dat$a))
    expect_false(
      "propensity_wt_within_dropped_message" %in% seen$classes,
      label = label
    )
    expect_false(anyNA(seen$value), label = label)
    conditional <- stats::dnorm(
      dat$a,
      stats::fitted(fit),
      sqrt(mean(stats::residuals(fit)^2))
    )
    expect_equal(
      as.numeric(seen$value),
      marginal / conditional,
      tolerance = 1e-10,
      label = label
    )
  }

  # The same holds where the penalty is not recognized, because the residual
  # of the unit is not zero.
  local_mocked_bindings(within_dose_penalized = function(model) integer())
  for (label in names(fits)) {
    weights <- wt_ate(fits[[label]], .exposure = dat$a)
    expect_false(anyNA(weights), label = label)
  }
})

test_that("a gam factor without a penalty still leaves a unit alone without a weight", {
  skip_if_not_installed("mgcv")
  dat <- sim_dose_lone_level()
  dat$race <- factor(dat$race)
  dat$shift <- factor(dat$shift)

  # A penalty on another term leaves the factor's columns unpenalized.
  fit <- mgcv::gam(
    a ~ x + race + shift,
    data = dat,
    paraPen = list(x = list(diag(1)))
  )
  weights <- wt_ate(fit, .exposure = dat$a)
  expect_identical(which(is.na(weights)), c(7L, 11L))
  terms <- vapply(within_dose_terms(fit), function(term) term$label, "")
  expect_identical(terms, c("race", "shift"))
})

test_that("a unit alone in its cluster has no weight whatever the units of the dose", {
  base <- sim_within_dose(singles = 3)
  alone <- within_dose_alone(base)
  cases <- list(
    small_dose = sim_within_dose(singles = 3, sa = 1e-6),
    large_dose = sim_within_dose(singles = 3, sa = 1e8),
    small_x = sim_within_dose(singles = 3, sx = 1e-6),
    large_x = sim_within_dose(singles = 3, sx = 1e8),
    shifted_dose = transform(base, a = a + 1e8)
  )
  for (label in names(cases)) {
    ps <- stats::lm(a ~ x + factor(g), data = cases[[label]])
    weights <- wt_ate(ps)
    expect_identical(is.na(as.numeric(weights)), alone, label = label)
  }
})

test_that("stabilized weights from a dose model read the moments without the units alone", {
  dat <- sim_dose_lone_level()
  alone <- seq_len(nrow(dat)) == 7L

  # A dose far from the others for the unit alone would move the marginal
  # moments a great deal if they read it.
  dat$a[alone] <- 40
  ps <- stats::lm(a ~ x + race, data = dat)
  rest <- stats::lm(a ~ x + race, data = dat[!alone, ])
  for (numerator in c("marginal", "integrated")) {
    expect_equal(
      as.numeric(wt_ate(ps, numerator = numerator))[!alone],
      as.numeric(wt_ate(rest, numerator = numerator)),
      tolerance = 1e-10,
      label = numerator
    )
  }
})

test_that("ipw() on a fixed effect per cluster with units alone reads na.exclude", {
  # The units alone come last and the row the fit drops follows them, so a
  # restricted fit that kept the record of the dropped row would pad what it
  # predicts to more rows than it holds.
  dat <- sim_within_dose(singles = 3)
  dat <- dat[order(within_dose_alone(dat)), ]
  dat <- rbind(dat, dat[1, ])
  rownames(dat) <- NULL
  dat$x[[nrow(dat)]] <- NA
  alone <- within_dose_alone(dat)
  excluding <- function(formula, data) {
    stats::lm(formula, data = data, na.action = stats::na.exclude)
  }
  fits <- within_dose_fits(dat, fit_fn = excluding)
  rest <- within_dose_fits(droplevels(dat[!alone, ]), fit_fn = excluding)
  expect_identical(which(is.na(fits$dat$w)), c(which(alone), nrow(dat)))

  result <- ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g)
  reference <- ipw(rest$ps, rest$out, .data = rest$dat, .cluster = g)
  expect_dose_estimates(result, reference)
  expect_identical(rownames(stats::vcov(result$wt_mod)), c("x", "sigma2_d"))

  unclustered <- ipw(fits$ps, fits$out, .data = fits$dat)
  reference <- ipw(rest$ps, rest$out, .data = rest$dat)
  expect_dose_estimates(unclustered, reference)
})

test_that("ipw() on a fixed effect per cluster reads the integrated numerator", {
  dat <- sim_within_dose(singles = 3)
  alone <- within_dose_alone(dat)
  integrated <- list(numerator = "integrated")
  fits <- within_dose_fits(dat, weight_args = integrated)
  rest <- within_dose_fits(
    droplevels(dat[!alone, ]),
    weight_args = integrated
  )

  seen <- jk_conditions(
    ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g)
  )
  expect_identical(seen$classes, "propensity_ipw_within_dropped_message")
  reference <- ipw(rest$ps, rest$out, .data = rest$dat, .cluster = g)
  expect_dose_estimates(seen$value, reference)
  expect_identical(
    rownames(stats::vcov(seen$value$wt_mod)),
    c("x", "sigma2_d")
  )
  expect_identical(seen$value$within_cluster$n_units_dropped, 3L)

  # The integrated numerator is a parameter of no model, so the profiled stack
  # and the stack with the dummies in it give the same estimate.
  unprofiled <- ipw(rest$ps, rest$out, .data = rest$dat)
  expect_equal(
    seen$value$estimates$estimate,
    unprofiled$estimates$estimate,
    tolerance = 1e-8
  )
})

test_that("a dose model fit with model = FALSE is read as one with its frame", {
  dat <- sim_within_dose(singles = 3)
  framed <- stats::lm(a ~ x + factor(g), data = dat)
  bare <- stats::lm(a ~ x + factor(g), data = dat, model = FALSE)

  framed_weights <- jk_conditions(wt_ate(framed))
  bare_weights <- jk_conditions(wt_ate(bare))
  expect_identical(bare_weights$classes, framed_weights$classes)
  expect_equal(
    as.numeric(bare_weights$value),
    as.numeric(framed_weights$value),
    tolerance = 1e-12
  )

  dat$w <- framed_weights$value
  out <- stats::lm(y ~ a, data = dat, weights = w)
  framed_result <- jk_conditions(ipw(framed, out, .data = dat, .cluster = g))
  bare_result <- jk_conditions(ipw(bare, out, .data = dat, .cluster = g))
  expect_identical(bare_result$classes, framed_result$classes)
  expect_equal(
    bare_result$value$estimates,
    framed_result$value$estimates,
    tolerance = 1e-10
  )
  expect_identical(
    rownames(stats::vcov(bare_result$value$wt_mod)),
    c("x", "sigma2_d")
  )
})

# ---- rows ---------------------------------------------------------------------

test_that("ipw() on a fixed effect per cluster refuses an outcome model fit to fewer rows", {
  dat <- sim_within_dose()
  dat$y[[5]] <- NA
  fits <- within_dose_fits(dat)
  for (se_method in c("mestimation", "robust")) {
    expect_error(
      ipw(
        fits$ps,
        fits$out,
        .data = fits$dat,
        .cluster = g,
        se_method = se_method
      ),
      class = "propensity_ipw_rows_mismatch_error",
      label = se_method
    )
  }
})

test_that("the profiled block needs the dose model's rows and offset", {
  dat <- sim_within_dose()
  ps <- stats::lm(a ~ x + factor(g) + offset(0.3 * x), data = dat)
  X <- stats::model.matrix(ps)
  cluster <- list(id = as.integer(dat$g))
  block <- function(fit, rows = seq_len(nrow(dat))) {
    ipw_within_dose_block(
      fit,
      X[rows, , drop = FALSE],
      stats::coef(fit),
      NULL,
      dat$a[rows],
      list(id = cluster$id[rows])
    )
  }
  expect_false(is.null(block(ps)))

  # Rows other than the ones the model was fit to, and an offset of another
  # length, leave the fixed effect in the stack.
  expect_null(block(ps, rows = -5))
  short <- ps
  short$offset <- short$offset[-1]
  expect_null(block(short))
})

# ---- columns the fixed effect absorbs -----------------------------------------

test_that("a profiled dose model leaves out the columns its fixed effect absorbs", {
  skip_if_not_installed("mgcv")
  dat <- sim_within_dose()

  # Both models are a fixed effect per ward, which nests the clusters. The
  # ward, with more levels, is the term profiled, and the columns of the
  # cluster, constant within each ward, are left out of the stack.
  forms <- list(
    "ward" = a ~ x +
      s(g, bs = "re", fx = TRUE) +
      s(ward, bs = "re", fx = TRUE),
    "factor(ward)" = a ~ x + factor(ward) + s(g, bs = "re", fx = TRUE)
  )
  for (group in names(forms)) {
    fits <- within_dose_fits(dat, forms[[group]], fit_fn = mgcv::gam)
    seen <- jk_conditions(
      ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g)
    )
    expect_identical(seen$classes, character(), label = group)
    result <- seen$value
    expect_identical(result$within_cluster$group, group)
    expect_identical(
      rownames(stats::vcov(result$wt_mod)),
      c("x", "sigma2_d"),
      label = group
    )

    hand <- within_dose_hand(fits, group = "ward", cluster = "g")
    reference <- hand_jackknife(hand$contributions, hand$theta)
    expect_equal(
      unname(result$fit@theta),
      hand$theta,
      tolerance = 1e-8,
      label = group
    )
    expect_equal(
      result$estimates$std.err,
      reference$se[[which(hand$names == "a")]],
      tolerance = 1e-6,
      label = group
    )
  }

  # A covariate that is constant within each cluster is absorbed by the fixed
  # effect too, and the stack is the one without it.
  dat$zc <- withr::with_seed(5501, stats::rnorm(nlevels(dat$g)))[dat$g]
  plain <- within_dose_fits(
    dat,
    a ~ x + s(g, bs = "re", fx = TRUE),
    fit_fn = mgcv::gam
  )
  level <- within_dose_fits(
    dat,
    a ~ x + zc + s(g, bs = "re", fx = TRUE),
    fit_fn = mgcv::gam
  )
  reference <- ipw(plain$ps, plain$out, .data = plain$dat, .cluster = g)
  seen <- jk_conditions(
    ipw(level$ps, level$out, .data = level$dat, .cluster = g)
  )
  expect_identical(seen$classes, character())
  expect_dose_estimates(seen$value, reference)
  expect_identical(rownames(stats::vcov(seen$value$wt_mod)), c("x", "sigma2_d"))
})

test_that("a fixed random effect in a gaussian gam is the within-cluster dose model", {
  skip_if_not_installed("mgcv")
  dat <- sim_within_dose(singles = 2)
  from_lm <- within_dose_fits(dat)
  from_gam <- within_dose_fits(
    dat,
    a ~ x + s(g, bs = "re", fx = TRUE),
    fit_fn = mgcv::gam
  )
  expect_identical(is.na(from_gam$dat$w), is.na(from_lm$dat$w))
  expect_equal(
    as.numeric(from_gam$dat$w),
    as.numeric(from_lm$dat$w),
    tolerance = 1e-8
  )

  lm_result <- ipw(from_lm$ps, from_lm$out, .data = from_lm$dat, .cluster = g)
  seen <- jk_conditions(
    ipw(from_gam$ps, from_gam$out, .data = from_gam$dat, .cluster = g)
  )
  result <- seen$value
  expect_identical(seen$classes, "propensity_ipw_within_dropped_message")
  expect_equal(
    result$estimates$estimate,
    lm_result$estimates$estimate,
    tolerance = 1e-8
  )
  expect_equal(
    result$estimates$std.err,
    lm_result$estimates$std.err,
    tolerance = 1e-6
  )
  expect_identical(rownames(stats::vcov(result$wt_mod)), c("x", "sigma2_d"))
  expect_identical(result$within_cluster$n_units_dropped, 2L)

  # A penalized smooth beside it is profiled with its penalty.
  reml <- function(formula, data) {
    mgcv::gam(formula, data = data, method = "REML")
  }
  smooth <- within_dose_fits(
    dat,
    a ~ s(x, k = 5) + s(g, bs = "re", fx = TRUE),
    fit_fn = reml
  )
  result <- ipw(smooth$ps, smooth$out, .data = smooth$dat, .cluster = g)
  used <- !is.na(smooth$dat$w)
  term <- smooth$ps$smooth[[1]]
  cols <- term$first.para:term$last.para
  hand <- within_dose_hand_stack(
    smooth$dat[used, ],
    X = stats::predict(smooth$ps, type = "lpmatrix")[used, cols],
    beta = unname(stats::coef(smooth$ps)[cols]),
    gamma = unname(stats::coef(smooth$out)),
    group = smooth$dat$g[used],
    penalty = smooth$ps$sp[[1]] * term$S[[1]]
  )
  reference <- hand_jackknife(hand$contributions, hand$theta)
  expect_equal(unname(result$fit@theta), hand$theta, tolerance = 1e-8)
  expect_equal(
    result$estimates$std.err,
    reference$se[[which(hand$names == "a")]],
    tolerance = 1e-6
  )
})

test_that("the profiled dose model reads a gaussian glm, an offset, and no covariate", {
  dat <- sim_within_dose()
  fits <- within_dose_fits(dat)
  result <- ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g)

  # A gaussian glm with the identity link is the same least-squares fit.
  glm_fits <- within_dose_fits(dat, fit_fn = stats::glm)
  seen <- jk_conditions(
    ipw(glm_fits$ps, glm_fits$out, .data = glm_fits$dat, .cluster = g)
  )
  expect_identical(seen$classes, character())
  expect_equal(
    seen$value$estimates$estimate,
    result$estimates$estimate,
    tolerance = 1e-8
  )
  expect_equal(
    seen$value$estimates$std.err,
    result$estimates$std.err,
    tolerance = 1e-6
  )

  # An offset that is a multiple of the covariate moves the covariate's
  # coefficient and leaves the fitted values, the weights, and the effect
  # where they were. A stack that dropped the offset would rebuild other
  # weights and be refused.
  offset_fits <- within_dose_fits(
    dat,
    ps_formula = a ~ x + factor(g) + offset(0.3 * x)
  )
  expect_equal(offset_fits$dat$w, fits$dat$w, tolerance = 1e-10)
  seen <- jk_conditions(
    ipw(offset_fits$ps, offset_fits$out, .data = offset_fits$dat, .cluster = g)
  )
  expect_identical(seen$classes, character())
  expect_equal(
    seen$value$estimates$estimate,
    result$estimates$estimate,
    tolerance = 1e-8
  )
  expect_equal(
    seen$value$estimates$std.err,
    result$estimates$std.err,
    tolerance = 1e-6
  )
  expect_equal(
    unname(seen$value$fit@theta[[1]]),
    unname(result$fit@theta[[1]]) - 0.3,
    tolerance = 1e-8
  )

  # With no covariate the dose model has no coefficient once the fixed effects
  # are profiled out, and its one parameter is the residual variance.
  bare <- within_dose_fits(dat, ps_formula = a ~ factor(g))
  seen <- jk_conditions(ipw(bare$ps, bare$out, .data = bare$dat, .cluster = g))
  expect_identical(seen$classes, character())
  hand <- within_dose_hand_stack(
    bare$dat,
    X = matrix(numeric(0), nrow = nrow(bare$dat), ncol = 0),
    beta = numeric(0),
    gamma = unname(stats::coef(bare$out))
  )
  reference <- hand_jackknife(hand$contributions, hand$theta)
  expect_equal(unname(seen$value$fit@theta), hand$theta, tolerance = 1e-8)
  expect_equal(
    seen$value$estimates$std.err,
    reference$se[[which(hand$names == "a")]],
    tolerance = 1e-6
  )
  expect_identical(rownames(stats::vcov(seen$value$wt_mod)), "sigma2_d")
})

test_that("the profiled stack does not depend on the units of the dose or a covariate", {
  base_fits <- within_dose_fits(sim_within_dose())
  base <- ipw(base_fits$ps, base_fits$out, .data = base_fits$dat, .cluster = g)

  for (column in c("x", "a")) {
    for (scale in c(1e-6, 1e8)) {
      label <- paste(column, scale)
      dat <- sim_within_dose(
        sx = if (column == "x") scale else 1,
        sa = if (column == "a") scale else 1
      )
      fits <- within_dose_fits(dat)
      seen <- jk_conditions(
        ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g)
      )
      expect_identical(seen$classes, character(), label = label)

      # The slope is per unit of the dose, so it scales with the dose.
      per_dose <- if (column == "a") scale else 1
      expect_equal(
        seen$value$estimates$estimate * per_dose,
        base$estimates$estimate,
        tolerance = 1e-8,
        label = label
      )
      # The delete-one variance is differenced in balanced coordinates, which
      # the units move: the largest change measured over these four systems
      # was 2.7e-5 relative.
      expect_equal(
        seen$value$estimates$std.err * per_dose,
        base$estimates$std.err,
        tolerance = 1e-4,
        label = label
      )
      expect_identical(
        rownames(stats::vcov(seen$value$wt_mod)),
        c("x", "sigma2_d"),
        label = label
      )
    }
  }
})

test_that("a binary exposure with a fixed effect per cluster runs with no warning", {
  dat <- sim_within_clusters(sizes = 4:8)
  first <- !duplicated(dat$g)
  dat$z[first] <- 0L
  dat$z[which(first) + 1L] <- 1L
  ps <- stats::glm(z ~ x + x2 + factor(g), data = dat, family = binomial())
  dat$w <- wt_ate(ps)
  out <- stats::lm(y ~ z, data = dat, weights = w)

  expect_no_warning(result <- ipw(ps, out, .data = dat, .cluster = g))
  expect_s3_class(result, "ipw_clustered")
  expect_identical(df.residual(result), 29L)
})
