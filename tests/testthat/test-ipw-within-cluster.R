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
