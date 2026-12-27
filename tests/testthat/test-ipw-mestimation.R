skip_on_cran()

test_that("deli integration: M-estimation solves and returns sandwich variance", {
  set.seed(1)
  y <- rnorm(50, mean = 3, sd = 2)

  psi <- function(theta) matrix(y - theta[1], nrow = 1)
  m <- deli::MEstimator(stacked_equations = psi, init = c(mu = 0))
  m <- deli::estimate(m)

  # the M-estimator for a mean solves to the sample mean
  expect_equal(unname(coef(m)), mean(y), tolerance = 1e-8)
  expect_named(coef(m), "mu")

  # empirical sandwich variance for a mean equals the finite-sample
  # variance of y divided by n
  se_sandwich <- sqrt(diag(vcov(m)))
  se_closed_form <- sqrt(mean((y - mean(y))^2) / length(y))
  expect_equal(unname(se_sandwich), se_closed_form, tolerance = 1e-6)
})

# ---- binary M-estimation engine --------------------------------------------
#
# Tests for the internal binary engine: the spec constructor ipw_spec_binary()
# (which builds the design-contract spec FROM FITTED MODELS, reusing the same
# extraction that ipw() uses), the preflight ipw_check_weight_consistency(), and
# the driver ipw_mestimation() (which runs the deli fit from the seeded init and
# returns list(estimates, fit)). Unlike the psi-layer tests in test-ipw-psi.R,
# these construct specs from fitted glm/lm models rather than hand-built lists.

# ---- data simulator ---------------------------------------------------------

sim_binary <- function(seed = 2024, n = 800) {
  withr::local_seed(seed)
  x1 <- rnorm(n)
  x2 <- rbinom(n, 1, 0.4)
  z <- rbinom(n, 1, plogis(0.3 * x1 - 0.6 * x2))
  y <- rbinom(n, 1, plogis(-0.4 + 1.1 * z + 0.5 * x1 - 0.3 * x2))
  yc <- 1.5 + 0.8 * z + 0.6 * x1 - 0.4 * x2 + rnorm(n)
  data.frame(x1, x2, z, y, yc)
}

# ---- model fitting: build the two models the engine consumes ----------------

# Fit the propensity score model and a weighted outcome model, returning both
# plus the psw weights. The weights are supplied to the outcome model as a psw
# object (unless strip_weights = TRUE) so the estimand and stabilization status
# survive into model.frame() and can be auto-detected by the spec constructor.
fit_binary_models <- function(
  dat,
  estimand,
  ps_link = "logit",
  outcome_family = "binomial",
  stabilize = FALSE,
  strip_weights = FALSE,
  adjust = TRUE
) {
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial(link = ps_link))
  wt_fun <- switch(
    estimand,
    ate = wt_ate,
    att = wt_att,
    atu = wt_atu,
    atm = wt_atm,
    ato = wt_ato,
    entropy = wt_entropy
  )
  wt_args <- list(ps_mod)
  if (estimand == "ate") {
    wt_args$stabilize <- stabilize
  }
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    do.call(wt_fun, wt_args)
  )
  model_wts <- if (strip_weights) as.double(wts) else wts

  outcome_var <- if (outcome_family == "binomial") "y" else "yc"
  rhs <- if (adjust) c("z", "x1") else "z"
  out_fmla <- stats::reformulate(rhs, response = outcome_var)
  if (outcome_family == "binomial") {
    # Tighten IRLS convergence so the reference outcome model sits at its MLE
    # to well below the 1e-8 point-estimate comparison tolerance. The default
    # glm tolerance can stop short of the root for some weight schemes (atm in
    # particular), while the M-estimator solves the score to machine precision.
    outcome_mod <- glm(
      out_fmla,
      data = dat,
      family = quasibinomial(),
      weights = model_wts,
      control = glm.control(epsilon = 1e-14, maxit = 200)
    )
  } else {
    outcome_mod <- lm(out_fmla, data = dat, weights = model_wts)
  }

  list(ps_mod = ps_mod, outcome_mod = outcome_mod, wts = wts)
}

# Fit the outcome model on the covariate alone, dropping the exposure, while
# keeping the ate weights the propensity score model implies. Used by the
# missing-exposure guard tests at the end of the file.
fit_outcome_without_exposure <- function(dat, wts) {
  glm(
    stats::reformulate("x1", response = "y"),
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )
}

# Estimand tilt h(e) for the standardized g-computation plug-in. ate is the flat
# tilt (h = 1); a tilted estimand weights each unit's counterfactual predictions
# by h of its propensity score. Mirrors the tilt the M-estimation marginal-mean
# rows apply when standardizing to the target population.
plugin_tilt <- function(ps, estimand, n) {
  if (estimand == "ate") {
    return(rep(1, n))
  }
  if (is.null(ps)) {
    stop("plugin_tilt(): a tilted estimand requires propensity scores in `ps`.")
  }
  switch(
    estimand,
    att = ps,
    atu = 1 - ps,
    atm = pmin(ps, 1 - ps),
    ato = ps * (1 - ps),
    entropy = -ps * log(ps) - (1 - ps) * log(1 - ps)
  )
}

# Direct plug-in reference: g-computation on the weighted outcome model, matching
# how the M-estimation marginal-mean rows construct counterfactual predictions.
# The counterfactual predictions are standardized to the target population by the
# estimand tilt h(ps): for ate (h = 1, ps = NULL) this is the ordinary mean; for
# a tilted estimand it is the h-weighted mean. The outcome family is detected from
# the model. Returns a named vector of the contrast point estimates.
plugin_contrasts <- function(
  outcome_mod,
  data,
  exposure_name = "z",
  estimand = "ate",
  ps = NULL
) {
  d1 <- data
  d0 <- data
  d1[[exposure_name]] <- 1
  d0[[exposure_name]] <- 0
  m1 <- predict(outcome_mod, newdata = d1, type = "response")
  m0 <- predict(outcome_mod, newdata = d0, type = "response")
  h <- plugin_tilt(ps, estimand, nrow(data))
  mu1 <- weighted.mean(m1, h)
  mu0 <- weighted.mean(m0, h)
  linear <- if (inherits(outcome_mod, "glm")) {
    stats::family(outcome_mod)$family == "gaussian"
  } else {
    TRUE
  }
  # Keyed by the pair of columns that names a row, so that the two
  # counterfactual mean rows are told apart rather than sharing the key "mean".
  means <- c("mean 0" = mu0, "mean 1" = mu1)
  if (linear) {
    c(means, "diff 1 vs 0" = mu1 - mu0)
  } else {
    c(
      means,
      "rd 1 vs 0" = mu1 - mu0,
      "log(rr) 1 vs 0" = log(mu1) - log(mu0),
      "log(or) 1 vs 0" = qlogis(mu1) - qlogis(mu0)
    )
  }
}

# ---- assertion helper -------------------------------------------------------

# The key one row of an estimates table is addressed by.
estimate_row_key <- function(estimates) {
  paste(estimates$effect, estimates$contrast)
}

# Compare an engine estimates table to a named reference vector, matching by the
# row key so row order is irrelevant.
expect_estimate_match <- function(estimates, reference, tolerance = 1e-8) {
  got <- estimates$estimate[match(
    names(reference),
    estimate_row_key(estimates)
  )]
  expect_equal(got, unname(reference), tolerance = tolerance)
}

# ---- point-estimate parity with the g-computation plug-in -------------------

test_that("ipw_mestimation ate point estimates match the g-computation plug-in for binomial outcomes", {
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")
  # The g-computation plug-in is the point-estimate oracle. Both standard error
  # methods report these same g-computation contrasts, so the plug-in pins the
  # engine estimates without routing through the linearization path, which is
  # restricted to exposure-only outcome models. ate is the flat tilt (h = 1);
  # the tilted estimands are pinned separately once standardization is in place.
  ref <- plugin_contrasts(mods$outcome_mod, dat, "z", estimand = "ate")
  spec <- ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
  got <- ipw_mestimation(spec)$estimates
  expect_estimate_match(got, ref, tolerance = 1e-8)
})

test_that("ipw_mestimation ate point estimates match the g-computation plug-in for gaussian outcomes", {
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate", outcome_family = "gaussian")
  ref <- plugin_contrasts(mods$outcome_mod, dat, "z", estimand = "ate")
  spec <- ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
  got <- ipw_mestimation(spec)$estimates
  expect_estimate_match(got, ref, tolerance = 1e-8)
})

# ---- standard-error cross-validation against linearization ------------------

# The linearization is a first-order (delta-method) approximation of the two-step
# variance, while M-estimation returns the exact empirical sandwich. The two are
# asymptotically equivalent but differ at finite samples by a realization-
# dependent amount. For most estimands that gap is well under 1 percent here, but
# the att log risk ratio sits around 2 percent at this sample size (the
# M-estimation value matches a nonparametric bootstrap; the linearization is the
# looser approximation). A 3 percent band keeps this a meaningful cross-method
# sanity check while accommodating that inherent gap. The outcome model is fit on
# the exposure alone, the domain where the linearization comparator is valid.
test_that("ipw_mestimation std.err matches linearization within 3 percent", {
  configs <- list(
    list(est = "ate", link = "logit", family = "binomial"),
    list(est = "ate", link = "probit", family = "binomial"),
    list(est = "ate", link = "cloglog", family = "binomial"),
    list(est = "att", link = "logit", family = "binomial"),
    list(est = "ato", link = "logit", family = "binomial"),
    list(est = "atm", link = "logit", family = "binomial"),
    list(est = "ate", link = "logit", family = "gaussian")
  )
  for (cfg in configs) {
    dat <- sim_binary()
    mods <- fit_binary_models(
      dat,
      cfg$est,
      ps_link = cfg$link,
      outcome_family = cfg$family,
      adjust = FALSE
    )
    ref <- ipw(
      mods$ps_mod,
      mods$outcome_mod,
      se_method = "linearization"
    )$estimates
    spec <- ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
    got <- ipw_mestimation(spec)$estimates
    got_se <- got$std.err[match(
      estimate_row_key(ref),
      estimate_row_key(got)
    )]
    rel <- abs(got_se - ref$std.err) / ref$std.err
    expect_true(
      all(rel < 0.03),
      label = paste0(
        cfg$est,
        "/",
        cfg$link,
        "/",
        cfg$family,
        " rel diff: ",
        paste(format(rel, digits = 3), collapse = ", ")
      )
    )
  }
})

# ---- atu and entropy: engine runs with finite SEs ---------------------------

# The tilted point-estimate parity for these estimands with an adjusted outcome
# model is pinned in the skipped tilt-standardization test below; here the engine
# is only exercised for a converged fit with finite, positive standard errors and
# ordered intervals, which holds regardless of the marginal-mean standardization.
test_that("ipw_mestimation runs atu and entropy with finite SEs", {
  for (est in c("atu", "entropy")) {
    dat <- sim_binary()
    mods <- fit_binary_models(dat, est)
    spec <- ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
    got <- ipw_mestimation(spec)$estimates

    expect_true(all(is.finite(got$std.err) & got$std.err > 0))
    expect_true(all(got$ci.lower < got$estimate & got$estimate < got$ci.upper))
  }
})

# ---- stabilized ate ---------------------------------------------------------

test_that("ipw_mestimation runs stabilized ate and matches the stabilized plug-in", {
  dat <- sim_binary(seed = 99, n = 2000)
  mods <- fit_binary_models(dat, "ate", stabilize = TRUE)
  spec <- ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
  got <- ipw_mestimation(spec)$estimates

  ref <- plugin_contrasts(mods$outcome_mod, dat, "z", estimand = "ate")
  expect_estimate_match(got, ref, tolerance = 1e-8)
  expect_true(all(is.finite(got$std.err) & got$std.err > 0))
})

# ---- estimates table shape --------------------------------------------------

test_that("ipw_mestimation estimates table has the documented shape", {
  dat <- sim_binary()

  mods <- fit_binary_models(dat, "ate")
  spec <- ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
  got <- ipw_mestimation(spec, conf_level = 0.95)$estimates

  expect_named(
    got,
    c(
      "effect",
      "contrast",
      "estimate",
      "std.err",
      "z",
      "ci.lower",
      "ci.upper",
      "conf.level",
      "p.value"
    )
  )
  expect_equal(got$effect, c("mean", "mean", "rd", "log(rr)", "log(or)"))
  expect_equal(got$contrast, c("0", "1", rep("1 vs 0", 3)))
  expect_true(all(got$conf.level == 0.95))

  # gaussian outcome collapses to a single difference row beside the means
  mods_g <- fit_binary_models(dat, "ate", outcome_family = "gaussian")
  spec_g <- ipw_spec_binary(mods_g$ps_mod, mods_g$outcome_mod)
  got_g <- ipw_mestimation(spec_g)$estimates
  expect_equal(got_g$effect, c("mean", "mean", "diff"))
  expect_equal(got_g$contrast, c("0", "1", "1 vs 0"))

  # a non-default confidence level rescales the interval half-width by qnorm
  got90 <- ipw_mestimation(spec, conf_level = 0.9)$estimates
  expect_true(all(got90$conf.level == 0.9))

  half95 <- (got$ci.upper - got$estimate) / got$std.err
  half90 <- (got90$ci.upper - got90$estimate) / got90$std.err
  expect_equal(half95, rep(qnorm(0.975), nrow(got)), tolerance = 1e-8)
  expect_equal(half90, rep(qnorm(0.95), nrow(got90)), tolerance = 1e-8)
  expect_true(all(half90 < half95))
})

# ---- fit object -------------------------------------------------------------

test_that("ipw_mestimation returns a converged deli fit with named theta", {
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")
  spec <- ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
  res <- ipw_mestimation(spec)
  fit <- res$fit

  co <- coef(fit)
  expect_true(all(is.finite(co)))
  expect_equal(length(co), length(ipw_theta_layout(spec)$init))

  nm <- names(co)
  expect_false(any(is.na(nm) | nm == ""))

  vc <- vcov(fit)
  expect_equal(dim(vc), c(length(co), length(co)))

  # the mean and contrast rows of the solved theta equal the reported estimates
  # (addressed by position, since theta names are not unique across blocks). The
  # binary mu block is seeded (mu1, mu0) and reported reference level first.
  got <- res$estimates
  layout <- ipw_theta_layout(spec)
  reported_idx <- c(rev(layout$idx$mu), layout$idx$contrast)
  expect_equal(unname(co[reported_idx]), got$estimate, tolerance = 1e-8)
})

# ---- name collisions between covariates and contrast labels ------------------

test_that("ipw_mestimation addresses contrast rows by position, not by name", {
  # A covariate literally named "rd" collides with the rd contrast label. The ps
  # and outcome coefficient blocks precede the contrast block in theta and keep
  # their term names, so name-based subsetting of coef(fit) would return the ps
  # coefficient on "rd" instead of the causal contrast. Positional indexing must
  # recover the true contrast.
  withr::local_seed(2024)
  n <- 800
  rd <- rnorm(n)
  x1 <- rnorm(n)
  z <- rbinom(n, 1, plogis(0.3 * rd - 0.2 * x1))
  y <- rbinom(n, 1, plogis(-0.4 + 1.1 * z + 0.5 * rd - 0.3 * x1))
  dat <- data.frame(rd, x1, z, y)

  ps_mod <- glm(z ~ rd + x1, data = dat, family = binomial())
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_mod)
  )
  outcome_mod <- glm(
    y ~ z + rd + x1,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )

  spec <- ipw_spec_binary(ps_mod, outcome_mod)
  got <- ipw_mestimation(spec)$estimates

  ref <- plugin_contrasts(outcome_mod, dat, "z", estimand = "ate")
  expect_estimate_match(got, ref, tolerance = 1e-8)

  # the reported rd row is the contrast, not the ps model's coefficient on the
  # covariate that shares its name
  rd_estimate <- got$estimate[got$effect == "rd"]
  expect_false(isTRUE(all.equal(rd_estimate, unname(coef(ps_mod)["rd"]))))
})

# ---- weight-consistency preflight -------------------------------------------

test_that("ipw_check_weight_consistency passes for consistent models", {
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")
  spec <- ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
  observed <- as.double(model.weights(model.frame(mods$outcome_mod)))
  expect_true(ipw_check_weight_consistency(spec, observed))
})

test_that("ipw_check_weight_consistency recomputes from the layout it is given", {
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")
  spec <- ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
  observed <- as.double(model.weights(model.frame(mods$outcome_mod)))
  layout <- ipw_theta_layout(spec)

  # The engine already holds the layout by the time it reaches the preflight, so
  # it hands that one over rather than partitioning the same spec twice. Passing
  # the layout the default would have built reaches the same verdict.
  expect_true(ipw_check_weight_consistency(spec, observed, layout = layout))

  # and the supplied layout is what the recomputation reads: moving its
  # propensity score block moves the weights it rebuilds, so consistent weights
  # are rejected against it
  moved <- layout
  moved$init[moved$idx$ps] <- moved$init[moved$idx$ps] + 0.5
  expect_error(
    ipw_check_weight_consistency(spec, observed, layout = moved),
    class = "propensity_ipw_weights_mismatch_error"
  )
})

test_that("ipw_check_weight_consistency reads two positional arguments", {
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")
  spec <- ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
  observed <- as.double(model.weights(model.frame(mods$outcome_mod)))

  # The layout sits between the weights and `call`, so the two-argument
  # positional form still has to resolve to the spec and the weights, and still
  # has to build its own layout.
  expect_true(ipw_check_weight_consistency(spec, observed))
  expect_error(
    ipw_check_weight_consistency(spec, 2 * observed),
    class = "propensity_ipw_weights_mismatch_error"
  )
})

test_that("ipw_check_weight_consistency errors on weights from a different ps model", {
  dat <- sim_binary()
  ps_a <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts_a <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_a)
  )
  outcome_mod <- glm(
    y ~ z + x1,
    data = dat,
    family = quasibinomial(),
    weights = wts_a
  )
  # the spec's ps block comes from a different model than the one that produced
  # the outcome weights, so the recomputed weights will not match
  ps_b <- glm(z ~ x1, data = dat, family = binomial())
  spec <- ipw_spec_binary(ps_b, outcome_mod)
  observed <- as.double(model.weights(model.frame(outcome_mod)))
  expect_error(
    ipw_check_weight_consistency(spec, observed),
    class = "propensity_ipw_weights_mismatch_error"
  )
})

test_that("ipw_check_weight_consistency errors on manually doubled weights", {
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")
  spec <- ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
  doubled <- 2 * as.double(model.weights(model.frame(mods$outcome_mod)))
  expect_error(
    ipw_check_weight_consistency(spec, doubled),
    class = "propensity_ipw_weights_mismatch_error"
  )
})

test_that("the weight-consistency error names a focal level as a possible cause", {
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")
  spec <- ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
  doubled <- 2 * as.double(model.weights(model.frame(mods$outcome_mod)))

  # Hand-built weights carry no focal level for the guard in ipw() to read, so
  # the mismatch error is the only place a flipped focal level can be raised as
  # an explanation.
  expect_error(
    ipw_check_weight_consistency(spec, doubled),
    class = "propensity_ipw_weights_mismatch_error",
    regexp = "focal"
  )
})

# ---- the weight-consistency message states a comparison, not a verdict ------
#
# The guard knows one thing: the weights it recomputed from `wt_mod` are not the
# weights `outcome_mod` was fit with. Several situations produce that, and only
# one of them is weights that are wrong. A `.data` whose values differ from the
# data the models were fit to moves the recomputed weights while the supplied
# ones stay exactly right, and so does a weight vector trimmed, truncated, or
# normalized after the fit. So the message reports the comparison, offers the
# causes as possibilities, and keeps the refit as the remedy for the cause it
# fits rather than presenting it as the diagnosis.

# Doubling is the simplest divergence that still leaves an estimand for the spec
# constructor to detect: psw arithmetic keeps the class and its attributes, so
# the values are the only thing wrong.
fit_mismatched_binary_models <- function(dat) {
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- withr::with_options(list(propensity.quiet = TRUE), wt_ate(ps_mod))
  outcome_mod <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts + wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )
  list(ps_mod = ps_mod, outcome_mod = outcome_mod)
}

# The condition holds the headline and the bullets in separate fields, each one
# still unwrapped, so reading them there keeps these assertions independent of
# the console width cli would otherwise wrap to. The stored strings carry cli's
# backslash line continuations, which collapse to single spaces here.
mismatch_message_parts <- function(err) {
  collapse <- function(x) {
    trimws(gsub("[[:space:]]+", " ", gsub("\\\\", "", x)))
  }
  list(
    headline = collapse(paste(err$message, collapse = " ")),
    bullets = setNames(collapse(unname(err$body)), names(err$body))
  )
}

# Raise the error on the binary M-estimation route and hand back the condition.
weight_mismatch_error <- function() {
  mods <- fit_mismatched_binary_models(sim_binary())
  expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation"),
    class = "propensity_ipw_weights_mismatch_error"
  )
}

test_that("the weight-consistency error opens with the comparison it made", {
  parts <- mismatch_message_parts(weight_mismatch_error())

  # The first line names both sides of the comparison and the fact that they
  # disagree. Which side is at fault is not settled here and must not be stated
  # as though it were.
  expect_match(parts$headline, "recomputed from `wt_mod`", fixed = TRUE)
  expect_match(parts$headline, "differ", fixed = TRUE)
  expect_match(parts$headline, "`outcome_mod`", fixed = TRUE)

  # Weights that are exactly right reach this error too, so the first line must
  # not open by declaring them wrong or by demanding something of them.
  expect_false(grepl("not consistent", parts$headline, fixed = TRUE))
  expect_false(grepl("inconsistent", parts$headline, fixed = TRUE))
  expect_false(grepl("\\bmust\\b", parts$headline))

  # The tolerance qualifies the claim: a divergence below it is not reported at
  # all, so the comparison is only meaningful with the number attached.
  full <- paste(c(parts$headline, parts$bullets), collapse = " ")
  expect_match(full, "relative tolerance 1e-6", fixed = TRUE)
})

test_that("the weight-consistency error lists the causes of a divergence", {
  parts <- mismatch_message_parts(weight_mismatch_error())
  info <- parts$bullets[names(parts$bullets) == "i"]
  expect_gt(length(info), 0)

  # One informational bullet raises the estimand and the focal level together:
  # weights built under either one differ from the weights `ipw()` resolved, and
  # neither difference is visible in the comparison itself.
  expect_true(any(grepl("estimand", info) & grepl("focal", info)))

  # Another raises `.data`, the cause that leaves the weights correct. Values
  # that differ from the data the models were fit to move the recomputed weights
  # on their own, and no amount of refitting addresses that.
  expect_true(any(grepl("`.data`", info, fixed = TRUE)))

  # A third raises weights modified after the propensity score model was fit.
  # The recomputation rebuilds them from that model alone, so trimming,
  # truncation, or normalization applied afterwards shows up here as a
  # divergence even though nothing about the analysis is wrong.
  expect_true(any(grepl("trimm", info) & grepl("normaliz", info)))
})

test_that("the weight-consistency error hedges the refit remedy", {
  parts <- mismatch_message_parts(weight_mismatch_error())
  refit <- parts$bullets[grepl("Refit", parts$bullets, fixed = TRUE)]
  expect_length(refit, 1)

  # Refitting is the fix when the weights are the cause and the wrong advice
  # when they are not, so the sentence has to carry that condition rather than
  # read as the single next step.
  expect_match(refit, "\\b(if|when)\\b")
})

test_that("the weight-consistency error message is stable on the binary mestimation route", {
  mods <- fit_mismatched_binary_models(sim_binary())

  expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation"),
    class = "propensity_ipw_weights_mismatch_error"
  )
  expect_snapshot(
    error = TRUE,
    cnd_class = TRUE,
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")
  )
})

test_that("ipw_spec_binary errors when the estimand cannot be determined", {
  dat <- sim_binary()
  # plain numeric weights carry no estimand attribute, so with estimand = NULL
  # there is nothing to detect
  mods <- fit_binary_models(dat, "ate", strip_weights = TRUE)
  expect_error(
    ipw_spec_binary(mods$ps_mod, mods$outcome_mod, estimand = NULL),
    class = "propensity_error"
  )
})

# ---- tilted marginal-mean standardization (att/atu/ato/atm/entropy) ----------
#
# The marginal-mean rows of the stacked system standardize to the estimand's
# target population, mu_a = sum_i h(e_i) m_a(x_i) / sum_i h(e_i). An unweighted
# mean of counterfactual predictions over the whole sample is correct only for
# ate; with a covariate-adjusted outcome model and a heterogeneous effect it
# reports the ate-type contrast for every estimand, which is why these tests
# combine both features. A saturated outcome model (y ~ z) has predictions
# constant within arm, so the tilt is a no-op on the contrast; that case is a
# live regression anchor.

# Heterogeneous-effect simulator with stored potential outcomes. The propensity
# e = plogis(1.5 x) and the effect y1 - y0 = 2 + 1.5 x are both increasing in x,
# so the tilted target populations (att up-weights high e, atu low e) carry
# genuinely different average effects than the ate.
sim_tilt <- function(seed = 501, n = 20000) {
  withr::local_seed(seed)
  x <- rnorm(n)
  e <- plogis(1.5 * x)
  z <- rbinom(n, 1, e)
  y0 <- x + rnorm(n)
  y1 <- y0 + (2 + 1.5 * x)
  y <- z * y1 + (1 - z) * y0
  data.frame(x, e, z, y0, y1, y)
}

test_that("mestimation diff matches the tilted oracle under a heterogeneous effect", {
  dat <- sim_tilt()
  ps_mod <- glm(z ~ x, data = dat, family = binomial())
  e_hat <- as.double(predict(ps_mod, type = "response"))
  tau <- dat$y1 - dat$y0

  for (est in c("att", "atu", "ato")) {
    wt_fun <- switch(est, att = wt_att, atu = wt_atu, ato = wt_ato)
    wts <- withr::with_options(list(propensity.quiet = TRUE), wt_fun(ps_mod))
    om <- lm(y ~ z * x, data = dat, weights = wts)
    spec <- ipw_spec_binary(ps_mod, om)
    got <- ipw_mestimation(spec)$estimates
    est_diff <- got$estimate[got$effect == "diff"]
    se <- got$std.err[got$effect == "diff"]

    # exact: the engine reports the tilt-standardized g-computation from the
    # fitted model, weighted.mean(m1 - m0, h(e_hat))
    ref <- plugin_contrasts(om, dat, "z", estimand = est, ps = e_hat)[[
      "diff 1 vs 0"
    ]]
    expect_equal(est_diff, ref, tolerance = 1e-6, label = est)

    # within sampling noise of the simulation oracle (h-tilted mean of the
    # simulated individual effects)
    oracle <- weighted.mean(tau, plugin_tilt(dat$e, est, nrow(dat)))
    expect_lt(abs(est_diff - oracle), 3 * se, label = est)

    # att and atu target populations are far from the ate
    if (est %in% c("att", "atu")) {
      ate_plain <- plugin_contrasts(om, dat, "z", estimand = "ate")[[
        "diff 1 vs 0"
      ]]
      expect_gt(abs(est_diff - ate_plain), 10 * se, label = est)
    }
  }
})

test_that("mestimation att marginal means equal the tilt-standardized predictions at the solved theta", {
  dat <- sim_binary()
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- withr::with_options(list(propensity.quiet = TRUE), wt_att(ps_mod))
  outcome_mod <- glm(
    y ~ z + x1,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )
  spec <- ipw_spec_binary(ps_mod, outcome_mod)
  res <- ipw_mestimation(spec)

  co <- coef(res$fit)
  layout <- ipw_theta_layout(spec)
  th_ps <- co[layout$idx$ps]
  th_out <- co[layout$idx$out]
  th_mu <- co[layout$idx$mu]

  # rebuild e_hat and the counterfactual predictions from the solved blocks
  e_hat <- plogis(as.vector(spec$ps$X %*% th_ps))
  pred1 <- plogis(as.vector(spec$outcome$X_counterfactual$X1 %*% th_out))
  pred0 <- plogis(as.vector(spec$outcome$X_counterfactual$X0 %*% th_out))

  # att tilt is h(e) = e
  expect_equal(
    unname(th_mu[[1]]),
    weighted.mean(pred1, e_hat),
    tolerance = 1e-8
  )
  expect_equal(
    unname(th_mu[[2]]),
    weighted.mean(pred0, e_hat),
    tolerance = 1e-8
  )
})

test_that("mestimation tilted point estimates match the tilt-standardized plug-in for binomial outcomes", {
  for (est in c("att", "atu", "atm", "ato", "entropy")) {
    dat <- sim_binary()
    mods <- fit_binary_models(dat, est)
    e_hat <- as.double(predict(mods$ps_mod, type = "response"))
    ref <- plugin_contrasts(
      mods$outcome_mod,
      dat,
      "z",
      estimand = est,
      ps = e_hat
    )
    spec <- ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
    got <- ipw_mestimation(spec)$estimates
    expect_estimate_match(got, ref, tolerance = 1e-8)
  }
})

test_that("mestimation att with a saturated outcome model matches the tilt-standardized plug-in", {
  # A saturated outcome model has predictions constant within arm, so the att
  # tilt is a no-op on the contrast and the engine matches the tilt-standardized
  # plug-in whether or not the standardization is applied. This anchors the
  # exposure-only case.
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "att", adjust = FALSE)
  e_hat <- as.double(predict(mods$ps_mod, type = "response"))
  ref <- plugin_contrasts(
    mods$outcome_mod,
    dat,
    "z",
    estimand = "att",
    ps = e_hat
  )
  spec <- ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
  got <- ipw_mestimation(spec)$estimates
  expect_estimate_match(got, ref, tolerance = 1e-8)
})

test_that("mestimation categorical att matches the tilt-standardized plug-in", {
  skip_if_not_installed("nnet")
  withr::local_seed(913)
  n <- 900
  x <- rnorm(n)
  eta_b <- -0.3 + 0.9 * x
  eta_c <- -0.2 - 0.8 * x
  den <- 1 + exp(eta_b) + exp(eta_c)
  u <- runif(n)
  pa <- 1 / den
  pb <- exp(eta_b) / den
  a <- ifelse(u < pa, "a", ifelse(u < pa + pb, "b", "c"))
  a <- factor(a, levels = c("a", "b", "c"))
  y <- rbinom(
    n,
    1,
    plogis(-0.4 + 0.6 * (a == "b") + 0.9 * (a == "c") + 0.5 * x)
  )
  dat <- data.frame(x, a, y)

  # Tighten the multinom convergence so the fitted coefficients sit at the same
  # multinomial score root the stacked ee_mlogit block re-solves; the default
  # tolerance leaves a ~1e-6 gap between the fitted probabilities that tilt the
  # oracle and the re-solved probabilities the engine tilts by.
  ps_mod <- nnet::multinom(a ~ x, data = dat, trace = FALSE, reltol = 1e-13)
  ps_mat <- predict(ps_mod, type = "probs")
  focal <- "b"
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_att(ps_mat, dat$a, exposure_type = "categorical", .focal_level = focal)
  )
  outcome_mod <- glm(
    y ~ a + x,
    data = dat,
    family = quasibinomial(),
    weights = wts
  )
  spec <- ipw_spec_categorical(ps_mod, outcome_mod, .focal_level = focal)
  got <- ipw_mestimation(spec)$estimates

  # tilt-standardized plug-in with h = e_focal (the focal-level probability)
  levs <- levels(dat$a)
  h <- ps_mat[, match(focal, levs)]
  mu <- vapply(
    levs,
    function(l) {
      d <- dat
      d$a <- factor(l, levels = levs)
      weighted.mean(predict(outcome_mod, newdata = d, type = "response"), h)
    },
    numeric(1)
  )
  nonref <- levs[-1]
  ref_rd <- vapply(nonref, function(l) mu[[l]] - mu[[1]], numeric(1))
  got_rd <- got$estimate[got$effect == "rd"]
  expect_equal(got_rd, unname(ref_rd), tolerance = 1e-8)
})

# ---- SE oracle: nonparametric bootstrap of the g-computation estimator -------

# Bootstrap the tilt-standardized g-computation estimator for a given estimand,
# refitting both the propensity score and outcome models on each resample. The
# tilt uses the resample's own fitted propensity scores. Runs on the
# heterogeneous-effect fixture so the att target genuinely differs from the ate.
boot_gcomp_diffs <- function(dat, estimand, reps = 200, seed = 7) {
  n <- nrow(dat)
  withr::local_seed(seed)
  replicate(reps, {
    idx <- sample(n, replace = TRUE)
    d <- dat[idx, ]
    ps_b <- glm(z ~ x, data = d, family = binomial())
    e_b <- as.double(predict(ps_b, type = "response"))
    wt_fun <- switch(estimand, ate = wt_ate, att = wt_att)
    w_b <- withr::with_options(list(propensity.quiet = TRUE), wt_fun(ps_b))
    om_b <- lm(y ~ z * x, data = d, weights = w_b)
    plugin_contrasts(om_b, d, "z", estimand = estimand, ps = e_b)[[
      "diff 1 vs 0"
    ]]
  })
}

test_that("mestimation ate SE matches a nonparametric bootstrap for an adjusted outcome model", {
  dat <- sim_tilt(seed = 321, n = 1500)
  ps_mod <- glm(z ~ x, data = dat, family = binomial())
  wts <- withr::with_options(list(propensity.quiet = TRUE), wt_ate(ps_mod))
  outcome_mod <- lm(y ~ z * x, data = dat, weights = wts)
  spec <- ipw_spec_binary(ps_mod, outcome_mod)
  got <- ipw_mestimation(spec)$estimates
  eng_diff <- got$estimate[got$effect == "diff"]
  eng_se <- got$std.err[got$effect == "diff"]

  boot <- boot_gcomp_diffs(dat, "ate")
  boot_se <- sd(boot)

  # the sandwich SE and the bootstrap SE of the g-computation estimator agree to
  # within a generous band; the point estimate sits inside the bootstrap spread
  expect_lt(abs(eng_se - boot_se) / boot_se, 0.15)
  expect_lt(abs(eng_diff - mean(boot)), 3 * boot_se)
})

test_that("mestimation att SE matches a nonparametric bootstrap for an adjusted outcome model", {
  dat <- sim_tilt(seed = 321, n = 1500)
  ps_mod <- glm(z ~ x, data = dat, family = binomial())
  wts <- withr::with_options(list(propensity.quiet = TRUE), wt_att(ps_mod))
  outcome_mod <- lm(y ~ z * x, data = dat, weights = wts)
  spec <- ipw_spec_binary(ps_mod, outcome_mod)
  got <- ipw_mestimation(spec)$estimates
  eng_diff <- got$estimate[got$effect == "diff"]
  eng_se <- got$std.err[got$effect == "diff"]

  boot <- boot_gcomp_diffs(dat, "att")
  boot_se <- sd(boot)

  # the engine must report the tilted estimator: its point estimate sits inside
  # the bootstrap spread of the tilted g-computation (the untilted engine reports
  # the ate-type contrast, many SEs away), and its SE matches the bootstrap
  expect_lt(abs(eng_diff - mean(boot)), 3 * boot_se)
  expect_lt(abs(eng_se - boot_se) / boot_se, 0.15)
})

# ---- outcome-family validation ----------------------------------------------
#
# Only an lm, a gaussian-identity glm, and a binomial or quasibinomial glm are
# supported as outcome models. The spec constructors classify the model with a
# two-way branch, gaussian/identity for an lm or gaussian glm and binomial/<link>
# otherwise, so without a validator ahead of it a poisson, quasipoisson, Gamma,
# or inverse-gaussian model is stacked as a binomial score and a non-identity
# gaussian link is stacked as identity. The rejection tests pin a classed error
# naming the unsupported family or link.

# Data with count and positive-continuous outcomes for the family tests, so an
# outcome model can be fit with poisson, quasipoisson, Gamma, inverse gaussian,
# or a non-identity gaussian link.
family_data <- function(seed = 2024, n = 500) {
  withr::local_seed(seed)
  x1 <- rnorm(n)
  x2 <- rbinom(n, 1, 0.4)
  z <- rbinom(n, 1, plogis(0.3 * x1 - 0.6 * x2))
  y <- rbinom(n, 1, plogis(-0.4 + 1.1 * z + 0.5 * x1 - 0.3 * x2))
  ycount <- rpois(n, exp(-0.6 + 0.3 * z + 0.2 * x1))
  ypos <- exp(0.2 + 0.3 * z + 0.2 * x1 + 0.3 * rnorm(n))
  data.frame(x1, x2, z, y, ycount, ypos)
}

# Logit ps model and an ATE-weighted outcome model of the requested family. The
# outcome fit is silenced because a binomial fit on fractional weights warns
# about non-integer successes; the family, not the fit, is under test.
family_binary_models <- function(dat, family, response) {
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  ps <- predict(ps_mod, type = "response")
  wts <- wt_ate(ps, dat$z, exposure_type = "binary", .focal_level = 1)
  fmla <- stats::reformulate("z", response)
  outcome_mod <- if (identical(family, "lm")) {
    lm(fmla, data = dat, weights = wts)
  } else {
    suppressWarnings(glm(fmla, data = dat, family = family, weights = wts))
  }
  list(ps_mod = ps_mod, outcome_mod = outcome_mod)
}

test_that("ipw_spec_binary rejects unsupported outcome families and links", {
  dat <- family_data()
  cases <- list(
    list(label = "poisson", family = poisson(), response = "ycount"),
    list(label = "quasipoisson", family = quasipoisson(), response = "ycount"),
    list(label = "Gamma", family = Gamma(), response = "ypos"),
    list(
      label = "inverse.gaussian",
      family = inverse.gaussian(),
      response = "ypos"
    ),
    list(
      label = "gaussian(log)",
      family = gaussian(link = "log"),
      response = "ypos"
    )
  )
  for (case in cases) {
    mods <- family_binary_models(dat, case$family, case$response)
    expect_error(
      ipw_spec_binary(mods$ps_mod, mods$outcome_mod),
      class = "propensity_ipw_family_error",
      label = case$label
    )
  }
})

test_that("ipw_spec_binary error names the unsupported outcome family", {
  dat <- family_data()
  mods <- family_binary_models(dat, poisson(), "ycount")
  expect_snapshot(
    error = TRUE,
    ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
  )
})

test_that("ipw_spec_binary accepts lm, gaussian-identity, binomial, and quasibinomial outcomes", {
  dat <- family_data()

  m_lm <- family_binary_models(dat, "lm", "y")
  spec_lm <- ipw_spec_binary(m_lm$ps_mod, m_lm$outcome_mod)
  expect_equal(spec_lm$outcome$family, "gaussian")
  expect_equal(spec_lm$outcome$link, "identity")

  m_g <- family_binary_models(dat, gaussian(), "y")
  spec_g <- ipw_spec_binary(m_g$ps_mod, m_g$outcome_mod)
  expect_equal(spec_g$outcome$family, "gaussian")
  expect_equal(spec_g$outcome$link, "identity")

  m_b <- family_binary_models(dat, binomial(), "y")
  spec_b <- ipw_spec_binary(m_b$ps_mod, m_b$outcome_mod)
  expect_equal(spec_b$outcome$family, "binomial")
  expect_equal(spec_b$outcome$link, "logit")

  m_qb <- family_binary_models(dat, quasibinomial(), "y")
  spec_qb <- ipw_spec_binary(m_qb$ps_mod, m_qb$outcome_mod)
  expect_equal(spec_qb$outcome$family, "binomial")
  expect_equal(spec_qb$outcome$link, "logit")
})

# ---- binary propensity score link validation --------------------------------
#
# `ps_link` documents exactly three links for a binary propensity score model:
# logit, probit, and cloglog, which is also the set the linearization path
# arg-matches in derive_link() and derive_score_factor(). The M-estimation path
# restricts the resolved link to the same three at the entry of
# ipw_spec_binary(). The guard belongs there because the resolved link is
# otherwise only ever consumed by ipw_inv_link(), which serves outcome-link
# reconstruction as well and so accepts identity and log too: an unsupported
# propensity model would be estimated without comment or abort from an internal
# frame with a message that names neither the argument nor the supported set.
#
# Controls for the three supported links on the M-estimation path are covered by
# "ipw_mestimation std.err matches linearization within 3 percent", which builds
# a spec with ipw_spec_binary() and solves it for each of logit, probit, and
# cloglog.

test_that("mestimation rejects a propensity score link outside the supported set", {
  dat <- sim_binary()
  # Both entry points are asserted. The validation belongs at spec construction,
  # so ipw_spec_binary() must reject the link on its own rather than relying on
  # ipw() to reach it first.
  for (link in c("cauchit", "log", "identity")) {
    mods <- fit_binary_models(dat, "ate", ps_link = link)
    expect_error(
      ipw(mods$ps_mod, mods$outcome_mod),
      class = "propensity_ipw_link_error",
      label = link
    )
    expect_error(
      ipw_spec_binary(mods$ps_mod, mods$outcome_mod),
      class = "propensity_ipw_link_error",
      label = link
    )
  }
})

test_that("the propensity score link error names the link and the supported set", {
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate", ps_link = "cauchit")

  cnd <- rlang::catch_cnd(ipw(mods$ps_mod, mods$outcome_mod))
  msg <- conditionMessage(cnd)

  # The message must name the offending link and every supported link, so a user
  # reading it knows both what was rejected and what to fit instead. Asserted
  # outside the snapshot because snapshots are skipped under --as-cran.
  expect_match(msg, "cauchit", fixed = TRUE)
  expect_match(msg, "logit", fixed = TRUE)
  expect_match(msg, "probit", fixed = TRUE)
  expect_match(msg, "cloglog", fixed = TRUE)

  # The error must be attributed to ipw(), the user-facing entry point, not to
  # the internal frame that raises it.
  expect_identical(as.character(cnd$call[[1]]), "ipw")

  expect_snapshot(error = TRUE, ipw(mods$ps_mod, mods$outcome_mod))
})

test_that("the ps_link argument is validated against the supported set", {
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate", ps_link = "logit")

  # Every call below supplies `ps_link`, which is deprecated. The deprecation is
  # pinned in test-ipw-se-method.R; silencing it here keeps this test about the
  # validation of the resolved link alone.
  withr::local_options(lifecycle_verbosity = "quiet")

  # A supported override is still accepted.
  expect_s3_class(ipw(mods$ps_mod, mods$outcome_mod, ps_link = "logit"), "ipw")

  # The argument overrides the family link, so what must be validated is the
  # resolved link rather than the link the propensity model was fit with. An
  # unsupported override otherwise reaches the weight-consistency preflight,
  # which reports a weights mismatch and directs the user to refit the outcome
  # model, naming the wrong problem.
  for (link in c("log", "identity", "cauchit")) {
    expect_error(
      ipw(mods$ps_mod, mods$outcome_mod, ps_link = link),
      class = "propensity_ipw_link_error",
      label = link
    )
  }
})

# ---- factor and logical outcome responses -----------------------------------
#
# The spec constructors store the outcome through ipw_outcome_numeric(), where
# the raw response comes from model.frame or a .data column. A plain
# as.double() on a binomial glm's factor response (first level failure, others
# success) yields level codes 1/2 instead of 0/1, leaving the stacked binomial
# score with no root and failing the solve. A logical response already doubles
# to 0/1. These tests pin that a factor response matches the numeric-0/1 fit.
# quasibinomial is used throughout: its $y matches binomial for a factor response
# and it is the weighted-outcome convention. quasibinomial does not warn about
# non-integer successes on fractional weights (unlike binomial), so the fixture
# fits are wrapped in suppressWarnings only defensively.

response_binary_data <- function() {
  dat <- sim_binary()
  dat$yf <- factor(ifelse(dat$y == 1, "yes", "no"), levels = c("no", "yes"))
  dat$yl <- dat$y == 1
  dat
}

response_binary_setup <- function(dat) {
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  wts <- wt_ate(
    predict(ps_mod, type = "response"),
    dat$z,
    exposure_type = "binary",
    .focal_level = 1
  )
  list(ps_mod = ps_mod, wts = wts)
}

response_outcome <- function(response, dat, wts) {
  suppressWarnings(glm(
    stats::reformulate("z", response),
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  ))
}

test_that("mestimation matches a factor outcome response to the numeric fit", {
  dat <- response_binary_data()
  s <- response_binary_setup(dat)
  num <- ipw(s$ps_mod, response_outcome("y", dat, s$wts))$estimates
  fac <- ipw(s$ps_mod, response_outcome("yf", dat, s$wts))$estimates
  expect_equal(fac$estimate, num$estimate, tolerance = 1e-8)
  expect_equal(fac$std.err, num$std.err, tolerance = 1e-8)
})

test_that("mestimation matches a logical outcome response to the numeric fit", {
  dat <- response_binary_data()
  s <- response_binary_setup(dat)
  num <- ipw(s$ps_mod, response_outcome("y", dat, s$wts))$estimates
  lgl <- ipw(s$ps_mod, response_outcome("yl", dat, s$wts))$estimates
  expect_equal(lgl$estimate, num$estimate, tolerance = 1e-8)
  expect_equal(lgl$std.err, num$std.err, tolerance = 1e-8)
})

test_that("mestimation matches a factor outcome supplied through .data", {
  dat <- response_binary_data()
  s <- response_binary_setup(dat)
  num <- ipw(s$ps_mod, response_outcome("y", dat, s$wts), .data = dat)$estimates
  fac <- ipw(
    s$ps_mod,
    response_outcome("yf", dat, s$wts),
    .data = dat
  )$estimates
  expect_equal(fac$estimate, num$estimate, tolerance = 1e-8)
  expect_equal(fac$std.err, num$std.err, tolerance = 1e-8)
})

test_that("mestimation matches a three-level factor outcome to the numeric fit", {
  dat <- response_binary_data()
  # A three-level factor whose first level is the failure: glm maps every
  # non-first level to success, so the response is 0/1, but as.double(f) is
  # 1/2/3 and as.double(f) - 1 is 0/1/2. Only reading the converted response
  # (level != first) gives the numeric fit; this pins the .data-column rule.
  dat$yf3 <- factor(
    ifelse(dat$y == 0, "none", ifelse(dat$x1 > 0, "severe", "mild")),
    levels = c("none", "mild", "severe")
  )
  dat$ynum <- as.double(dat$yf3 != "none")
  s <- response_binary_setup(dat)
  num <- ipw(
    s$ps_mod,
    response_outcome("ynum", dat, s$wts),
    .data = dat
  )$estimates
  fac <- ipw(
    s$ps_mod,
    response_outcome("yf3", dat, s$wts),
    .data = dat
  )$estimates
  expect_equal(fac$estimate, num$estimate, tolerance = 1e-8)
  expect_equal(fac$std.err, num$std.err, tolerance = 1e-8)
})

# ---- binary ps design extraction with .data ---------------------------------
#
# ipw_spec_binary takes its propensity design from the shared
# ipw_extract_ps_design() helper, in parity with the categorical and continuous
# paths. So a binary ps model fit with model = FALSE whose fitting data is gone
# rebuilds its design from .data, and without .data raises the informative
# propensity_ipw_data_error rather than a raw "object not found". These tests
# pin the guarded, .data-aware behavior.

ps_design_data <- function(seed = 2024, n = 600) {
  withr::local_seed(seed)
  x1 <- rnorm(n)
  cov <- factor(sample(c("a", "b", "c"), n, replace = TRUE))
  z <- rbinom(n, 1, plogis(0.3 * x1 - 0.4 * (cov == "b")))
  y <- rbinom(n, 1, plogis(-0.4 + 1.0 * z + 0.5 * x1))
  data.frame(x1, cov, z, y)
}

# A three-level exposure drawn from a multinomial in `x1`. Cutting `x1` into
# three bins instead would make the exposure a deterministic function of the
# covariate, which separates the multinomial fit: its fitted probabilities
# reach exactly 0 and 1, which are outside the open interval the weight
# functions require.
ps_design_categorical <- function(dat, seed = 2025) {
  withr::local_seed(seed)
  eta_b <- -0.2 + 0.8 * dat$x1
  eta_c <- 0.1 - 0.6 * dat$x1
  denom <- 1 + exp(eta_b) + exp(eta_c)
  p_a <- 1 / denom
  p_b <- exp(eta_b) / denom
  u <- runif(nrow(dat))
  factor(
    ifelse(u < p_a, "a", ifelse(u < p_a + p_b, "b", "c")),
    levels = c("a", "b", "c")
  )
}

test_that("mestimation reconstructs the binary ps design from .data when the fit frame is gone", {
  dat <- ps_design_data()
  ctrl <- glm.control(epsilon = 1e-14, maxit = 200)
  # model = FALSE drops the stored model frame; removing the fitting data leaves
  # model.matrix(ps_mod) unable to reconstruct it, so .data must rebuild it.
  ps_gone <- glm(z ~ x1, data = dat, family = binomial(), model = FALSE)
  wts <- wt_ate(
    predict(ps_gone, type = "response"),
    dat$z,
    exposure_type = "binary",
    .focal_level = 1
  )
  out <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = ctrl
  )
  # reconstructable reference: an identical fit whose frame is retained
  ps_ref <- glm(z ~ x1, data = dat, family = binomial())
  dat_copy <- dat
  rm(dat)

  ref <- ipw(ps_ref, out, se_method = "mestimation")$estimates
  res <- ipw(
    ps_gone,
    out,
    .data = dat_copy,
    se_method = "mestimation"
  )$estimates
  expect_equal(res, ref, tolerance = 1e-8)
})

test_that("mestimation errors with the supply-.data hint when the binary ps fit frame is gone", {
  dat <- ps_design_data()
  ps_gone <- glm(z ~ x1, data = dat, family = binomial(), model = FALSE)
  wts <- wt_ate(
    predict(ps_gone, type = "response"),
    dat$z,
    exposure_type = "binary",
    .focal_level = 1
  )
  out <- glm(y ~ z, data = dat, family = quasibinomial(), weights = wts)
  rm(dat)

  # Without .data the design cannot be rebuilt, so the guarded error stands in
  # for the raw "object not found".
  expect_error(
    ipw(ps_gone, out, se_method = "mestimation"),
    class = "propensity_ipw_data_error"
  )
})

test_that("the ps frame-gone error names the propensity model and the remedy", {
  # Parity with the outcome model's frame-gone snapshot. The two messages are
  # deliberately different: `.data` rebuilds a propensity design and is offered
  # here, whereas it cannot stand in for the outcome model's frame, which holds
  # the weights. Snapshotting both keeps that difference visible if either is
  # edited.
  dat <- ps_design_data()
  ps_gone <- glm(z ~ x1, data = dat, family = binomial(), model = FALSE)
  wts <- wt_ate(
    predict(ps_gone, type = "response"),
    dat$z,
    exposure_type = "binary",
    .focal_level = 1
  )
  out <- glm(y ~ z, data = dat, family = quasibinomial(), weights = wts)
  rm(dat)

  expect_snapshot(
    error = TRUE,
    ipw(ps_gone, out, se_method = "mestimation")
  )
})

test_that("mestimation rejects an outcome model that cannot distinguish the exposure levels", {
  # The binary companion to the categorical indistinguishable-design tests. A
  # term that is constant across both exposure levels leaves the two
  # counterfactual designs identical, so the contrast between them is degenerate.
  #
  # Such a term is necessarily constant in sample as well, so glm aliases it and
  # reports an NA coefficient. That is expected and does not weaken the pin: the
  # guard reads the designs, not the coefficients, and fires before anything
  # would consult them. There is no binary construction that yields identical
  # designs without a rank-deficient column, so this is the honest fixture rather
  # than a contrived one.
  dat <- ps_design_data()
  ps_mod <- glm(z ~ x1, data = dat, family = binomial())
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(
      predict(ps_mod, type = "response"),
      dat$z,
      exposure_type = "binary",
      .focal_level = 1
    )
  )
  degenerate <- glm(
    y ~ I(z * 0) + x1,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )

  # the fixture is the degeneracy it claims to be: both designs coincide
  out_terms <- stats::delete.response(stats::terms(degenerate))
  mf <- stats::model.frame(degenerate)
  design_at <- function(value) {
    d <- mf
    d[["z"]] <- value
    stats::model.matrix(out_terms, d, contrasts.arg = degenerate$contrasts)
  }
  expect_equal(unname(design_at(0)), unname(design_at(1)))

  err <- expect_error(
    ipw(ps_mod, degenerate, .data = dat, se_method = "mestimation"),
    class = "propensity_ipw_exposure_error"
  )

  # the reported pair follows the exposure's level order, low then high
  msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
  expect_match(msg, "identical counterfactual designs", fixed = TRUE)
  expect_match(msg, "`z` to \"0\" and \"1\"", fixed = TRUE)
})

test_that("mestimation binary estimates are unchanged when redundant .data is supplied", {
  # A normal, reconstructable ps fit with a factor covariate: supplying .data
  # must not change the estimates. The rebuild reproduces the same design
  # (xlevels and all), so this guards against drift when .data is redundant and
  # exercises the factor-covariate design rebuild.
  dat <- ps_design_data(seed = 11)
  ps_mod <- glm(z ~ x1 + cov, data = dat, family = binomial())
  wts <- wt_ate(
    predict(ps_mod, type = "response"),
    dat$z,
    exposure_type = "binary",
    .focal_level = 1
  )
  out <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )

  no_data <- ipw(ps_mod, out, se_method = "mestimation")$estimates
  with_data <- ipw(
    ps_mod,
    out,
    .data = dat,
    se_method = "mestimation"
  )$estimates
  expect_equal(with_data, no_data, tolerance = 1e-8)
})

test_that("mestimation binary estimates are unchanged when .data re-levels a ps factor covariate", {
  # .data with the same factor-covariate values but a reordered levels attribute
  # (a user re-leveling for presentation after fitting) stays row-aligned. The
  # ps design rebuild honors ps_mod$xlevels so the design matches the fit.
  dat <- ps_design_data(seed = 11)
  ps_mod <- glm(z ~ x1 + cov, data = dat, family = binomial())
  wts <- wt_ate(
    predict(ps_mod, type = "response"),
    dat$z,
    exposure_type = "binary",
    .focal_level = 1
  )
  out <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )
  dat_relevel <- dat
  dat_relevel$cov <- factor(as.character(dat$cov), levels = c("c", "b", "a"))

  no_data <- ipw(ps_mod, out, se_method = "mestimation")$estimates
  releveled <- ipw(
    ps_mod,
    out,
    .data = dat_relevel,
    se_method = "mestimation"
  )$estimates
  expect_equal(releveled, no_data, tolerance = 1e-8)
})

# ---- an outcome model whose fitting data is gone -----------------------------
#
# The propensity model's counterpart is handled: a `wt_mod` that cannot rebuild
# its design says so and names `.data` as the remedy, and supplying `.data`
# recovers the analysis. An `outcome_mod` in the same state raw-errors with
# whatever object the fitting call could not find.
#
# It is not the same situation, and the guidance cannot be the same. The weights
# live in the outcome model's frame, and `ipw()` reads them from there before it
# does anything else, so a frame it cannot rebuild means weights it cannot
# recover. `.data` carries covariates, not weights, and does not help: every
# route below fails identically with and without it. What the user needs to be
# told is to refit the outcome model where its data survives, not to supply
# something that cannot fix it.
#
# The failure is at the weight extraction each `ipw()` method performs first,
# ahead of any design work, so it is shared by all three exposure types. The
# categorical pin below is here because that shared site has one call per method
# and fixing only the binary one would look complete.

frame_gone_outcome <- function(dat, wts) {
  # model = FALSE alone is not enough: model.frame() rebuilds from the fitting
  # environment when it still holds the data. Fitting inside a local() whose
  # bindings are removed leaves the reconstruction nothing to reach.
  local({
    d_local <- dat
    w_local <- wts
    m <- glm(
      y ~ z,
      data = d_local,
      family = quasibinomial(),
      weights = w_local,
      model = FALSE,
      control = glm.control(epsilon = 1e-14, maxit = 200)
    )
    rm(d_local, w_local)
    m
  })
}

test_that("mestimation errors informatively when the outcome model frame is gone", {
  dat <- ps_design_data()
  ps_mod <- glm(z ~ x1 + cov, data = dat, family = binomial())
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(
      predict(ps_mod, type = "response"),
      dat$z,
      exposure_type = "binary",
      .focal_level = 1
    )
  )
  outcome_gone <- frame_gone_outcome(dat, wts)

  # the fixture is genuinely unreconstructable
  expect_error(stats::model.frame(outcome_gone))

  for (supplied in list(NULL, dat)) {
    err <- expect_error(
      ipw(ps_mod, outcome_gone, .data = supplied, se_method = "mestimation"),
      class = "propensity_ipw_data_error"
    )
    msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
    expect_match(msg, "outcome_mod", fixed = TRUE)
  }
})

test_that("linearization errors informatively when the outcome model frame is gone", {
  dat <- ps_design_data()
  ps_mod <- glm(z ~ x1 + cov, data = dat, family = binomial())
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(
      predict(ps_mod, type = "response"),
      dat$z,
      exposure_type = "binary",
      .focal_level = 1
    )
  )
  outcome_gone <- frame_gone_outcome(dat, wts)

  for (supplied in list(NULL, dat)) {
    err <- expect_error(
      ipw(ps_mod, outcome_gone, .data = supplied, se_method = "linearization"),
      class = "propensity_ipw_data_error"
    )
    msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
    expect_match(msg, "outcome_mod", fixed = TRUE)
  }
})

test_that("the frame-gone outcome error explains why .data cannot help", {
  dat <- ps_design_data()
  ps_mod <- glm(z ~ x1 + cov, data = dat, family = binomial())
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(
      predict(ps_mod, type = "response"),
      dat$z,
      exposure_type = "binary",
      .focal_level = 1
    )
  )
  outcome_gone <- frame_gone_outcome(dat, wts)

  expect_snapshot(
    error = TRUE,
    ipw(ps_mod, outcome_gone, se_method = "mestimation")
  )
})

test_that("the categorical path errors informatively when the outcome frame is gone", {
  skip_if_not_installed("nnet")
  # The weight extraction is per method, so the guided treatment has to reach
  # every one of them.
  dat <- ps_design_data()
  dat$a <- ps_design_categorical(dat)
  ps_mod <- nnet::multinom(
    a ~ x1,
    data = dat,
    trace = FALSE,
    reltol = 1e-14,
    maxit = 2000
  )
  ps <- unname(predict(ps_mod, type = "probs"))
  colnames(ps) <- ps_mod$lev
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps, dat$a, exposure_type = "categorical")
  )
  outcome_gone <- local({
    d_local <- dat
    w_local <- wts
    m <- glm(
      y ~ a,
      data = d_local,
      family = quasibinomial(),
      weights = w_local,
      model = FALSE,
      control = glm.control(epsilon = 1e-14, maxit = 200)
    )
    rm(d_local, w_local)
    m
  })

  err <- expect_error(
    ipw(ps_mod, outcome_gone),
    class = "propensity_ipw_data_error"
  )
  msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
  expect_match(msg, "outcome_mod", fixed = TRUE)
})

# ---- a .data that rebuilds a different design -------------------------------
#
# The width check lives in the shared extraction, so the binary path gets it for
# the same reason the categorical one does: the rebuilt design multiplies the
# fitted coefficients positionally. On the categorical path the mismatch first
# showed up in the coefficient naming; here it would be a non-conformable
# multiply. The categorical companions are "ipw() categorical rejects a .data
# whose covariate types skew the design" and its same-width control in
# test-ipw-categorical.R.

test_that("mestimation rejects a .data whose covariate types skew the design", {
  dat <- ps_design_data()
  # x1 is numeric in the fit, so the propensity model records no contrasts for
  # it and the design has one column for it. As a three-level factor in .data it
  # expands to two, and the design gains a column the coefficients cannot match.
  ps_mod <- glm(z ~ x1, data = dat, family = binomial())
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(
      predict(ps_mod, type = "response"),
      dat$z,
      exposure_type = "binary",
      .focal_level = 1
    )
  )
  out <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )

  dat_skew <- dat
  dat_skew$x1 <- cut(dat$x1, breaks = 3, labels = c("lo", "mid", "hi"))
  expect_equal(length(coef(ps_mod)), 2)
  expect_equal(ncol(model.matrix(~x1, data = dat_skew)), 3)

  err <- expect_error(
    ipw(ps_mod, out, .data = dat_skew, se_method = "mestimation"),
    class = "propensity_ipw_data_error"
  )

  msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
  expect_match(msg, ".data", fixed = TRUE)
})

# ---- a .data column contradicting a fitted factor coding --------------------
#
# A model fit with a factor covariate records that covariate's levels and its
# contrast coding, and every design rebuilt from `.data` is rebuilt under that
# coding. A column supplied as numeric therefore reaches `model.matrix()` with a
# contrast specification that cannot be applied to it, and the rebuild dies
# inside base R: an unclassed "variable 'cov' is not a factor" warning followed
# by "contrasts apply only to factors". Neither names `.data`, and neither says
# what to supply instead.
#
# The mirror direction, a numeric-fit column supplied as a factor, is caught by
# the design-width check above, because a factor takes more design columns than
# a numeric does. This direction has no width signature to catch it: a two-level
# factor supplied as numeric rebuilds to exactly the same width, so it needs a
# guard of its own, raised before the rebuild.
#
# What the models recorded is the trigger, not the supplied column's type in
# general. Both models count. The propensity design is rebuilt from `.data`
# here, and the outcome model's counterfactual designs are rebuilt from the same
# frame, so an outcome-only factor covariate reaches the same failure by a
# different route.

test_that("mestimation rejects a numeric .data column where the ps model fit a factor", {
  dat <- ps_design_data()
  ps_mod <- glm(z ~ x1 + cov, data = dat, family = binomial())
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_mod)
  )
  out <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )

  # the fit records cov as a three-level factor; .data hands back its codes
  expect_identical(ps_mod$xlevels$cov, c("a", "b", "c"))
  dat_num <- dat
  dat_num$cov <- as.numeric(dat$cov)
  expect_true(is.numeric(dat_num$cov))

  err <- expect_no_warning(
    expect_error(
      ipw(ps_mod, out, .data = dat_num, se_method = "mestimation"),
      class = "propensity_ipw_data_error"
    )
  )

  msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
  # word-bounded: "covariate" must not satisfy the column-name assertion
  expect_match(msg, "\\bcov\\b")
  expect_match(msg, "factor", fixed = TRUE)
  # the message is about the column and the fit, not about model.matrix internals
  expect_false(grepl("contrasts apply only to factors", msg, fixed = TRUE))
})

test_that("mestimation rejects a numeric .data column where the outcome model fit a factor", {
  # The propensity model never reads cov, so the ps design rebuild is untroubled
  # by it and the mismatch first reaches the counterfactual designs.
  dat <- ps_design_data()
  ps_mod <- glm(z ~ x1, data = dat, family = binomial())
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_mod)
  )
  out <- glm(
    y ~ z + cov,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )

  expect_null(ps_mod$contrasts)
  expect_identical(out$xlevels$cov, c("a", "b", "c"))
  dat_num <- dat
  dat_num$cov <- as.numeric(dat$cov)

  err <- expect_no_warning(
    expect_error(
      ipw(ps_mod, out, .data = dat_num, se_method = "mestimation"),
      class = "propensity_ipw_data_error"
    )
  )

  msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
  # word-bounded: "covariate" must not satisfy the column-name assertion
  expect_match(msg, "\\bcov\\b")
  expect_match(msg, "factor", fixed = TRUE)
  expect_false(grepl("contrasts apply only to factors", msg, fixed = TRUE))
})

test_that("the fitted-factor .data error names the column and how the fit recorded it", {
  # Snapshots are reported as skips under `--as-cran`, so the classed assertion
  # below carries the contract and the snapshot records the wording.
  dat <- ps_design_data()
  ps_mod <- glm(z ~ x1 + cov, data = dat, family = binomial())
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_mod)
  )
  out <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )
  dat_num <- dat
  dat_num$cov <- as.numeric(dat$cov)

  expect_snapshot(
    error = TRUE,
    ipw(ps_mod, out, .data = dat_num, se_method = "mestimation")
  )

  expect_no_warning(
    expect_error(
      ipw(ps_mod, out, .data = dat_num, se_method = "mestimation"),
      class = "propensity_ipw_data_error"
    )
  )
})

test_that("mestimation accepts a character .data column where the ps model fit a factor", {
  # Character is not the rejected case, and the guard must not widen into one.
  # The rebuild re-levels a character column against the recorded levels, so the
  # rebuilt design is the fitted one and the estimates match the model-frame
  # route, which is the oracle for this seam. The fitted levels are re-leveled
  # away from alphabetical order first: a rebuild that ordered the column on its
  # own would agree with the fit by coincidence otherwise.
  dat <- ps_design_data()
  dat$cov <- factor(as.character(dat$cov), levels = c("c", "b", "a"))
  ps_mod <- glm(z ~ x1 + cov, data = dat, family = binomial())
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_mod)
  )
  out <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )

  dat_chr <- dat
  dat_chr$cov <- as.character(dat$cov)
  expect_true(is.character(dat_chr$cov))

  chr <- expect_no_warning(
    ipw(ps_mod, out, .data = dat_chr, se_method = "mestimation")
  )$estimates
  fac <- ipw(ps_mod, out, .data = dat, se_method = "mestimation")$estimates
  frame <- ipw(ps_mod, out, se_method = "mestimation")$estimates
  expect_equal(chr, fac, tolerance = 1e-12)
  expect_equal(chr, frame, tolerance = 1e-12)
})

test_that("mestimation accepts a character .data column where the outcome model fit a factor", {
  # The same seam on the outcome model's side, and the same non-alphabetical
  # fitted levels, so the counterfactual designs are rebuilt under the order the
  # fit recorded rather than under the one a character column sorts into.
  dat <- ps_design_data()
  dat$cov <- factor(as.character(dat$cov), levels = c("c", "b", "a"))
  ps_mod <- glm(z ~ x1, data = dat, family = binomial())
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_mod)
  )
  out <- glm(
    y ~ z + cov,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )

  dat_chr <- dat
  dat_chr$cov <- as.character(dat$cov)

  chr <- expect_no_warning(
    ipw(ps_mod, out, .data = dat_chr, se_method = "mestimation")
  )$estimates
  fac <- ipw(ps_mod, out, .data = dat, se_method = "mestimation")$estimates
  frame <- ipw(ps_mod, out, se_method = "mestimation")$estimates
  expect_equal(chr, fac, tolerance = 1e-12)
  expect_equal(chr, frame, tolerance = 1e-12)
})

# ---- a wrong-sized .data is a data problem ----------------------------------
#
# The linearization path already rejects a `.data` whose row count disagrees
# with the fitted models, naming the two counts and pointing at `.data`. The
# M-estimation paths size everything to `.data` instead, so the disagreement
# surfaces further downstream in the weight-consistency preflight, whose message
# is about weights and focal levels. That message sends someone to look at how
# they built their weights when what they actually passed was the wrong data
# frame. The row count is the more specific diagnosis and belongs first.
#
# The count check owns count mismatches only. A `.data` of the right size but
# the wrong content is not detectable from a row count and stays with the
# preflight, which recomputes the propensity scores and notices; that division
# is pinned below.
#
# The linearization behavior these mirror is pinned in test-ipw-se-method.R by
# "linearization errors when .data has fewer rows than the fitted models".

test_that("mestimation rejects a .data with too few rows", {
  dat <- ps_design_data()
  ps_mod <- glm(z ~ x1 + cov, data = dat, family = binomial())
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(
      predict(ps_mod, type = "response"),
      dat$z,
      exposure_type = "binary",
      .focal_level = 1
    )
  )
  out <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )

  err <- expect_error(
    ipw(ps_mod, out, .data = dat[-1, ], se_method = "mestimation"),
    class = "propensity_ipw_data_error"
  )

  msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
  expect_match(msg, "one row per observation", fixed = TRUE)
})

test_that("mestimation rejects a .data with too many rows", {
  # A longer .data is the same mistake as a shorter one and today produces the
  # same weights-mismatch message. The check is on inequality, not on being
  # short, so both directions must report the row counts.
  dat <- ps_design_data()
  ps_mod <- glm(z ~ x1 + cov, data = dat, family = binomial())
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(
      predict(ps_mod, type = "response"),
      dat$z,
      exposure_type = "binary",
      .focal_level = 1
    )
  )
  out <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )

  err <- expect_error(
    ipw(
      ps_mod,
      out,
      .data = rbind(dat, dat[1, ]),
      se_method = "mestimation"
    ),
    class = "propensity_ipw_data_error"
  )

  msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
  expect_match(msg, "one row per observation", fixed = TRUE)
})

test_that("a right-sized .data with the wrong content stays a weights problem", {
  # The boundary between the two checks. Different data of the same size passes
  # any row count comparison, and the propensity scores recomputed from it no
  # longer reproduce the supplied weights, which is what the preflight exists to
  # catch. The new count check must not take this case over.
  dat <- ps_design_data(seed = 11)
  other <- ps_design_data(seed = 99)
  expect_identical(nrow(other), nrow(dat))

  ps_mod <- glm(z ~ x1 + cov, data = dat, family = binomial())
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(
      predict(ps_mod, type = "response"),
      dat$z,
      exposure_type = "binary",
      .focal_level = 1
    )
  )
  out <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )

  expect_error(
    ipw(ps_mod, out, .data = other, se_method = "mestimation"),
    class = "propensity_ipw_weights_mismatch_error"
  )
})

# ---- design rebuilds must honor the fitted models' contrasts ----------------
#
# Every design the engine rebuilds is multiplied by coefficients from the model
# that produced it, and the multiply is positional. A model fit under
# non-default contrasts therefore has to be rebuilt under those same contrasts
# or the two disagree column for column. A contrast change is only a
# reparameterization: the fit, its fitted values, and every marginal quantity
# are unchanged, so the estimates must match the default-coded fit exactly.
# These pin against a default-coded fit computed in the test rather than against
# stored numbers.
#
# The exposure column and the covariate columns fare differently. model.frame()
# keeps the contrasts attribute on the columns it stores, so a rebuild that only
# replaces the exposure leaves a covariate's coding intact; the binary
# counterfactual rebuild is faithful for that reason and is pinned below as a
# regression. The .data rebuild of the ps design is not: model.matrix() rebuilds
# the factor against xlev, which drops the attribute.

contrast_design_data <- function(seed = 2024, n = 800) {
  withr::local_seed(seed)
  x1 <- rnorm(n)
  g <- factor(
    sample(c("p", "q", "r"), n, replace = TRUE),
    levels = c("p", "q", "r")
  )
  z <- rbinom(n, 1, plogis(0.3 * x1 - 0.6 * (g == "r")))
  y <- rbinom(n, 1, plogis(-0.4 + 1.1 * z + 0.5 * x1 - 0.3 * (g == "q")))
  data.frame(x1, g, z, y)
}

# Propensity score model adjusted for the factor covariate, ate weights, and an
# exposure-only outcome model, so the covariate reaches the ps design rebuild
# and nothing else.
fit_contrast_models <- function(dat) {
  ps_mod <- glm(z ~ x1 + g, data = dat, family = binomial())
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_mod)
  )
  outcome_mod <- glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )
  list(ps_mod = ps_mod, outcome_mod = outcome_mod, wts = wts)
}

test_that("mestimation accepts a sum-coded ps covariate rebuilt from .data", {
  # The ps design rebuild drops the sum coding and rebuilds under treatment
  # coding, so the recomputed propensity scores no longer match the fit. The
  # weights supplied to the outcome model are correct; it is the rebuild that is
  # wrong, and today the mismatch is reported as though the user's weights were
  # at fault.
  dat <- contrast_design_data()
  dat_sum <- dat
  contrasts(dat_sum$g) <- contr.sum(3)

  default <- fit_contrast_models(dat)
  sum_coded <- fit_contrast_models(dat_sum)

  # a reparameterization: same fit, same weights, different coefficient basis
  expect_equal(
    names(coef(sum_coded$ps_mod)),
    c("(Intercept)", "x1", "g1", "g2")
  )
  expect_equal(
    as.double(sum_coded$wts),
    as.double(default$wts),
    tolerance = 1e-10
  )

  reference <- ipw(
    default$ps_mod,
    default$outcome_mod,
    .data = dat,
    se_method = "mestimation"
  )$estimates
  got <- ipw(
    sum_coded$ps_mod,
    sum_coded$outcome_mod,
    .data = dat_sum,
    se_method = "mestimation"
  )$estimates

  # As elsewhere in this section, the point estimates agree to machine precision
  # and the sandwich standard errors carry the numerical derivative's noise at a
  # different coefficient basis.
  expect_equal(got$estimate, reference$estimate, tolerance = 1e-12)
  expect_equal(got, reference, tolerance = 1e-6)
})

test_that("the .data ps design rebuild does not warn on a sum-coded covariate", {
  # Rebuilding the factor against xlev drops its contrasts attribute, and R
  # signals that with a bare "contrasts dropped from factor g" warning. The
  # linearization estimates survive it because the two codings span the same
  # column space and the correction is a projection, but the warning is a real
  # signal that the rebuilt design is not the fitted one.
  dat <- contrast_design_data()
  dat_sum <- dat
  contrasts(dat_sum$g) <- contr.sum(3)
  mods <- fit_contrast_models(dat_sum)

  expect_no_warning(
    ipw(
      mods$ps_mod,
      mods$outcome_mod,
      .data = dat_sum,
      se_method = "linearization"
    )
  )
})

test_that("mestimation binary counterfactual designs keep a sum-coded outcome covariate", {
  # Regression pin, correct today. The counterfactual rebuild replaces only the
  # exposure column, and model.frame() hands back the covariate with its
  # contrasts attribute intact, so the rebuilt design already matches the fit.
  # Threading contrasts through the rebuilds must not disturb this.
  dat <- contrast_design_data()
  dat_sum <- dat
  contrasts(dat_sum$g) <- contr.sum(3)
  ctrl <- glm.control(epsilon = 1e-14, maxit = 200)

  fit_adjusted <- function(d) {
    ps_mod <- glm(z ~ x1 + g, data = d, family = binomial())
    wts <- withr::with_options(
      list(propensity.quiet = TRUE),
      wt_ate(ps_mod)
    )
    outcome_mod <- glm(
      y ~ z + g,
      data = d,
      family = quasibinomial(),
      weights = wts,
      control = ctrl
    )
    ipw(ps_mod, outcome_mod, se_method = "mestimation")$estimates
  }

  got <- fit_adjusted(dat_sum)
  reference <- fit_adjusted(dat)

  # The point estimates are what the counterfactual rebuild determines, and they
  # agree to machine precision. The sandwich standard errors carry a relative
  # difference around 1e-7, which is the numerical derivative evaluated at a
  # different coefficient basis rather than a coding mismatch; a real one moves
  # the estimates themselves by whole percentage points.
  expect_equal(got$estimate, reference$estimate, tolerance = 1e-12)
  expect_equal(got, reference, tolerance = 1e-6)
})

test_that("mestimation binary counterfactual designs keep a sum-coded factor exposure", {
  # A two-level factor exposure carries contrasts of its own. The counterfactual
  # levels come from sort(unique(exposure)), and that subsetting drops the
  # attribute before the column is ever set,
  # so this is the binary counterpart of the categorical rebuild rather than of
  # the covariate case above: without the fit's coding the design is treatment
  # coded against sum-coded coefficients and the contrast changes sign.
  dat <- contrast_design_data()
  dat$zf <- factor(
    ifelse(dat$z == 1, "trt", "ctl"),
    levels = c("ctl", "trt")
  )
  dat_sum <- dat
  contrasts(dat_sum$zf) <- contr.sum(2)
  ctrl <- glm.control(epsilon = 1e-14, maxit = 200)

  fit_factor_exposure <- function(d) {
    ps_mod <- glm(zf ~ x1, data = d, family = binomial())
    wts <- withr::with_options(
      list(propensity.quiet = TRUE),
      wt_ate(
        predict(ps_mod, type = "response"),
        d$zf,
        exposure_type = "binary",
        .focal_level = "trt"
      )
    )
    outcome_mod <- glm(
      y ~ zf + x1,
      data = d,
      family = quasibinomial(),
      weights = wts,
      control = ctrl
    )
    ipw(ps_mod, outcome_mod, se_method = "mestimation")$estimates
  }

  got <- fit_factor_exposure(dat_sum)
  reference <- fit_factor_exposure(dat)

  expect_equal(got$estimate, reference$estimate, tolerance = 1e-12)
  expect_equal(got, reference, tolerance = 1e-6)
})

test_that("mestimation is unaffected by a contrasts option changed after fitting", {
  # The rebuilds used to consult the ambient contrasts option rather than the
  # fit, so a fit made under a non-default option and analyzed after it was
  # restored silently disagreed with itself. Reading the coding off the fitted
  # models makes the call independent of the option in force when it runs.
  dat <- contrast_design_data()

  under_option <- withr::with_options(
    list(contrasts = c("contr.sum", "contr.poly")),
    fit_contrast_models(dat)
  )
  expect_equal(
    names(coef(under_option$ps_mod)),
    c("(Intercept)", "x1", "g1", "g2")
  )
  expect_equal(getOption("contrasts")[["unordered"]], "contr.treatment")

  default <- fit_contrast_models(dat)

  expect_equal(
    ipw(
      under_option$ps_mod,
      under_option$outcome_mod,
      se_method = "mestimation"
    )$estimates$estimate,
    ipw(
      default$ps_mod,
      default$outcome_mod,
      se_method = "mestimation"
    )$estimates$estimate,
    tolerance = 1e-12
  )
})

# ---- separation in the propensity score model -------------------------------
#
# A propensity model whose covariates perfectly predict the exposure has no
# finite maximum likelihood estimate. `glm` stops when its convergence criterion
# is met rather than at an optimum, leaving a linear predictor in the tens of
# thousands, and reports that fitted probabilities of numerically zero or one
# occurred.
#
# `glm` itself never hands back an exact zero or one: `binomial()$linkinv`
# clamps its argument, so the largest fitted value it can produce is the double
# just below one. The M-estimation path does not go through that clamp. It
# rebuilds the propensity scores as `plogis(X %*% theta)`, and `plogis`
# saturates to exactly one above about 36.74, so the weights recomputed for the
# preflight contain 0/0 where the supplied weights were finite. What the user
# sees is the generic weight-consistency error, which asks them to check how
# they built their weights and to consider the focal level. Neither is the
# cause, and neither leads anywhere: the weights are the ones this propensity
# model implies, and the model is the problem.
#
# Only the `ate` weights go non-finite. The other estimands carry a tilt that
# vanishes at the saturation point, which cancels the singularity, so their
# recomputed weights stay finite and the preflight is satisfied. They break
# further in instead; that is recorded separately and is not what these pin.

separation_data <- function(seed = 2024, n = 400) {
  set.seed(seed)
  x1 <- rnorm(n)
  # x1 predicts z with no error, so the fit has no finite optimum
  z <- as.integer(x1 > 0)
  y <- rbinom(n, 1, plogis(-0.5 + 0.8 * z + 0.4 * x1))
  data.frame(x1, z, y)
}

# The propensity fit warns that fitted probabilities of zero or one occurred,
# which is the fixture working as intended rather than anything under test. The
# iteration limit is raised so the linear predictor reaches the range where
# plogis saturates, which is the state these tests are about.
separation_models <- function(dat) {
  ps_mod <- suppressWarnings(glm(
    z ~ x1,
    data = dat,
    family = binomial(),
    control = glm.control(maxit = 200, epsilon = 1e-14)
  ))
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps_mod)
  )
  outcome_mod <- suppressWarnings(glm(
    y ~ z,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  ))
  list(ps_mod = ps_mod, outcome_mod = outcome_mod, wts = wts)
}

test_that("mestimation reports separation in the propensity model as its own error", {
  dat <- separation_data()
  mods <- separation_models(dat)

  # The fixture is separated, and the weights the user holds are finite: the
  # mismatch is manufactured by the rebuild, not by anything they did.
  expect_gt(max(abs(predict(mods$ps_mod))), 100)
  expect_true(all(is.finite(as.double(mods$wts))))

  err <- expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation"),
    class = "propensity_ipw_separation_error"
  )

  msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
  expect_match(msg, "separation", ignore.case = TRUE)
})

test_that("mestimation reports separation when .data is supplied", {
  # The propensity scores are rebuilt from the same coefficients either way, so
  # supplying .data does not change what saturates.
  dat <- separation_data()
  mods <- separation_models(dat)

  err <- expect_error(
    ipw(mods$ps_mod, mods$outcome_mod, .data = dat, se_method = "mestimation"),
    class = "propensity_ipw_separation_error"
  )

  msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
  expect_match(msg, "separation", ignore.case = TRUE)
})

test_that("mestimation reports separation for every estimand", {
  # Only the ate weights go non-finite under separation: every other estimand
  # carries a tilt that vanishes where the propensity score saturates, which
  # cancels the singularity and left the weight comparison satisfied. Those
  # estimands used to reach the solver and fail there with an error from deli,
  # carrying no indication that the propensity model was the problem. Keying the
  # guard on the saturated scores rather than on the weights is what makes the
  # diagnosis the same for all of them.
  dat <- separation_data()
  ps_mod <- suppressWarnings(glm(
    z ~ x1,
    data = dat,
    family = binomial(),
    control = glm.control(maxit = 200, epsilon = 1e-14)
  ))

  for (est in c("att", "atu", "atm", "ato", "entropy")) {
    wt_fun <- switch(
      est,
      att = wt_att,
      atu = wt_atu,
      atm = wt_atm,
      ato = wt_ato,
      entropy = wt_entropy
    )
    wts <- withr::with_options(
      list(propensity.quiet = TRUE),
      wt_fun(ps_mod)
    )
    outcome_mod <- suppressWarnings(glm(
      y ~ z,
      data = dat,
      family = quasibinomial(),
      weights = wts,
      control = glm.control(epsilon = 1e-14, maxit = 200)
    ))

    # the premise: these weights are finite, so a non-finite weight check would
    # not have caught any of them
    expect_true(all(is.finite(as.double(wts))))
    expect_error(
      ipw(ps_mod, outcome_mod, se_method = "mestimation"),
      class = "propensity_ipw_separation_error"
    )
  }
})

test_that("the separation error reads in the user's terms and points at the model", {
  dat <- separation_data()
  mods <- separation_models(dat)

  # The count is masked and pinned separately; see `mask_saturated_count()`.
  expect_snapshot(
    error = TRUE,
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation"),
    transform = mask_saturated_count
  )
})

# The linearization path refuses the same fit at the same threshold, keyed on
# the same unclamped inverse link. Those pins live beside the rest of the
# linearization coverage, in test-ipw-se-method.R.

# ---- a propensity score model that diverged ---------------------------------

test_that("a separated fit that stopped short of converging is still separation", {
  # The separated fixture never converges, since its coefficients have no
  # finite value to converge to, but it fits the exposure better than the
  # intercept alone does, so separation is the accurate diagnosis.
  mods <- separation_models(separation_data())
  expect_false(mods$ps_mod$converged)
  expect_lt(mods$ps_mod$deviance, mods$ps_mod$null.deviance)
  for (se_method in c("mestimation", "linearization")) {
    expect_error(
      ipw(mods$ps_mod, mods$outcome_mod, se_method = se_method),
      class = "propensity_ipw_separation_error"
    )
  }
})

test_that("a fit cut short of converging is analyzed as before", {
  # One iteration leaves the fit short of its estimate but nowhere near
  # diverging, and nothing about such a fit changes.
  dat <- sim_binary()
  ps_mod <- suppressWarnings(glm(
    z ~ x1 + x2,
    data = dat,
    family = binomial(),
    control = glm.control(maxit = 1)
  ))
  expect_false(ps_mod$converged)
  expect_lt(ps_mod$deviance, ps_mod$null.deviance)
  dat$wts <- wt_ate(ps_mod)
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)
  expect_s3_class(ipw(ps_mod, outcome_mod), "ipw")
})

test_that("a propensity score model that diverged is reported as such", {
  # A fit that stopped at coefficients worse than the intercept alone is not
  # near any estimate, whatever saturates. Such a fit is rare without case
  # weights, so the record of one is written onto a fit that converged.
  dat <- sim_binary()
  ps_mod <- glm(z ~ x1 + x2, data = dat, family = binomial())
  dat$wts <- wt_ate(ps_mod)
  outcome_mod <- lm(y ~ z, data = dat, weights = wts)
  diverged <- ps_mod
  diverged$converged <- FALSE
  diverged$deviance <- 2 * ps_mod$null.deviance

  expect_propensity_error(ipw(diverged, outcome_mod))
  for (se_method in c("mestimation", "linearization", "robust")) {
    expect_error(
      ipw(diverged, outcome_mod, se_method = se_method),
      class = "propensity_ipw_convergence_error"
    )
  }
  expect_identical(condition_call_name(ipw(diverged, outcome_mod)), "ipw")

  # The deviance alone is divergence. A fit at a maximum of the likelihood can
  # never fit worse than its intercept alone, the null model being nested in
  # it, and a fit that diverged until every fitted value saturated stops
  # changing its deviance, so `glm` reports `converged = TRUE` for it.
  reports_converged <- diverged
  reports_converged$converged <- TRUE
  expect_error(
    ipw(reports_converged, outcome_mod),
    class = "propensity_ipw_convergence_error"
  )

  # `converged = FALSE` alone is a fit cut short, not divergence.
  cut_short <- ps_mod
  cut_short$converged <- FALSE
  expect_s3_class(ipw(cut_short, outcome_mod), "ipw")

  # A deviance at or a rounding error above the null deviance is a fit whose
  # covariates explain nothing, not divergence.
  for (excess in c(0, 1e-10)) {
    at_null <- ps_mod
    at_null$deviance <- ps_mod$null.deviance * (1 + excess)
    expect_s3_class(ipw(at_null, outcome_mod), "ipw")
  }
})

# ---- the outcome model must contain the exposure -----------------------------
#
# The counterfactual designs are built by setting the exposure to each level in
# the outcome model's data, so an outcome model fit on covariates alone yields
# identical X1 and X0 designs: without a guard every contrast would collapse to
# zero with a degenerate standard error rather than erroring.
# check_ipw_outcome_exposure() reads the model terms, so it fires on both
# extraction routes. The .data route was the degenerate one; the no-.data route
# reached check_exposure(), whose "Please specify .data" hint funnelled the user
# straight into it. Both routes are pinned below, so moving the guard into the
# .data branch alone would fail. A transformed exposure such as I(z^2) still
# names the exposure and is not this error; that case belongs to
# check_exposure() and is pinned in test-ipw.R.

test_that("mestimation rejects a binary outcome model that omits the exposure when .data is supplied", {
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")
  no_exposure <- fit_outcome_without_exposure(dat, mods$wts)

  expect_error(
    ipw(mods$ps_mod, no_exposure, .data = dat),
    class = "propensity_ipw_exposure_error"
  )
})

test_that("mestimation rejects a binary outcome model that omits the exposure without .data", {
  # The guard reads the model terms, so it fires before the frame-based
  # check_exposure() on this route too. Without it the call reached
  # check_exposure(), whose "Please specify .data" hint sent the user to the
  # .data route and its silently degenerate fit.
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")
  no_exposure <- fit_outcome_without_exposure(dat, mods$wts)

  expect_error(
    ipw(mods$ps_mod, no_exposure),
    class = "propensity_ipw_exposure_error"
  )
})

test_that("the missing-exposure error names the exposure and directs the user to refit", {
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")
  no_exposure <- fit_outcome_without_exposure(dat, mods$wts)

  expect_snapshot(
    error = TRUE,
    ipw(mods$ps_mod, no_exposure, .data = dat)
  )
})

test_that("mestimation accepts a binary outcome model containing the exposure when .data is supplied", {
  # The guard must not fire on the ordinary case: the same call with the
  # exposure on the right-hand side runs through to an ipw object.
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")

  res <- ipw(mods$ps_mod, mods$outcome_mod, .data = dat)

  expect_s3_class(res, "ipw")
  expect_equal(res$estimand, "ate")
})

# ---- degenerate counterfactual designs --------------------------------------
#
# The counterfactual designs come from delete.response(terms(outcome_mod)) with
# the exposure set to each level in turn. A numeric exposure fit without an
# intercept, y ~ z - 1, leaves the design at z = 0 identically zero, so mu0 is
# inv_link(0) for every unit whatever the data say: 0.5 for a logit or probit
# outcome link and 0 for a linear model. Nothing about the fit signals it.
# On this fixture the risk difference reads 0.1306 against the correct 0.2347, with a standard
# error of 0.0255 against 0.0340, and the linear model reports a difference of
# 2.179 against the correct 0.788.
#
# The condition is a design that is identically zero, not a missing intercept.
# A saturated factor coding, y ~ 0 + zf, has dummy columns that sum to one at
# every level and reproduces the with-intercept fit; y ~ z + x1 - 1 still
# estimates mu0 from the covariate and is honest g-computation on the model as
# specified. Both must keep working.

# Two-level factor recoding of the numeric exposure, with the propensity score
# model and the ate weights that coding implies. A no-intercept outcome model
# on this coding is a saturated reparameterization, not a degenerate one.
fit_binary_factor_models <- function(dat, intercept = TRUE) {
  dat$zf <- factor(dat$z, levels = c(0, 1), labels = c("no", "yes"))
  ps_mod <- glm(zf ~ x1 + x2, data = dat, family = binomial())
  wts <- withr::with_options(list(propensity.quiet = TRUE), wt_ate(ps_mod))
  outcome_mod <- glm(
    if (intercept) y ~ zf else y ~ 0 + zf,
    data = dat,
    family = quasibinomial(),
    weights = wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )
  list(ps_mod = ps_mod, outcome_mod = outcome_mod, dat = dat)
}

# The weighted outcome model of a numeric binary exposure, refit without the
# intercept. Any `outcome_family` other than "binomial" fits the linear
# counterpart on the continuous outcome.
fit_outcome_no_intercept <- function(dat, wts, outcome_family = "binomial") {
  if (identical(outcome_family, "binomial")) {
    glm(
      y ~ z - 1,
      data = dat,
      family = quasibinomial(),
      weights = wts,
      control = glm.control(epsilon = 1e-14, maxit = 200)
    )
  } else {
    lm(yc ~ z - 1, data = dat, weights = wts)
  }
}

test_that("mestimation rejects a binary outcome model whose unexposed design is identically zero", {
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")
  no_intercept <- fit_outcome_no_intercept(dat, mods$wts)

  err <- expect_error(
    ipw(mods$ps_mod, no_intercept),
    class = "propensity_error",
    regexp = "identically zero"
  )

  # The message must name the exposure level whose design is degenerate, so a
  # user can tell which marginal mean was pinned. Whitespace is normalized
  # because cli wraps the bullet.
  msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
  expect_match(msg, "`z` to \"0\"", fixed = TRUE)
})

test_that("mestimation rejects a degenerate counterfactual design when .data is supplied", {
  # Supplying .data rebuilds the counterfactual designs from the supplied
  # columns rather than from the model frame. The guard must fire on that route
  # too.
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")
  no_intercept <- fit_outcome_no_intercept(dat, mods$wts)

  expect_error(
    ipw(mods$ps_mod, no_intercept, .data = dat),
    class = "propensity_error",
    regexp = "identically zero"
  )
})

test_that("mestimation rejects a degenerate counterfactual design in a linear outcome model", {
  # The guard reads the design, not the family, so the linear model whose mu0 is
  # pinned at 0 rather than 0.5 is rejected on the same grounds.
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate", outcome_family = "gaussian")
  no_intercept <- fit_outcome_no_intercept(dat, mods$wts, "gaussian")

  expect_error(
    ipw(mods$ps_mod, no_intercept),
    class = "propensity_error",
    regexp = "identically zero"
  )
})

test_that("the degenerate-design error names the pinned level and the remedy", {
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")
  no_intercept <- fit_outcome_no_intercept(dat, mods$wts)

  expect_snapshot(
    error = TRUE,
    ipw(mods$ps_mod, no_intercept)
  )
})

test_that("mestimation accepts a saturated no-intercept factor outcome model", {
  # y ~ 0 + zf is a reparameterization of y ~ zf, not a model without a
  # baseline: its counterfactual designs are the level indicators, which are
  # never zero. It must give the same answer as the with-intercept fit.
  dat <- sim_binary()
  with_intercept <- fit_binary_factor_models(dat, intercept = TRUE)
  saturated <- fit_binary_factor_models(dat, intercept = FALSE)

  res_sat <- ipw(saturated$ps_mod, saturated$outcome_mod)
  res_int <- ipw(with_intercept$ps_mod, with_intercept$outcome_mod)

  expect_s3_class(res_sat, "ipw")
  expect_equal(res_sat$estimates$effect, res_int$estimates$effect)
  expect_equal(
    res_sat$estimates$estimate,
    res_int$estimates$estimate,
    tolerance = 1e-6
  )
  expect_equal(
    res_sat$estimates$std.err,
    res_int$estimates$std.err,
    tolerance = 1e-6
  )
})

test_that("mestimation accepts a no-intercept outcome model adjusted for a covariate", {
  # y ~ z + x1 - 1 has no intercept, but the covariate still varies at z = 0, so
  # mu0 is estimated from the data rather than pinned. It is g-computation on
  # the model as specified and must run.
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")
  adjusted <- glm(
    y ~ z + x1 - 1,
    data = dat,
    family = quasibinomial(),
    weights = mods$wts,
    control = glm.control(epsilon = 1e-14, maxit = 200)
  )

  res <- ipw(mods$ps_mod, adjusted)

  expect_s3_class(res, "ipw")
  expect_true(all(is.finite(res$estimates$estimate)))
  expect_true(all(res$estimates$std.err > 0))
})

# ---- degenerate contrast diagnostics ----------------------------------------
#
# A contrast row of the stacked equations evaluates log() or qlogis() of a
# marginal mean held in theta. Those means are free parameters, so the solver
# reaches values outside the range the contrast is defined on: a risk pushed a
# hair past 1 has no logit and a risk pushed a hair below 0 has no logarithm.
# Both cases signal base's unclassed "NaNs produced", which names neither the
# effect measure that degenerated nor the contrast it belongs to, and which no
# handler can select on.
#
# Measured at the two emission sites. A binary exposure whose exposed arm is
# entirely made up of events reaches `stats::qlogis(mu_hi)` with the exposed
# marginal mean just above 1, degenerating log(or). A categorical exposure with
# a level that has no events reaches `log(mu_hi)` with that level's marginal
# mean just below 0, degenerating log(rr) for that level against the reference.
# The binary fit then completes and reports contrasts whose standard errors are
# on the order of 1e-35; the categorical fit ends in a bread-matrix error from
# the solver. The contract is the same either way: whatever propensity signals
# about a degenerate contrast has to carry a class and say which contrast it
# concerns, and the unclassed warning must not reach the user alongside it.

# Every warning raised while evaluating `expr`, muffled so none reaches the
# reporter, alongside the value or the error the expression ended with. A
# degenerate fit can warn and then error, and the warning contract holds either
# way.
collect_ipw_warnings <- function(expr) {
  seen <- new.env(parent = emptyenv())
  seen$warnings <- list()
  value <- tryCatch(
    withCallingHandlers(
      expr,
      warning = function(cnd) {
        seen$warnings[[length(seen$warnings) + 1L]] <- cnd
        invokeRestart("muffleWarning")
      }
    ),
    error = function(cnd) cnd
  )

  list(value = value, warnings = seen$warnings)
}

# TRUE for a warning carrying no class of its own. This is what base `warning()`
# raises, and it is the shape of the "NaNs produced" the contrast rows signal
# today.
is_bare_warning <- function(cnd) {
  identical(class(cnd), c("simpleWarning", "warning", "condition"))
}

# Whether any collected warning inherits `class`.
any_warning_class <- function(warnings, class) {
  any(vapply(warnings, inherits, logical(1), class))
}

# Messages of the collected warnings inheriting `class`, whitespace normalized
# because cli wraps its bullets.
warning_messages <- function(warnings, class) {
  matched <- Filter(function(cnd) inherits(cnd, class), warnings)
  gsub(
    "[[:space:]]+",
    " ",
    vapply(matched, conditionMessage, character(1))
  )
}

# A binary fixture with no finite log odds ratio: every exposed unit has the
# event and almost no unexposed unit does, so the exposed marginal mean sits
# against 1 and the solver steps past it.
sim_degenerate_binary <- function() {
  withr::local_seed(6)
  x1 <- rnorm(60)
  z <- rbinom(60, 1, plogis(0.4 * x1))
  y <- rbinom(60, 1, ifelse(z == 1, 1, 0.01))
  data.frame(x1, z, y)
}

fit_degenerate_binary_models <- function(dat) {
  ps_mod <- glm(z ~ x1, data = dat, family = binomial())
  wts <- withr::with_options(list(propensity.quiet = TRUE), wt_ate(ps_mod))
  outcome_mod <- glm(
    y ~ z + x1,
    data = dat,
    family = quasibinomial(),
    weights = wts
  )

  list(ps_mod = ps_mod, outcome_mod = outcome_mod, wts = wts)
}

# A three-level exposure whose "c" arm has event probability `p_c`. At p_c = 0
# the marginal mean at "c" sits against 0 and its log risk ratio against the
# reference level "a" has no finite value; at an ordinary p_c the same fixture
# is healthy and is the silence guard.
sim_categorical_arms <- function(p_c) {
  withr::local_seed(15)
  x1 <- rnorm(120)
  a <- factor(
    sample(c("a", "b", "c"), 120, replace = TRUE),
    levels = c("a", "b", "c")
  )
  p <- ifelse(a == "a", 0.4, ifelse(a == "b", 0.6, p_c))
  y <- rbinom(120, 1, p)

  data.frame(x1, a, y)
}

fit_categorical_arm_models <- function(dat) {
  ps_mod <- nnet::multinom(a ~ x1, data = dat, trace = FALSE)
  ps <- unname(predict(ps_mod, type = "probs"))
  colnames(ps) <- levels(dat$a)
  wts <- withr::with_options(
    list(propensity.quiet = TRUE),
    wt_ate(ps, dat$a, exposure_type = "categorical")
  )
  outcome_mod <- glm(
    y ~ a + x1,
    data = dat,
    family = quasibinomial(),
    weights = wts
  )

  list(ps_mod = ps_mod, outcome_mod = outcome_mod, wts = wts)
}

test_that("a degenerate binary contrast warns with a propensity class", {
  dat <- sim_degenerate_binary()
  mods <- fit_degenerate_binary_models(dat)

  out <- collect_ipw_warnings(
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")
  )

  expect_true(any_warning_class(
    out$warnings,
    "propensity_ipw_contrast_warning"
  ))
  expect_true(any_warning_class(out$warnings, "propensity_warning"))
})

test_that("the degenerate binary contrast warning names the effect it concerns", {
  # The degeneracy is in the logit of the exposed marginal mean, so the warning
  # has to name log(or) rather than report an undefined number in the abstract.
  dat <- sim_degenerate_binary()
  mods <- fit_degenerate_binary_models(dat)

  out <- collect_ipw_warnings(
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")
  )
  msgs <- warning_messages(out$warnings, "propensity_ipw_contrast_warning")

  expect_true(any(grepl("log(or)", msgs, fixed = TRUE)))
})

test_that("no bare base warning escapes a degenerate binary contrast", {
  dat <- sim_degenerate_binary()
  mods <- fit_degenerate_binary_models(dat)

  out <- collect_ipw_warnings(
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")
  )

  expect_false(any(vapply(out$warnings, is_bare_warning, logical(1))))
})

test_that("a degenerate categorical contrast warning names its effect and contrast", {
  skip_if_not_installed("nnet")
  # One contrast of several degenerates here, so naming the effect alone would
  # leave the user reading three contrasts to find it.
  dat <- sim_categorical_arms(0)
  mods <- fit_categorical_arm_models(dat)

  out <- collect_ipw_warnings(
    ipw(mods$ps_mod, mods$outcome_mod, .data = dat, se_method = "mestimation")
  )
  msgs <- warning_messages(out$warnings, "propensity_ipw_contrast_warning")

  expect_true(any(grepl("log(rr)", msgs, fixed = TRUE)))
  expect_true(any(grepl("c vs a", msgs, fixed = TRUE)))
})

test_that("no bare base warning escapes a degenerate categorical contrast", {
  skip_if_not_installed("nnet")
  # This fit ends in an error from the solver rather than returning estimates.
  # The unclassed warning is signalled before that and reaches the user anyway,
  # so the contract has to hold on the erroring route too.
  dat <- sim_categorical_arms(0)
  mods <- fit_categorical_arm_models(dat)

  out <- collect_ipw_warnings(
    ipw(mods$ps_mod, mods$outcome_mod, .data = dat, se_method = "mestimation")
  )

  expect_false(any(vapply(out$warnings, is_bare_warning, logical(1))))
})

test_that("a healthy binary mestimation fit raises no warning", {
  # The guard against a diagnostic that fires on working fits.
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")

  out <- collect_ipw_warnings(
    ipw(mods$ps_mod, mods$outcome_mod, se_method = "mestimation")
  )

  expect_length(out$warnings, 0)
  expect_s3_class(out$value, "ipw")
})

test_that("a healthy categorical mestimation fit raises no warning", {
  skip_if_not_installed("nnet")
  dat <- sim_categorical_arms(0.35)
  mods <- fit_categorical_arm_models(dat)

  out <- collect_ipw_warnings(
    ipw(mods$ps_mod, mods$outcome_mod, .data = dat, se_method = "mestimation")
  )

  expect_length(out$warnings, 0)
  expect_s3_class(out$value, "ipw")
})

# A theta whose exposed marginal mean sits above 1. The odds ratio has no logit
# there and degenerates; the risk ratio still has a logarithm and stays quiet,
# so a report from this theta is one warning and not two.
degenerate_mu_theta <- function(layout) {
  theta <- layout$init
  theta[[layout$idx$mu[[1]]]] <- 1.5
  theta
}

test_that("a degenerate contrast reports once however often psi is evaluated", {
  # The solver evaluates psi at the same undefined marginal means many times
  # over a fit, once per step and again per column of the bread, so the report
  # is held for the life of the built psi rather than raised per evaluation.
  # Driving psi directly pins that without depending on a solver trajectory.
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")
  spec <- ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
  layout <- ipw_theta_layout(spec)
  theta <- degenerate_mu_theta(layout)

  psi <- build_ipw_psi(spec, layout)
  out <- collect_ipw_warnings({
    psi(theta)
    psi(theta)
    invisible(NULL)
  })

  msgs <- warning_messages(out$warnings, "propensity_ipw_contrast_warning")
  expect_length(msgs, 1)
  expect_true(grepl("log(or)", msgs, fixed = TRUE))
  expect_length(out$warnings, 1)
})

test_that("a freshly built psi reports a degenerate contrast again", {
  # The report is held per built psi, not for the session: a second fit of the
  # same models has to hear about the same degenerate effect.
  dat <- sim_binary()
  mods <- fit_binary_models(dat, "ate")
  spec <- ipw_spec_binary(mods$ps_mod, mods$outcome_mod)
  layout <- ipw_theta_layout(spec)
  theta <- degenerate_mu_theta(layout)

  first <- collect_ipw_warnings(build_ipw_psi(spec, layout)(theta))
  second <- collect_ipw_warnings(build_ipw_psi(spec, layout)(theta))

  expect_length(
    warning_messages(first$warnings, "propensity_ipw_contrast_warning"),
    1
  )
  expect_length(
    warning_messages(second$warnings, "propensity_ipw_contrast_warning"),
    1
  )
})
