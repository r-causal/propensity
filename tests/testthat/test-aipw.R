# The augmented estimator for a binary exposure and the ate. The reference for
# the stacked system is `deli::ee_aipw()`, which solves the Horvitz-Thompson
# form of the estimator, while `aipw()` solves the normalized form, so the two
# are compared through a stack written separately in helper-aipw.R: in its
# Horvitz-Thompson form it reproduces `ee_aipw()`, and in its normalized form it
# is what `aipw()` should reproduce. Both comparisons hold to 1e-6.

aipw_fixture <- function() {
  dat <- aipw_sim_data()
  list(
    dat = dat,
    ps_mod = glm(z ~ x1 + I(x1^2) + x2 + x3, family = binomial(), data = dat),
    out_lin = lm(y ~ z + x1 + I(x1^2) + x2 + x3, data = dat),
    out_bin = glm(yb ~ z + x1 + x2 + x3, family = binomial(), data = dat)
  )
}

# ---- the reference ------------------------------------------------------------

test_that("the reference stack in Horvitz-Thompson form is deli::ee_aipw()", {
  skip_on_cran()
  fx <- aipw_fixture()
  dat <- fx$dat
  w_design <- model.matrix(fx$ps_mod)

  for (out in list(fx$out_lin, fx$out_bin)) {
    x <- model.matrix(out)
    x1 <- x
    x1[, "z"] <- 1
    x0 <- x
    x0[, "z"] <- 0
    y <- model.response(model.frame(out))

    ee_fit <- deli::m_estimate(
      stacked_equations = function(theta) {
        deli::ee_aipw(
          theta,
          y = y,
          A = dat$z,
          W = w_design,
          X = x,
          X1 = x1,
          X0 = x0
        )
      },
      init = c(0, mean(y), mean(y), coef(fx$ps_mod), coef(out))
    )
    ee_est <- unname(coef(ee_fit)[1:3])
    ee_se <- unname(sqrt(diag(vcov(ee_fit)))[1:3])

    ht <- aipw_oracle(fx$ps_mod, out, dat, form = "ht")
    ht_rows <- match(c(ht$term[[3]], "mean 1", "mean 0"), ht$term)

    expect_equal(ht$estimate[ht_rows], ee_est, tolerance = 1e-6)
    expect_equal(ht$std.err[ht_rows], ee_se, tolerance = 1e-6)
  }
})

# ---- the estimator ------------------------------------------------------------

test_that("aipw() solves the normalized augmented stack for a linear outcome", {
  skip_on_cran()
  fx <- aipw_fixture()

  res <- aipw(fx$ps_mod, fx$out_lin)
  oracle <- aipw_oracle(fx$ps_mod, fx$out_lin, fx$dat)

  expect_equal(aipw_result_rows(res), oracle, tolerance = 1e-6)
})

test_that("aipw() solves the normalized augmented stack for a logistic outcome", {
  skip_on_cran()
  fx <- aipw_fixture()

  res <- aipw(fx$ps_mod, fx$out_bin)
  oracle <- aipw_oracle(fx$ps_mod, fx$out_bin, fx$dat)

  expect_equal(aipw_result_rows(res), oracle, tolerance = 1e-6)
})

test_that("aipw() reports the augmented means the fitted models define", {
  fx <- aipw_fixture()

  res <- aipw(fx$ps_mod, fx$out_lin)
  plugin <- aipw_plugin_means(fx$ps_mod, fx$out_lin, fx$dat)
  est <- res$estimates

  expect_equal(
    est$estimate[est$effect == "mean"],
    unname(plugin[c("mu0", "mu1")]),
    tolerance = 1e-8
  )
  expect_equal(
    est$estimate[est$effect == "diff"],
    unname(plugin[["mu1"]] - plugin[["mu0"]]),
    tolerance = 1e-8
  )
})

# The two forms are different estimators that agree as the sample grows: they
# differ only in whether each arm's residual mean is divided by the sample size
# or by the sum of the arm's weights, and both of those estimate the same
# quantity. On this sample the effect estimates differ by about one part in
# ten thousand and the standard errors by less, so a relative tolerance of 1e-3
# separates them from a stack that is wrong.
test_that("aipw() agrees with deli::ee_aipw() to within the two forms' gap", {
  skip_on_cran()
  fx <- aipw_fixture()

  for (out in list(fx$out_lin, fx$out_bin)) {
    res <- aipw_result_rows(aipw(fx$ps_mod, out))
    ht <- aipw_oracle(fx$ps_mod, out, fx$dat, form = "ht")

    expect_equal(res$estimate, ht$estimate, tolerance = 1e-3)
    expect_equal(res$std.err, ht$std.err, tolerance = 1e-3)
  }
})

# ---- the result ---------------------------------------------------------------

test_that("aipw() returns an augmented result with the ipw() estimates layout", {
  fx <- aipw_fixture()
  wts <- wt_ate(fx$ps_mod)
  weighted_out <- lm(
    y ~ z + x1 + I(x1^2) + x2 + x3,
    data = fx$dat,
    weights = wts
  )

  res <- aipw(fx$ps_mod, fx$out_lin)
  ref <- ipw(fx$ps_mod, weighted_out)

  expect_s3_class(res, c("aipw", "ipw"), exact = TRUE)
  expect_identical(res$estimand, "ate")
  expect_identical(res$se_method, "mestimation")
  expect_identical(names(res$estimates), names(ref$estimates))
  expect_identical(res$estimates$effect, ref$estimates$effect)
  expect_identical(res$estimates$contrast, ref$estimates$contrast)
  expect_identical(res$estimates$contrast, c("0", "1", "1 vs 0"))
})

test_that("a binary outcome reports the risk difference and both ratios", {
  fx <- aipw_fixture()

  res <- aipw(fx$ps_mod, fx$out_bin)

  expect_identical(
    res$estimates$effect,
    c("mean", "mean", "rd", "log(rr)", "log(or)")
  )
  expect_identical(
    res$estimates$contrast,
    c("0", "1", "1 vs 0", "1 vs 0", "1 vs 0")
  )
})

test_that("the conditional reading is the unweighted outcome model's own", {
  fx <- aipw_fixture()

  res <- aipw(fx$ps_mod, fx$out_lin, effects = "conditional")
  vc <- vcov(res$outcome_mod)

  expect_identical(res$effects, "conditional")
  expect_identical(rownames(vc), names(coef(fx$out_lin)))
  expect_equal(coef(res$outcome_mod), coef(fx$out_lin))
  expect_identical(rownames(vcov(res$wt_mod)), names(coef(fx$ps_mod)))
  expect_null(weights(res))
})

test_that("conf_level sets the width of the reported intervals", {
  fx <- aipw_fixture()

  res <- aipw(fx$ps_mod, fx$out_lin, conf_level = 0.9)
  est <- res$estimates
  half <- qnorm(0.95) * est$std.err

  expect_equal(est$ci.upper - est$estimate, half)
  expect_identical(unique(est$conf.level), 0.9)
})

# ---- invariances --------------------------------------------------------------

test_that("a factor exposure gives the estimates its 0/1 coding gives", {
  fx <- aipw_fixture()
  dat <- fx$dat
  dat$zf <- factor(dat$z, levels = c(0, 1))
  ps_f <- glm(zf ~ x1 + I(x1^2) + x2 + x3, family = binomial(), data = dat)
  out_f <- lm(y ~ zf + x1 + I(x1^2) + x2 + x3, data = dat)

  res <- aipw(fx$ps_mod, fx$out_lin)
  res_f <- aipw(ps_f, out_f)

  expect_equal(res_f$estimates, res$estimates, tolerance = 1e-8)
})

test_that("aipw() reaches the same fit through .data", {
  fx <- aipw_fixture()

  res <- aipw(fx$ps_mod, fx$out_bin)
  res_data <- aipw(fx$ps_mod, fx$out_bin, .data = fx$dat)

  expect_equal(res_data$estimates, res$estimates, tolerance = 1e-10)
})

test_that("an exposure interaction model is the per-arm fits", {
  fx <- aipw_fixture()
  dat <- fx$dat
  out_int <- lm(y ~ z * (x1 + I(x1^2) + x2 + x3), data = dat)
  arm_formula <- y ~ x1 + I(x1^2) + x2 + x3
  fit1 <- lm(arm_formula, data = dat[dat$z == 1, ])
  fit0 <- lm(arm_formula, data = dat[dat$z == 0, ])

  e <- unname(fitted(fx$ps_mod))
  m1 <- unname(predict(fit1, newdata = dat))
  m0 <- unname(predict(fit0, newdata = dat))
  w1 <- dat$z / e
  w0 <- (1 - dat$z) / (1 - e)
  mu1 <- mean(m1) + sum(w1 * (dat$y - m1)) / sum(w1)
  mu0 <- mean(m0) + sum(w0 * (dat$y - m0)) / sum(w0)

  res <- aipw(fx$ps_mod, out_int)

  expect_equal(res$estimates$estimate, c(mu0, mu1, mu1 - mu0), tolerance = 1e-8)
})

test_that("probit and cloglog propensity score links are stacked as fit", {
  skip_on_cran()
  fx <- aipw_fixture()

  for (link in c("probit", "cloglog")) {
    ps_link <- glm(
      z ~ x1 + I(x1^2) + x2 + x3,
      family = binomial(link = link),
      data = fx$dat
    )

    res <- aipw(ps_link, fx$out_lin)
    oracle <- aipw_oracle(ps_link, fx$out_lin, fx$dat)

    expect_equal(aipw_result_rows(res), oracle, tolerance = 1e-6)
  }
})

test_that("a propensity score model's link changes the fit", {
  fx <- aipw_fixture()
  ps_probit <- glm(
    z ~ x1 + I(x1^2) + x2 + x3,
    family = binomial(link = "probit"),
    data = fx$dat
  )

  res <- aipw(fx$ps_mod, fx$out_lin)
  res_probit <- aipw(ps_probit, fx$out_lin)
  plugin <- aipw_plugin_means(ps_probit, fx$out_lin, fx$dat)

  # IRLS stops a probit fit a little short of its score's root, which the
  # solver then reaches, so the plug-in from the fitted values agrees to the
  # fit's own convergence tolerance rather than to rounding.
  expect_false(isTRUE(all.equal(res$estimates, res_probit$estimates)))
  expect_equal(
    res_probit$estimates$estimate[1:2],
    unname(plugin[c("mu0", "mu1")]),
    tolerance = 1e-6
  )
})

# ---- trimming -----------------------------------------------------------------

# Trimming reaches `aipw()` through its models: both are fit to the rows the
# trimmed scores keep, which is the refit `ps_refit()` makes of the propensity
# score model.
test_that("aipw() estimates over the rows a trimmed propensity score keeps", {
  withr::local_options(propensity.quiet = TRUE)
  fx <- aipw_fixture()
  dat <- fx$dat

  trimmed <- ps_trim(fitted(fx$ps_mod), method = "ps", lower = 0.1, upper = 0.9)
  refit <- ps_refit(trimmed, model = fx$ps_mod)
  kept <- dat[!is_unit_trimmed(trimmed), ]
  ps_kept <- glm(z ~ x1 + I(x1^2) + x2 + x3, family = binomial(), data = kept)
  out_kept <- lm(y ~ z + x1 + I(x1^2) + x2 + x3, data = kept)

  expect_equal(
    unname(fitted(ps_kept)),
    as.numeric(refit)[!is_unit_trimmed(trimmed)]
  )

  res <- aipw(ps_kept, out_kept)
  plugin <- aipw_plugin_means(ps_kept, out_kept, kept)

  expect_equal(
    res$estimates$estimate[1:2],
    unname(plugin[c("mu0", "mu1")]),
    tolerance = 1e-8
  )
})

# ---- outcome links ------------------------------------------------------------

# A link other than the canonical one leaves IRLS a little short of its score's
# root, which the solver then reaches, so the plug-in from the fitted values
# agrees to the fit's convergence tolerance rather than to rounding.
test_that("every binomial outcome link reports the augmented means", {
  fx <- aipw_fixture()
  dat <- fx$dat

  for (link in c("probit", "cloglog", "log", "identity")) {
    # The log and identity links are fit on the binary covariate alone, which
    # keeps every fitted risk inside (0, 1) without starting values.
    f <- if (link %in% c("log", "identity")) {
      yb ~ z + x2
    } else {
      yb ~ z + x1 + x2 + x3
    }
    out <- glm(f, family = binomial(link = link), data = dat)

    res <- aipw(fx$ps_mod, out)
    plugin <- aipw_plugin_means(fx$ps_mod, out, dat)

    expect_identical(
      res$estimates$effect,
      c("mean", "mean", "rd", "log(rr)", "log(or)")
    )
    expect_equal(
      res$estimates$estimate[1:2],
      unname(plugin[c("mu0", "mu1")]),
      tolerance = 1e-6
    )
  }
})

test_that("a quasibinomial fit on either side is stacked as its binomial fit", {
  fx <- aipw_fixture()
  dat <- fx$dat
  ps_quasi <- glm(
    z ~ x1 + I(x1^2) + x2 + x3,
    family = quasibinomial(),
    data = dat
  )
  out_quasi <- glm(yb ~ z + x1 + x2 + x3, family = quasibinomial(), data = dat)

  res <- aipw(fx$ps_mod, fx$out_bin)
  res_ps <- aipw(ps_quasi, fx$out_bin)
  res_out <- aipw(fx$ps_mod, out_quasi)
  plugin <- aipw_plugin_means(ps_quasi, out_quasi, dat)

  expect_equal(res_ps$estimates, res$estimates)
  expect_equal(res_out$estimates, res$estimates)
  expect_equal(
    aipw(ps_quasi, out_quasi)$estimates$estimate[1:2],
    unname(plugin[c("mu0", "mu1")]),
    tolerance = 1e-8
  )
})

# ---- rows ---------------------------------------------------------------------

test_that("the same rows under different row names are the same rows", {
  fx <- aipw_fixture()
  kept <- fx$dat[fx$dat$x1 > -1, ]
  renamed <- kept
  rownames(renamed) <- NULL
  ps_kept <- glm(z ~ x1 + I(x1^2) + x2 + x3, family = binomial(), data = kept)

  res <- aipw(ps_kept, lm(y ~ z + x1 + I(x1^2) + x2 + x3, data = kept))
  res_renamed <- aipw(
    ps_kept,
    lm(y ~ z + x1 + I(x1^2) + x2 + x3, data = renamed)
  )
  res_data <- aipw(
    ps_kept,
    lm(y ~ z + x1 + I(x1^2) + x2 + x3, data = renamed),
    .data = renamed
  )

  expect_equal(res_renamed$estimates, res$estimates)
  expect_equal(res_data$estimates, res$estimates, tolerance = 1e-10)
})

test_that("the same rows read back from a CSV file are the same rows", {
  fx <- aipw_fixture()
  path <- withr::local_tempfile(fileext = ".csv")
  utils::write.csv(fx$dat, path, row.names = FALSE)
  round_trip <- utils::read.csv(path)
  # Written to 15 significant digits, the covariate comes back a few units in
  # the last place away from the value the propensity score model was fit to.
  expect_false(identical(round_trip$x1, fx$dat$x1))
  expect_lt(max(abs(round_trip$x1 - fx$dat$x1)), 1e-12)

  out_csv <- lm(y ~ z + x1 + I(x1^2) + x2 + x3, data = round_trip)
  res <- aipw(fx$ps_mod, fx$out_lin)

  # The data differ in the last place, so the solver stops at a slightly
  # different point within its own tolerance and the standard errors move in
  # their seventh digit.
  expect_equal(
    aipw(fx$ps_mod, out_csv)$estimates,
    res$estimates,
    tolerance = 1e-6
  )
  expect_equal(
    aipw(fx$ps_mod, fx$out_lin, .data = round_trip)$estimates,
    res$estimates,
    tolerance = 1e-6
  )
})

# ---- undefined ratios ---------------------------------------------------------

# An exposure group with almost no events under a confounder that pushes the
# augmentation below zero: the augmented risk among the unexposed is negative,
# so neither ratio of the two risks exists.
aipw_negative_risk_data <- function() {
  withr::with_seed(13, {
    n <- 150
    x <- stats::rnorm(n)
    z <- stats::rbinom(n, 1, stats::plogis(1.5 * x))
    yb <- stats::rbinom(
      n,
      1,
      ifelse(z == 1, stats::plogis(-2 + 2 * x), 0.03)
    )
    data.frame(x = x, z = z, yb = yb)
  })
}

test_that("an augmented risk outside (0, 1) reports the ratios as missing", {
  dat <- aipw_negative_risk_data()
  ps_mod <- glm(z ~ x, family = binomial(), data = dat)
  out_mod <- glm(yb ~ z + x, family = binomial(), data = dat)
  plugin <- aipw_plugin_means(ps_mod, out_mod, dat)
  expect_lt(plugin[["mu0"]], 0)

  res <- expect_propensity_warning(aipw(ps_mod, out_mod))
  est <- res$estimates

  expect_s3_class(res, "aipw")
  expect_identical(est$effect, c("mean", "mean", "rd", "log(rr)", "log(or)"))
  expect_equal(
    est$estimate[1:3],
    unname(c(plugin[c("mu0", "mu1")], plugin[["mu1"]] - plugin[["mu0"]])),
    tolerance = 1e-8
  )
  expect_true(all(is.finite(est$std.err[1:3])))
  expect_true(all(is.na(est$estimate[4:5])))
  expect_true(all(is.na(est$std.err[4:5])))
  expect_identical(dim(vcov(res)), c(5L, 5L))
  expect_true(all(is.na(vcov(res)[4:5, ])))
})

test_that("the undefined ratios are reported in aipw()'s own terms", {
  dat <- aipw_negative_risk_data()
  ps_mod <- glm(z ~ x, family = binomial(), data = dat)
  out_mod <- glm(yb ~ z + x, family = binomial(), data = dat)

  seen <- new.env(parent = emptyenv())
  seen$raised <- list()
  withCallingHandlers(
    aipw(ps_mod, out_mod),
    warning = function(cnd) {
      seen$raised <- c(seen$raised, list(cnd))
      invokeRestart("muffleWarning")
    }
  )
  raised <- seen$raised

  expect_length(raised, 1L)
  expect_s3_class(raised[[1]], "propensity_aipw_contrast_warning")
  expect_false(inherits(raised[[1]], "propensity_ipw_contrast_warning"))
})

test_that("an augmented risk just above 1 is reported as above 1", {
  # Flipping the outcome carries the unexposed risk from just below 0 to just
  # above 1, close enough that three significant digits would read as 1.
  dat <- aipw_negative_risk_data()
  dat$yb <- 1 - dat$yb
  ps_mod <- glm(z ~ x, family = binomial(), data = dat)
  out_mod <- glm(yb ~ z + x, family = binomial(), data = dat)
  plugin <- aipw_plugin_means(ps_mod, out_mod, dat)
  expect_gt(plugin[["mu0"]], 1)
  expect_lt(plugin[["mu0"]], 1.01)

  cnd <- expect_warning(
    res <- aipw(ps_mod, out_mod),
    class = "propensity_aipw_contrast_warning"
  )
  excess <- format(signif(plugin[["mu0"]] - 1, 3))
  expect_match(conditionMessage(cnd), excess, fixed = TRUE)
  expect_identical(is.na(res$estimates$estimate), rep(c(FALSE, TRUE), c(4, 1)))
  expect_propensity_warning(aipw(ps_mod, out_mod))
})

test_that("an undefined ratio is announced only once the solve succeeds", {
  # The unexposed risk is below 0, so both ratios are undefined, and the solve
  # is made to find no variance, as it does for a design whose derivatives are
  # not finite at the solution. The refusal is then all the user reads.
  dat <- aipw_negative_risk_data()
  ps_mod <- glm(z ~ x, family = binomial(), data = dat)
  out_mod <- glm(yb ~ z + x, family = binomial(), data = dat)
  local_mocked_bindings(
    ipw_solve = function(m) {
      list(fit = NULL, unsolved = FALSE, no_variance = TRUE)
    }
  )

  seen <- new.env(parent = emptyenv())
  seen$classes <- character()
  expect_error(
    withCallingHandlers(
      aipw(ps_mod, out_mod),
      warning = function(cnd) {
        seen$classes <- c(seen$classes, class(cnd)[[1]])
        invokeRestart("muffleWarning")
      }
    ),
    class = "propensity_ipw_variance_error"
  )
  expect_false("propensity_aipw_contrast_warning" %in% seen$classes)
})

test_that("an outcome that is the exposure gives the same result in any row order", {
  # Every exposed unit has the event and no unexposed unit does, so the risks
  # lie on 1 and 0 to within rounding, on whichever side the order of the rows
  # puts them. The difference is 1 with no sampling variability, which the fit
  # reports with a degenerate standard error, and both ratios are undefined.
  dat <- aipw_sim_data()
  dat$yb <- dat$z
  orders <- c(
    list(seq_len(nrow(dat))),
    withr::with_seed(1, lapply(1:3, function(i) sample(nrow(dat))))
  )

  for (i in seq_along(orders)) {
    d <- dat[orders[[i]], ]
    ps_mod <- glm(z ~ x1 + x2, family = binomial(), data = d)
    out_mod <- suppressWarnings(glm(yb ~ z + x1, family = binomial(), data = d))

    seen <- new.env(parent = emptyenv())
    seen$classes <- character()
    res <- withCallingHandlers(
      aipw(ps_mod, out_mod),
      warning = function(cnd) {
        seen$classes <- c(seen$classes, class(cnd)[[1]])
        invokeRestart("muffleWarning")
      }
    )
    est <- res$estimates

    expect_equal(est$estimate[est$effect == "rd"], 1, tolerance = 1e-12)
    expect_true(all(is.na(est$estimate[
      est$effect %in% c("log(rr)", "log(or)")
    ])))
    expect_true("propensity_aipw_contrast_warning" %in% seen$classes)
    expect_true("propensity_ipw_degenerate_se_warning" %in% seen$classes)
  }
})

# ---- surfaces -----------------------------------------------------------------

test_that("tidy() and glance() read an augmented result", {
  fx <- aipw_fixture()
  res <- aipw(fx$ps_mod, fx$out_bin)

  tidied <- tidy(res)
  expect_identical(nrow(tidied), 5L)
  expect_equal(tidied$estimate, res$estimates$estimate)
  expect_identical(glance(res)$nobs, nrow(fx$dat))
})
