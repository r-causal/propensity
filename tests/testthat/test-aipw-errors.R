# What `aipw()` refuses, and in whose name. Each refusal carries a class of its
# own and is attributed to the call the user wrote.

aipw_error_fixture <- function() {
  dat <- aipw_sim_data(n = 200)
  list(
    dat = dat,
    ps_mod = glm(z ~ x1 + x2, family = binomial(), data = dat),
    out_mod = lm(y ~ z + x1 + x2, data = dat)
  )
}

test_that("aipw() refuses an outcome model fit with weights", {
  fx <- aipw_error_fixture()
  wts <- wt_ate(fx$ps_mod)
  weighted <- lm(y ~ z + x1 + x2, data = fx$dat, weights = wts)
  weighted_glm <- glm(
    yb ~ z + x1 + x2,
    family = quasibinomial(),
    data = fx$dat,
    weights = wts
  )

  expect_error(
    aipw(fx$ps_mod, weighted),
    class = "propensity_aipw_weighted_outcome_error"
  )
  expect_error(
    aipw(fx$ps_mod, weighted_glm),
    class = "propensity_aipw_weighted_outcome_error"
  )
  expect_identical(
    condition_call_name(aipw(fx$ps_mod, weighted)),
    "aipw"
  )
  expect_propensity_error(aipw(fx$ps_mod, weighted))
})

test_that("an outcome model fit with unit weights is an unweighted one", {
  fx <- aipw_error_fixture()
  unit <- lm(y ~ z + x1 + x2, data = fx$dat, weights = rep(1, nrow(fx$dat)))

  expect_equal(
    aipw(fx$ps_mod, unit)$estimates,
    aipw(fx$ps_mod, fx$out_mod)$estimates
  )
})

test_that("aipw() refuses models fit to different rows", {
  fx <- aipw_error_fixture()
  dat_na <- fx$dat
  dat_na$y[c(3, 7)] <- NA
  out_na <- lm(y ~ z + x1 + x2, data = dat_na)

  expect_error(
    aipw(fx$ps_mod, out_na),
    class = "propensity_aipw_rows_mismatch_error"
  )
  expect_error(
    aipw(fx$ps_mod, out_na, .data = dat_na),
    class = "propensity_aipw_rows_mismatch_error"
  )
  expect_identical(condition_call_name(aipw(fx$ps_mod, out_na)), "aipw")
  expect_propensity_error(aipw(fx$ps_mod, out_na))
})

test_that("aipw() refuses models fit to as many but different rows", {
  fx <- aipw_error_fixture()
  ps_sub <- glm(z ~ x1 + x2, family = binomial(), data = fx$dat[-1, ])
  out_sub <- lm(y ~ z + x1 + x2, data = fx$dat[-2, ])

  expect_error(
    aipw(ps_sub, out_sub),
    class = "propensity_aipw_rows_mismatch_error"
  )
  expect_propensity_error(aipw(ps_sub, out_sub))
})

test_that("aipw() refuses a gaussian propensity score model", {
  fx <- aipw_error_fixture()
  ps_gauss <- glm(z ~ x1 + x2, family = gaussian(), data = fx$dat)

  expect_error(
    aipw(ps_gauss, fx$out_mod),
    class = "propensity_model_family_error"
  )
  expect_identical(condition_call_name(aipw(ps_gauss, fx$out_mod)), "aipw")
  expect_propensity_error(aipw(ps_gauss, fx$out_mod))
})

test_that("aipw() refuses an outcome model that omits the exposure", {
  fx <- aipw_error_fixture()
  out_no_z <- lm(y ~ x1 + x2, data = fx$dat)

  expect_error(
    aipw(fx$ps_mod, out_no_z),
    class = "propensity_ipw_exposure_error"
  )
  expect_identical(condition_call_name(aipw(fx$ps_mod, out_no_z)), "aipw")
  expect_propensity_error(aipw(fx$ps_mod, out_no_z))
})

test_that("aipw() refuses an outcome family it cannot stack", {
  fx <- aipw_error_fixture()
  dat <- fx$dat
  dat$count <- rpois(nrow(dat), 2)
  out_pois <- glm(count ~ z + x1 + x2, family = poisson(), data = dat)
  out_cauchit <- glm(
    yb ~ z + x1 + x2,
    family = binomial(link = "cauchit"),
    data = dat
  )

  expect_error(
    aipw(fx$ps_mod, out_pois),
    class = "propensity_ipw_family_error"
  )
  expect_error(
    aipw(fx$ps_mod, out_cauchit),
    class = "propensity_ipw_family_error"
  )
  expect_identical(condition_call_name(aipw(fx$ps_mod, out_pois)), "aipw")
  expect_propensity_error(aipw(fx$ps_mod, out_pois))
})

test_that("aipw() refuses a propensity score link it is not written for", {
  fx <- aipw_error_fixture()
  ps_cauchit <- glm(
    z ~ x1 + x2,
    family = binomial(link = "cauchit"),
    data = fx$dat
  )

  expect_error(
    aipw(ps_cauchit, fx$out_mod),
    class = "propensity_ipw_link_error"
  )
  expect_propensity_error(aipw(ps_cauchit, fx$out_mod))
})

test_that("aipw() refuses arguments left in the dots", {
  fx <- aipw_error_fixture()

  expect_error(
    aipw(fx$ps_mod, fx$out_mod, fx$dat),
    class = "rlib_error_dots_nonempty"
  )
  expect_error(
    aipw(fx$ps_mod, fx$out_mod, se_method = "mestimation"),
    class = "rlib_error_dots_nonempty"
  )
  expect_propensity_error(aipw(fx$ps_mod, fx$out_mod, fx$dat))
})

test_that("aipw() refuses an estimand that names none", {
  fx <- aipw_error_fixture()

  expect_error(
    aipw(fx$ps_mod, fx$out_mod, estimand = "ace"),
    class = "propensity_aipw_estimand_error"
  )
  expect_error(
    aipw(fx$ps_mod, fx$out_mod, estimand = c("ate", "att")),
    class = "propensity_aipw_estimand_error"
  )
  expect_identical(
    condition_call_name(aipw(fx$ps_mod, fx$out_mod, estimand = "ace")),
    "aipw"
  )
  expect_propensity_error(aipw(fx$ps_mod, fx$out_mod, estimand = "ace"))
})

test_that("aipw() refuses a weighting object that is not a model", {
  withr::local_options(propensity.quiet = TRUE)
  fx <- aipw_error_fixture()
  trimmed <- ps_trim(fitted(fx$ps_mod), method = "ps", lower = 0.1, upper = 0.9)
  refit <- ps_refit(trimmed, model = fx$ps_mod)

  expect_error(aipw(refit, fx$out_mod), class = "propensity_method_error")
  expect_error(
    aipw(fitted(fx$ps_mod), fx$out_mod),
    class = "propensity_method_error"
  )
  expect_propensity_error(aipw(refit, fx$out_mod))
})

test_that("aipw() refuses a propensity score model fit with case weights", {
  fx <- aipw_error_fixture()
  ps_wt <- glm(
    z ~ x1 + x2,
    family = binomial(),
    data = fx$dat,
    weights = rep(c(1, 2), length.out = nrow(fx$dat))
  )

  expect_error(
    aipw(ps_wt, fx$out_mod),
    class = "propensity_ipw_ps_weights_error"
  )
  expect_propensity_error(aipw(ps_wt, fx$out_mod))
})

test_that("aipw() refuses a propensity score model fit with an offset", {
  fx <- aipw_error_fixture()
  dat <- fx$dat
  dat$off <- 0.8 * dat$x2
  ps_term <- glm(z ~ x1 + offset(off), family = binomial(), data = dat)
  ps_arg <- glm(z ~ x1, family = binomial(), data = dat, offset = off)

  for (ps_off in list(ps_term, ps_arg)) {
    cnd <- expect_error(
      aipw(ps_off, fx$out_mod),
      class = "propensity_ipw_offset_error"
    )
    expect_match(conditionMessage(cnd), "wt_mod", fixed = TRUE)
    expect_error(
      aipw(ps_off, fx$out_mod, .data = dat),
      class = "propensity_ipw_offset_error"
    )
  }
  expect_propensity_error(aipw(ps_term, fx$out_mod))
})

test_that("aipw() refuses a matrix outcome response in its own terms", {
  fx <- aipw_error_fixture()
  dat <- fx$dat
  dat$fail <- 1 - dat$yb
  out_cbind <- glm(
    cbind(yb, fail) ~ z + x1 + x2,
    family = binomial(),
    data = dat
  )

  expect_error(
    aipw(fx$ps_mod, out_cbind),
    class = "propensity_ipw_response_error"
  )
  expect_propensity_error(aipw(fx$ps_mod, out_cbind))
})

# ---- rows the two fits share --------------------------------------------------

test_that("aipw() refuses an outcome model fit to the rows in another order", {
  fx <- aipw_error_fixture()
  shuffled <- withr::with_seed(1, fx$dat[sample(nrow(fx$dat)), ])
  rownames(shuffled) <- NULL
  out_shuffled <- lm(y ~ z + x1 + x2, data = shuffled)

  expect_error(
    aipw(fx$ps_mod, out_shuffled),
    class = "propensity_aipw_rows_mismatch_error"
  )
  expect_propensity_error(aipw(fx$ps_mod, out_shuffled))
})

test_that("aipw() refuses tibbles of different rows that number the same", {
  fx <- aipw_error_fixture()
  tb <- tibble::as_tibble(fx$dat)
  ps_tb <- glm(z ~ x1 + x2, family = binomial(), data = tb[-1, ])
  out_tb <- lm(y ~ z + x1 + x2, data = tb[-2, ])

  expect_error(
    aipw(ps_tb, out_tb),
    class = "propensity_aipw_rows_mismatch_error"
  )
  expect_error(
    aipw(ps_tb, out_tb, .data = tb[-1, ]),
    class = "propensity_aipw_rows_mismatch_error"
  )
})

test_that("aipw() refuses a .data whose rows are not the fitted ones", {
  fx <- aipw_error_fixture()
  shuffled <- withr::with_seed(1, fx$dat[sample(nrow(fx$dat)), ])
  rownames(shuffled) <- NULL
  other <- aipw_sim_data(n = 200, seed = 99)

  expect_error(
    aipw(fx$ps_mod, fx$out_mod, .data = shuffled),
    class = "propensity_aipw_data_mismatch_error"
  )
  expect_error(
    aipw(fx$ps_mod, fx$out_mod, .data = other),
    class = "propensity_aipw_data_mismatch_error"
  )
  expect_identical(
    condition_call_name(aipw(fx$ps_mod, fx$out_mod, .data = other)),
    "aipw"
  )
  expect_propensity_error(aipw(fx$ps_mod, fx$out_mod, .data = shuffled))
})

test_that("aipw() refuses rows reordered under a covariate far from zero", {
  # A covariate near 1e9 moves by about 1 between rows, a change of one part in
  # a billion. Reordering the rows within each cell of the exposure and the
  # other covariate leaves those columns as they were, so only this one shows
  # the reordering.
  withr::local_seed(6)
  n <- 300
  dat <- data.frame(x2 = stats::rbinom(n, 1, 0.5))
  dat$c9 <- 1e9 + stats::rnorm(n)
  dat$z <- stats::rbinom(
    n,
    1,
    stats::plogis(-0.3 + 0.8 * dat$x2 + 0.5 * (dat$c9 - 1e9))
  )
  dat$y <- 1 + dat$z + (dat$c9 - 1e9) + stats::rnorm(n)

  idx <- seq_len(n)
  cell <- interaction(dat$z, dat$x2)
  for (level in levels(cell)) {
    rows <- which(cell == level)
    idx[rows] <- rows[sample.int(length(rows))]
  }
  reordered <- dat[idx, ]
  rownames(reordered) <- NULL
  expect_identical(reordered$z, dat$z)
  expect_identical(reordered$x2, dat$x2)

  # `glm()` pivots at a far smaller tolerance than `lm()`, so it keeps the
  # covariate that `lm()` would drop as all but constant.
  ps_mod <- glm(z ~ x2 + c9, family = binomial(), data = dat)
  out_reordered <- glm(y ~ z + x2 + c9, family = gaussian(), data = reordered)
  expect_false(anyNA(coef(ps_mod)))
  expect_false(anyNA(coef(out_reordered)))

  expect_error(
    aipw(ps_mod, out_reordered),
    class = "propensity_aipw_rows_mismatch_error"
  )
})

test_that("aipw() accepts derived columns read back from a text file", {
  # A round trip through a CSV file moves a value by a few units in its last
  # place. A basis or a log computed from the moved values carries that
  # rounding on the scale of the whole column, so its entries near zero move
  # by far more than their own size, and the rows are still the same rows.
  dat <- aipw_sim_data(n = 400, seed = 6)
  dat$x3 <- NULL
  dat$w <- exp(dat$x1 / 4)
  path <- withr::local_tempfile(fileext = ".csv")
  utils::write.csv(dat, path, row.names = FALSE)
  read_back <- utils::read.csv(path)

  for (term in c("poly(x1, 2)", "splines::ns(x1, 3)", "log(w)")) {
    ps_mod <- glm(reformulate(c(term, "x2"), "z"), binomial(), data = dat)
    outcome <- reformulate(c("z", term, "x2"), "y")
    original <- aipw(ps_mod, lm(outcome, data = dat))
    out_read_back <- lm(outcome, data = read_back)

    expect_equal(
      aipw(ps_mod, out_read_back)$estimates,
      original$estimates,
      tolerance = 1e-6
    )
    expect_equal(
      aipw(ps_mod, out_read_back, .data = read_back)$estimates,
      original$estimates,
      tolerance = 1e-6
    )
  }
})

test_that("aipw() refuses rows that differ, whatever the covariate's scale", {
  # Two rows of one covariate trade places, and nothing else moves. The
  # covariate is read on its own scale, so the swap is as plain at 1e-9 as it
  # is at 1e9.
  for (size in c(1e-9, 1, 1e9)) {
    dat <- aipw_sim_data(n = 200)
    dat$x3 <- NULL
    dat$xs <- dat$x1 * size
    swapped <- dat
    swapped$xs[1:2] <- dat$xs[2:1]

    ps_mod <- glm(z ~ xs + x2, family = binomial(), data = dat)
    out_mod <- lm(y ~ z + x2, data = dat)

    expect_error(
      aipw(ps_mod, lm(y ~ z + xs + x2, data = swapped)),
      class = "propensity_aipw_rows_mismatch_error"
    )
    # The outcome model does not read the covariate, so only the propensity
    # scores rebuilt from `.data` show the swap.
    expect_error(
      aipw(ps_mod, out_mod, .data = swapped),
      class = "propensity_aipw_data_mismatch_error"
    )
  }
})

test_that("aipw() reads a covariate centered in one fit as the same covariate", {
  fx <- aipw_error_fixture()
  centered <- fx$dat
  centered$x1 <- centered$x1 - mean(centered$x1)

  expect_equal(
    aipw(fx$ps_mod, lm(y ~ z + x1 + x2, data = centered))$estimates,
    aipw(fx$ps_mod, fx$out_mod)$estimates,
    tolerance = 1e-6
  )
})

test_that("the .data exposure check refuses in aipw()'s name", {
  dat <- aipw_sim_data(n = 200)
  dat$x3 <- NULL
  ps_dat <- dat
  ps_dat$z <- dat$z == 1
  out_dat <- dat
  out_dat$z <- 1 - dat$z
  ps_mod <- glm(z ~ x1 + x2, family = binomial(), data = ps_dat)
  out_mod <- lm(y ~ z + x1 + x2, data = out_dat)

  # The two fits code the exposure in opposite directions, which the
  # comparison of the fits refuses first. With it out of the way, `.data`,
  # which codes the exposure as the propensity score model does, is refused
  # against the outcome model on the same terms.
  expect_error(
    aipw(ps_mod, out_mod, .data = ps_dat),
    class = "propensity_aipw_rows_mismatch_error"
  )
  local_mocked_bindings(check_aipw_rows = function(...) invisible(TRUE))
  cnd <- expect_error(
    aipw(ps_mod, out_mod, .data = ps_dat),
    class = "propensity_aipw_rows_mismatch_error"
  )
  expect_match(conditionMessage(cnd), "as `wt_mod` and `.data` code it")
  expect_identical(
    condition_call_name(aipw(ps_mod, out_mod, .data = ps_dat)),
    "aipw"
  )
})

test_that("aipw() refuses models that read a shared variable as two types", {
  fx <- aipw_error_fixture()
  recoded <- fx$dat
  recoded$x2 <- factor(recoded$x2)
  out_recoded <- lm(y ~ z + x1 + x2, data = recoded)

  cnd <- expect_error(
    aipw(fx$ps_mod, out_recoded),
    class = "propensity_aipw_rows_mismatch_error"
  )
  expect_match(conditionMessage(cnd), "numeric")
  expect_match(conditionMessage(cnd), "factor")
  expect_no_match(conditionMessage(cnd), "differs between them")
  expect_propensity_error(aipw(fx$ps_mod, out_recoded))
})

test_that("aipw() refuses an outcome model whose data is gone", {
  fx <- aipw_error_fixture()
  out_gone <- local({
    d_out <- fx$dat
    fit <- lm(y ~ z + x1 + x2, data = d_out, model = FALSE)
    rm(d_out)
    fit
  })

  expect_error(
    aipw(fx$ps_mod, out_gone),
    class = "propensity_ipw_data_error"
  )
  expect_error(
    aipw(fx$ps_mod, out_gone, .data = fx$dat),
    class = "propensity_ipw_data_error"
  )
  expect_propensity_error(aipw(fx$ps_mod, out_gone, .data = fx$dat))
})

test_that("aipw() checks .data against an outcome on any scale", {
  fx <- aipw_error_fixture()
  dat <- fx$dat
  dat$y_small <- dat$y * 1e-9
  out_small <- lm(y_small ~ z + x1 + x2, data = dat)
  changed <- dat
  changed$y_small <- rev(changed$y_small)

  expect_no_error(aipw(fx$ps_mod, out_small, .data = dat))
  expect_error(
    aipw(fx$ps_mod, out_small, .data = changed),
    class = "propensity_aipw_data_mismatch_error"
  )
})

test_that("aipw() refuses a .data whose outcome is not the fitted one", {
  fx <- aipw_error_fixture()
  changed <- fx$dat
  changed$y <- changed$y + 1

  expect_error(
    aipw(fx$ps_mod, fx$out_mod, .data = changed),
    class = "propensity_aipw_data_mismatch_error"
  )
  expect_propensity_error(aipw(fx$ps_mod, fx$out_mod, .data = changed))
})

test_that("aipw() refuses a .data whose outcome design is not the fitted one", {
  fx <- aipw_error_fixture()
  dat <- fx$dat
  dat$w <- dat$x1^2
  ps_mod <- glm(z ~ x1 + x2, family = binomial(), data = dat)
  out_mod <- lm(y ~ z + x1 + x2 + w, data = dat)
  changed <- dat
  changed$w <- rev(changed$w)

  expect_error(
    aipw(ps_mod, out_mod, .data = changed),
    class = "propensity_aipw_data_mismatch_error"
  )
  expect_propensity_error(aipw(ps_mod, out_mod, .data = changed))
})

test_that("aipw() refuses a multivariate outcome model as a matrix response", {
  fx <- aipw_error_fixture()
  out_mlm <- lm(cbind(y, x1) ~ z + x2, data = fx$dat)

  expect_error(
    aipw(fx$ps_mod, out_mlm),
    class = "propensity_ipw_response_error"
  )
})

# ---- conf_level ---------------------------------------------------------------

test_that("aipw() refuses a conf_level that is not a probability", {
  fx <- aipw_error_fixture()

  for (bad in list(0, 1, 1.5, -0.1, NA_real_, c(0.9, 0.95), "0.95", NULL)) {
    expect_error(
      aipw(fx$ps_mod, fx$out_mod, conf_level = bad),
      class = "propensity_aipw_conf_level_error"
    )
  }
  expect_propensity_error(aipw(fx$ps_mod, fx$out_mod, conf_level = 95))
  expect_propensity_error(aipw(fx$ps_mod, fx$out_mod, conf_level = "0.95"))
})

# ---- shared refusals, in aipw()'s name ----------------------------------------

test_that("the shared data refusals name aipw() when it is the caller", {
  fx <- aipw_error_fixture()
  holes <- fx$dat
  holes$x2[5] <- NA

  cnd <- expect_error(
    aipw(fx$ps_mod, fx$out_mod, .data = holes),
    class = "propensity_ipw_data_error"
  )
  # The augmented estimator reads no weights, so the refusal names none.
  expect_no_match(conditionMessage(cnd), "weights")
  expect_propensity_error(aipw(fx$ps_mod, fx$out_mod, .data = holes))

  dat <- fx$dat
  dat$zf <- factor(dat$z, levels = c(0, 1))
  ps_f <- glm(zf ~ x1 + x2, family = binomial(), data = dat)
  out_f <- lm(y ~ zf + x1 + x2, data = dat)
  releveled <- dat
  releveled$zf <- factor(releveled$zf, levels = c(1, 0))

  expect_error(
    aipw(ps_f, out_f, .data = releveled),
    class = "propensity_ipw_data_error"
  )
  expect_propensity_error(aipw(ps_f, out_f, .data = releveled))
})

test_that("the outcome rank refusal names aipw() when it is the caller", {
  fx <- aipw_error_fixture()
  dat <- fx$dat
  dat$x1_twice <- 2 * dat$x1
  out_rank <- lm(y ~ z + x1 + x1_twice, data = dat)

  expect_error(
    aipw(fx$ps_mod, out_rank),
    class = "propensity_ipw_rank_error"
  )
  expect_propensity_error(aipw(fx$ps_mod, out_rank))
})

test_that("aipw() never solves on placeholder counterfactual designs", {
  withr::local_seed(77)
  n <- 300
  dat <- data.frame(x = rnorm(n))
  dat$z <- rbinom(n, 1, plogis(0.4 * dat$x))
  dat$y <- rnorm(n, dat$z + dat$x)

  # The labels a and b given to opposite arms in each fit leave no pairing the
  # counterfactual designs can be written from. The row checks refuse such a
  # pair, and with them out of the way the solve refuses to read the designs
  # built in the meantime.
  ps_dat <- dat
  ps_dat$z <- factor(c("a", "b")[dat$z + 1])
  out_dat <- dat
  out_dat$z <- factor(c("b", "a")[dat$z + 1], levels = c("b", "a"))
  ps_mod <- glm(z ~ x, family = binomial(), data = ps_dat)
  out_mod <- lm(y ~ z + x, data = out_dat)

  expect_error(
    aipw(ps_mod, out_mod, .data = ps_dat),
    class = "propensity_aipw_rows_mismatch_error"
  )

  local_mocked_bindings(
    check_aipw_rows = function(...) invisible(TRUE),
    check_aipw_data_rows = function(...) invisible(TRUE),
    ipw_run_rows_check = function(...) invisible(TRUE)
  )
  expect_error(
    aipw(ps_mod, out_mod, .data = ps_dat),
    "placeholder",
    class = "propensity_internal_error"
  )
})
