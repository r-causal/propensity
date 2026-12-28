# The `wt_models()` record of a treatment model and the censoring models of
# each follow-up interval, and the weights read from it.
#
# The data are wide, one row per unit, with one censoring indicator per
# interval. A unit censored in an interval is missing every later indicator,
# so a censoring model fit to `.data` drops the units censored before its
# interval and is fit to exactly its risk set.

# ---- data -------------------------------------------------------------------

wm_data <- local({
  withr::local_seed(20261228)
  n <- 300
  x <- stats::rnorm(n)
  z <- stats::rnorm(n)
  a <- stats::rbinom(n, 1, stats::plogis(0.2 + 0.7 * x))

  # A three-level treatment, drawn from a multinomial logit in `x`.
  eta <- cbind(0, 0.3 + 0.6 * x, -0.2 - 0.5 * x)
  probs <- exp(eta) / rowSums(exp(eta))
  a3 <- factor(
    apply(probs, 1, function(p) sample(c("p", "q", "r"), 1, prob = p)),
    levels = c("p", "q", "r")
  )
  dose <- 1 + 0.5 * x + stats::rnorm(n)

  c1 <- stats::rbinom(n, 1, stats::plogis(-1.8 + 0.5 * x + 0.4 * a))
  l2 <- x + stats::rnorm(n)
  c2 <- stats::rbinom(n, 1, stats::plogis(-1.6 + 0.5 * l2 - 0.3 * a))
  c2[c1 == 1] <- NA
  l3 <- l2 + stats::rnorm(n)
  c3 <- stats::rbinom(n, 1, stats::plogis(-1.7 + 0.4 * l3 + 0.2 * z))
  c3[c1 == 1 | c2 %in% 1] <- NA

  s <- sample(1:3, n, replace = TRUE)
  s0 <- s
  s0[c(4, 40, 90, 150, 260)] <- 0

  data.frame(x, z, a, a3, dose, c1, l2, c2, l3, c3, s, s0)
})

# A binomial fit to the fixture, with the case weights named by a column when
# `weights` is given. The call is built with the column written into it, so the
# fit records `weights = s` as a call written out by hand would.
wm_glm <- function(formula, weights = NULL) {
  call <- if (is.null(weights)) {
    bquote(stats::glm(.(formula), data = wm_data, family = stats::binomial()))
  } else {
    bquote(stats::glm(
      .(formula),
      data = wm_data,
      family = stats::binomial(),
      weights = .(as.name(weights))
    ))
  }
  eval(call)
}

wm_ps <- function(weights = NULL) {
  wm_glm(a ~ x + z, weights)
}

wm_cens <- function(weights = NULL) {
  list(
    wm_glm(c1 ~ x + a, weights),
    wm_glm(c2 ~ l2 + a, weights),
    wm_glm(c3 ~ l3 + z, weights)
  )
}

# The censoring factor of each unit, built unit by unit from each model's
# predictions for every row of the data: the running product of the reciprocal
# of the probability of remaining uncensored, over the intervals the unit
# entered, and 0 once the unit is censored.
wm_reference_factor <- function(models, indicators, d = wm_data) {
  p <- vapply(
    models,
    function(m) stats::predict(m, newdata = d, type = "response"),
    numeric(nrow(d))
  )
  vapply(
    seq_len(nrow(d)),
    function(i) {
      w <- 1
      for (k in seq_along(models)) {
        if (is.na(indicators[[k]][[i]])) {
          return(NA_real_)
        }
        w <- w / (1 - p[i, k])
        if (indicators[[k]][[i]] == 1) {
          return(0)
        }
      }
      w
    },
    numeric(1)
  )
}

test_that("the fixture censors units in every interval", {
  d <- wm_data
  expect_gt(sum(d$c1), 10)
  expect_gt(sum(d$c2, na.rm = TRUE), 10)
  expect_gt(sum(d$c3, na.rm = TRUE), 10)
  expect_gt(sum(d$c3 %in% 0), 100)
})

# ---- the record -------------------------------------------------------------

test_that("wt_models() records a treatment model with no censoring", {
  ps <- wm_ps()
  mods <- wt_models(ps, .data = wm_data)

  expect_true(is_wt_models(mods))
  expect_false(is_wt_models(ps))
  expect_s3_class(mods, "wt_models")
  expect_named(
    mods,
    c(
      "treatment",
      "treatment_type",
      "censoring",
      "censoring_names",
      "data",
      "at_risk",
      "censored_in",
      "sampling_weights"
    )
  )
  expect_identical(mods$treatment_type, "binary")
  expect_identical(mods$censoring, list())
  expect_identical(mods$censoring_names, character())
  expect_identical(dim(mods$at_risk), c(300L, 0L))
  expect_identical(mods$censored_in, rep(NA_integer_, 300))
  expect_null(mods$sampling_weights)
})

test_that("wt_models() records one censoring model", {
  d <- wm_data
  cm <- wm_cens()[[1]]
  mods <- wt_models(wm_ps(), cm, .data = d)

  expect_length(mods$censoring, 1)
  expect_identical(mods$censoring_names, "1")
  expect_identical(unname(mods$at_risk[, 1]), rep(TRUE, 300))
  expect_identical(mods$censored_in, ifelse(d$c1 == 1, 1L, NA_integer_))
})

test_that("wt_models() derives nested risk sets from three indicators", {
  d <- wm_data
  mods <- wt_models(wm_ps(), wm_cens(), .data = d)

  expect_identical(mods$censoring_names, c("1", "2", "3"))
  expect_identical(colnames(mods$at_risk), c("1", "2", "3"))
  expect_identical(unname(mods$at_risk[, 1]), rep(TRUE, 300))
  expect_identical(unname(mods$at_risk[, 2]), d$c1 == 0)
  expect_identical(unname(mods$at_risk[, 3]), d$c1 == 0 & d$c2 %in% 0)

  expected <- rep(NA_integer_, 300)
  expected[d$c1 == 1] <- 1L
  expected[d$c2 %in% 1] <- 2L
  expected[d$c3 %in% 1] <- 3L
  expect_identical(mods$censored_in, expected)
})

test_that("the names of a list of censoring models label the intervals", {
  cms <- wm_cens()
  names(cms) <- c("baseline", "month 6", "month 12")
  mods <- wt_models(wm_ps(), cms, .data = wm_data)

  expect_identical(mods$censoring_names, c("baseline", "month 6", "month 12"))
  expect_identical(colnames(mods$at_risk), mods$censoring_names)
  expect_null(names(mods$censoring))

  partly <- wm_cens()
  names(partly) <- c("baseline", "", "end")
  expect_identical(
    wt_models(wm_ps(), partly, .data = wm_data)$censoring_names,
    c("baseline", "2", "end")
  )
})

test_that("factor and logical indicators give the weights of 0/1 ones", {
  d <- wm_data
  d$c1f <- factor(d$c1, levels = 0:1, labels = c("stayed", "left"))
  d$c1l <- d$c1 == 1
  ps <- glm(a ~ x + z, data = d, family = binomial())

  numeric_mods <- wt_models(
    ps,
    glm(c1 ~ x + a, data = d, family = binomial()),
    .data = d
  )
  factor_mods <- wt_models(
    ps,
    glm(c1f ~ x + a, data = d, family = binomial()),
    .data = d
  )
  logical_mods <- wt_models(
    ps,
    glm(c1l ~ x + a, data = d, family = binomial()),
    .data = d
  )

  expect_identical(factor_mods$censored_in, numeric_mods$censored_in)
  expect_identical(logical_mods$censored_in, numeric_mods$censored_in)
  expect_equal(wt_ate(factor_mods), wt_ate(numeric_mods))
  expect_equal(wt_ate(logical_mods), wt_ate(numeric_mods))
})

test_that("rows the treatment model dropped are outside every risk set", {
  d <- wm_data
  d$x[c(2, 7)] <- NA
  ps <- glm(a ~ x + z, data = d, family = binomial())
  cm <- glm(c1 ~ x + a, data = d, family = binomial())
  mods <- wt_models(ps, cm, .data = d)

  expect_false(any(mods$at_risk[c(2, 7), 1]))
  expect_identical(sum(mods$at_risk[, 1]), 298L)

  w <- wt_ate(mods)
  expect_length(w, 300)
  expect_true(all(is.na(w[c(2, 7)])))
  expect_identical(censoring_meta(w)$censored[c(2, 7)], c(NA, NA))
  expect_false(anyNA(vec_data(w)[-c(2, 7)]))
})

test_that("fits under na.exclude give the weights of fits under na.omit", {
  d <- wm_data
  d$x[c(2, 7)] <- NA
  ps_omit <- glm(a ~ x + z, data = d, family = binomial())
  cm_omit <- glm(c1 ~ x + a, data = d, family = binomial())
  ps_exclude <- glm(
    a ~ x + z,
    data = d,
    family = binomial(),
    na.action = na.exclude
  )
  cm_exclude <- glm(
    c1 ~ x + a,
    data = d,
    family = binomial(),
    na.action = na.exclude
  )

  excluded <- wt_models(ps_exclude, cm_exclude, .data = d)
  omitted <- wt_models(ps_omit, cm_omit, .data = d)
  expect_identical(excluded$at_risk, omitted$at_risk)

  w <- wt_ate(excluded)
  expect_equal(w, wt_ate(omitted))
  expect_equal(vec_data(w), vec_data(wt_ate(ps_exclude) * wt_cens(cm_exclude)))
  expect_true(all(is.na(w[c(2, 7)])))
  expect_equal(
    vec_data(wt_ate(wt_models(ps_exclude, cm_omit, .data = d))),
    vec_data(w)
  )
})

test_that("values of another length are returned unchanged when no row was omitted", {
  d <- wm_data
  mod <- glm(a ~ x + z, data = d, family = binomial())
  expect_null(attr(stats::model.frame(mod), "na.action"))

  # A vector that does not match the rows of the fit is not this function's to
  # reshape: a later check reports the mismatch.
  x <- seq_len(nrow(d) + 5L)
  expect_identical(wt_models_unpadded(mod, x), x)
  expect_identical(wt_models_unpadded(mod, x[1:3]), x[1:3])

  # The same values padded for the rows a fit omitted are unpadded.
  d$x[c(2, 7)] <- NA
  omitting <- glm(a ~ x + z, data = d, family = binomial())
  padded <- seq_len(nrow(d))
  expect_identical(
    wt_models_unpadded(omitting, padded),
    padded[-c(2, 7)]
  )
})

test_that("a fit's own record of its omitted rows is read when its data has changed", {
  skip_if_not_installed("MASS")
  skip_if_not_installed("mgcv")
  skip_if_not_installed("nnet")
  d <- wm_data
  d$x[c(2, 7)] <- NA
  fits <- list(
    glm = glm(
      a ~ x + z,
      data = d,
      family = binomial(),
      na.action = na.exclude,
      model = FALSE
    ),
    lm = lm(dose ~ x + z, data = d, na.action = na.exclude, model = FALSE),
    rlm = MASS::rlm(
      dose ~ x + z,
      data = d,
      na.action = na.exclude,
      model = FALSE
    ),
    gam = mgcv::gam(
      a ~ x + z,
      data = d,
      family = binomial(),
      na.action = na.exclude
    ),
    multinom = nnet::multinom(
      a3 ~ x + z,
      data = d,
      na.action = na.exclude,
      trace = FALSE
    )
  )
  padded <- lapply(fits, function(fit) {
    values <- stats::fitted(fit)
    as.vector(if (is.matrix(values)) values[, 2] else values)
  })

  # Dropping the omitted rows from the data, or filling in the values they were
  # missing, changes the frame `model.frame()` rebuilds for a fit that keeps
  # none, but not the rows the fit records it omitted.
  changes <- list(
    function(d) d[-c(2, 7), ],
    function(d) {
      d$x[c(2, 7)] <- 0
      d
    }
  )
  fit_data <- d
  for (change in changes) {
    d <- change(fit_data)
    expect_null(attr(stats::model.frame(fits$glm), "na.action"))
    for (name in names(fits)) {
      expect_identical(
        wt_models_unpadded(fits[[name]], padded[[name]]),
        padded[[name]][!is.na(padded[[name]])],
        info = name
      )
    }
  }
})

test_that("a treatment model under na.exclude ignores sampling weights on its dropped rows", {
  d <- wm_data
  d$x[c(2, 7)] <- NA
  d$s_gap <- d$s
  d$s_gap[c(2, 7)] <- c(NA, -1)
  excluded <- glm(
    a ~ x + z,
    data = d,
    family = binomial(),
    weights = s_gap,
    na.action = na.exclude
  )
  omitted <- glm(a ~ x + z, data = d, family = binomial(), weights = s_gap)
  cm <- glm(c1 ~ x + a, data = d, family = binomial(), weights = s_gap)

  from_excluded <- wt_models(excluded, cm, .data = d, .sampling_weights = s_gap)
  from_omitted <- wt_models(omitted, cm, .data = d, .sampling_weights = s_gap)

  expect_equal(wt_ate(from_excluded), wt_ate(from_omitted))
  expect_equal(
    wt_ate(from_excluded, stabilize = TRUE),
    wt_ate(from_omitted, stabilize = TRUE)
  )
  expect_true(all(is.na(wt_ate(from_excluded)[c(2, 7)])))
})

test_that("sampling weights are read from a column or a vector", {
  d <- wm_data
  ps <- wm_ps("s")
  cms <- wm_cens("s")

  from_column <- wt_models(ps, cms, .data = d, .sampling_weights = s)
  from_vector <- wt_models(ps, cms, .data = d, .sampling_weights = d$s)

  expect_identical(from_column$sampling_weights, as.double(d$s))
  expect_identical(from_vector$sampling_weights, as.double(d$s))
})

test_that("five sampling weights of zero are accepted", {
  d <- wm_data
  ps <- wm_ps("s0")
  cms <- wm_cens("s0")

  mods <- wt_models(ps, cms, .data = d, .sampling_weights = s0)
  expect_identical(mods$sampling_weights, as.double(d$s0))

  w <- wt_ate(mods)
  expect_identical(vec_data(w)[d$s0 == 0], rep(0, 5))
})

# ---- refusals ---------------------------------------------------------------

test_that("wt_models() refuses a missing or non-data-frame .data", {
  ps <- wm_ps()
  expect_propensity_error(wt_models(ps))
  expect_propensity_error(wt_models(ps, .data = as.matrix(wm_data[1:3])))

  expect_error(wt_models(ps), class = "propensity_wt_models_data_error")
  expect_error(wt_models(ps), class = "propensity_wt_models_error")
})

test_that("wt_models() refuses a treatment model of the wrong class", {
  d <- wm_data
  poisson_fit <- glm(c1 ~ x, data = d, family = poisson())

  expect_propensity_error(wt_models(poisson_fit, .data = d))
  expect_propensity_error(wt_models(d, .data = d))

  expect_error(
    wt_models(poisson_fit, .data = d),
    class = "propensity_wt_models_model_error"
  )
  expect_error(
    wt_models(poisson_fit, .data = d),
    class = "propensity_wt_models_error"
  )
})

test_that("wt_models() refuses a censoring model of the wrong class or family", {
  d <- wm_data
  ps <- wm_ps()
  linear <- lm(c1 ~ x, data = d)
  poisson_fit <- glm(c1 ~ x, data = d, family = poisson())
  cauchit <- glm(c1 ~ x, data = d, family = binomial(link = "cauchit"))

  expect_propensity_error(wt_models(ps, linear, .data = d))
  expect_propensity_error(wt_models(ps, list(poisson_fit), .data = d))
  expect_propensity_error(
    wt_models(ps, list(first = wm_cens()[[1]], second = cauchit), .data = d)
  )

  expect_error(
    wt_models(ps, linear, .data = d),
    class = "propensity_wt_models_model_error"
  )
  expect_error(
    wt_models(ps, cauchit, .data = d),
    class = "propensity_wt_models_error"
  )
})

test_that("wt_models() refuses two intervals under one label", {
  cms <- wm_cens()
  names(cms) <- c("a", "b", "a")
  expect_propensity_error(wt_models(wm_ps(), cms, .data = wm_data))
})

test_that("wt_models() refuses a treatment model fit to other rows", {
  d <- wm_data
  ps <- glm(a ~ x + z, data = d[1:250, ], family = binomial())

  expect_propensity_error(wt_models(ps, .data = d))
  expect_error(
    wt_models(ps, .data = d),
    class = "propensity_wt_models_rows_error"
  )
})

test_that("wt_models() refuses a censoring model fit to every unit", {
  d <- wm_data
  # The indicator is filled in for units censored earlier in the frame the
  # model is fit to, so the model reads every unit rather than its risk set.
  filled <- d
  filled$c2[is.na(filled$c2)] <- 0
  all_units <- glm(c2 ~ l2 + a, data = filled, family = binomial())
  cms <- wm_cens()
  cms[[2]] <- all_units

  expect_propensity_error(wt_models(wm_ps(), cms, .data = d))
  expect_error(
    wt_models(wm_ps(), cms, .data = d),
    class = "propensity_wt_models_rows_error"
  )
  expect_error(
    wt_models(wm_ps(), cms, .data = d),
    class = "propensity_wt_models_error"
  )
})

test_that("a refused row count names the rows a censoring model has too many or too few of", {
  d <- wm_data
  # A unit the treatment model dropped, still in a later model that does not
  # read the covariate it is missing.
  dropped <- d
  dropped$x[2] <- NA
  dropped$c3[2] <- NA
  ps <- glm(a ~ x + z, data = dropped, family = binomial())
  cms <- list(
    glm(c1 ~ x + a, data = dropped, family = binomial()),
    glm(c2 ~ l2 + a, data = dropped, family = binomial())
  )
  expect_propensity_error(wt_models(ps, cms, .data = dropped))

  # A covariate missing for a unit at risk, which the censoring model drops.
  missing_covariate <- d
  at_risk <- which(d$c1 == 0)[1:2]
  missing_covariate$l2[at_risk] <- NA
  cms <- wm_cens()
  cms[[2]] <- glm(c2 ~ l2 + a, data = missing_covariate, family = binomial())
  expect_propensity_error(wt_models(wm_ps(), cms, .data = missing_covariate))
  expect_error(
    wt_models(wm_ps(), cms, .data = missing_covariate),
    class = "propensity_wt_models_rows_error"
  )

  # A model fit to a frame of another size, whose rows `.data` cannot place.
  expect_propensity_error(wt_models(
    wm_ps(),
    glm(c1 ~ x + a, data = d[1:200, ], family = binomial()),
    .data = d
  ))
})

test_that("wt_models() refuses a .data whose indicators differ from the fits", {
  d <- wm_data
  ps <- glm(a ~ x + z, data = d, family = binomial())

  # The treatment of two units recoded after the fit, with every covariate
  # unchanged, so only the responses differ.
  recoded_treatment <- d
  recoded_treatment$a[c(10, 11)] <- 1 - recoded_treatment$a[c(10, 11)]
  expect_error(
    wt_models(ps, .data = recoded_treatment),
    class = "propensity_wt_models_rows_error"
  )

  cm <- glm(c1 ~ x, data = d, family = binomial())
  recoded_censoring <- d
  recoded_censoring$c1[c(10, 11)] <- 1 - recoded_censoring$c1[c(10, 11)]
  expect_error(
    wt_models(ps, cm, .data = recoded_censoring),
    class = "propensity_wt_models_rows_error"
  )
})

test_that("a censoring model with an aliased coefficient is accepted", {
  d <- wm_data
  d$x2 <- 2 * d$x
  ps <- glm(a ~ x + z, data = d, family = binomial())
  aliased <- glm(c2 ~ x + x2 + a, data = d, family = binomial())
  expect_true(anyNA(coef(aliased)))

  # A covariate constant over the risk set is aliased with the intercept.
  d$entry <- ifelse(d$c1 == 0, 1, d$z)
  constant <- glm(c2 ~ l2 + entry, data = d, family = binomial())
  expect_true(anyNA(coef(constant)))

  cm1 <- glm(c1 ~ x + a, data = d, family = binomial())
  mods <- wt_models(ps, list(cm1, aliased), .data = d)
  expect_no_error(wt_models(ps, list(cm1, constant), .data = d))

  p2 <- rep(0, nrow(d))
  p2[d$c1 == 0] <- fitted(aliased)
  factor <- ifelse(
    d$c1 == 1 | d$c2 %in% 1,
    0,
    1 / ((1 - fitted(cm1)) * (1 - p2))
  )
  expect_equal(vec_data(wt_ate(mods)), unname(vec_data(wt_ate(ps)) * factor))
})

test_that("a treatment model with an aliased coefficient is accepted without a warning", {
  d <- wm_data
  d$x2 <- 2 * d$x
  continuous <- lm(dose ~ x + x2, data = d)
  binary <- glm(a ~ x + x2 + z, data = d, family = binomial())
  expect_true(anyNA(coef(continuous)))
  expect_true(anyNA(coef(binary)))

  expect_no_warning(mods <- wt_models(continuous, wm_cens(), .data = d))
  expect_equal(
    vec_data(wt_ate(mods)),
    vec_data(wt_ate(continuous)) *
      wm_reference_factor(wm_cens(), list(d$c1, d$c2, d$c3))
  )
  expect_no_warning(wt_models(binary, .data = d))
})

test_that("an aliased fit is refused against a .data its fit cannot predict", {
  d <- wm_data
  d$x2 <- 2 * d$x
  withr::local_seed(12)
  changed <- d
  changed$x2 <- changed$x2 + stats::rnorm(nrow(changed))

  # The aliased column no longer equals twice `x`, so the rows of `.data` are
  # not the ones the fits were made to.
  continuous <- lm(dose ~ x + x2, data = d)
  expect_no_warning(
    expect_error(
      wt_models(continuous, .data = changed),
      class = "propensity_wt_models_rows_error"
    )
  )

  ps <- glm(a ~ z, data = changed, family = binomial())
  censoring <- glm(c1 ~ x + x2, data = d, family = binomial())
  expect_no_warning(
    expect_error(
      wt_models(ps, censoring, .data = changed),
      class = "propensity_wt_models_rows_error"
    )
  )
})

test_that("wt_models() refuses a treatment model fit to its rows in another order", {
  d <- wm_data
  withr::local_seed(11)
  shuffled <- d[sample(nrow(d)), ]

  binary <- glm(a ~ x + z, data = shuffled, family = binomial())
  expect_propensity_error(wt_models(binary, .data = d))
  expect_error(
    wt_models(binary, .data = d),
    class = "propensity_wt_models_rows_error"
  )

  continuous <- lm(dose ~ x, data = shuffled)
  expect_error(
    wt_models(continuous, wm_cens(), .data = d),
    class = "propensity_wt_models_rows_error"
  )

  skip_if_not_installed("nnet")
  categorical <- nnet::multinom(a3 ~ x, data = shuffled, trace = FALSE)
  expect_error(
    wt_models(categorical, .data = d),
    class = "propensity_wt_models_error"
  )
})

test_that("wt_models() refuses a binomial treatment model of counts", {
  d <- wm_data
  counts <- glm(cbind(a, 1 - a) ~ x, data = d, family = binomial())
  expect_propensity_error(wt_models(counts, .data = d))
  expect_error(
    wt_models(counts, .data = d),
    class = "propensity_wt_models_model_error"
  )
})

test_that("wt_models() refuses a censoring model fit to its risk set in another order", {
  d <- wm_data
  withr::local_seed(3)
  at_risk <- d[d$c1 == 0, ]
  shuffled <- at_risk[sample(nrow(at_risk)), ]
  cms <- wm_cens()
  cms[[2]] <- glm(c2 ~ l2 + a, data = shuffled, family = binomial())

  expect_propensity_error(wt_models(wm_ps(), cms, .data = d))
  expect_error(
    wt_models(wm_ps(), cms, .data = d),
    class = "propensity_wt_models_rows_error"
  )
})

test_that("a censoring model that reads a covariate outside .data is refused by name", {
  d <- wm_data
  # `xe` holds a value for every row of `.data`, while the later-interval model
  # is fit to its risk set alone, so its rows cannot be rebuilt from `.data`.
  xe <- d$x
  cms <- wm_cens()
  cms[[2]] <- glm(c2 ~ xe + l2, data = d, family = binomial())

  expect_no_warning(
    expect_error(
      wt_models(wm_ps(), cms, .data = d),
      class = "propensity_wt_models_rows_error"
    )
  )
  expect_propensity_error(wt_models(wm_ps(), cms, .data = d))
})

test_that("a vector constant in a censoring formula is not read as a covariate", {
  d <- wm_data
  # `knots` holds two values, a constant of the spline rather than a covariate,
  # and the first-interval model is fit to the rows in another order.
  knots <- c(-0.5, 0.5)
  cms <- wm_cens()
  cms[[1]] <- glm(
    c1 ~ splines::ns(x, knots = knots) + a,
    data = d[order(d$x), ],
    family = binomial()
  )

  err <- expect_error(
    wt_models(wm_ps(), cms, .data = d),
    class = "propensity_wt_models_rows_error"
  )
  expect_no_match(conditionMessage(err), "knots", fixed = TRUE)
  expect_match(conditionMessage(err), "in another", fixed = TRUE)
  expect_propensity_error(wt_models(wm_ps(), cms, .data = d))

  # Fit to the rows in order, the same formula is accepted.
  cms[[1]] <- glm(
    c1 ~ splines::ns(x, knots = knots) + a,
    data = d,
    family = binomial()
  )
  expect_s3_class(wt_models(wm_ps(), cms, .data = d), "wt_models")
})

test_that("the treatment model is refused by name or by its rows as the censoring models are", {
  d <- wm_data
  # A vector constant in a treatment model fit to the rows in another order.
  breaks <- c(-Inf, -1, 0, 1, Inf)
  ps <- glm(
    a ~ cut(x, breaks = breaks) + z,
    data = d[order(d$z), ],
    family = binomial()
  )
  err <- expect_error(
    wt_models(ps, wm_cens(), .data = d),
    class = "propensity_wt_models_rows_error"
  )
  expect_no_match(conditionMessage(err), "breaks", fixed = TRUE)
  expect_propensity_error(wt_models(ps, wm_cens(), .data = d))

  # A covariate read from outside `.data`, which the rows of a fit in another
  # order cannot be rebuilt from.
  xe <- d$x
  ps <- glm(a ~ xe + z, data = d[order(d$z), ], family = binomial())
  expect_no_warning(
    err <- expect_error(
      wt_models(ps, wm_cens(), .data = d),
      class = "propensity_wt_models_rows_error"
    )
  )
  expect_match(conditionMessage(err), "xe", fixed = TRUE)
  expect_propensity_error(wt_models(ps, wm_cens(), .data = d))
})

test_that("wt_models() refuses indicators that are not monotone", {
  d <- wm_data
  # Two units censored in the first interval that are uncensored in the second.
  returned <- which(d$c1 == 1)[1:2]
  d$c2[returned] <- 0
  cm2 <- glm(c2 ~ l2 + a, data = d[d$c1 == 0, ], family = binomial())
  cms <- wm_cens()
  cms[[2]] <- cm2

  expect_propensity_error(wt_models(wm_ps(), cms, .data = d))
  expect_error(
    wt_models(wm_ps(), cms, .data = d),
    class = "propensity_wt_models_risk_set_error"
  )
  expect_error(
    wt_models(wm_ps(), cms, .data = d),
    class = "propensity_wt_models_error"
  )
})

test_that("indicators that carry a censoring forward are accepted", {
  d <- wm_data
  carried <- d
  carried$c2[carried$c1 == 1] <- 1
  carried$c3[carried$c1 == 1 | carried$c2 == 1] <- 1
  cms <- list(
    glm(c1 ~ x + a, data = carried, family = binomial()),
    glm(c2 ~ l2 + a, data = carried, family = binomial(), subset = c1 == 0),
    glm(
      c3 ~ l3 + z,
      data = carried,
      family = binomial(),
      subset = c1 == 0 & c2 == 0
    )
  )
  ps <- glm(a ~ x + z, data = carried, family = binomial())

  mods <- wt_models(ps, cms, .data = carried)
  reference <- wt_models(wm_ps(), wm_cens(), .data = d)

  expect_identical(mods$censored_in, reference$censored_in)
  expect_identical(mods$at_risk, reference$at_risk)
  expect_equal(vec_data(wt_ate(mods)), vec_data(wt_ate(reference)))
})

test_that("wt_models() refuses an indicator missing for a unit at risk", {
  d <- wm_data
  d$c2[which(d$c1 == 0)[1]] <- NA
  cms <- wm_cens()
  cms[[2]] <- glm(c2 ~ l2 + a, data = d, family = binomial())

  expect_propensity_error(wt_models(wm_ps(), cms, .data = d))
  expect_error(
    wt_models(wm_ps(), cms, .data = d),
    class = "propensity_wt_models_risk_set_error"
  )
})

test_that("wt_models() refuses an indicator that is not a column or not 0/1", {
  d <- wm_data
  computed <- glm(I(c1 == 1) ~ x, data = d, family = binomial())
  expect_propensity_error(wt_models(wm_ps(), computed, .data = d))

  # A binomial fit reads every level after the first as a success, so a
  # three-level factor fits, but which level is censoring is not clear.
  d$c1_three <- factor(
    ifelse(d$c1 == 1, ifelse(d$x > 0, "moved", "withdrew"), "stayed"),
    levels = c("stayed", "moved", "withdrew")
  )
  three <- glm(c1_three ~ x, data = d, family = binomial())
  expect_propensity_error(wt_models(wm_ps(), three, .data = d))

  expect_error(
    wt_models(wm_ps(), computed, .data = d),
    class = "propensity_wt_models_indicator_error"
  )
  expect_error(
    wt_models(wm_ps(), three, .data = d),
    class = "propensity_wt_models_error"
  )
})

test_that("wt_models() refuses models not fit with the sampling weights", {
  d <- wm_data
  d$other <- rev(d$s)

  unweighted <- wm_ps()
  expect_propensity_error(
    wt_models(unweighted, .data = d, .sampling_weights = s)
  )

  cms <- wm_cens("s")
  cms[[3]] <- glm(
    c3 ~ l3 + z,
    data = d,
    family = binomial(),
    weights = other
  )
  expect_propensity_error(
    wt_models(wm_ps("s"), cms, .data = d, .sampling_weights = s)
  )

  expect_error(
    wt_models(unweighted, .data = d, .sampling_weights = s),
    class = "propensity_sampling_weights_model_error"
  )
  expect_error(
    wt_models(wm_ps("s"), cms, .data = d, .sampling_weights = s),
    class = "propensity_wt_models_error"
  )

  # Case weights a constant multiple of the sampling weights are accepted.
  d$s2 <- 2 * d$s
  expect_no_error(
    wt_models(
      glm(a ~ x + z, data = d, family = binomial(), weights = s2),
      wm_cens("s"),
      .data = d,
      .sampling_weights = s
    )
  )
})

test_that("models fit with case weights are recorded without sampling weights", {
  d <- wm_data
  ps <- wm_ps("s")
  cms <- wm_cens()
  cms[[2]] <- wm_glm(c2 ~ l2 + a, "s")
  mods <- wt_models(ps, cms, .data = d)
  expect_s3_class(mods, "wt_models")
  expect_null(mods$sampling_weights)

  # The weight functions read each model's fitted values as they are, and
  # multiply in no sampling weights.
  reference <- wm_reference_factor(cms, list(d$c1, d$c2, d$c3))
  fns <- list(
    ate = wt_ate,
    att = wt_att,
    atu = wt_atu,
    atm = wt_atm,
    ato = wt_ato,
    entropy = wt_entropy
  )
  for (name in names(fns)) {
    fn <- fns[[name]]
    w <- fn(mods)
    expect_equal(vec_data(w), vec_data(fn(ps)) * reference, info = name)
    expect_identical(estimand(w), paste0(name, ", uncensored"), info = name)
    expect_false(is_sampling_weighted(w), info = name)
  }
})

test_that("an unweighted fit is accepted when the sampling weights are constant", {
  d <- wm_data
  mods <- wt_models(
    wm_ps(),
    wm_cens(),
    .data = d,
    .sampling_weights = rep(2, nrow(d))
  )
  expect_identical(mods$sampling_weights, rep(2, nrow(d)))
  expect_equal(
    vec_data(wt_ate(mods)),
    2 * vec_data(wt_ate(wt_models(wm_ps(), wm_cens(), .data = d)))
  )
})

test_that("a robust treatment model must read the sampling weights as case weights", {
  skip_if_not_installed("MASS")
  d <- wm_data
  inverse_variance <- MASS::rlm(dose ~ x, data = d, weights = s)
  expect_propensity_error(
    wt_models(inverse_variance, .data = d, .sampling_weights = s)
  )
  expect_error(
    wt_models(inverse_variance, .data = d, .sampling_weights = s),
    class = "propensity_wt_models_error"
  )
})

test_that("sampling weights of zero over a later risk set are reported as such", {
  d <- wm_data
  reference <- wt_models(wm_ps(), wm_cens(), .data = d)
  d$s_late <- d$s
  d$s_late[reference$at_risk[, 3]] <- 0
  ps <- glm(a ~ x + z, data = d, family = binomial(), weights = s_late)
  cms <- list(
    glm(c1 ~ x + a, data = d, family = binomial(), weights = s_late),
    glm(c2 ~ l2 + a, data = d, family = binomial(), weights = s_late),
    glm(c3 ~ l3 + z, data = d, family = binomial())
  )
  expect_propensity_error(
    wt_models(ps, cms, .data = d, .sampling_weights = s_late)
  )
  expect_error(
    wt_models(ps, cms, .data = d, .sampling_weights = s_late),
    class = "propensity_sampling_weights_error"
  )
})

test_that("sampling weights are checked over the treatment model's rows only", {
  d <- wm_data
  d$x[c(2, 7)] <- NA
  d$c2[c(2, 7)] <- NA
  d$c3[c(2, 7)] <- NA
  d$s_gap <- d$s
  d$s_gap[c(2, 7)] <- c(NA, -1)
  ps <- glm(a ~ x + z, data = d, family = binomial(), weights = s_gap)
  cms <- list(
    glm(c1 ~ x + a, data = d, family = binomial(), weights = s_gap),
    glm(c2 ~ l2 + a, data = d, family = binomial(), weights = s_gap),
    glm(c3 ~ l3 + z, data = d, family = binomial(), weights = s_gap)
  )
  mods <- wt_models(ps, cms, .data = d, .sampling_weights = s_gap)
  w <- wt_ate(mods)

  rows <- -c(2, 7)
  reference <- wm_reference_factor(cms, list(d$c1, d$c2, d$c3), d = d)
  treatment <- wt_ate(ps, .sampling_weights = d$s[rows])
  expect_equal(vec_data(w)[rows], (vec_data(treatment) * reference[rows]))
  expect_true(all(is.na(w[c(2, 7)])))
  expect_true(is_sampling_weighted(w))
})

test_that("wt_models() refuses invalid sampling weights", {
  d <- wm_data
  ps <- wm_ps()
  negative <- d$s
  negative[3] <- -1
  missing_value <- d$s
  missing_value[5] <- NA
  infinite <- d$s
  infinite[8] <- Inf

  expect_propensity_error(wt_models(
    ps,
    .data = d,
    .sampling_weights = negative
  ))
  expect_propensity_error(
    wt_models(ps, .data = d, .sampling_weights = missing_value)
  )
  expect_propensity_error(wt_models(
    ps,
    .data = d,
    .sampling_weights = infinite
  ))
  expect_propensity_error(wt_models(ps, .data = d, .sampling_weights = 1:3))
  expect_propensity_error(
    wt_models(ps, .data = d, .sampling_weights = rep(0, 300))
  )
  expect_propensity_error(
    wt_models(ps, .data = d, .sampling_weights = as.character(d$s))
  )
  expect_propensity_error(wt_models(ps, .data = d, .sampling_weights = nope))
  # An expression that evaluates to `NULL` is a mistake rather than a request
  # for no sampling weights, which is written `NULL` itself.
  expect_propensity_error(
    wt_models(ps, .data = d, .sampling_weights = d$typo)
  )

  several <- d$s
  several[c(3, 9, 12, 20, 31, 44, 50)] <- -1
  expect_propensity_error(wt_models(ps, .data = d, .sampling_weights = several))

  expect_error(
    wt_models(ps, .data = d, .sampling_weights = negative),
    class = "propensity_sampling_weights_error"
  )
  expect_error(
    wt_models(ps, .data = d, .sampling_weights = negative),
    class = "propensity_wt_models_error"
  )
})

# ---- weights ----------------------------------------------------------------

test_that("with one interval, wt_ate() is wt_ate(ps) * wt_cens(cm)", {
  ps <- wm_ps()
  cm <- wm_cens()[[1]]
  mods <- wt_models(ps, cm, .data = wm_data)

  w <- wt_ate(mods)
  expected <- wt_ate(ps) * wt_cens(cm)

  expect_equal(w, expected)
  expect_identical(estimand(w), "ate, uncensored")
  expect_equal(censoring_meta(w), censoring_meta(expected))
  expect_identical(censoring_meta(w)$intervals, 1L)
})

test_that("with no censoring, the weights are the treatment weights", {
  ps <- wm_ps()
  mods <- wt_models(ps, .data = wm_data)

  expect_identical(wt_ate(mods), wt_ate(ps))
  expect_identical(estimand(wt_ate(mods)), "ate")
  expect_null(censoring_meta(wt_ate(mods)))
  expect_identical(
    wt_ate(mods, stabilize = TRUE),
    wt_ate(ps, stabilize = TRUE)
  )
})

test_that("with three intervals, the weights match a cumulative product by unit", {
  d <- wm_data
  ps <- wm_ps()
  cms <- wm_cens()
  mods <- wt_models(ps, cms, .data = d)

  reference <- wm_reference_factor(cms, list(d$c1, d$c2, d$c3))
  w <- wt_ate(mods)

  expect_equal(vec_data(w), vec_data(wt_ate(ps)) * reference)
  expect_identical(estimand(w), "ate, uncensored")
  expect_true(all(vec_data(w)[!is.na(mods$censored_in)] == 0))

  meta <- censoring_meta(w)
  expect_identical(meta$intervals, 3L)
  expect_false(meta$stabilized)
  expect_identical(meta$censored, !is.na(mods$censored_in))
  expect_equal(meta$factor, reference)
})

test_that("the treatment weight's records are kept", {
  ps <- wm_ps()
  mods <- wt_models(ps, wm_cens(), .data = wm_data)

  stabilized <- wt_ate(mods, stabilize = TRUE)
  expect_true(is_stabilized(stabilized))
  expect_false(censoring_meta(stabilized)$stabilized)
  expect_identical(exposure_type(stabilized), "binary")
  expect_false(is_sampling_weighted(stabilized))

  numerator <- glm(a ~ z, data = wm_data, family = binomial())
  with_model <- wt_ate(mods, stabilize = numerator)
  expect_true(is_stabilized(with_model))
  expect_equal(
    numerator_model(with_model),
    numerator_model(wt_ate(ps, stabilize = numerator))
  )
})

test_that("with sampling weights, unstabilized weights are s times the unweighted product", {
  d <- wm_data
  ps <- wm_ps("s")
  cms <- wm_cens("s")
  mods <- wt_models(ps, cms, .data = d, .sampling_weights = s)

  reference <- wm_reference_factor(cms, list(d$c1, d$c2, d$c3))
  w <- wt_ate(mods)

  expect_equal(vec_data(w), d$s * vec_data(wt_ate(ps)) * reference)
  expect_true(is_sampling_weighted(w))
  expect_identical(estimand(w), "ate, uncensored")
  # The record holds the censoring factor without the sampling weights.
  expect_equal(censoring_meta(w)$factor, reference)
})

test_that("with sampling weights, stabilized weights use the weighted stabilizer", {
  d <- wm_data
  ps <- wm_ps("s")
  cms <- wm_cens("s")
  mods <- wt_models(ps, cms, .data = d, .sampling_weights = s)

  reference <- wm_reference_factor(cms, list(d$c1, d$c2, d$c3))
  w <- wt_ate(mods, stabilize = TRUE)
  treatment <- wt_ate(ps, .sampling_weights = d$s, stabilize = TRUE)

  expect_equal(vec_data(w), vec_data(treatment) * reference)
  expect_true(is_stabilized(w))
  expect_true(is_sampling_weighted(w))
})

test_that("every weight function a binary treatment supports reads the record", {
  d <- wm_data
  ps <- wm_ps()
  cms <- wm_cens()
  mods <- wt_models(ps, cms, .data = d)
  reference <- wm_reference_factor(cms, list(d$c1, d$c2, d$c3))

  fns <- list(
    ate = wt_ate,
    att = wt_att,
    atu = wt_atu,
    atm = wt_atm,
    ato = wt_ato,
    entropy = wt_entropy
  )
  for (name in names(fns)) {
    fn <- fns[[name]]
    w <- fn(mods)
    expect_equal(vec_data(w), vec_data(fn(ps)) * reference, info = name)
    expect_identical(estimand(w), paste0(name, ", uncensored"), info = name)
    expect_identical(censoring_meta(w)$intervals, 3L, info = name)
  }
})

test_that("a categorical treatment is weighted by every function it supports", {
  skip_if_not_installed("nnet")
  d <- wm_data
  ps <- nnet::multinom(a3 ~ x, data = d, trace = FALSE)
  cms <- wm_cens()
  mods <- wt_models(ps, cms, .data = d)
  expect_identical(mods$treatment_type, "categorical")
  reference <- wm_reference_factor(cms, list(d$c1, d$c2, d$c3))

  calls <- list(
    ate = function(m) wt_ate(m),
    att = function(m) wt_att(m, .focal_level = "q"),
    atu = function(m) wt_atu(m, .focal_level = "q"),
    atm = function(m) wt_atm(m),
    ato = function(m) wt_ato(m),
    entropy = function(m) wt_entropy(m)
  )
  for (name in names(calls)) {
    fn <- calls[[name]]
    w <- fn(mods)
    expected <- fn(ps)
    expect_equal(vec_data(w), vec_data(expected) * reference, info = name)
    expect_identical(
      estimand(w),
      paste0(estimand(expected), ", uncensored"),
      info = name
    )
    expect_identical(exposure_type(w), "categorical", info = name)
  }

  stabilized <- wt_ate(mods, stabilize = TRUE)
  expect_equal(
    vec_data(stabilized),
    vec_data(wt_ate(ps, stabilize = TRUE)) * reference
  )
  expect_true(is_stabilized(stabilized))
})

test_that("a continuous treatment is weighted by wt_ate() alone", {
  d <- wm_data
  ps <- lm(dose ~ x, data = d)
  cms <- wm_cens()
  mods <- wt_models(ps, cms, .data = d)
  expect_identical(mods$treatment_type, "continuous")
  reference <- wm_reference_factor(cms, list(d$c1, d$c2, d$c3))

  w <- wt_ate(mods)
  expect_equal(vec_data(w), vec_data(wt_ate(ps)) * reference)
  expect_identical(estimand(w), "ate, uncensored")
  expect_identical(exposure_type(w), "continuous")
  expect_true(is_stabilized(w))

  expect_propensity_error(wt_att(mods))
  expect_error(wt_ato(mods), class = "propensity_wt_models_estimand_error")
})

test_that("a continuous treatment with sampling weights uses the weighted density", {
  d <- wm_data
  ps <- lm(dose ~ x, data = d, weights = s)
  cms <- wm_cens("s")
  mods <- wt_models(ps, cms, .data = d, .sampling_weights = s)
  reference <- wm_reference_factor(cms, list(d$c1, d$c2, d$c3))

  w <- wt_ate(mods)
  treatment <- wt_ate(ps, .sampling_weights = d$s)
  expect_equal(vec_data(w), vec_data(treatment) * reference)
  expect_true(is_sampling_weighted(w))
})

test_that("arguments are passed to the treatment weight function", {
  d <- wm_data
  ps <- wm_ps()
  cm <- wm_cens()[[1]]
  mods <- wt_models(ps, cm, .data = d)

  expect_equal(
    wt_att(mods, .focal_level = 0),
    wt_att(ps, .focal_level = 0) * wt_cens(cm)
  )
})

test_that("the deprecated level arguments are attributed to the caller", {
  d <- wm_data
  mods <- wt_models(wm_ps(), wm_cens(), .data = d)

  messages <- deprecation_warnings_from_user(
    quote(wt_att(mods, .treated = 1)),
    data = list(mods = mods)
  )
  expect_length(messages, 1)
  expect_false(deprecation_misattributed(messages))

  expect_equal(
    withCallingHandlers(
      wt_atu(mods, .untreated = 0),
      lifecycle_warning_deprecated = function(cnd) {
        invokeRestart("muffleWarning")
      }
    ),
    wt_atu(mods, .reference_level = 0)
  )
})

test_that("the weight methods refuse .exposure and .sampling_weights", {
  d <- wm_data
  mods <- wt_models(wm_ps(), wm_cens(), .data = d)

  expect_propensity_error(wt_ate(mods, .exposure = d$a))
  expect_propensity_error(wt_att(mods, .sampling_weights = d$s))
  expect_error(
    wt_ate(mods, .sampling_weights = d$s),
    class = "propensity_wt_models_args_error"
  )
})

test_that("mixed models are read through their fitted probabilities", {
  skip_if_not_installed("lme4")
  skip_on_cran()
  withr::local_seed(41)
  n <- 400
  g <- factor(sample(seq_len(20), n, replace = TRUE))
  u <- stats::rnorm(20, sd = 0.8)[g]
  x <- stats::rnorm(n)
  a <- stats::rbinom(n, 1, stats::plogis(0.2 + 0.6 * x + u))
  c1 <- stats::rbinom(n, 1, stats::plogis(-1.5 + 0.4 * x + u))
  l2 <- x + stats::rnorm(n)
  c2 <- stats::rbinom(n, 1, stats::plogis(-1.5 + 0.4 * l2))
  c2[c1 == 1] <- NA
  d <- data.frame(g, x, a, c1, l2, c2)

  ps <- lme4::glmer(a ~ x + (1 | g), data = d, family = binomial())
  cm1 <- lme4::glmer(c1 ~ x + (1 | g), data = d, family = binomial())
  cm2 <- glm(c2 ~ l2, data = d, family = binomial())
  mods <- wt_models(ps, list(cm1, cm2), .data = d)
  expect_identical(mods$treatment_type, "binary")

  e <- stats::fitted(ps)
  p1 <- stats::fitted(cm1)
  p2 <- stats::predict(cm2, newdata = d, type = "response")
  treatment <- ifelse(a == 1, 1 / e, 1 / (1 - e))
  factor <- ifelse(c1 == 1, 0, ifelse(c2 %in% 1, 0, 1 / ((1 - p1) * (1 - p2))))

  w <- wt_ate(mods)
  expect_equal(vec_data(w), unname(treatment * factor))
  expect_identical(estimand(w), "ate, uncensored")

  att <- wt_att(mods)
  expect_equal(
    vec_data(att),
    unname(ifelse(a == 1, 1, e / (1 - e)) * factor)
  )

  # Naming the other level as focal reads the complement of the fitted
  # probabilities.
  att_untreated <- wt_att(mods, .focal_level = 0)
  expect_equal(
    vec_data(att_untreated),
    unname(ifelse(a == 0, 1, (1 - e) / e) * factor)
  )
})

test_that("mixed models under na.exclude give the weights of fits under na.omit", {
  skip_if_not_installed("lme4")
  skip_on_cran()
  withr::local_seed(41)
  n <- 400
  g <- factor(sample(seq_len(20), n, replace = TRUE))
  u <- stats::rnorm(20, sd = 0.8)[g]
  x <- stats::rnorm(n)
  a <- stats::rbinom(n, 1, stats::plogis(0.2 + 0.6 * x + u))
  c1 <- stats::rbinom(n, 1, stats::plogis(-1.5 + 0.4 * x + u))
  d <- data.frame(g, x, a, c1)
  d$x[c(3, 9)] <- NA

  ps_exclude <- lme4::glmer(
    a ~ x + (1 | g),
    data = d,
    family = binomial(),
    na.action = na.exclude
  )
  cm_exclude <- lme4::glmer(
    c1 ~ x + (1 | g),
    data = d,
    family = binomial(),
    na.action = na.exclude
  )
  ps_omit <- lme4::glmer(a ~ x + (1 | g), data = d, family = binomial())
  cm_omit <- lme4::glmer(c1 ~ x + (1 | g), data = d, family = binomial())

  excluded <- wt_models(ps_exclude, cm_exclude, .data = d)
  omitted <- wt_models(ps_omit, cm_omit, .data = d)
  w <- wt_ate(excluded)

  expect_equal(w, wt_ate(omitted))
  expect_true(all(is.na(w[c(3, 9)])))
  expect_false(anyNA(vec_data(w)[-c(3, 9)]))
})

# ---- printing ---------------------------------------------------------------

test_that("wt_models() prints its models, risk sets, and counts", {
  d <- wm_data
  # A unit the treatment model drops is at risk in no interval, so its later
  # indicators are missing too, which keeps the later models off it.
  d$x[2] <- NA
  d$c2[2] <- NA
  d$c3[2] <- NA
  ps <- glm(a ~ x + z, data = d, family = binomial(), weights = s)
  cms <- list(
    baseline = glm(c1 ~ x + a, data = d, family = binomial(), weights = s),
    `month 6` = glm(c2 ~ l2 + a, data = d, family = binomial(), weights = s),
    `month 12` = glm(c3 ~ l3 + z, data = d, family = binomial(), weights = s)
  )
  mods <- wt_models(ps, cms, .data = d, .sampling_weights = s)
  expect_snapshot(print(mods))

  expect_snapshot(print(wt_models(wm_ps(), .data = wm_data)))
  expect_snapshot(
    print(wt_models(
      lm(dose ~ x, data = wm_data),
      wm_cens()[[1]],
      .data = wm_data
    ))
  )
})
