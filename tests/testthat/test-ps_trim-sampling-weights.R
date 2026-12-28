# Sampling weights in `ps_trim()` and `ps_refit()`.
#
# Every population quantity a trimming rule estimates is read in the population
# the sampling weights describe: the mean of 1 / (e (1 - e)) behind Crump's
# rule, the quantiles of the scores, the prevalence behind the preference
# score, the mean behind Yang's rule, and for a dose the conditional spread and
# the quantile of the conditional density. Units of sampling weight zero stand
# for no one and take no part in any of them. The trim records the sampling
# weights it read, and the weight functions and `ps_refit()` refuse to mix a
# trim read in one population with weights read in another.

# ---- data -------------------------------------------------------------------

trim_sw_data <- local({
  withr::local_seed(20261227)
  n <- 400
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  z <- rbinom(n, 1, plogis(-0.2 + 1.4 * x1 - 0.6 * x2))
  pr <- cbind(1, exp(0.9 * x1 + 0.3 * x2), exp(-0.8 * x1 + 0.6 * x2))
  pr <- pr / rowSums(pr)
  zm <- factor(apply(pr, 1, function(p) sample(c("a", "b", "c"), 1, prob = p)))
  a <- 1 + 0.6 * x1 - 0.4 * x2 + stats::rt(n, df = 3)
  s <- exp(0.7 * x1 + rnorm(n, sd = 0.5))
  s <- s / mean(s) * 2
  data.frame(x1, x2, z, zm, a, s)
})

trim_sw_glm <- function(data = trim_sw_data, weights = data$s) {
  data$w_fit <- weights
  stats::glm(
    z ~ x1 + x2,
    data = data,
    weights = w_fit,
    family = stats::quasibinomial()
  )
}

trim_sw_multinom <- function(data = trim_sw_data, weights = data$s) {
  data$w_fit <- weights
  nnet::multinom(zm ~ x1 + x2, data = data, weights = w_fit, trace = FALSE)
}

trim_sw_lm <- function(data = trim_sw_data, weights = data$s, ...) {
  data$w_fit <- weights
  stats::lm(a ~ x1 + x2, data = data, weights = w_fit, ...)
}

# The parts of a trimming record that say nothing about the sampling weights,
# so that a trim read with sampling weights of one can be held against the
# same trim read without them.
without_sampling_record <- function(meta) {
  meta$sampling_weighted <- NULL
  meta$sampling_weights <- NULL
  meta
}

# The weighted type 7 quantile, written out. Each sorted value sits at the
# middle of its own share of the weight, measured from the middle of the first
# value's share to the middle of the last one's, and the quantile is read off
# the line through those positions.
hand_weighted_quantile <- function(x, p, w) {
  keep <- !is.na(x) & w > 0
  x <- x[keep]
  w <- w[keep]
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  centers <- cumsum(w) - w / 2
  positions <- (centers - centers[1]) / (centers[length(x)] - centers[1])
  stats::approx(positions, x, xout = p)$y
}

# Crump's rule with each unit's 1 / (e (1 - e)) counting for its sampling
# weight, written out on the units of positive weight.
hand_crump_cutoff <- function(ps, w) {
  keep <- w > 0
  v <- 1 / (ps[keep] * (1 - ps[keep]))
  w <- w[keep]
  if (2 * sum(w * v) / sum(w) - max(v) >= 0) {
    return(0)
  }
  g <- function(x) {
    below <- v <= x
    x - 2 * sum(w[below] * v[below]) / sum(w[below])
  }
  lambda <- stats::uniroot(g, lower = min(v), upper = max(v))$root
  0.5 - sqrt(0.25 - 1 / lambda)
}

# Yang's rule with each row's sum of inverse scores counting for its sampling
# weight.
hand_optimal_lambda <- function(ps_matrix, w) {
  keep <- w > 0
  v <- rowSums(1 / ps_matrix)[keep]
  w <- w[keep]
  g <- function(x) {
    below <- v <= x
    x -
      2 * (sum(w[below] * v[below]) / sum(w[below])) / (sum(w[below]) / sum(w))
  }
  stats::uniroot(g, lower = min(v), upper = max(v))$root
}

# ---- the weighted quantile --------------------------------------------------

test_that("the weighted quantile reduces to the type 7 quantile under equal weights", {
  withr::local_seed(11)
  x <- c(rnorm(37), NA)
  probs <- c(0, 0.01, 0.05, 0.25, 0.5, 0.77, 0.95, 1)
  expected <- unname(stats::quantile(x, probs, type = 7, na.rm = TRUE))

  for (p in seq_along(probs)) {
    expect_identical(
      sampling_weighted_quantile(x, probs[[p]]),
      expected[[p]]
    )
    for (constant in c(1, 0.3, 7.25)) {
      expect_identical(
        sampling_weighted_quantile(
          x,
          probs[[p]],
          rep(constant, length(x))
        ),
        expected[[p]]
      )
    }
  }
})

test_that("the weighted quantile reads the middle of each value's share of the weight", {
  # Four values with weights 1, 3, 1, 1: the cumulative middles are 0.5, 2.5,
  # 4.5, and 5.5, so the positions are 0, 0.4, 0.8, and 1.
  x <- c(4, 1, 3, 2)
  w <- c(1, 1, 1, 3)
  expect_equal(sampling_weighted_quantile(x, 0.2, w), 1.5)
  expect_equal(sampling_weighted_quantile(x, 0.4, w), 2)
  expect_equal(sampling_weighted_quantile(x, 0.5, w), 2.25)
  expect_equal(sampling_weighted_quantile(x, 0.9, w), 3.5)
  expect_identical(sampling_weighted_quantile(x, 0, w), 1)
  expect_identical(sampling_weighted_quantile(x, 1, w), 4)

  # A heavy value sits at the middle of its own share, so a median read
  # against one dominant unit is that unit.
  expect_equal(sampling_weighted_quantile(c(1, 2, 3), 0.5, c(1, 100, 1)), 2)

  withr::local_seed(12)
  y <- rexp(50)
  s <- runif(50, 0.2, 3)
  for (p in c(0.01, 0.1, 0.5, 0.9, 0.99)) {
    expect_equal(
      sampling_weighted_quantile(y, p, s),
      hand_weighted_quantile(y, p, s),
      tolerance = 1e-12
    )
  }
})

test_that("the weighted quantile reads positions that tie in floating point without a warning", {
  # Beside a weight of 1e17, a weight of one is below the spacing of the
  # doubles, so the middles of the light values after the heavy one coincide.
  x <- c(5, 1, 9, 3, 7, 2, 8, 4, 6, 10)
  probs <- c(0, 0.01, 0.5, 0.99, 1)

  # The heavy value is the smallest, so every value after it ties at 1, or it
  # lies in the middle, so the values after it tie near 1.
  for (heavy in c(2, 1)) {
    w <- rep(1, 10)
    w[[heavy]] <- 1e17
    expect_no_warning(q <- sampling_weighted_quantile(x, probs, w))
    expect_identical(q[[1]], min(x))
    expect_identical(q[[length(probs)]], max(x))
    expect_false(is.unsorted(q))
  }

  # A heavy value in the middle holds nearly all of the weight, so the median
  # is that value.
  expect_identical(q[[3]], x[[1]])
})

test_that("values of sampling weight zero and missing values drop out of the weighted quantile", {
  withr::local_seed(13)
  x <- rnorm(40)
  w <- runif(40, 0.5, 2)
  w[c(3, 9, 27)] <- 0
  x_na <- x
  x_na[c(5, 30)] <- NA

  for (p in c(0.05, 0.5, 0.95)) {
    expect_identical(
      sampling_weighted_quantile(x, p, w),
      sampling_weighted_quantile(x[w > 0], p, w[w > 0])
    )
    present <- !is.na(x_na)
    expect_identical(
      sampling_weighted_quantile(x_na, p, w),
      sampling_weighted_quantile(x_na[present], p, w[present])
    )
  }

  # Zeros that leave every other weight equal leave the type 7 quantile of the
  # rest.
  equal <- ifelse(w > 0, 2, 0)
  expect_identical(
    sampling_weighted_quantile(x, 0.3, equal),
    unname(stats::quantile(x[w > 0], 0.3, type = 7))
  )
})

# ---- each rule's weighted quantity ------------------------------------------

test_that("an adaptive trim reads Crump's rule with sampling weights", {
  ps <- fitted(trim_sw_glm())
  s <- trim_sw_data$s

  trimmed <- ps_trim(ps, method = "adaptive", .sampling_weights = s)
  meta <- ps_trim_meta(trimmed)
  expect_equal(meta$cutoff, hand_crump_cutoff(ps, s), tolerance = 1e-6)
  expect_identical(
    meta$keep_idx,
    which(pmin(ps, 1 - ps) > meta$cutoff)
  )
  expect_true(meta$sampling_weighted)
  expect_identical(meta$sampling_weights, s)

  # The rule reads a weighted population, so its cutoff moves.
  unweighted <- ps_trim(ps, method = "adaptive")
  expect_false(isTRUE(all.equal(meta$cutoff, ps_trim_meta(unweighted)$cutoff)))
  expect_null(ps_trim_meta(unweighted)$sampling_weighted)

  # Integer weights count each unit that many times, so the rule is the one
  # the replicated sample gives.
  m <- rep(1:3, length.out = length(ps))
  replicated <- ps_trim(rep(ps, m), method = "adaptive")
  weighted <- ps_trim(ps, method = "adaptive", .sampling_weights = m)
  expect_equal(
    ps_trim_meta(weighted)$cutoff,
    ps_trim_meta(replicated)$cutoff,
    tolerance = 1e-6
  )
  expect_identical(
    rep(is_unit_trimmed(weighted), m),
    is_unit_trimmed(replicated)
  )
})

test_that("a percentile trim reads the weighted quantiles of the scores", {
  ps <- fitted(trim_sw_glm())
  s <- trim_sw_data$s

  trimmed <- ps_trim(ps, method = "pctl", .sampling_weights = s)
  meta <- ps_trim_meta(trimmed)
  expect_equal(meta$q_lower, hand_weighted_quantile(ps, 0.05, s))
  expect_equal(meta$q_upper, hand_weighted_quantile(ps, 0.95, s))
  expect_identical(
    meta$keep_idx,
    which(ps >= meta$q_lower & ps <= meta$q_upper)
  )
})

test_that("a preference score trim centers on the weighted prevalence", {
  ps <- fitted(trim_sw_glm())
  z <- trim_sw_data$z
  s <- trim_sw_data$s

  trimmed <- ps_trim(ps, method = "pref", .exposure = z, .sampling_weights = s)
  meta <- ps_trim_meta(trimmed)
  expect_equal(meta$P, sum(s * z) / sum(s))
  pref <- plogis(qlogis(ps) - qlogis(meta$P))
  expect_identical(meta$keep_idx, which(pref >= 0.3 & pref <= 0.7))

  # Integer weights count each unit that many times.
  m <- rep(1:3, length.out = length(ps))
  expect_equal(
    ps_trim_meta(
      ps_trim(ps, method = "pref", .exposure = z, .sampling_weights = m)
    )$P,
    ps_trim_meta(ps_trim(rep(ps, m), method = "pref", .exposure = rep(z, m)))$P
  )
})

test_that("a common range trim leaves out units of sampling weight zero", {
  ps <- fitted(trim_sw_glm())
  z <- trim_sw_data$z
  s <- trim_sw_data$s

  # The lowest focal score and the highest reference score, given weight zero,
  # stand for no one in the population, so the range is read without them.
  low_focal <- which(z == 1)[which.min(ps[z == 1])]
  high_reference <- which(z == 0)[which.max(ps[z == 0])]
  s[c(low_focal, high_reference)] <- 0

  trimmed <- ps_trim(ps, method = "cr", .exposure = z, .sampling_weights = s)
  meta <- ps_trim_meta(trimmed)
  expect_identical(meta$cr_lower, min(ps[z == 1 & s > 0]))
  expect_identical(meta$cr_upper, max(ps[z == 0 & s > 0]))
  expect_true(all(c(low_focal, high_reference) %in% meta$trimmed_idx))

  # Positive weights move no bound.
  expect_identical(
    trim_parameters(ps_trim_meta(
      ps_trim(ps, method = "cr", .exposure = z, .sampling_weights = s + 1)
    ))[c("cr_lower", "cr_upper")],
    trim_parameters(ps_trim_meta(ps_trim(ps, method = "cr", .exposure = z)))[
      c("cr_lower", "cr_upper")
    ]
  )
})

test_that("a common range trim refuses a group whose units all have sampling weight zero", {
  ps <- fitted(trim_sw_glm())
  z <- trim_sw_data$z
  s <- trim_sw_data$s
  s[z == 1] <- 0

  expect_propensity_error(
    ps_trim(ps, method = "cr", .exposure = z, .sampling_weights = s)
  )
  expect_error(
    ps_trim(ps, method = "cr", .exposure = z, .sampling_weights = s),
    class = "propensity_sampling_weights_error"
  )
})

test_that("a preference score trim refuses a group whose units all have sampling weight zero", {
  ps <- fitted(trim_sw_glm())
  z <- trim_sw_data$z

  # A group that stands for no one leaves a prevalence of 0 or 1, at which
  # every preference score is 0 or 1 and every unit would be trimmed.
  for (level in 0:1) {
    s <- trim_sw_data$s
    s[z == level] <- 0
    expect_error(
      ps_trim(ps, method = "pref", .exposure = z, .sampling_weights = s),
      class = "propensity_sampling_weights_error"
    )
    expect_identical(
      condition_call_name(
        ps_trim(ps, method = "pref", .exposure = z, .sampling_weights = s)
      ),
      "ps_trim"
    )
  }

  s <- trim_sw_data$s
  s[z == 1] <- 0
  expect_propensity_error(
    ps_trim(ps, method = "pref", .exposure = z, .sampling_weights = s)
  )

  # One unit of positive weight in each group is enough.
  s[which(z == 1)[[1]]] <- 1
  expect_s3_class(
    ps_trim(ps, method = "pref", .exposure = z, .sampling_weights = s),
    "ps_trim"
  )
})

test_that("an optimal trim reads Yang's rule with sampling weights", {
  skip_if_not_installed("nnet")
  fit <- trim_sw_multinom()
  ps <- fitted(fit)
  s <- trim_sw_data$s
  zm <- trim_sw_data$zm

  trimmed <- ps_trim(
    ps,
    method = "optimal",
    .exposure = zm,
    .sampling_weights = s
  )
  meta <- ps_trim_meta(trimmed)
  expect_equal(meta$lambda, hand_optimal_lambda(ps, s), tolerance = 1e-6)
  expect_identical(meta$keep_idx, which(rowSums(1 / ps) <= meta$lambda))
  expect_true(meta$sampling_weighted)

  # Integer weights count each row that many times.
  m <- rep(1:3, length.out = nrow(ps))
  replicated <- ps_trim(
    ps[rep(seq_len(nrow(ps)), m), ],
    method = "optimal",
    .exposure = zm[rep(seq_len(nrow(ps)), m)]
  )
  weighted <- ps_trim(
    ps,
    method = "optimal",
    .exposure = zm,
    .sampling_weights = m
  )
  expect_equal(
    ps_trim_meta(weighted)$lambda,
    ps_trim_meta(replicated)$lambda,
    tolerance = 1e-6
  )

  # The model reads the same rule.
  expect_identical(
    ps_trim_meta(ps_trim(fit, method = "optimal", .sampling_weights = s)),
    meta
  )
})

test_that("a rule that reads no sampling weights records none", {
  skip_if_not_installed("nnet")
  fit <- trim_sw_glm()
  ps <- fitted(fit)
  s <- trim_sw_data$s
  z <- trim_sw_data$z

  # A fixed bound reads only the scores, so the trim is the one made without
  # the sampling weights, record and all.
  trimmed <- ps_trim(ps, .sampling_weights = s)
  expect_identical(trimmed, ps_trim(ps))
  expect_null(ps_trim_meta(trimmed)$sampling_weighted)
  expect_null(ps_trim_meta(trimmed)$sampling_weights)
  expect_identical(
    ps_trim(fit, .sampling_weights = s),
    ps_trim(fit)
  )

  # So it combines with the trim made without them, with nothing to report.
  combined <- expect_no_warning(vec_c(trimmed, ps_trim(ps)))
  expect_s3_class(combined, "ps_trim")

  # Neither a truncation nor a calibration of it carries a record either.
  expect_identical(
    ps_trunc(trimmed, method = "ps"),
    ps_trunc(ps_trim(ps), method = "ps")
  )
  expect_identical(
    ps_calibrate(trimmed, z, smooth = FALSE),
    ps_calibrate(ps_trim(ps), z, smooth = FALSE)
  )

  # The same holds for a matrix of scores.
  fit_m <- trim_sw_multinom()
  expect_identical(
    ps_trim(fit_m, method = "ps", .sampling_weights = s),
    ps_trim(fit_m, method = "ps")
  )

  # And for a bound on the standardized residual read at a supplied spread.
  fit_a <- trim_sw_lm()
  expect_identical(
    ps_trim(
      fit_a,
      method = "resid",
      upper = 2.5,
      .sigma = 1.2,
      .sampling_weights = s
    ),
    ps_trim(fit_a, method = "resid", upper = 2.5, .sigma = 1.2)
  )
})

# ---- a dose -----------------------------------------------------------------

test_that("a density trim of a dose reads the weighted spread and quantile", {
  fit <- trim_sw_lm()
  s <- trim_sw_data$s
  a <- trim_sw_data$a
  r <- a - fitted(fit)

  trimmed <- ps_trim(
    fit,
    method = "density",
    lower = 0.05,
    .sampling_weights = s
  )
  meta <- ps_trim_meta(trimmed)
  sigma <- sqrt(sum(s * r^2) / sum(s))
  expect_equal(meta$sigma, sigma, tolerance = 1e-12)
  f <- stats::dnorm(r / sigma) / sigma
  expect_equal(
    meta$threshold,
    hand_weighted_quantile(f, 0.05, s),
    tolerance = 1e-12
  )
  expect_identical(meta$keep_idx, unname(which(f >= meta$threshold)))
  expect_true(meta$sampling_weighted)

  # The spread is the one the weights read the untrimmed model at, so weights
  # rebuilt at the recorded spread are those weights.
  expect_equal(
    as.numeric(wt_ate(
      as.numeric(fitted(fit)),
      a,
      .sigma = meta$sigma,
      .sampling_weights = s
    )),
    as.numeric(wt_ate(fit, .sampling_weights = s)),
    tolerance = 1e-12
  )
})

test_that("a residual trim of a dose reads the weighted spread of its family", {
  fit <- trim_sw_lm()
  s <- trim_sw_data$s
  a <- trim_sw_data$a
  r <- a - fitted(fit)

  trimmed <- ps_trim(fit, method = "resid", upper = 2.5, .sampling_weights = s)
  meta <- ps_trim_meta(trimmed)
  sigma <- sqrt(sum(s * r^2) / sum(s))
  expect_equal(meta$sigma, sigma, tolerance = 1e-12)
  expect_equal(meta$threshold, stats::dnorm(2.5) / sigma, tolerance = 1e-12)
  expect_identical(meta$keep_idx, unname(which(abs(r / sigma) <= 2.5)))

  # A family fit by maximum likelihood reads its own scale with the sampling
  # weights: the root of the weighted score for the t, and the weighted mean
  # absolute residual for the Laplace. Both are the scales the weight functions
  # read the untrimmed model at.
  t_meta <- ps_trim_meta(ps_trim(
    fit,
    method = "resid",
    upper = 3,
    .density = dens_t(4, sigma_method = "mle"),
    .sampling_weights = s
  ))
  t_root <- stats::uniroot(
    function(sd) sum(s * 5 * r^2 / (4 * sd^2 + r^2)) / sum(s) - 1,
    interval = c(0.01, 20),
    tol = 1e-14
  )$root
  expect_equal(t_meta$sigma, t_root, tolerance = 1e-8)
  expect_equal(
    t_meta$sigma,
    density_scale_estimate(
      r,
      as_density_spec(dens_t(4, sigma_method = "mle")),
      weights = s
    ),
    tolerance = 1e-12
  )
  expect_equal(
    ps_trim_meta(ps_trim(
      fit,
      method = "resid",
      upper = 3,
      .density = "laplace",
      .sampling_weights = s
    ))$sigma,
    sum(s * abs(r)) / sum(s),
    tolerance = 1e-12
  )

  # Integer weights count each unit that many times in the spread. The model
  # here is fit without case weights, which the trim accepts with any sampling
  # weights.
  m <- rep(1:3, length.out = length(a))
  plain <- trim_sw_lm(weights = rep(1, length(a)))
  r_plain <- a - fitted(plain)
  expect_equal(
    ps_trim_meta(ps_trim(
      plain,
      method = "resid",
      upper = 3,
      .sampling_weights = m
    ))$sigma,
    sqrt(mean(rep(r_plain, m)^2)),
    tolerance = 1e-12
  )
})

test_that("a dose trim refuses a kernel density with sampling weights", {
  fit <- trim_sw_lm()
  expect_propensity_error(
    ps_trim(
      fit,
      method = "density",
      .density = "kernel",
      .sampling_weights = trim_sw_data$s
    )
  )
  expect_error(
    ps_trim(
      fit,
      method = "density",
      .density = "kernel",
      .sampling_weights = trim_sw_data$s
    ),
    class = "propensity_sampling_weights_density_error"
  )
})

# ---- invariance -------------------------------------------------------------

test_that("sampling weights all equal give the trim made without them", {
  skip_if_not_installed("nnet")
  ps <- fitted(trim_sw_glm(weights = rep(1, nrow(trim_sw_data))))
  z <- trim_sw_data$z
  ones <- rep(1, length(ps))

  score_calls <- list(
    list(method = "ps"),
    list(method = "adaptive"),
    list(method = "pctl"),
    list(method = "pref", .exposure = z),
    list(method = "cr", .exposure = z)
  )
  for (args in score_calls) {
    without <- rlang::exec(ps_trim, ps, !!!args)
    for (constant in c(1, 3.5)) {
      with_s <- rlang::exec(
        ps_trim,
        ps,
        !!!args,
        .sampling_weights = constant * ones
      )
      expect_identical(vec_data(with_s), vec_data(without), info = args$method)
      expect_identical(
        without_sampling_record(ps_trim_meta(with_s)),
        ps_trim_meta(without),
        info = args$method
      )
    }
  }

  ps_matrix <- fitted(trim_sw_multinom(weights = ones))
  zm <- trim_sw_data$zm
  without <- ps_trim(ps_matrix, method = "optimal", .exposure = zm)
  for (constant in c(1, 3.5)) {
    with_s <- ps_trim(
      ps_matrix,
      method = "optimal",
      .exposure = zm,
      .sampling_weights = constant * ones
    )
    expect_identical(unclass(with_s)[,], unclass(without)[,])
    expect_identical(
      without_sampling_record(ps_trim_meta(with_s)),
      ps_trim_meta(without)
    )
  }

  fit <- trim_sw_lm(weights = ones)
  for (method_args in list(
    list(method = "density"),
    list(method = "resid", upper = 2.5)
  )) {
    without <- rlang::exec(ps_trim, fit, !!!method_args)
    for (constant in c(1, 3.5)) {
      with_s <- rlang::exec(
        ps_trim,
        fit,
        !!!method_args,
        .sampling_weights = constant * ones
      )
      expect_identical(vec_data(with_s), vec_data(without))
      # The spread is the weighted root mean square, which equal weights move
      # by rounding alone.
      params <- trim_parameters(ps_trim_meta(with_s))
      expect_true(params$sampling_weighted)
      params$sampling_weighted <- FALSE
      expect_equal(
        params,
        trim_parameters(ps_trim_meta(without)),
        tolerance = 1e-12
      )
      expect_identical(
        ps_trim_meta(with_s)$keep_idx,
        ps_trim_meta(without)$keep_idx
      )
    }
  }
})

# ---- models -----------------------------------------------------------------

test_that("a trimmed model may be fit without case weights or with proportional ones", {
  s <- trim_sw_data$s
  for (fit in list(
    trim_sw_glm(),
    trim_sw_glm(weights = 3 * s),
    trim_sw_glm(weights = rep(1, length(s)))
  )) {
    trimmed <- ps_trim(fit, method = "adaptive", .sampling_weights = s)
    expect_equal(
      ps_trim_meta(trimmed)$cutoff,
      hand_crump_cutoff(fitted(fit), s),
      tolerance = 1e-6
    )
  }

  expect_propensity_error(
    ps_trim(
      trim_sw_glm(weights = s^2),
      method = "adaptive",
      .sampling_weights = s
    )
  )
  expect_error(
    ps_trim(trim_sw_glm(weights = s^2), method = "pctl", .sampling_weights = s),
    class = "propensity_sampling_weights_model_error"
  )
  expect_error(
    ps_trim(
      trim_sw_lm(weights = s^2),
      method = "density",
      .sampling_weights = s
    ),
    class = "propensity_sampling_weights_model_error"
  )
})

test_that("a robust dose fit with inverse-variance weights is refused", {
  skip_if_not_installed("MASS")
  dat <- trim_sw_data
  dat$w_fit <- dat$s
  fit <- MASS::rlm(a ~ x1 + x2, data = dat, weights = w_fit)
  expect_error(
    ps_trim(fit, method = "density", .sampling_weights = dat$s),
    class = "propensity_sampling_weights_model_error"
  )

  case_fit <- MASS::rlm(
    a ~ x1 + x2,
    data = dat,
    weights = w_fit,
    wt.method = "case"
  )
  expect_s3_class(
    ps_trim(case_fit, method = "density", .sampling_weights = dat$s),
    "ps_trim"
  )
})

test_that("invalid sampling weights are refused by the trim", {
  ps <- fitted(trim_sw_glm())
  s <- trim_sw_data$s

  bad <- list(
    short = s[-1],
    negative = replace(s, 4, -1),
    missing = replace(s, 4, NA),
    text = as.character(s),
    zero = rep(0, length(s))
  )
  for (name in names(bad)) {
    expect_error(
      ps_trim(ps, method = "pctl", .sampling_weights = bad[[name]]),
      class = "propensity_sampling_weights_error",
      info = name
    )
  }
  expect_propensity_error(ps_trim(
    ps,
    method = "pctl",
    .sampling_weights = s[-1]
  ))

  # Weight held only by units whose scores are missing leaves the trim no
  # population to read.
  ps_na <- ps
  ps_na[1:10] <- NA
  only_missing <- replace(rep(0, length(s)), 1:10, 1)
  expect_propensity_error(
    ps_trim(ps_na, method = "adaptive", .sampling_weights = only_missing)
  )
  expect_error(
    ps_trim(ps_na, method = "adaptive", .sampling_weights = only_missing),
    class = "propensity_sampling_weights_error"
  )
  expect_identical(
    condition_call_name(
      ps_trim(ps_na, method = "adaptive", .sampling_weights = only_missing)
    ),
    "ps_trim"
  )
})

# ---- the weight functions ---------------------------------------------------

test_that("weights from a trim read with sampling weights must be built with them", {
  fit <- trim_sw_glm()
  s <- trim_sw_data$s
  z <- trim_sw_data$z
  refit <- ps_refit(
    ps_trim(fit, method = "adaptive", .sampling_weights = s),
    fit,
    .sampling_weights = s
  )

  expect_propensity_error(wt_ate(refit, .exposure = z))
  expect_error(
    wt_ate(refit, .exposure = z),
    class = "propensity_sampling_weights_trim_error"
  )
  expect_error(
    wt_att(refit, .exposure = z),
    class = "propensity_sampling_weights_error"
  )
  expect_identical(condition_call_name(wt_ato(refit, .exposure = z)), "wt_ato")

  # Other sampling weights describe another population.
  expect_propensity_error(
    wt_ate(refit, .exposure = z, .sampling_weights = rev(s))
  )
  expect_error(
    wt_ate(refit, .exposure = z, .sampling_weights = rev(s)),
    class = "propensity_sampling_weights_trim_error"
  )

  # A constant multiple describes the same population.
  expect_equal(
    as.numeric(wt_ate(refit, .exposure = z, .sampling_weights = 2 * s)),
    2 * as.numeric(wt_ate(refit, .exposure = z, .sampling_weights = s)),
    tolerance = 1e-12
  )
  expect_true(is_sampling_weighted(
    wt_ate(refit, .exposure = z, .sampling_weights = s)
  ))
})

test_that("weights with sampling weights need a trim read with them", {
  fit <- trim_sw_glm()
  s <- trim_sw_data$s
  z <- trim_sw_data$z
  refit <- ps_refit(ps_trim(fit, method = "pctl"), fit)

  expect_propensity_error(wt_ate(refit, .exposure = z, .sampling_weights = s))
  expect_error(
    wt_ate(refit, .exposure = z, .sampling_weights = s),
    class = "propensity_sampling_weights_trim_error"
  )
  expect_error(
    wt_cens(refit, .exposure = z, .sampling_weights = s),
    class = "propensity_sampling_weights_trim_error"
  )

  # A fixed bound reads nothing the sampling weights change, so it takes them
  # either way.
  fixed <- ps_refit(ps_trim(fit), fit)
  expect_s3_class(wt_ate(fixed, .exposure = z, .sampling_weights = s), "psw")
  fixed_s <- ps_refit(ps_trim(fit, .sampling_weights = s), fit)
  expect_s3_class(wt_ate(fixed_s, .exposure = z), "psw")
  expect_s3_class(
    wt_ate(fixed_s, .exposure = z, .sampling_weights = rev(s)),
    "psw"
  )
})

test_that("a dose trim holds the weights to the sampling weights it was read with", {
  fit <- trim_sw_lm()
  s <- trim_sw_data$s
  trimmed <- ps_trim(fit, method = "density", .sampling_weights = s)

  # The refusal comes before the reminder to refit, which would describe
  # weights that are never built.
  expect_error(
    wt_ate(trimmed, .exposure = trim_sw_data$a),
    class = "propensity_sampling_weights_trim_error"
  )
  expect_propensity_error(
    wt_ate(
      ps_trim(fit, method = "density"),
      .exposure = trim_sw_data$a,
      .sampling_weights = s
    )
  )
})

test_that("a categorical trim read with sampling weights holds the weights to them", {
  skip_if_not_installed("nnet")
  fit <- trim_sw_multinom()
  s <- trim_sw_data$s
  zm <- trim_sw_data$zm
  refit <- ps_refit(
    ps_trim(fit, method = "optimal", .sampling_weights = s),
    fit,
    .sampling_weights = s
  )

  expect_error(
    wt_ate(refit, .exposure = zm),
    class = "propensity_sampling_weights_trim_error"
  )
  expect_s3_class(wt_ate(refit, .exposure = zm, .sampling_weights = s), "psw")
})

# ---- ps_refit() ---------------------------------------------------------------

test_that("a binary refit with sampling weights refits on the kept rows", {
  fit <- trim_sw_glm()
  dat <- trim_sw_data
  s <- dat$s
  trimmed <- ps_trim(fit, method = "adaptive", .sampling_weights = s)
  kept <- ps_trim_meta(trimmed)$keep_idx

  refit <- ps_refit(trimmed, fit, .sampling_weights = s)
  expect_true(is_refit(refit))
  expect_identical(ps_trim_meta(refit)$sampling_weights, s)

  by_hand <- trim_sw_glm(data = dat[kept, ], weights = s[kept])
  expect_equal(
    as.numeric(refit)[kept],
    unname(fitted(by_hand)),
    tolerance = 1e-10
  )

  # The weights built from the refit at the kept units are the weights built
  # from the model fit to the kept rows.
  expect_equal(
    as.numeric(wt_ate(refit, .exposure = dat$z, .sampling_weights = s))[kept],
    as.numeric(wt_ate(by_hand, .sampling_weights = s[kept])),
    tolerance = 1e-10
  )
  expect_true(all(is.na(as.numeric(refit)[-kept])))
})

test_that("a categorical refit with sampling weights refits on the kept rows", {
  skip_if_not_installed("nnet")
  fit <- trim_sw_multinom()
  dat <- trim_sw_data
  s <- dat$s
  trimmed <- ps_trim(fit, method = "optimal", .sampling_weights = s)
  kept <- ps_trim_meta(trimmed)$keep_idx

  refit <- ps_refit(trimmed, fit, .sampling_weights = s)
  by_hand <- trim_sw_multinom(data = dat[kept, ], weights = s[kept])
  expect_equal(
    unclass(refit)[kept, ],
    unname(fitted(by_hand)),
    tolerance = 1e-5,
    ignore_attr = TRUE
  )
})

test_that("a dose refit with sampling weights re-estimates the weighted spread", {
  dat <- trim_sw_data
  s <- dat$s
  fit <- trim_sw_lm()
  trimmed <- ps_trim(
    fit,
    method = "density",
    lower = 0.05,
    .sampling_weights = s
  )
  kept <- ps_trim_meta(trimmed)$keep_idx

  refit <- ps_refit(trimmed, fit, .sampling_weights = s)
  by_hand <- trim_sw_lm(data = dat[kept, ], weights = s[kept])
  r <- residuals(by_hand)
  expect_equal(
    ps_trim_meta(refit)$sigma,
    sqrt(sum(s[kept] * r^2) / sum(s[kept])),
    tolerance = 1e-12
  )

  # The weights built from the refit at the kept units are the weights built
  # from the model fit to the kept rows, stabilized by the same marginal
  # density.
  expect_equal(
    as.numeric(wt_ate(refit, .exposure = dat$a, .sampling_weights = s))[kept],
    as.numeric(wt_ate(by_hand, .sampling_weights = s[kept])),
    tolerance = 1e-10
  )

  # A model fit without case weights is refit without them, and its spread is
  # still read in the population.
  plain <- trim_sw_lm(weights = rep(1, nrow(dat)))
  plain_refit <- ps_refit(
    ps_trim(plain, method = "density", lower = 0.05, .sampling_weights = s),
    plain,
    .sampling_weights = s
  )
  kept <- ps_trim_meta(plain_refit)$keep_idx
  r <- residuals(lm(a ~ x1 + x2, data = dat[kept, ]))
  expect_equal(
    ps_trim_meta(plain_refit)$sigma,
    sqrt(sum(s[kept] * r^2) / sum(s[kept])),
    tolerance = 1e-12
  )
})

test_that("a dose refit reads the sampling weights of the rows it analyzed", {
  dat <- trim_sw_data
  s <- dat$s
  dat$w_fit <- s
  fit <- lm(a ~ x1 + x2, data = dat, weights = w_fit)
  trimmed <- ps_trim(
    fit,
    method = "density",
    lower = 0.05,
    .sampling_weights = s
  )
  kept <- ps_trim_meta(trimmed)$keep_idx

  # A `subset` passed to the refit leaves some kept rows out of it, and the
  # spread is read over the rows the refit analyzed, with their own weights.
  refit <- ps_refit(
    trimmed,
    fit,
    .data = dat,
    subset = x2 < 1,
    .sampling_weights = s
  )
  analyzed <- kept[dat$x2[kept] < 1]
  by_hand <- lm(a ~ x1 + x2, data = dat[analyzed, ], weights = w_fit)
  r <- residuals(by_hand)
  expect_equal(
    ps_trim_meta(refit)$sigma,
    sqrt(sum(s[analyzed] * r^2) / sum(s[analyzed])),
    tolerance = 1e-12
  )
})

test_that("a refit holds its sampling weights to the trim's", {
  fit <- trim_sw_glm()
  s <- trim_sw_data$s

  weighted <- ps_trim(fit, method = "adaptive", .sampling_weights = s)
  expect_propensity_error(ps_refit(weighted, fit))
  expect_error(
    ps_refit(weighted, fit),
    class = "propensity_sampling_weights_trim_error"
  )
  expect_error(
    ps_refit(weighted, fit, .sampling_weights = rev(s)),
    class = "propensity_sampling_weights_trim_error"
  )
  expect_s3_class(ps_refit(weighted, fit, .sampling_weights = 4 * s), "ps_trim")

  unweighted <- ps_trim(fit, method = "adaptive")
  expect_error(
    ps_refit(unweighted, fit, .sampling_weights = s),
    class = "propensity_sampling_weights_trim_error"
  )

  # The model is held to the sampling weights as the trim holds it.
  other <- trim_sw_glm(weights = s^2)
  expect_error(
    ps_refit(
      ps_trim(fitted(other), method = "adaptive", .sampling_weights = s),
      other,
      .sampling_weights = s
    ),
    class = "propensity_sampling_weights_model_error"
  )
  expect_error(
    ps_refit(weighted, fit, .sampling_weights = s[-1]),
    class = "propensity_sampling_weights_error"
  )

  # A dose trim read with sampling weights is refit with them.
  dose <- trim_sw_lm()
  dose_trim <- ps_trim(dose, method = "density", .sampling_weights = s)
  expect_propensity_error(ps_refit(dose_trim, dose))
})

# ---- the record under subsetting and combining ------------------------------

test_that("subsetting a sampling-weighted trim re-indexes its sampling weights", {
  fit <- trim_sw_glm()
  s <- trim_sw_data$s
  trimmed <- ps_refit(
    ps_trim(fit, method = "adaptive", .sampling_weights = s),
    fit,
    .sampling_weights = s
  )

  i <- c(5, 1, 1, 30, 200)
  sub <- trimmed[i]
  expect_identical(ps_trim_meta(sub)$sampling_weights, s[i])
  expect_true(ps_trim_meta(sub)$sampling_weighted)
  expect_identical(
    ps_trim_meta(sort(trimmed))$sampling_weights,
    s[order(as.numeric(trimmed), na.last = NA)]
  )
  expect_identical(
    ps_trim_meta(na.omit(trimmed))$sampling_weights,
    s[!is.na(as.numeric(trimmed))]
  )

  # A subset is weighted against its own rows.
  z <- trim_sw_data$z
  expect_s3_class(
    wt_ate(sub, .exposure = z[i], .sampling_weights = s[i]),
    "psw"
  )
  expect_error(
    wt_ate(sub, .exposure = z[i], .sampling_weights = s[rev(i)]),
    class = "propensity_sampling_weights_trim_error"
  )

  # A route that cannot say where the units went drops the vector with the
  # positions and keeps the flag.
  sliced <- vctrs::vec_slice(trimmed, 1:20)
  expect_null(ps_trim_meta(sliced)$sampling_weights)
  expect_true(ps_trim_meta(sliced)$sampling_weighted)
  expect_s3_class(
    wt_ate(sliced, .exposure = z[1:20], .sampling_weights = rev(s[1:20])),
    "psw"
  )
  expect_error(
    wt_ate(sliced, .exposure = z[1:20]),
    class = "propensity_sampling_weights_trim_error"
  )
})

test_that("combining trims holds their sampling weights to one description", {
  ps <- fitted(trim_sw_glm())
  # Equal sampling weights set the cutoffs the unweighted trim sets, so the two
  # trims differ only in whether they were read with sampling weights.
  s <- rep(2, length(ps))
  weighted <- ps_trim(ps, method = "adaptive", .sampling_weights = s)
  unweighted <- ps_trim(ps, method = "adaptive")
  expect_identical(
    without_sampling_record(ps_trim_meta(weighted)),
    ps_trim_meta(unweighted)
  )

  combined <- c(weighted[1:5], weighted[6:10])
  expect_s3_class(combined, "ps_trim")
  expect_true(ps_trim_meta(combined)$sampling_weighted)
  expect_null(ps_trim_meta(combined)$sampling_weights)

  expect_warning(
    mixed <- c(weighted[1:5], unweighted[6:10]),
    class = "propensity_coercion_warning"
  )
  expect_false(inherits(mixed, "ps_trim"))
})

test_that("the weights carry the trim's sampling weights in their record", {
  s <- trim_sw_data$s
  z <- trim_sw_data$z
  trimmed <- ps_refit(
    ps_trim(trim_sw_glm(), method = "pctl", .sampling_weights = s),
    trim_sw_glm(),
    .sampling_weights = s
  )
  wts <- wt_ate(trimmed, .exposure = z, .sampling_weights = s)
  expect_identical(ps_trim_meta(wts)$sampling_weights, s)
  expect_identical(ps_trim_meta(wts[3:7])$sampling_weights, s[3:7])
})

# ---- truncating a trim ------------------------------------------------------

test_that("ps_trunc() refuses sampling weights on every route", {
  skip_if_not_installed("nnet")
  fit <- trim_sw_glm()
  s <- trim_sw_data$s
  z <- trim_sw_data$z
  zm <- trim_sw_data$zm
  e <- unname(fitted(fit))
  fit_m <- trim_sw_multinom()
  pm <- fitted(fit_m)

  routes <- list(
    default = function(...) ps_trunc(e, ...),
    matrix = function(...) ps_trunc(pm, .exposure = zm, ...),
    binary_frame = function(...) {
      ps_trunc(data.frame(.pred_0 = 1 - e, .pred_1 = e), ...)
    },
    categorical_frame = function(...) {
      ps_trunc(as.data.frame(pm), .exposure = zm, ...)
    },
    glm = function(...) ps_trunc(fit, ...),
    lm = function(...) ps_trunc(trim_sw_lm(), ...),
    multinom = function(...) ps_trunc(fit_m, ...),
    truncated = function(...) ps_trunc(ps_trunc(e), ...)
  )

  for (route in names(routes)) {
    truncate <- routes[[route]]
    cnd <- rlang::catch_cnd(truncate(.sampling_weights = s), classes = "error")
    expect_s3_class(cnd, "propensity_sampling_weights_unsupported_error")
    expect_s3_class(cnd, "propensity_sampling_weights_error")
    expect_identical(
      condition_call_name(truncate(.sampling_weights = s)),
      "ps_trunc"
    )

    # Any other argument the methods do not take is still refused.
    expect_error(truncate(foo = 1), class = "rlib_error_dots_nonempty")

    # A wrapper forwarding an optional argument it was not given passes NULL,
    # which asks for no sampling weights and is accepted. Scores already
    # truncated are returned with the warning that says so, and a dose model
    # is refused for what it is, with or without the argument.
    if (identical(route, "lm")) {
      expect_error(
        truncate(.sampling_weights = NULL),
        class = "propensity_model_family_error"
      )
      next
    }
    quietly <- function(expr) {
      withCallingHandlers(
        expr,
        propensity_already_modified_warning = function(cnd) {
          invokeRestart("muffleWarning")
        }
      )
    }
    expect_identical(
      quietly(truncate(.sampling_weights = NULL)),
      quietly(truncate())
    )
  }

  expect_propensity_error(ps_trunc(e, .sampling_weights = s))
})

test_that("truncating a trim read with sampling weights keeps their record", {
  fit <- trim_sw_glm()
  s <- trim_sw_data$s
  z <- trim_sw_data$z
  truncated <- ps_trunc(
    ps_trim(fit, method = "adaptive", .sampling_weights = s),
    method = "ps"
  )

  meta <- ps_trunc_meta(truncated)
  expect_identical(meta$trim_method, "adaptive")
  expect_true(meta$trim_sampling_weighted)
  expect_identical(meta$trim_sampling_weights, s)

  # The truncation replaces the trim, but the trim's cutoffs still describe
  # the population, so the weights are held to the sampling weights as they
  # are for the trim itself.
  expect_propensity_error(wt_ate(truncated, .exposure = z))
  expect_error(
    wt_ate(truncated, .exposure = z),
    class = "propensity_sampling_weights_trim_error"
  )
  expect_identical(
    condition_call_name(wt_att(truncated, .exposure = z)),
    "wt_att"
  )
  expect_error(
    wt_ate(truncated, .exposure = z, .sampling_weights = rev(s)),
    class = "propensity_sampling_weights_trim_error"
  )
  expect_equal(
    as.numeric(wt_ate(truncated, .exposure = z, .sampling_weights = s)),
    as.numeric(wt_ate(
      ps_trunc(
        as.numeric(ps_trim(fit, method = "adaptive", .sampling_weights = s)),
        method = "ps"
      ),
      .exposure = z,
      .sampling_weights = s
    ))
  )
  expect_s3_class(
    wt_ate(truncated, .exposure = z, .sampling_weights = 2 * s),
    "psw"
  )

  # The vector follows the units, and a route that cannot say where they went
  # keeps the flag alone.
  i <- c(9, 2, 2, 40)
  expect_identical(ps_trunc_meta(truncated[i])$trim_sampling_weights, s[i])
  expect_true(ps_trunc_meta(truncated[i])$trim_sampling_weighted)
  sliced <- vctrs::vec_slice(truncated, 1:20)
  expect_null(ps_trunc_meta(sliced)$trim_sampling_weights)
  expect_true(ps_trunc_meta(sliced)$trim_sampling_weighted)
  expect_error(
    wt_ate(sliced, .exposure = z[1:20]),
    class = "propensity_sampling_weights_trim_error"
  )
  expect_s3_class(
    wt_ate(sliced, .exposure = z[1:20], .sampling_weights = rev(s[1:20])),
    "psw"
  )
})

test_that("truncating a trim read without sampling weights is unchanged", {
  fit <- trim_sw_glm()
  s <- trim_sw_data$s
  z <- trim_sw_data$z

  # A trim that read no sampling weights, or read them but estimated nothing,
  # leaves no record on the truncation, which reads as any truncation does.
  for (trimmed in list(
    ps_trim(fit, method = "adaptive"),
    ps_trim(fit, method = "ps", .sampling_weights = s)
  )) {
    truncated <- ps_trunc(trimmed, method = "ps")
    expect_identical(
      ps_trunc_meta(truncated),
      ps_trunc_meta(ps_trunc(as.numeric(trimmed), method = "ps"))
    )
    expect_s3_class(wt_ate(truncated, .exposure = z), "psw")
    expect_s3_class(
      wt_ate(truncated, .exposure = z, .sampling_weights = s),
      "psw"
    )
  }
})

test_that("truncations of trims read in different populations do not combine", {
  fit <- trim_sw_glm()
  s <- trim_sw_data$s
  weighted <- ps_trunc(
    ps_trim(fit, method = "adaptive", .sampling_weights = s),
    method = "ps"
  )
  unweighted <- ps_trunc(ps_trim(fit, method = "adaptive"), method = "ps")

  combined <- c(weighted[1:5], weighted[6:10])
  expect_s3_class(combined, "ps_trunc")
  expect_true(ps_trunc_meta(combined)$trim_sampling_weighted)

  expect_warning(
    mixed <- c(weighted[1:5], unweighted[6:10]),
    class = "propensity_coercion_warning"
  )
  expect_false(inherits(mixed, "ps_trunc"))
})

test_that("truncating a categorical trim read with sampling weights keeps their record", {
  skip_if_not_installed("nnet")
  fit <- trim_sw_multinom()
  s <- trim_sw_data$s
  zm <- trim_sw_data$zm
  truncated <- ps_trunc(
    ps_trim(fit, method = "optimal", .sampling_weights = s),
    .exposure = zm
  )

  expect_true(ps_trunc_meta(truncated)$trim_sampling_weighted)
  expect_identical(ps_trunc_meta(truncated)$trim_method, "optimal")
  expect_error(
    wt_ate(truncated, .exposure = zm),
    class = "propensity_sampling_weights_trim_error"
  )
  expect_s3_class(
    wt_ate(truncated, .exposure = zm, .sampling_weights = s),
    "psw"
  )
})

test_that("truncating a data frame of a categorical trim keeps its record", {
  skip_if_not_installed("nnet")
  fit <- trim_sw_multinom()
  s <- trim_sw_data$s
  zm <- trim_sw_data$zm
  trimmed <- ps_trim(fit, method = "optimal", .sampling_weights = s)

  # The frame stands for the trimmed matrix it was made from, as it does for
  # the weight functions.
  truncated <- ps_trunc(as.data.frame(trimmed), .exposure = zm)
  expect_true(ps_trunc_meta(truncated)$trim_sampling_weighted)
  expect_error(
    wt_ate(truncated, .exposure = zm),
    class = "propensity_sampling_weights_trim_error"
  )
  expect_s3_class(
    wt_ate(truncated, .exposure = zm, .sampling_weights = s),
    "psw"
  )

  # A frame of plain scores is truncated as before.
  plain <- as.data.frame(unclass(fitted(fit)))
  expect_identical(
    ps_trunc_meta(ps_trunc(plain, .exposure = zm)),
    ps_trunc_meta(ps_trunc(as.matrix(plain), .exposure = zm))
  )
})

test_that("a missing subscript leaves the sampling weights compared where they are known", {
  fit <- trim_sw_glm()
  s <- trim_sw_data$s
  z <- trim_sw_data$z
  trimmed <- ps_refit(
    ps_trim(fit, method = "adaptive", .sampling_weights = s),
    fit,
    .sampling_weights = s
  )
  truncated <- ps_trunc(trimmed, method = "ps")
  i <- c(1, NA, 3)

  for (scores in list(trimmed[i], truncated[i])) {
    # The record holds no sampling weight for the unit the missing subscript
    # made, and the comparison reads the units it does hold.
    expect_s3_class(
      wt_ate(scores, .exposure = z[1:3], .sampling_weights = s[1:3]),
      "psw"
    )
    expect_error(
      wt_ate(scores, .exposure = z[1:3], .sampling_weights = c(s[1], 1, s[2])),
      class = "propensity_sampling_weights_trim_error"
    )
  }
})

test_that("scores trimmed with sampling weights and then modified are not trimmed again", {
  skip_if_not_installed("nnet")
  fit <- trim_sw_glm()
  s <- trim_sw_data$s
  z <- trim_sw_data$z
  trimmed <- ps_trim(fit, method = "adaptive", .sampling_weights = s)

  # Trimming again would replace the record of the first trim, whose cutoffs
  # were set in the population, as `ps_trim()` already declines to trim a trim.
  for (modified in list(
    ps_trunc(trimmed, method = "ps"),
    ps_calibrate(trimmed, z, smooth = FALSE)
  )) {
    for (method in c("ps", "adaptive")) {
      expect_error(
        ps_trim(modified, method = method),
        class = "propensity_sampling_weights_trim_error"
      )
      expect_error(
        ps_trim(modified, method = method, .sampling_weights = s),
        class = "propensity_sampling_weights_error"
      )
    }
    expect_identical(condition_call_name(ps_trim(modified)), "ps_trim")
  }
  expect_propensity_error(ps_trim(ps_trunc(trimmed, method = "ps")))

  # So is a categorical one, as a matrix or a data frame.
  mfit <- trim_sw_multinom()
  zm <- trim_sw_data$zm
  mtruncated <- ps_trunc(
    ps_trim(mfit, method = "optimal", .sampling_weights = s),
    .exposure = zm
  )
  expect_error(
    ps_trim(mtruncated, .exposure = zm),
    class = "propensity_sampling_weights_trim_error"
  )
  expect_error(
    ps_trim(as.data.frame(mtruncated), .exposure = zm),
    class = "propensity_sampling_weights_trim_error"
  )

  # Scores trimmed without sampling weights, or by a fixed bound, are trimmed
  # again as before.
  for (first in list(
    ps_trim(fit, method = "adaptive"),
    ps_trim(fit, method = "ps", .sampling_weights = s)
  )) {
    modified <- ps_trunc(first, method = "ps")
    expect_identical(
      ps_trim_meta(ps_trim(modified, method = "ps")),
      ps_trim_meta(ps_trim(as.numeric(modified), method = "ps"))
    )
  }
})

test_that("taking every column of a modified score matrix keeps its record", {
  skip_if_not_installed("nnet")
  fit <- trim_sw_multinom()
  s <- trim_sw_data$s
  zm <- trim_sw_data$zm
  trimmed <- ps_refit(
    ps_trim(fit, method = "optimal", .sampling_weights = s),
    fit,
    .sampling_weights = s
  )
  truncated <- ps_trunc(trimmed, .exposure = zm)

  # Every column is still a score matrix the weights can be built from, so it
  # is the same scores with the same record.
  for (scores in list(trimmed, truncated)) {
    every <- scores[, seq_len(ncol(scores))]
    expect_s3_class(every, class(scores)[[1]])
    expect_identical(unclass(every)[], unclass(scores)[])
    expect_error(
      wt_ate(every, .exposure = zm),
      class = "propensity_sampling_weights_trim_error"
    )
    expect_s3_class(wt_ate(every, .exposure = zm, .sampling_weights = s), "psw")

    # Fewer columns are no score matrix for this exposure, and no weights are
    # built from them.
    fewer <- scores[, 1:2]
    expect_false(inherits(fewer, "ps_trim") || inherits(fewer, "ps_trunc"))
    expect_error(wt_ate(fewer, .exposure = zm), class = "propensity_error")
  }
})

test_that("the weighted quantile reads weights near the largest double", {
  x <- c(4, 1, 3, 2)
  w <- c(1, 1, 1, 3)
  # The cumulative sum of such weights overflows, so they are read relative to
  # the largest of them, which is the same quantile.
  big <- w * (.Machine$double.xmax / 4)
  expect_false(is.finite(sum(big)))
  for (p in c(0, 0.2, 0.5, 0.9, 1)) {
    expect_equal(
      sampling_weighted_quantile(x, p, big),
      sampling_weighted_quantile(x, p, w)
    )
  }
})

test_that("a data frame of trim columns is already trimmed, as its matrix is", {
  skip_if_not_installed("nnet")
  fit <- trim_sw_multinom()
  s <- trim_sw_data$s
  zm <- trim_sw_data$zm

  for (trimmed in list(
    ps_trim(fit, method = "optimal", .sampling_weights = s),
    ps_trim(fit, method = "optimal")
  )) {
    expect_warning(
      ps_trim(trimmed, .exposure = zm),
      class = "propensity_already_modified_warning"
    )
    frame <- as.data.frame(trimmed)
    expect_warning(
      out <- ps_trim(frame, .exposure = zm),
      class = "propensity_already_modified_warning"
    )
    expect_identical(out, frame)
  }

  # A binary frame holding a trim column reads as that trim does.
  binary <- ps_trim(trim_sw_glm(), method = "adaptive", .sampling_weights = s)
  frame <- data.frame(ps = binary)
  expect_warning(
    ps_trim(binary),
    class = "propensity_already_modified_warning"
  )
  expect_warning(
    out <- ps_trim(frame),
    class = "propensity_already_modified_warning"
  )
  expect_identical(out, frame)
})
