# Fixed-effect propensity models and the cost of their stacked equations
#
# A propensity model with a fixed effect per cluster carries one indicator
# column per cluster, so its stacked equations hold one row per cluster, and
# each row is zero outside its own cluster. Every derivative the solver takes
# is a difference of the summed equations, which the M-estimation route sums
# from those indicator rows directly, one cluster at a time, instead of forming
# the full matrix. The sums are taken in the order the full matrix is summed
# in, so the two agree to the last bit, and every result the route reports is
# the one the full matrix gives. The anchors here are that identity, on the
# sums themselves and on whole fits, and the products with diagonal matrices
# that the solver forms as row and column scalings.

# ---- data and fits -----------------------------------------------------------

# Clusters of equal size with a normal cluster effect in the exposure and the
# outcome. Every cluster keeps both exposures, since a fixed-effect model of a
# cluster with only one is refused. The regions group the clusters into three
# coarser clusters, and `k` is a second factor that crosses the clusters.
sim_fixed_effects <- function(seed = 20261229, n_clusters = 12, size = 8) {
  withr::local_seed(seed)
  n <- n_clusters * size
  g <- rep(seq_len(n_clusters), each = size)
  region <- rep(rep(seq_len(3), length.out = n_clusters), each = size)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  u <- rnorm(n_clusters, sd = 0.5)[g]
  a <- rbinom(n, 1, plogis(-0.2 + 0.5 * x1 - 0.3 * x2 + u))
  first <- !duplicated(g)
  a[first] <- 0L
  a[which(first) + 1L] <- 1L
  y <- a + 0.5 * x1 + 0.3 * x2 + u + rnorm(n)
  yb <- rbinom(n, 1, plogis(-0.3 + a + 0.4 * x1 + u))
  v <- rep(c(0, 1), length.out = n)
  k <- rep(seq_len(3), length.out = n)
  data.frame(g, region, k, x1, x2, a, y, yb, v)
}

fit_fixed_effects <- function(
  dat,
  ps_formula = a ~ x1 + x2 + factor(g),
  wt_fn = wt_ate,
  stabilize = FALSE,
  outcome = c("linear", "binary")
) {
  outcome <- rlang::arg_match(outcome)
  ps_mod <- glm(ps_formula, data = dat, family = binomial())
  wts <- if (stabilize) wt_fn(ps_mod, stabilize = TRUE) else wt_fn(ps_mod)
  outcome_mod <- if (identical(outcome, "linear")) {
    lm(y ~ a, data = dat, weights = wts)
  } else {
    glm(yb ~ a, data = dat, weights = wts, family = quasibinomial())
  }
  list(ps_mod = ps_mod, outcome_mod = outcome_mod)
}

# A categorical exposure with three levels, every one of them present in
# every cluster, from a multinomial model with the same cluster effect.
sim_fixed_effects_categorical <- function(
  seed = 20261230,
  n_clusters = 10,
  size = 9
) {
  withr::local_seed(seed)
  n <- n_clusters * size
  g <- rep(seq_len(n_clusters), each = size)
  x1 <- rnorm(n)
  u <- rnorm(n_clusters, sd = 0.5)[g]
  eta_b <- -0.2 + 0.5 * x1 + u
  eta_c <- 0.1 - 0.4 * x1 - u
  denom <- 1 + exp(eta_b) + exp(eta_c)
  draw <- runif(n)
  level <- ifelse(
    draw < 1 / denom,
    1L,
    ifelse(draw < (1 + exp(eta_b)) / denom, 2L, 3L)
  )
  first <- which(!duplicated(g))
  level[first] <- 1L
  level[first + 1L] <- 2L
  level[first + 2L] <- 3L
  a_cat <- factor(c("a", "b", "c")[level], levels = c("a", "b", "c"))
  y <- 0.5 * (level == 2) + (level == 3) + 0.5 * x1 + u + rnorm(n)
  data.frame(g, x1, a_cat, y)
}

fit_fixed_effects_categorical <- function(dat) {
  ps_mod <- nnet::multinom(
    a_cat ~ x1 + factor(g),
    data = dat,
    trace = FALSE,
    maxit = 1000,
    reltol = 1e-12
  )
  wts <- wt_ate(
    predict(ps_mod, type = "probs"),
    dat$a_cat,
    exposure_type = "categorical"
  )
  list(
    ps_mod = ps_mod,
    outcome_mod = lm(y ~ a_cat, data = dat, weights = wts)
  )
}

# Run `code` with the indicator columns left undetected, so that every sum the
# solver takes is the row sum of the full matrix.
with_dense_sums <- function(code) {
  with_mocked_bindings(code, ipw_fixed_effect_design = function(...) NULL)
}

# Every numeric quantity the variance code produces, from the estimates table
# to the bread and meat of the stacked system.
ipw_numeric_content <- function(res) {
  list(
    estimates = as.data.frame(res$estimates),
    vcov = stats::vcov(res),
    confint = stats::confint(res),
    theta = res$fit@theta,
    bread = res$fit@bread,
    meat = res$fit@meat,
    asymptotic_variance = res$fit@asymptotic_variance,
    variance = res$fit@variance,
    ps_vcov = stats::vcov(res$wt_mod),
    outcome_vcov = stats::vcov(res$outcome_mod)
  )
}

expect_same_as_dense <- function(call_ipw) {
  structured <- call_ipw()
  dense <- with_dense_sums(call_ipw())
  expect_identical(
    ipw_numeric_content(structured),
    ipw_numeric_content(dense)
  )
}

# The stacked equations of a binary fit, before and after clustering, with the
# sums the solver reads beside them.
fixed_effect_system <- function(
  fits,
  dat,
  cluster = FALSE,
  spec_fn = ipw_spec_binary
) {
  spec <- if (cluster) {
    spec_fn(
      fits$ps_mod,
      fits$outcome_mod,
      .data = dat,
      .cluster = rlang::quo(g)
    )
  } else {
    spec_fn(fits$ps_mod, fits$outcome_mod)
  }
  layout <- ipw_theta_layout(spec)
  psi <- build_ipw_psi(spec, layout)
  stacked <- ipw_cluster_psi(psi, spec$cluster)
  list(
    spec = spec,
    layout = layout,
    psi = psi,
    stacked = stacked,
    summed = attr(ipw_attach_summed(stacked, psi, spec$cluster), "ipw_summed")
  )
}

# ---- products with diagonal matrices -----------------------------------------

test_that("row and column scaling reproduce the products with a diagonal matrix", {
  withr::local_seed(1)
  x <- matrix(rnorm(24), nrow = 4)
  rows <- runif(4, 0.1, 10)
  cols <- runif(6, 0.1, 10)

  expect_identical(ipw_scale_rows(x, rows), diag(rows) %*% x)
  expect_identical(ipw_scale_cols(x, cols), x %*% diag(cols))

  named <- x
  dimnames(named) <- list(letters[1:4], LETTERS[1:6])
  expect_identical(ipw_scale_rows(named, rows), diag(rows) %*% named)
  expect_identical(ipw_scale_cols(named, cols), named %*% diag(cols))

  # The matrix product carries a value that is not finite into every entry
  # its row or column meets through the zeros off the diagonal, and the
  # scaling does the same.
  for (bad in c(NaN, Inf, -Inf, NA)) {
    broken <- x
    broken[2, 3] <- bad
    expect_identical(ipw_scale_rows(broken, rows), diag(rows) %*% broken)
    expect_identical(ipw_scale_cols(broken, cols), broken %*% diag(cols))
  }
})

# ---- detection ---------------------------------------------------------------

test_that("the indicator columns of a fixed-effect design are detected", {
  dat <- sim_fixed_effects()
  ps_mod <- glm(a ~ x1 + x2 + factor(g), data = dat, family = binomial())
  design <- ipw_fixed_effect_design(model.matrix(ps_mod), coef(ps_mod))

  expect_false(is.null(design))
  expect_identical(design$dummy_cols, 4:14)
  expect_identical(
    design$dummy_units,
    unname(split(which(dat$g > 1), dat$g[dat$g > 1]))
  )

  # In whatever order the terms are written, and with two such factors.
  for (ps_formula in list(
    a ~ factor(g) + x1 + x2,
    a ~ x1 + factor(g) + x2,
    a ~ 0 + factor(g) + x1,
    a ~ x1 + factor(k) + x2 + factor(g)
  )) {
    ps_mod <- glm(ps_formula, data = dat, family = binomial())
    expect_false(
      is.null(ipw_fixed_effect_design(model.matrix(ps_mod), coef(ps_mod)))
    )
  }
})

test_that("a design without indicator columns takes the full sums", {
  dat <- sim_fixed_effects()
  for (ps_formula in list(a ~ x1 + x2, a ~ x1 * x2, a ~ x1 + v)) {
    ps_mod <- glm(ps_formula, data = dat, family = binomial())
    expect_null(ipw_fixed_effect_design(model.matrix(ps_mod), coef(ps_mod)))
  }
})

test_that("a linear predictor the indicators do not reproduce takes the full sums", {
  dat <- sim_fixed_effects()
  ps_mod <- glm(a ~ x1 + x2 + factor(g), data = dat, family = binomial())
  eta <- ipw_fixed_effect_eta
  with_mocked_bindings(
    expect_null(ipw_fixed_effect_design(model.matrix(ps_mod), coef(ps_mod))),
    ipw_fixed_effect_eta = function(design, beta) {
      out <- eta(design, beta)
      out[[1]] <- out[[1]] * (1 + 4 * .Machine$double.eps)
      out
    }
  )
})

test_that("the structured sums are attached to fixed-effect systems only", {
  dat <- sim_fixed_effects()
  fits <- fit_fixed_effects(dat)
  system <- fixed_effect_system(fits, dat)
  expect_true(is.function(system$summed))

  plain <- fit_fixed_effects(dat, ps_formula = a ~ x1 + x2)
  expect_null(fixed_effect_system(plain, dat)$summed)

  skip_if_not_installed("nnet")
  dat <- sim_fixed_effects_categorical()
  fits <- fit_fixed_effects_categorical(dat)
  system <- fixed_effect_system(fits, dat, spec_fn = ipw_spec_categorical)
  expect_true(is.function(system$summed))
})

test_that("the solver reads the structured sums", {
  skip_on_cran()
  dat <- sim_fixed_effects()
  fits <- fit_fixed_effects(dat)
  summed <- ipw_fixed_effect_summed
  seen <- new.env(parent = emptyenv())
  seen$calls <- 0L
  for (clustered in c(FALSE, TRUE)) {
    seen$calls <- 0L
    with_mocked_bindings(
      if (clustered) {
        ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = g)
      } else {
        ipw(fits$ps_mod, fits$outcome_mod)
      },
      ipw_fixed_effect_summed = function(...) {
        f <- summed(...)
        function(theta, row_scale = NULL) {
          seen$calls <- seen$calls + 1L
          f(theta, row_scale)
        }
      }
    )
    # The derivatives at the initial values, the solve, the bread, and its
    # check with longer steps each take two sums per parameter.
    expect_gt(seen$calls, 6L * length(coef(fits$ps_mod)))
  }
})

# ---- the sums ------------------------------------------------------------------

test_that("the structured sums equal the row sums of the full matrix", {
  dat <- sim_fixed_effects()
  withr::local_seed(2)
  for (ps_formula in list(
    a ~ x1 + x2 + factor(g),
    a ~ factor(g) + x1 + x2,
    a ~ 0 + factor(g) + x1,
    a ~ x1 + factor(k) + x2 + factor(g)
  )) {
    fits <- fit_fixed_effects(dat, ps_formula = ps_formula)
    for (cluster in c(FALSE, TRUE)) {
      system <- fixed_effect_system(fits, dat, cluster = cluster)
      init <- system$layout$init
      p <- length(init)
      points <- list(
        unname(init),
        unname(init) + rnorm(p, sd = 0.05),
        unname(init) * (1 + 1e-9)
      )
      for (theta in points) {
        value <- system$stacked(theta)
        expect_identical(system$summed(theta), unname(rowSums(value)))
        scale <- runif(p, 0.01, 100)
        expect_identical(
          system$summed(theta, scale),
          unname(rowSums(diag(scale) %*% value))
        )
      }
    }
  }
})

test_that("the structured sums of a multinomial model equal the full row sums", {
  skip_if_not_installed("nnet")
  dat <- sim_fixed_effects_categorical()
  fits <- fit_fixed_effects_categorical(dat)
  withr::local_seed(4)
  for (cluster in c(FALSE, TRUE)) {
    system <- fixed_effect_system(
      fits,
      dat,
      cluster = cluster,
      spec_fn = ipw_spec_categorical
    )
    init <- unname(system$layout$init)
    p <- length(init)
    for (theta in list(init, init + rnorm(p, sd = 0.05))) {
      value <- system$stacked(theta)
      expect_identical(system$summed(theta), unname(rowSums(value)))
      scale <- runif(p, 0.01, 100)
      expect_identical(
        system$summed(theta, scale),
        unname(rowSums(diag(scale) %*% value))
      )
    }
  }
})

test_that("the structured sums of clusters that cross the fixed effect are exact", {
  dat <- sim_fixed_effects()
  withr::local_seed(3)
  # The regions group the clusters, and each cluster's fixed effect crosses
  # nothing; clustering on the region instead sums several fixed effects into
  # each cluster, and clustering on a unit-level split puts each fixed effect
  # into several clusters.
  dat$half <- rep(c(1, 2), length.out = nrow(dat))
  fits <- fit_fixed_effects(dat)
  for (cluster_on in c("region", "half")) {
    spec <- ipw_spec_binary(
      fits$ps_mod,
      fits$outcome_mod,
      .data = dat,
      .cluster = rlang::new_quosure(rlang::sym(cluster_on))
    )
    layout <- ipw_theta_layout(spec)
    psi <- build_ipw_psi(spec, layout)
    stacked <- ipw_cluster_psi(psi, spec$cluster)
    summed <- attr(ipw_attach_summed(stacked, psi, spec$cluster), "ipw_summed")
    p <- length(layout$init)
    theta <- unname(layout$init) + rnorm(p, sd = 0.05)
    value <- stacked(theta)
    scale <- runif(p, 0.01, 100)
    expect_identical(summed(theta), unname(rowSums(value)))
    expect_identical(
      summed(theta, scale),
      unname(rowSums(diag(scale) %*% value))
    )
  }
})

test_that("the structured sums at values that are not finite are the full sums", {
  dat <- sim_fixed_effects()
  fits <- fit_fixed_effects(dat)
  for (cluster in c(FALSE, TRUE)) {
    system <- fixed_effect_system(fits, dat, cluster = cluster)
    p <- length(system$layout$init)
    scale <- seq(0.5, 2, length.out = p)
    for (position in c(1L, 5L, p)) {
      for (bad in c(NaN, Inf, 1e308)) {
        theta <- unname(system$layout$init)
        theta[[position]] <- bad
        value <- suppressWarnings(system$stacked(theta))
        expect_identical(
          suppressWarnings(system$summed(theta)),
          unname(rowSums(value))
        )
        expect_identical(
          suppressWarnings(system$summed(theta, scale)),
          unname(rowSums(diag(scale) %*% value))
        )
      }
    }
  }
})

# ---- whole fits ----------------------------------------------------------------

test_that("a fixed-effect fit is the one the full sums give", {
  dat <- sim_fixed_effects()
  fits <- fit_fixed_effects(dat)
  expect_same_as_dense(function() ipw(fits$ps_mod, fits$outcome_mod))
  expect_same_as_dense(function() {
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = g)
  })
})

test_that("fixed-effect fits on every binary route are the ones the full sums give", {
  skip_on_cran()
  dat <- sim_fixed_effects()
  cases <- list(
    att = fit_fixed_effects(dat, wt_fn = wt_att),
    ato = fit_fixed_effects(dat, wt_fn = wt_ato),
    stabilized = fit_fixed_effects(dat, stabilize = TRUE),
    binary_outcome = fit_fixed_effects(dat, outcome = "binary"),
    leading_factor = fit_fixed_effects(dat, ps_formula = a ~ factor(g) + x1),
    two_factors = fit_fixed_effects(
      dat,
      ps_formula = a ~ x1 + factor(k) + factor(g)
    )
  )
  for (fits in cases) {
    expect_same_as_dense(function() ipw(fits$ps_mod, fits$outcome_mod))
    expect_same_as_dense(function() {
      ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = g)
    })
  }

  # Effects within the levels of a modifier.
  dat$modifier <- factor(dat$v, labels = c("low", "high"))
  ps_by <- glm(a ~ x1 + modifier + factor(g), data = dat, family = binomial())
  out_by <- lm(y ~ a * modifier, data = dat, weights = wt_ate(ps_by))
  expect_same_as_dense(function() {
    ipw(ps_by, out_by, .data = dat, .by = modifier)
  })
  expect_same_as_dense(function() {
    ipw(ps_by, out_by, .data = dat, .by = modifier, .cluster = g)
  })

  # Clusters coarser than the fixed effect.
  fits <- fit_fixed_effects(dat)
  expect_same_as_dense(function() {
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = region)
  })
})

test_that("a multinomial fixed-effect fit is the one the full sums give", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- sim_fixed_effects_categorical()
  fits <- fit_fixed_effects_categorical(dat)
  expect_same_as_dense(function() ipw(fits$ps_mod, fits$outcome_mod))
  expect_same_as_dense(function() {
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = g)
  })
})

test_that("a fit solved directly is the one the full sums give", {
  dat <- sim_fixed_effects()
  fits <- fit_fixed_effects(dat)
  direct <- function(code) {
    with_mocked_bindings(code, ipw_solve_balanced = function(...) NULL)
  }
  expect_same_as_dense(function() {
    direct(ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = g))
  })
})
