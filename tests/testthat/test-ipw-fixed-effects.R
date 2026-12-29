# Fixed-effect propensity models and the cost of their stacked equations
#
# A propensity model with a fixed effect per cluster carries one indicator
# column per cluster, so its stacked equations hold one row per cluster, and
# each row is zero outside its own cluster. The M-estimation route takes what
# it needs from that structure instead of forming the full matrix.
#
# Two things are anchored here. The structured sums of the equations are
# taken in the order the full matrix is summed in, so where the linked BLAS
# sums a matrix product one column after the other, as R's reference BLAS
# does, they agree with the full sums to the last bit, and the solves that
# difference them give every result the full matrix gives, bit for bit. The
# tests of that identity skip themselves under a BLAS that does not give it.
# The solve that takes its derivatives from the structure is held to an
# accuracy rule instead: its estimates agree with the differenced solve to
# 1e-10, its standard errors agree with a sandwich built on a Richardson
# reference Jacobian to 1e-9 and with the differenced solve to 1e-6, the
# precision of that solve's own differences, and a system it cannot solve
# that accurately is left to the differenced solve.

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

# Skip a test of the bitwise identity of the structured sums where the linked
# BLAS does not reproduce the linear predictor to the last bit, and the
# structured sums are then not used in place of the full ones.
skip_unless_bitwise_sums <- function() {
  dat <- sim_fixed_effects()
  ps_mod <- glm(a ~ x1 + x2 + factor(g), data = dat, family = binomial())
  design <- ipw_fixed_effect_design(model.matrix(ps_mod), coef(ps_mod))
  if (!isTRUE(design$exact)) {
    skip("The linked BLAS does not reproduce the linear predictor bit for bit.")
  }
}

# Run `code` with the solve that takes the derivatives from the structure left
# out, so that the system is solved in balanced coordinates by differences of
# its sums, as it is wherever the structure gives no derivatives.
without_structured_solve <- function(code) {
  with_mocked_bindings(code, ipw_solve_structured = function(...) NULL)
}

# The structured sums give, bit for bit, the fit the full sums give, on the
# solves that difference them.
expect_same_as_dense <- function(call_ipw) {
  structured <- without_structured_solve(call_ipw())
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
  perturbed <- function(by) {
    function(design, beta) {
      out <- eta(design, beta)
      out[[1]] <- out[[1]] * (1 + by)
      out
    }
  }
  with_mocked_bindings(
    expect_null(ipw_fixed_effect_design(model.matrix(ps_mod), coef(ps_mod))),
    ipw_fixed_effect_eta = perturbed(1e-6)
  )

  # A predictor that misses by rounding, as one from a BLAS that sums in
  # blocks does, is the structure's, but not to the last bit.
  design <- with_mocked_bindings(
    ipw_fixed_effect_design(model.matrix(ps_mod), coef(ps_mod)),
    ipw_fixed_effect_eta = perturbed(4 * .Machine$double.eps)
  )
  expect_false(is.null(design))
  expect_false(design$exact)
})

test_that("the structured sums are attached to fixed-effect systems only", {
  skip_unless_bitwise_sums()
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
  skip_unless_bitwise_sums()
  skip_on_cran()
  dat <- sim_fixed_effects()
  fits <- fit_fixed_effects(dat)
  summed <- ipw_fixed_effect_summed
  seen <- new.env(parent = emptyenv())
  seen$calls <- 0L
  for (clustered in c(FALSE, TRUE)) {
    seen$calls <- 0L
    with_mocked_bindings(
      without_structured_solve(
        if (clustered) {
          ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = g)
        } else {
          ipw(fits$ps_mod, fits$outcome_mod)
        }
      ),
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
  skip_unless_bitwise_sums()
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
  skip_unless_bitwise_sums()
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
  skip_unless_bitwise_sums()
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
  skip_unless_bitwise_sums()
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
  skip_unless_bitwise_sums()
  dat <- sim_fixed_effects()
  fits <- fit_fixed_effects(dat)
  expect_same_as_dense(function() ipw(fits$ps_mod, fits$outcome_mod))
  expect_same_as_dense(function() {
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = g)
  })
})

test_that("fixed-effect fits on every binary route are the ones the full sums give", {
  skip_unless_bitwise_sums()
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
  skip_unless_bitwise_sums()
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
  skip_unless_bitwise_sums()
  dat <- sim_fixed_effects()
  fits <- fit_fixed_effects(dat)
  direct <- function(code) {
    with_mocked_bindings(
      code,
      ipw_solve_balanced = function(...) NULL,
      ipw_solve_structured = function(...) NULL
    )
  }
  expect_same_as_dense(function() {
    direct(ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = g))
  })
})

# ---- derivatives from the structure ------------------------------------------

# The Jacobian of the summed equations `rowSums(psi(theta))`, by central
# differences along each parameter refined by two rounds of Richardson
# extrapolation, which leaves an error in the sixth power of the step. It
# differences the full matrix, not the structure, along the parameters
# themselves, not the units' linear predictors, so it shares no step and no
# code with the derivatives under test.
reference_jacobian <- function(psi, theta) {
  theta <- unname(theta)
  columns <- lapply(seq_along(theta), function(j) {
    h <- 2^-5 * max(abs(theta[[j]]), 2^-3)
    at <- function(d) {
      moved <- theta
      moved[[j]] <- moved[[j]] + d
      unname(rowSums(psi(moved)))
    }
    central <- lapply(c(1, 1 / 2, 1 / 4), function(k) {
      (at(k * h) - at(-k * h)) / (2 * k * h)
    })
    first <- (4 * central[[2]] - central[[1]]) / 3
    second <- (4 * central[[3]] - central[[2]]) / 3
    (16 * second - first) / 15
  })
  matrix(unlist(columns), nrow = length(theta))
}

# The largest difference between two Jacobians, each entry measured against
# the geometric mean of the largest entries of its row and its column in the
# reference, so that rows and columns on very different scales are each held
# to their own.
jacobian_difference <- function(jacobian, reference) {
  rows <- apply(abs(reference), 1, max)
  cols <- apply(abs(reference), 2, max)
  max(abs(jacobian - reference) / sqrt(outer(rows, cols)))
}

# The standard errors a sandwich built on `jacobian` gives at the fit's root,
# with the fit's own meat.
sandwich_se <- function(fit, jacobian) {
  n <- fit@n_obs
  inverse <- solve(jacobian)
  sqrt(diag(n^2 * inverse %*% fit@meat %*% t(inverse)) / n)
}

# Run `code` and report whether the solve that takes the derivatives from the
# structure was the one kept.
structured_solve_kept <- function(code) {
  solve <- ipw_solve_structured
  seen <- new.env(parent = emptyenv())
  seen$kept <- FALSE
  value <- with_mocked_bindings(
    code,
    ipw_solve_structured = function(...) {
      out <- solve(...)
      seen$kept <- !is.null(out)
      out
    }
  )
  list(value = value, kept = seen$kept)
}

# A fit solved with the derivatives from the structure, against the same fit
# solved by differences in balanced coordinates and against a sandwich built
# on the reference Jacobian. The estimates agree with the differenced solve to
# 1e-10, the standard errors with the reference to 1e-9 and with the
# differenced solve to 1e-6, the precision of its own differences. `reported`
# holds the positions of the parameters compared.
expect_structured_fit <- function(call_ipw, reported = NULL) {
  run <- structured_solve_kept(call_ipw())
  expect_true(run$kept)
  new <- run$value
  old <- without_structured_solve(call_ipw())

  theta_new <- new$fit@theta
  theta_old <- old$fit@theta
  expect_lte(
    max(abs(theta_new - theta_old) / pmax(abs(theta_old), 1)),
    1e-10
  )

  if (is.null(reported)) {
    reported <- seq_along(theta_new)
  }
  se_new <- sqrt(diag(new$fit@variance))[reported]
  se_old <- sqrt(diag(old$fit@variance))[reported]
  reference <- reference_jacobian(new$fit@stacked_equations, theta_new)
  se_reference <- sandwich_se(new$fit, reference)[reported]
  expect_lte(max(abs(se_new - se_reference) / se_reference), 1e-9)
  expect_lte(max(abs(se_new - se_old) / se_old), 1e-6)

  table_new <- as.data.frame(new$estimates)
  table_old <- as.data.frame(old$estimates)
  expect_lte(
    max(abs(table_new$std.err - table_old$std.err) / table_old$std.err),
    1e-6
  )
  expect_lte(
    max(
      abs(table_new$estimate - table_old$estimate) /
        pmax(abs(table_old$estimate), 1)
    ),
    1e-10
  )
  invisible(new)
}

# The positions of the parameters a clustered fit reports.
reported_positions <- function(fits, dat) {
  spec <- ipw_spec_binary(fits$ps_mod, fits$outcome_mod)
  idx <- ipw_theta_layout(spec)$idx
  unlist(idx[c("out", "mu", "contrast")], use.names = FALSE)
}

test_that("the structured Jacobian matches a Richardson reference", {
  skip_on_cran()
  dat <- sim_fixed_effects()
  withr::local_seed(3)
  cases <- list(
    ate = fit_fixed_effects(dat),
    att = fit_fixed_effects(dat, wt_fn = wt_att),
    stabilized = fit_fixed_effects(dat, stabilize = TRUE),
    binary_outcome = fit_fixed_effects(dat, outcome = "binary"),
    leading_factor = fit_fixed_effects(dat, ps_formula = a ~ factor(g) + x1)
  )
  for (fits in cases) {
    for (cluster in c(FALSE, TRUE)) {
      system <- fixed_effect_system(fits, dat, cluster = cluster)
      jacobian <- attr(
        ipw_attach_summed(system$stacked, system$psi, system$spec$cluster),
        "ipw_jacobian"
      )
      expect_true(is.function(jacobian))
      init <- system$layout$init
      for (theta in list(init, init + rnorm(length(init), sd = 0.05))) {
        arrow <- jacobian(theta)
        expect_lte(
          jacobian_difference(
            ipw_arrow_dense(arrow),
            reference_jacobian(system$stacked, theta)
          ),
          1e-9
        )
      }
    }
  }
})

test_that("the structured Jacobian of a multinomial model matches a Richardson reference", {
  skip_on_cran()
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
    jacobian <- attr(
      ipw_attach_summed(system$stacked, system$psi, system$spec$cluster),
      "ipw_jacobian"
    )
    init <- system$layout$init
    for (theta in list(init, init + rnorm(length(init), sd = 0.05))) {
      expect_lte(
        jacobian_difference(
          ipw_arrow_dense(jacobian(theta)),
          reference_jacobian(system$stacked, theta)
        ),
        1e-9
      )
    }
  }
})

test_that("solves through the arrow match dense solves", {
  dat <- sim_fixed_effects()
  fits <- fit_fixed_effects(dat)
  system <- fixed_effect_system(fits, dat)
  jacobian <- attr(
    ipw_attach_summed(system$stacked, system$psi, NULL),
    "ipw_jacobian"
  )
  arrow <- jacobian(system$layout$init)
  dense <- ipw_arrow_dense(arrow)
  withr::local_seed(5)
  rhs <- matrix(rnorm(nrow(dense) * 3), ncol = 3)
  expect_equal(
    ipw_arrow_solve(ipw_arrow_factor(arrow), rhs),
    solve(dense, rhs),
    tolerance = 1e-10
  )
  expect_equal(ipw_arrow_multiply(arrow, rhs), dense %*% rhs, tolerance = 1e-12)
})

test_that("a fixed-effect fit solved from the structure meets the accuracy rule", {
  dat <- sim_fixed_effects(n_clusters = 20, size = 10)
  fits <- fit_fixed_effects(dat)
  expect_structured_fit(function() ipw(fits$ps_mod, fits$outcome_mod))
  expect_structured_fit(
    function() ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = g),
    reported = reported_positions(fits, dat)
  )
})

test_that("fixed-effect fits on every binary route solved from the structure meet the accuracy rule", {
  skip_on_cran()
  dat <- sim_fixed_effects(n_clusters = 20, size = 10)
  cases <- list(
    att = fit_fixed_effects(dat, wt_fn = wt_att),
    ato = fit_fixed_effects(dat, wt_fn = wt_ato),
    stabilized = fit_fixed_effects(dat, stabilize = TRUE),
    binary_outcome = fit_fixed_effects(dat, outcome = "binary"),
    leading_factor = fit_fixed_effects(dat, ps_formula = a ~ factor(g) + x1)
  )
  for (fits in cases) {
    expect_structured_fit(function() ipw(fits$ps_mod, fits$outcome_mod))
    expect_structured_fit(
      function() ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = g),
      reported = reported_positions(fits, dat)
    )
  }

  # Effects within the levels of a modifier, and clusters coarser than the
  # fixed effect.
  dat$modifier <- factor(dat$v, labels = c("low", "high"))
  ps_by <- glm(a ~ x1 + modifier + factor(g), data = dat, family = binomial())
  out_by <- lm(y ~ a * modifier, data = dat, weights = wt_ate(ps_by))
  expect_structured_fit(function() {
    ipw(ps_by, out_by, .data = dat, .by = modifier)
  })
  fits <- fit_fixed_effects(dat)
  expect_structured_fit(
    function() {
      ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = region)
    },
    reported = reported_positions(fits, dat)
  )
})

test_that("a multinomial fixed-effect fit solved from the structure meets the accuracy rule", {
  skip_on_cran()
  skip_if_not_installed("nnet")
  dat <- sim_fixed_effects_categorical(n_clusters = 15)
  fits <- fit_fixed_effects_categorical(dat)
  expect_structured_fit(function() ipw(fits$ps_mod, fits$outcome_mod))
  spec <- ipw_spec_categorical(fits$ps_mod, fits$outcome_mod)
  idx <- ipw_theta_layout(spec)$idx
  expect_structured_fit(
    function() ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = g),
    reported = unlist(idx[c("out", "mu", "contrast")], use.names = FALSE)
  )
})

test_that("designs the structure gives no derivatives for are solved as before", {
  dat <- sim_fixed_effects()
  two_factors <- fit_fixed_effects(
    dat,
    ps_formula = a ~ x1 + factor(k) + factor(g)
  )
  matching <- fit_fixed_effects(dat, wt_fn = wt_atm)
  for (fits in list(two_factors, matching)) {
    system <- fixed_effect_system(fits, dat)
    expect_null(attr(
      ipw_attach_summed(system$stacked, system$psi, NULL),
      "ipw_jacobian"
    ))
    run <- structured_solve_kept(ipw(fits$ps_mod, fits$outcome_mod))
    expect_false(run$kept)
    expect_identical(
      ipw_numeric_content(run$value),
      ipw_numeric_content(
        without_structured_solve(ipw(fits$ps_mod, fits$outcome_mod))
      )
    )
  }
})

test_that("fits without a fixed effect never reach the structured solve", {
  dat <- sim_fixed_effects()
  fits <- fit_fixed_effects(dat, ps_formula = a ~ x1 + x2)
  unreachable <- function(...) stop("the structured solve was reached")
  plain <- with_mocked_bindings(
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = g),
    ipw_solve_structured = unreachable
  )
  expect_s3_class(plain, "ipw")
})

test_that("the structured meat matches the meat of the full matrix", {
  dat <- sim_fixed_effects()
  fits <- fit_fixed_effects(dat)
  spec_of <- function(cluster) {
    if (is.null(cluster)) {
      ipw_spec_binary(fits$ps_mod, fits$outcome_mod)
    } else {
      ipw_spec_binary(
        fits$ps_mod,
        fits$outcome_mod,
        .data = dat,
        .cluster = cluster
      )
    }
  }
  for (cluster in list(NULL, rlang::quo(g), rlang::quo(region))) {
    spec <- spec_of(cluster)
    layout <- ipw_theta_layout(spec)
    psi <- build_ipw_psi(spec, layout)
    stacked <- ipw_attach_summed(
      ipw_cluster_psi(psi, spec$cluster),
      psi,
      spec$cluster
    )
    theta <- layout$init
    sums <- attr(stacked, "ipw_meat")(theta)
    full <- stacked(theta)
    expect_identical(sums$n_obs, ncol(full))
    expect_equal(sums$meat, tcrossprod(unname(full)), tolerance = 1e-12)
  }

  skip_if_not_installed("nnet")
  dat <- sim_fixed_effects_categorical()
  fits <- fit_fixed_effects_categorical(dat)
  for (cluster in c(FALSE, TRUE)) {
    system <- fixed_effect_system(
      fits,
      dat,
      cluster = cluster,
      spec_fn = ipw_spec_categorical
    )
    stacked <- ipw_attach_summed(
      system$stacked,
      system$psi,
      system$spec$cluster
    )
    theta <- system$layout$init
    expect_equal(
      attr(stacked, "ipw_meat")(theta)$meat,
      tcrossprod(unname(system$stacked(theta))),
      tolerance = 1e-12
    )
  }
})

test_that("a fit solved from the structure carries what deli records", {
  dat <- sim_fixed_effects()
  fits <- fit_fixed_effects(dat)
  for (clustered in c(FALSE, TRUE)) {
    call_ipw <- function() {
      if (clustered) {
        ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = g)
      } else {
        ipw(fits$ps_mod, fits$outcome_mod)
      }
    }
    new <- call_ipw()$fit
    old <- without_structured_solve(call_ipw())$fit
    for (prop in c("n_obs", "applied_correction", "init", "subset")) {
      expect_identical(
        attr(new, prop, exact = TRUE),
        attr(old, prop, exact = TRUE)
      )
    }
    expect_identical(dimnames(new@meat), dimnames(old@meat))
    expect_identical(dimnames(new@variance), dimnames(old@variance))
    expect_equal(new@meat, old@meat, tolerance = 1e-8)
  }
})

test_that("a probit fixed-effect model takes its score derivatives by differences", {
  dat <- sim_fixed_effects()
  ps_mod <- glm(
    a ~ x1 + x2 + factor(g),
    data = dat,
    family = binomial(link = "probit")
  )
  fits <- list(
    ps_mod = ps_mod,
    outcome_mod = lm(y ~ a, data = dat, weights = wt_ate(ps_mod))
  )
  system <- fixed_effect_system(fits, dat)
  jacobian <- attr(
    ipw_attach_summed(system$stacked, system$psi, NULL),
    "ipw_jacobian"
  )
  theta <- system$layout$init
  expect_lte(
    jacobian_difference(
      ipw_arrow_dense(jacobian(theta)),
      reference_jacobian(system$stacked, theta)
    ),
    1e-9
  )
  expect_structured_fit(function() ipw(fits$ps_mod, fits$outcome_mod))
})

test_that("a design reproduced only to rounding takes the structured solve and not the structured sums", {
  dat <- sim_fixed_effects()
  fits <- fit_fixed_effects(dat)
  eta <- ipw_fixed_effect_eta
  rounded <- function(code) {
    with_mocked_bindings(
      code,
      ipw_fixed_effect_eta = function(design, beta) {
        out <- eta(design, beta)
        out[[1]] <- out[[1]] * (1 + 4 * .Machine$double.eps)
        out
      }
    )
  }
  system <- rounded(fixed_effect_system(fits, dat))
  stacked <- rounded(
    ipw_attach_summed(system$stacked, system$psi, system$spec$cluster)
  )
  expect_null(attr(stacked, "ipw_summed"))
  expect_true(is.function(attr(stacked, "ipw_structured_sums")))
  expect_true(is.function(attr(stacked, "ipw_jacobian")))

  run <- rounded(structured_solve_kept(
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = g)
  ))
  expect_true(run$kept)
  old <- without_structured_solve(
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = g)
  )
  expect_equal(
    as.data.frame(run$value$estimates)$std.err,
    as.data.frame(old$estimates)$std.err,
    tolerance = 1e-6
  )
})


# ---- scale, corrections, and settled variances ---------------------------------

# A factor covariate beside a continuous one, the shape every factor coded as
# indicator columns takes.
sim_factor_covariate <- function(seed = 99, n = 400) {
  withr::local_seed(seed)
  f <- factor(sample(c("p", "q", "r", "s"), n, replace = TRUE))
  x1 <- rnorm(n)
  a <- rbinom(n, 1, plogis(-0.2 + 0.5 * x1 + 0.3 * (f == "q")))
  y <- a + 0.5 * x1 + rnorm(n)
  data.frame(f, x1, a, y, cl = rep(seq_len(40), length.out = n))
}

fit_factor_covariate <- function(dat, ps_formula, outcome_formula) {
  ps_mod <- glm(
    ps_formula,
    data = dat,
    family = binomial(),
    control = glm.control(epsilon = 1e-12, maxit = 100)
  )
  dat$wts <- wt_ate(ps_mod)
  list(
    ps_mod = ps_mod,
    outcome_mod = lm(outcome_formula, data = dat, weights = wts)
  )
}

test_that("data on any scale is solved from the structure to the accuracy rule", {
  skip_on_cran()
  dat <- sim_factor_covariate()
  base <- fit_factor_covariate(dat, a ~ x1 + f, y ~ a)
  se_of <- function(res) as.data.frame(res$estimates)$std.err
  reference <- se_of(ipw(base$ps_mod, base$outcome_mod))
  reference_clustered <- se_of(
    ipw(base$ps_mod, base$outcome_mod, .data = dat, .cluster = cl)
  )

  # Rescaling a covariate leaves the standard errors where they were, and
  # rescaling the outcome multiplies them by the same factor.
  for (scale in c(1e8, 1e-8)) {
    dat$xs <- scale * dat$x1
    dat$ys <- scale * dat$y
    covariate <- fit_factor_covariate(dat, a ~ xs + f, y ~ a)
    outcome <- fit_factor_covariate(dat, a ~ x1 + f, ys ~ a)
    for (cluster in c(FALSE, TRUE)) {
      call_ipw <- function(fits) {
        if (cluster) {
          ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)
        } else {
          ipw(fits$ps_mod, fits$outcome_mod)
        }
      }
      expected <- if (cluster) reference_clustered else reference
      run <- structured_solve_kept(call_ipw(covariate))
      expect_true(run$kept)
      expect_lte(max(abs(se_of(run$value) - expected) / expected), 1e-9)
      run <- structured_solve_kept(call_ipw(outcome))
      expect_true(run$kept)
      expect_lte(
        max(abs(se_of(run$value) / scale - expected) / expected),
        1e-9
      )
    }
  }
})

test_that("a system too poorly conditioned for the structure is left to the differenced solve", {
  skip_on_cran()
  dat <- sim_factor_covariate()
  for (shift in c(2e4, 2e5)) {
    dat$xb <- shift + dat$x1
    fits <- fit_factor_covariate(dat, a ~ xb + f, y ~ a)
    for (cluster in c(FALSE, TRUE)) {
      call_ipw <- function() {
        if (cluster) {
          ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = cl)
        } else {
          ipw(fits$ps_mod, fits$outcome_mod)
        }
      }
      new <- tryCatch(structured_solve_kept(call_ipw()), error = identity)
      old <- tryCatch(without_structured_solve(call_ipw()), error = identity)
      if (inherits(old, "error")) {
        expect_s3_class(new, class(old)[[1]])
      } else {
        expect_false(new$kept)
        expect_identical(
          ipw_numeric_content(new$value),
          ipw_numeric_content(old)
        )
      }
    }
  }
})

test_that("an uncorrected clustered reading of a fixed-effect fit matches the differenced solve", {
  dat <- sim_fixed_effects()
  fits <- fit_fixed_effects(dat)
  uncorrected <- function(code) {
    with_mocked_bindings(code, ipw_cluster_correction = function() "none")
  }
  run <- uncorrected(structured_solve_kept(
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = g)
  ))
  expect_true(run$kept)
  new <- run$value
  old <- uncorrected(without_structured_solve(
    ipw(fits$ps_mod, fits$outcome_mod, .data = dat, .cluster = g)
  ))
  expect_null(new$fit@applied_correction)
  expect_identical(new$fit@applied_correction, old$fit@applied_correction)
  expect_identical(new$fit@n_obs, old$fit@n_obs)
  expect_identical(stats::df.residual(new), stats::df.residual(old))
  expect_equal(new$fit@meat, old$fit@meat, tolerance = 1e-8)
  expect_equal(
    as.data.frame(new$estimates)$std.err,
    as.data.frame(old$estimates)$std.err,
    tolerance = 1e-6
  )
})

test_that("the structured meat of a multinomial model with clusters that cross the factor matches the full matrix", {
  skip_if_not_installed("nnet")
  dat <- sim_fixed_effects_categorical()
  dat$crossing <- rep(seq_len(4), length.out = nrow(dat))
  fits <- fit_fixed_effects_categorical(dat)
  spec <- ipw_spec_categorical(
    fits$ps_mod,
    fits$outcome_mod,
    .data = dat,
    .cluster = rlang::quo(crossing)
  )
  layout <- ipw_theta_layout(spec)
  psi <- build_ipw_psi(spec, layout)
  stacked <- ipw_attach_summed(
    ipw_cluster_psi(psi, spec$cluster),
    psi,
    spec$cluster
  )
  theta <- layout$init
  sums <- attr(stacked, "ipw_meat")(theta)
  expect_identical(sums$n_obs, 4L)
  expect_equal(
    sums$meat,
    tcrossprod(unname(stacked(theta))),
    tolerance = 1e-12
  )
})

test_that("a parameter with no clustered variance is settled at zero on the structured solve", {
  withr::local_seed(7)
  n_clusters <- 60
  size <- 8
  g <- rep(seq_len(n_clusters), each = size)
  region <- factor(
    rep(sample(c("n", "s", "e", "w"), n_clusters, TRUE), each = size)
  )
  x <- rnorm(n_clusters * size)
  xbar <- ave(x, g)
  u <- rnorm(n_clusters)[g]
  # The exposure is shared within each cluster, so the coefficient on a unit
  # covariate beside its own cluster mean is 0 in every sample.
  a <- rep(
    rbinom(
      n_clusters,
      1,
      plogis(
        0.9 *
          tapply(x, g, mean) +
          0.4 * (tapply(as.integer(region), g, mean) > 2)
      )
    ),
    each = size
  )
  y <- a + 0.5 * x + u + rnorm(n_clusters * size)
  dat <- data.frame(g, region, x, xbar, a, y)
  ps_mod <- glm(a ~ x + xbar + region, data = dat, family = binomial())
  outcome_mod <- lm(y ~ a, data = dat, weights = wt_ate(ps_mod))

  run <- structured_solve_kept(
    ipw(ps_mod, outcome_mod, .data = dat, .cluster = g)
  )
  expect_true(run$kept)
  old <- without_structured_solve(
    ipw(ps_mod, outcome_mod, .data = dat, .cluster = g)
  )
  variance <- run$value$fit@variance
  expect_true(all(variance["x", ] == 0))
  expect_true(all(variance[, "x"] == 0))
  expect_identical(variance["x", ], old$fit@variance["x", ])
  expect_equal(
    as.data.frame(run$value$estimates)$std.err,
    as.data.frame(old$estimates)$std.err,
    tolerance = 1e-6
  )
})
