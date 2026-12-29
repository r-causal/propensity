# M-estimation for a continuous exposure on data far from zero beside its
# spread
#
# The stacked system for a continuous exposure holds two designs with an
# intercept next to a column that can sit far from zero: the dose model's
# `(1, x, ...)` and the marginal structural model's `(1, a, ...)`. When the
# system was solved in the coordinates the models were fit in, a dose near 1e6
# that varied by 1 left the derivatives of the system singular to working
# precision, and the standard errors came back wrong by orders of magnitude.
# `ipw()` solves the system on standardized data instead and reads the fit back
# exactly. These
# tests pin the map between the two systems, and that the reported effect and
# its standard error do not depend on where the dose, a covariate, or the
# outcome sits or on the units it is measured in.

# ---- data and moves -----------------------------------------------------------

continuous_scale_data <- function(seed = 5, n = 300) {
  withr::local_seed(seed)
  d <- data.frame(
    x = rnorm(n),
    z = rnorm(n),
    v = rbinom(n, 1, 0.5),
    f = factor(sample(c("p", "q", "r"), n, replace = TRUE))
  )
  d$a <- 3 + 0.5 * d$x + 0.3 * d$v + 0.2 * d$z + rnorm(n)
  d$yc <- rnorm(n, 0.5 * d$a + d$x)
  d$yb <- rbinom(n, 1, plogis(0.4 * (d$a - 3) + 0.5 * d$x))
  d
}

# The dose becomes `sa * a + ma`, the covariate `x` becomes `sx * x + mx`, and
# the continuous outcome becomes `yc + my`.
continuous_move <- function(d, ma = 0, sa = 1, mx = 0, sx = 1, my = 0) {
  d$a <- sa * d$a + ma
  d$x <- sx * d$x + mx
  d$yc <- d$yc + my
  d
}

# The same stored values moved back. A fit on these reads exactly the rounded
# values the fit on the moved data reads, so comparing the two measures the
# solve rather than the rounding of the inputs.
continuous_move_back <- function(d, ma = 0, sa = 1, mx = 0, sx = 1, my = 0) {
  d$a <- (d$a - ma) / sa
  d$x <- (d$x - mx) / sx
  d$yc <- d$yc - my
  d
}

continuous_scale_weights <- function(...) {
  withr::with_options(list(propensity.quiet = TRUE), wt_ate(...))
}

# The smoothing parameter of the additive dose model is fixed so that the fits
# on the moved data and on the data moved back carry the same penalty. Left to
# REML, the fit on a covariate and dose scaled by 1e-3 settles on a smoothing
# parameter of 1138 where the fit at the original scale settles on 3076, and
# the two are then different models of the dose rather than one model solved
# twice. The robust fit is iterated to a far tighter tolerance than its default,
# so that its coefficients are the root of the score `ipw()` stacks rather than
# the point the iteration stopped at, and the estimate is the outcome model's
# own coefficient.
continuous_scale_ps <- function(d, kind = "lm") {
  switch(
    kind,
    lm = lm(a ~ x + v, data = d),
    glm = glm(a ~ x + v, data = d),
    rlm = MASS::rlm(a ~ x + v, data = d, acc = 1e-10, maxit = 200),
    gam = mgcv::gam(a ~ s(x) + v, data = d, sp = 10)
  )
}

# The models `ipw()` is given, as a function of the data. Each returns the
# dose model, the weighted outcome model, and the `.data` the call passes.
continuous_scale_models <- function(
  ps = function(d) continuous_scale_ps(d),
  weights = function(ps, d) continuous_scale_weights(ps),
  outcome = function(d) lm(yc ~ a, data = d, weights = w),
  with_data = FALSE
) {
  function(d) {
    wt_mod <- ps(d)
    d$w <- weights(wt_mod, d)
    list(
      wt_mod = wt_mod,
      outcome_mod = outcome(d),
      .data = if (with_data) d
    )
  }
}

continuous_scale_ipw <- function(models) {
  ipw(models$wt_mod, models$outcome_mod, .data = models$.data)
}

# Where the dose or the covariate is so far from zero beside its spread that
# the fitting function itself cannot tell its column from the intercept.
continuous_scale_ratio <- function(d) {
  columns <- d[c("a", "x")]
  max(abs(colMeans(columns)) / vapply(columns, stats::sd, numeric(1)))
}

# One cell of the grid: the fit on the moved data against the fit on the same
# values moved back. The coefficient of the dose is compared after undoing the
# scale of the dose, which a slope carries as `1 / sa` and the coefficient of
# a square as `1 / sa^2`; a shift changes neither. Intercepts and the
# component covariances are not invariant, so they are checked only for being
# finite.
#
# The two fits differ by the rounding of two well-conditioned solves in
# different coordinates, and deli differentiates by central differences with
# steps near 1e-9, so standard errors agree to about 1e-8 and no better. The
# tolerance leaves room above that for another linear algebra library.
expect_continuous_scale_cell <- function(
  make_models,
  base,
  moves,
  label,
  row = 1,
  power = 1,
  tolerance = 1e-7
) {
  moved <- do.call(continuous_move, c(list(base), moves))
  back <- do.call(continuous_move_back, c(list(moved), moves))
  ratio <- continuous_scale_ratio(moved)

  models <- tryCatch(make_models(moved), error = function(e) e)
  if (inherits(models, "error")) {
    # `MASS::rlm()` refuses a design it finds singular before `ipw()` sees it.
    expect_match(conditionMessage(models), "singular", label = label)
    expect_gt(ratio, 1e6, label = label)
    return(invisible())
  }
  # A fit that dropped a column is refused by `ipw()` here as it is anywhere
  # else. That happens only far past a mean a million times the spread, where
  # the fitting function can no longer tell the column from the intercept.
  dropped <- anyNA(stats::coef(models$wt_mod)) ||
    anyNA(stats::coef(models$outcome_mod))
  if (dropped) {
    expect_gt(ratio, 1e6, label = label)
    expect_error(
      continuous_scale_ipw(models),
      class = "propensity_ipw_rank_error"
    )
    return(invisible())
  }

  got <- expect_no_warning(continuous_scale_ipw(models))
  expect_continuous_scale_own_coefficients(got, models$outcome_mod, label)
  want <- continuous_scale_ipw(make_models(back))
  unit <- (if (is.null(moves$sa)) 1 else moves$sa)^power

  expect_equal(
    unit * got$estimates$estimate[[row]],
    want$estimates$estimate[[row]],
    tolerance = tolerance,
    label = paste(label, "estimate")
  )
  expect_equal(
    unit * got$estimates$std.err[[row]],
    want$estimates$std.err[[row]],
    tolerance = tolerance,
    label = paste(label, "standard error")
  )
  expect_true(all(is.finite(got$fit@theta)), label = paste(label, "theta"))
  expect_true(
    all(is.finite(got$fit@variance)),
    label = paste(label, "variance")
  )
  expect_true(
    isSymmetric(unname(got$fit@variance), tol = sqrt(.Machine$double.eps)),
    label = paste(label, "symmetric variance")
  )
  invisible(got)
}

# The weighted outcome model sits at the root of its own score, and the
# weights `ipw()` rebuilds are the ones it was fit with, so the estimates
# `ipw()` reports are that model's own coefficients of the dose. This holds
# whatever the reference fit on the data moved back says, so it catches a
# standardization that changes the model as well as one that solves it badly.
expect_continuous_scale_own_coefficients <- function(fit, outcome_mod, label) {
  own <- stats::coef(outcome_mod)
  own <- own[intersect(c("a", "I(a^2)"), names(own))]
  expect_equal(
    fit$estimates$estimate,
    unname(own),
    tolerance = 1e-7,
    label = paste(label, "estimate against the outcome model")
  )
}

# The moves of the grid: offsets from 0 to 1e8 by spreads from 1e-3 to 1e3, on
# the dose alone, the covariate alone, the outcome alone (offsets only), and on
# all three together.
continuous_scale_grid <- function(target) {
  offsets <- c(0, 1e2, 1e4, 1e6, 1e8)
  spreads <- c(1e-3, 1, 1e3)
  if (identical(target, "outcome")) {
    return(lapply(offsets, function(off) list(my = off)))
  }
  cells <- expand.grid(off = offsets, spread = spreads)
  lapply(seq_len(nrow(cells)), function(i) {
    off <- cells$off[[i]]
    spread <- cells$spread[[i]]
    switch(
      target,
      dose = list(ma = off, sa = spread),
      covariate = list(mx = off, sx = spread),
      all = list(ma = off, sa = spread, mx = -off, sx = spread, my = off)
    )
  })
}

continuous_scale_label <- function(kind, target, moves) {
  paste0(
    kind,
    ", ",
    target,
    " moved by ",
    paste(names(moves), format(unlist(moves)), sep = " = ", collapse = ", ")
  )
}

# ---- the map between the two systems --------------------------------------

# The standardized equations are the original ones with their parameters
# moved through `theta = c + T phi` and their rows combined by `R`. Checked at
# values away from the root, on data near zero where the original equations
# are trustworthy, this pins every block of the map without trusting a solve.
expect_continuous_scale_map <- function(wt_mod, outcome_mod, label) {
  expect_continuous_scale_spec_map(
    ipw_spec_continuous(wt_mod, outcome_mod),
    label
  )
}

expect_continuous_scale_spec_map <- function(spec, label) {
  layout <- ipw_theta_layout(spec)
  psi <- build_ipw_psi(spec, layout)
  std <- ipw_continuous_standardize(spec, layout)
  expect_false(is.null(std), label = label)
  layout_s <- ipw_theta_layout(std$spec)
  psi_s <- build_ipw_psi(std$spec, layout_s)
  p <- length(layout$init)

  expect_equal(
    std$shift + drop(std$T %*% layout_s$init),
    unname(layout$init),
    tolerance = 1e-12,
    ignore_attr = "names",
    label = paste(label, "starting values")
  )
  expect_equal(
    std$T %*% std$T_inv,
    diag(p),
    tolerance = 1e-10,
    ignore_attr = TRUE,
    label = paste(label, "inverse of T")
  )
  expect_equal(
    std$R %*% std$R_inv,
    diag(p),
    tolerance = 1e-10,
    ignore_attr = TRUE,
    label = paste(label, "inverse of R")
  )

  withr::local_seed(1)
  phi <- layout_s$init + rnorm(p, sd = 0.02)
  rows_s <- psi_s(phi)
  rows <- std$R %*% psi(std$shift + drop(std$T %*% phi))
  gap <- max(abs(rows_s - rows) / (abs(rows) + 1e-8 * max(abs(rows))))
  expect_lt(gap, 1e-8, label = paste(label, "rows"))
  invisible(std)
}

continuous_map_data <- function() {
  d <- continuous_scale_data()
  d$x <- 2 * d$x + 1
  d$yc <- d$yc + 2
  d
}

test_that("the standardized continuous system is the original one moved by an exact map", {
  d <- continuous_map_data()
  ps <- lm(a ~ x + v, data = d)
  cases <- list(
    "marginal numerator" = continuous_scale_weights(ps),
    "unstabilized, laplace density" = continuous_scale_weights(
      ps,
      stabilize = FALSE,
      .density = dens_laplace()
    ),
    "t density" = continuous_scale_weights(ps, .density = dens_t(5)),
    "numerator score" = continuous_scale_weights(
      ps,
      stabilization_score = stats::dnorm(d$a, mean(d$a), stats::sd(d$a))
    )
  )
  for (case in names(cases)) {
    d$w <- cases[[case]]
    expect_continuous_scale_map(
      ps,
      lm(yc ~ a + I(a^2), data = d, weights = w),
      case
    )
  }

  d$w <- continuous_scale_weights(ps)
  expect_continuous_scale_map(
    ps,
    glm(yb ~ a, data = d, weights = w, family = quasibinomial()),
    "binomial outcome"
  )

  intercept_free <- lm(a ~ 0 + x + v, data = d)
  d$w <- continuous_scale_weights(intercept_free)
  expect_continuous_scale_map(
    intercept_free,
    lm(yc ~ a, data = d, weights = w),
    "dose model with no intercept"
  )
})

test_that("the map holds for every numerator, density, and dose model the route stacks", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  skip_if_not_installed("mgcv")
  d <- continuous_map_data()
  ps <- lm(a ~ x + v, data = d)

  weights <- list(
    "integrated numerator" = function(ps) {
      continuous_scale_weights(ps, numerator = "integrated")
    },
    "numerator model" = function(ps) {
      continuous_scale_weights(ps, stabilize = lm(a ~ v, data = d))
    },
    "gam numerator model" = function(ps) {
      continuous_scale_weights(
        ps,
        stabilize = mgcv::gam(a ~ s(z, k = 5), data = d, sp = 2)
      )
    },
    "t density, root mean square scale" = function(ps) {
      continuous_scale_weights(ps, .density = dens_t(5, "rms"))
    },
    "custom density" = function(ps) {
      continuous_scale_weights(
        ps,
        .density = dens_fn(function(z) stats::dlogis(z))
      )
    },
    "fixed sigma" = function(ps) continuous_scale_weights(ps, .sigma = 1.1)
  )
  for (case in names(weights)) {
    d$w <- weights[[case]](ps)
    expect_continuous_scale_map(
      ps,
      lm(yc ~ a + v + z, data = d, weights = w),
      case
    )
  }

  dose_models <- list(
    "factor without an intercept" = lm(a ~ 0 + f + x, data = d),
    "raw polynomial and interaction" = lm(
      a ~ poly(x, 2, raw = TRUE) * v,
      data = d
    ),
    "glm, identity link" = glm(a ~ x + v, data = d),
    "glm, log link" = glm(
      a ~ x + v,
      data = d,
      family = gaussian("log"),
      start = c(log(mean(d$a)), 0, 0)
    ),
    "rlm, huber" = MASS::rlm(a ~ x + v, data = d),
    "rlm, bisquare" = MASS::rlm(a ~ x + v, data = d, psi = MASS::psi.bisquare),
    "rlm, hampel" = MASS::rlm(a ~ x + v, data = d, psi = MASS::psi.hampel),
    "gam" = mgcv::gam(a ~ s(x) + v, data = d, method = "REML"),
    "gam, two smooths" = mgcv::gam(
      a ~ s(x) + s(z) + v,
      data = d,
      method = "REML"
    ),
    "gam, log link" = mgcv::gam(
      a ~ s(x) + v,
      data = d,
      family = gaussian("log")
    ),
    # Two designs that are rank deficient without their penalty: the random
    # effect's columns sum to the intercept, and so do the factor smooth's.
    "gam, random effect" = mgcv::gam(a ~ s(f, bs = "re") + x, data = d, sp = 5),
    "gam, factor smooth" = mgcv::gam(
      a ~ s(x, f, bs = "fs", k = 4),
      data = d,
      method = "REML"
    )
  )
  for (case in names(dose_models)) {
    dose_model <- dose_models[[case]]
    d$w <- continuous_scale_weights(dose_model)
    expect_continuous_scale_map(
      dose_model,
      lm(yc ~ a, data = d, weights = w),
      case
    )
  }
})

test_that("standardization is left out where it does not apply", {
  expect_null(ipw_continuous_standardize(list(exposure_type = "binary"), NULL))

  # A design holding a value that is not finite cannot be decomposed, and the
  # system is solved as it is.
  d <- continuous_map_data()
  ps <- lm(a ~ x + v, data = d)
  d$w <- continuous_scale_weights(ps)
  spec <- ipw_spec_continuous(ps, lm(yc ~ a, data = d, weights = w))
  layout <- ipw_theta_layout(spec)
  spec$outcome$X[1, 2] <- Inf
  expect_null(ipw_continuous_standardize(spec, layout))

  # A design with more columns than rows, and an unpenalized design that is rank
  # deficient, have no unique fit for a standardized one to reproduce. A square
  # design, which fits every response exactly, is the boundary and is left out
  # too.
  withr::local_seed(3)
  expect_null(ipw_standardize_design(matrix(rnorm(6), 2, 3)))
  expect_null(ipw_standardize_design(matrix(rnorm(9), 3, 3)))
  x <- rnorm(50)
  expect_null(ipw_standardize_design(cbind(1, x, 2 * x)))
})

test_that("a penalized design that is rank deficient is standardized over its rank", {
  withr::local_seed(3)
  n <- 50
  x <- rnorm(n)
  f <- factor(sample(c("p", "q", "r"), n, replace = TRUE))
  X <- cbind(1, stats::model.matrix(~ 0 + f), x)
  design <- ipw_standardize_design(X, penalized = TRUE)
  expect_false(is.null(design))
  p <- ncol(X)

  # One direction of the coefficients is invisible to the design, and the
  # basis carries the column space in the others.
  empty <- colSums(design$X^2) == 0
  expect_equal(sum(empty), 1)
  expect_equal(
    crossprod(design$X),
    diag(ifelse(empty, 0, n)),
    tolerance = 1e-10,
    ignore_attr = TRUE
  )
  expect_equal(X %*% design$G, design$X, tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(design$G %*% design$Ginv, diag(p), tolerance = 1e-10)
  expect_equal(design$Ginv %*% design$G, diag(p), tolerance = 1e-10)

  # The triangular solves agree with the matrices they stand in for.
  v <- rnorm(p)
  expect_equal(ipw_design_apply_g(design, v), drop(design$G %*% v))
  X2 <- X[1:7, ]
  expect_equal(
    ipw_design_rows(design, X2),
    X2 %*% design$G,
    tolerance = 1e-10,
    ignore_attr = TRUE
  )

  # The constant is the intercept column's, exactly, so a penalty on the
  # factor's columns alone leaves it untouched.
  expect_equal(design$constant, c(1, rep(0, p - 1)))
  expect_equal(
    drop(design$X %*% design$e),
    rep(1, n),
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
  expect_true(ipw_penalty_spares_constant(diag(c(0, 1, 1, 1, 0)), design))
  expect_false(ipw_penalty_spares_constant(diag(p), design))
})

test_that("the dose is not centered where a design only nearly spans the constant", {
  # A covariate near 1e9 that varies by 1, in a dose model with no intercept,
  # nearly plays the intercept's part. Centering the dose there would move
  # every residual by the dose's mean times what the covariate misses of the
  # constant, which at a dose near 1e6 moved the estimate in its fourth digit.
  d <- continuous_scale_data()
  d$x <- d$x + 1e9
  design <- ipw_standardize_design(stats::model.matrix(~ 0 + x + v, d))
  expect_null(design$e)
  expect_null(design$constant)

  skip_on_cran()
  for (offset in c(1e3, 1e6)) {
    moved <- d
    moved$a <- moved$a + offset
    ps <- lm(a ~ 0 + x + v, data = moved)
    moved$w <- continuous_scale_weights(ps)
    outcome_mod <- lm(yc ~ a, data = moved, weights = w)
    fit <- expect_no_warning(ipw(ps, outcome_mod))
    expect_continuous_scale_own_coefficients(
      fit,
      outcome_mod,
      paste("dose plus", offset)
    )
  }
})

test_that("a dummy-coded design with no intercept spans the constant at a small n", {
  # The dummies sum to the constant, so the design spans it exactly. At a dozen
  # rows the projection of the constant onto the standardized basis can miss by
  # more than the number of rows times machine epsilon, and these seeds do so
  # for a covariate with a mean away from zero. A bound that refuses them would
  # leave the dose uncentered for a model that has an exact constant.
  for (seed in c(474, 754, 1043, 1072)) {
    withr::local_seed(seed)
    n <- 12
    f <- factor(
      sample(c("a", "b", "c"), n, replace = TRUE),
      levels = c("a", "b", "c")
    )
    x <- rnorm(n, 5, 2)
    a <- rnorm(n)
    X <- stats::model.matrix(lm(a ~ 0 + f + x))
    design <- ipw_standardize_design(X)
    expect_false(is.null(design$e), info = paste("seed", seed))
    expect_equal(
      drop(X %*% design$constant),
      rep(1, n),
      ignore_attr = "names",
      info = paste("seed", seed)
    )
  }

  for (n in c(15, 20)) {
    withr::local_seed(n)
    f <- factor(rep(c("a", "b", "c"), length.out = n))
    X <- stats::model.matrix(lm(rnorm(n) ~ 0 + f + rnorm(n, 5, 2)))
    expect_false(is.null(ipw_standardize_design(X)$e))
  }
})

test_that("a penalty that does not spare the constant leaves the dose uncentered", {
  skip_if_not_installed("mgcv")
  d <- continuous_map_data()
  ps <- mgcv::gam(a ~ s(x) + v, data = d, sp = 10)
  d$w <- continuous_scale_weights(ps)
  spec <- ipw_spec_continuous(ps, lm(yc ~ a, data = d, weights = w))

  # Penalizing the intercept makes a shift of the dose a different model, so
  # the dose is scaled but not centered, and the map still holds.
  spec$ps$penalty[1, 1] <- 1
  std <- expect_continuous_scale_spec_map(spec, "penalized intercept")
  expect_equal(std$spec$exposure, spec$exposure / stats::sd(spec$exposure))
})

test_that("the component covariances match the direct solve on data near zero", {
  d <- continuous_map_data()
  ps <- lm(a ~ x + v, data = d)
  d$w <- continuous_scale_weights(ps)
  outcome_mod <- lm(yc ~ a + v, data = d, weights = w)
  fit <- ipw(ps, outcome_mod)

  spec <- ipw_spec_continuous(ps, outcome_mod)
  layout <- ipw_theta_layout(spec)
  direct <- ipw_solve_scaled(
    function() build_ipw_psi(spec, layout),
    layout$init
  )
  vc <- stats::vcov(direct$fit)
  expect_equal(
    stats::vcov(fit$wt_mod),
    ipw_component_vcov(vc, layout, "ps"),
    tolerance = 1e-6,
    ignore_attr = TRUE
  )
  expect_equal(
    stats::vcov(fit$outcome_mod),
    ipw_component_vcov(vc, layout, "out"),
    tolerance = 1e-6,
    ignore_attr = TRUE
  )
})

# ---- the grid ---------------------------------------------------------------

test_that("an lm dose model gives the same inference wherever the data sit", {
  skip_on_cran()
  base <- continuous_scale_data()
  make_models <- continuous_scale_models()
  for (target in c("dose", "covariate", "outcome", "all")) {
    for (moves in continuous_scale_grid(target)) {
      expect_continuous_scale_cell(
        make_models,
        base,
        moves,
        continuous_scale_label("lm", target, moves)
      )
    }
  }
})

test_that("glm, rlm, and gam dose models give the same inference wherever the data sit", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  skip_if_not_installed("mgcv")
  base <- continuous_scale_data()
  for (kind in c("glm", "rlm", "gam")) {
    make_models <- continuous_scale_models(
      ps = function(d) continuous_scale_ps(d, kind)
    )
    for (moves in continuous_scale_grid("all")) {
      expect_continuous_scale_cell(
        make_models,
        base,
        moves,
        continuous_scale_label(kind, "all", moves)
      )
    }
  }
})

test_that("additive dose models that need their penalty to be identified give the same inference far from zero", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  base <- continuous_scale_data()
  # A shift of the dose is absorbed by the unpenalized intercept, so REML
  # settles on the same smoothing parameters for the data moved and moved
  # back, and the two are the same model.
  dose_models <- list(
    "gam, random effect, fixed sp" = function(d) {
      mgcv::gam(a ~ s(f, bs = "re") + x, data = d, sp = 5)
    },
    "gam, random effect, REML" = function(d) {
      mgcv::gam(a ~ s(f, bs = "re") + x, data = d, method = "REML")
    },
    "gam, factor smooth" = function(d) {
      mgcv::gam(a ~ s(x, f, bs = "fs", k = 4), data = d, method = "REML")
    }
  )
  for (case in names(dose_models)) {
    for (offset in c(1e4, 1e6)) {
      expect_continuous_scale_cell(
        continuous_scale_models(ps = dose_models[[case]]),
        base,
        list(ma = offset),
        paste(case, "dose plus", offset)
      )
    }
  }
})

# ---- every variant at one hard point ----------------------------------------

test_that("every weight and model the route stacks gives the same inference far from zero", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  skip_if_not_installed("mgcv")
  base <- continuous_scale_data()
  far <- list(ma = 1e6, mx = 1e6, my = 1e6)
  lm_ps <- function(d) lm(a ~ x + v, data = d)

  variants <- list(
    "unstabilized" = continuous_scale_models(
      weights = function(ps, d) continuous_scale_weights(ps, stabilize = FALSE)
    ),
    "integrated numerator" = continuous_scale_models(
      weights = function(ps, d) {
        continuous_scale_weights(ps, numerator = "integrated")
      }
    ),
    "integrated numerator with .data" = continuous_scale_models(
      weights = function(ps, d) {
        continuous_scale_weights(ps, numerator = "integrated")
      },
      with_data = TRUE
    ),
    "numerator model" = continuous_scale_models(
      weights = function(ps, d) {
        continuous_scale_weights(ps, stabilize = lm(a ~ v, data = d))
      },
      outcome = function(d) lm(yc ~ a + v, data = d, weights = w)
    ),
    # The smoothing parameter is fixed so that both fits carry the same
    # penalty. Left to mgcv, the fits on the two sets of data settle on
    # different smoothing parameters, which makes them different models.
    "gam numerator model" = continuous_scale_models(
      weights = function(ps, d) {
        continuous_scale_weights(
          ps,
          stabilize = mgcv::gam(a ~ s(x, k = 5), data = d, sp = 2)
        )
      },
      outcome = function(d) lm(yc ~ a + x, data = d, weights = w)
    ),
    "numerator score" = continuous_scale_models(
      weights = function(ps, d) {
        continuous_scale_weights(
          ps,
          stabilization_score = stats::dnorm(d$a, mean(d$a), stats::sd(d$a))
        )
      }
    ),
    "t density" = continuous_scale_models(
      weights = function(ps, d) {
        continuous_scale_weights(ps, .density = dens_t(5))
      }
    ),
    "t density, root mean square scale" = continuous_scale_models(
      weights = function(ps, d) {
        continuous_scale_weights(ps, .density = dens_t(5, "rms"))
      }
    ),
    "laplace density" = continuous_scale_models(
      weights = function(ps, d) {
        continuous_scale_weights(ps, .density = dens_laplace())
      }
    ),
    "fixed sigma" = continuous_scale_models(
      weights = function(ps, d) continuous_scale_weights(ps, .sigma = 1.1)
    ),
    "binomial outcome" = continuous_scale_models(
      outcome = function(d) {
        glm(yb ~ a, data = d, weights = w, family = quasibinomial())
      }
    ),
    "spline by factor covariates" = continuous_scale_models(
      ps = function(d) lm(a ~ splines::ns(x, 3) * f, data = d)
    ),
    "covariate in the outcome model" = continuous_scale_models(
      outcome = function(d) lm(yc ~ a + v, data = d, weights = w)
    ),
    "rlm, bisquare" = continuous_scale_models(
      ps = function(d) {
        MASS::rlm(
          a ~ x + v,
          data = d,
          psi = MASS::psi.bisquare,
          acc = 1e-10,
          maxit = 200
        )
      }
    ),
    "gam, two smooths" = continuous_scale_models(
      ps = function(d) {
        mgcv::gam(a ~ s(x) + s(z) + v, data = d, method = "REML")
      }
    )
  )
  for (variant in names(variants)) {
    expect_continuous_scale_cell(variants[[variant]], base, far, variant)
  }

  # Where moving the dose is not a change of parameters of the model (a log
  # link, a dose model with no intercept), the dose is rescaled instead.
  scaled <- list(sa = 1e3, mx = 1e6, my = 1e6)
  expect_continuous_scale_cell(
    continuous_scale_models(
      ps = function(d) {
        glm(
          a ~ x + v,
          data = d,
          family = gaussian("log"),
          start = c(log(mean(d$a)), 0, 0)
        )
      }
    ),
    base,
    scaled,
    "glm, log link",
    tolerance = 1e-6
  )
  expect_continuous_scale_cell(
    continuous_scale_models(ps = function(d) lm(a ~ 0 + x + v, data = d)),
    base,
    list(sa = 1e3, my = 1e6),
    "dose model with no intercept"
  )
  # A curve in the dose: only the coefficient of its square is unchanged by a
  # shift, so the dose is rescaled and that coefficient is compared.
  expect_continuous_scale_cell(
    continuous_scale_models(
      outcome = function(d) lm(yc ~ a + I(a^2), data = d, weights = w)
    ),
    base,
    scaled,
    "quadratic curve in the dose",
    row = 2,
    power = 2
  )
})
