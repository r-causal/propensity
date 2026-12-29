# M-estimation for a joint exposure with a dose on data far from zero beside
# its spread
#
# The two-model route with a dose stacks the dose model's rows, which are the
# continuous route's, beside the first treatment's binomial or multinomial score
# and the marginal structural model's. When that system was solved as written, a
# dose or a covariate near 1e6 that varied by 1 left the derivatives singular to
# working precision, and the standard errors came back wrong by orders of
# magnitude, or the solve stopped with a density that came out at zero. `ipw()`
# solves the system on standardized data instead and reads the fit back exactly.
# These tests pin the map between the two systems, and that the reported rows
# and their standard errors do not depend on where the dose, a covariate, or the
# outcome sits or on the units the dose is measured in.

# ---- data and moves -----------------------------------------------------------

# A binary treatment `a` and a three-level one `g`, each assigned from the
# covariates, a dose `e` that depends on both, and an outcome that reads the
# treatments, the covariates, and an interaction of two covariates.
joint_scale_data <- function(seed = 7501, n = 300) {
  withr::local_seed(seed)
  d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.5), z = rnorm(n))
  d$a <- rbinom(n, 1, plogis(0.3 * d$x1 - 0.4 * d$x2))
  eta_mid <- -0.1 + 0.5 * d$x1 + 0.3 * d$x2
  eta_hi <- -0.3 + 0.3 * d$x1 - 0.4 * d$x2
  probs <- cbind(1, exp(eta_mid), exp(eta_hi))
  probs <- probs / rowSums(probs)
  u <- stats::runif(n)
  d$g <- factor(
    c("lo", "mid", "hi")[1L + (u > probs[, 1]) + (u > probs[, 1] + probs[, 2])],
    levels = c("lo", "mid", "hi")
  )
  d$e <- 0.4 +
    0.5 * d$x1 -
    0.3 * d$x2 -
    0.8 * d$a +
    0.3 * (d$g == "mid") -
    0.4 * (d$g == "hi") +
    rnorm(n)
  d$y <- 1 +
    0.7 * d$a +
    0.2 * (d$g == "mid") +
    0.5 * d$e +
    0.4 * d$x1 +
    0.3 * d$z * d$x2 +
    rnorm(n)
  d$yb <- rbinom(n, 1, plogis(-0.4 + 0.6 * d$a + 0.4 * d$e))
  d
}

# The dose becomes `sa * e + ma`, the covariate `x1` becomes `sx * x1 + mx`,
# and the continuous outcome becomes `y + my`.
joint_move <- function(d, ma = 0, sa = 1, mx = 0, sx = 1, my = 0) {
  d$e <- sa * d$e + ma
  d$x1 <- sx * d$x1 + mx
  d$y <- d$y + my
  d
}

# The same stored values moved back. A fit on these reads exactly the rounded
# values the fit on the moved data reads, so comparing the two measures the
# solve rather than the rounding of the inputs.
joint_move_back <- function(d, ma = 0, sa = 1, mx = 0, sx = 1, my = 0) {
  d$e <- (d$e - ma) / sa
  d$x1 <- (d$x1 - mx) / sx
  d$y <- d$y - my
  d
}

joint_scale_weights <- function(expr) {
  withr::with_options(list(propensity.quiet = TRUE), expr)
}

# The first treatment's model, iterated to a far tighter tolerance than its
# default, so that its coefficients are the root of the score `ipw()` stacks
# rather than the point the iteration stopped at.
joint_scale_first <- function(d, first = "binary") {
  switch(
    first,
    binary = glm(
      a ~ x1 + x2,
      data = d,
      family = binomial(),
      control = glm.control(epsilon = 1e-14, maxit = 100)
    ),
    categorical = nnet::multinom(
      g ~ x1 + x2,
      data = d,
      trace = FALSE,
      reltol = 1e-14,
      maxit = 2000
    )
  )
}

# The dose models the registry reads. The smoothing parameter of the additive
# model is fixed so that the fits on the moved data and on the data moved back
# carry the same penalty, and the robust fit is iterated to a far tighter
# tolerance than its default, for the reason the first treatment's is.
joint_scale_dose <- function(d, kind = "lm", first = "binary") {
  treatment <- if (identical(first, "binary")) "a" else "g"
  fmla <- stats::reformulate(c(treatment, "x1", "x2"), response = "e")
  switch(
    kind,
    lm = lm(fmla, data = d),
    glm = glm(fmla, data = d),
    rlm = MASS::rlm(fmla, data = d, acc = 1e-10, maxit = 200),
    gam = mgcv::gam(
      stats::reformulate(c(treatment, "s(x1)", "x2"), response = "e"),
      data = d,
      sp = 10
    )
  )
}

# A categorical treatment's weights, built from its fitted probabilities, which
# is how `wt_ate()` weights a multinomial.
joint_scale_categorical_weights <- function(ps, d, stabilize = NULL) {
  probabilities <- unname(stats::predict(ps, type = "probs"))
  colnames(probabilities) <- ps$lev
  wt_ate(
    probabilities,
    d$g,
    exposure_type = "categorical",
    stabilize = stabilize
  )
}

# The models `ipw()` is given, as a function of the data. Each returns the
# container, the weighted outcome model, the two treatment models, and the
# `.data` the call passes. The first treatment is a name, `"binary"` or
# `"categorical"`, or a function of the data that returns a binary treatment's
# fit, the way the dose model is.
joint_scale_models <- function(
  first = "binary",
  dose = function(d) joint_scale_dose(d, first = first_kind),
  first_weights = NULL,
  dose_weights = function(ps, d) wt_ate(ps, stabilize = TRUE),
  outcome = function(d) lm(y ~ a + e + x1 + z * x2, data = d, weights = w),
  with_data = FALSE
) {
  first_fit <- if (is.function(first)) first else NULL
  first_kind <- if (is.function(first)) "binary" else first
  if (is.null(first_weights)) {
    first_weights <- if (identical(first_kind, "binary")) {
      function(ps, d) wt_ate(ps)
    } else {
      function(ps, d) joint_scale_categorical_weights(ps, d)
    }
  }
  function(d) {
    ps_first <- if (is.null(first_fit)) {
      joint_scale_first(d, first_kind)
    } else {
      first_fit(d)
    }
    ps_dose <- dose(d)
    d$w <- joint_scale_weights(wt_joint(
      first_weights(ps_first, d),
      dose_weights(ps_dose, d),
      exposure_type = c(first_kind, "continuous")
    ))
    models <- if (identical(first_kind, "binary")) {
      joint_wt_models(a = ps_first, e = ps_dose)
    } else {
      joint_wt_models(g = ps_first, e = ps_dose)
    }
    list(
      models = models,
      fits = list(ps_first, ps_dose),
      outcome_mod = outcome(d),
      .data = if (with_data) d
    )
  }
}

joint_scale_ipw <- function(models) {
  ipw(models$models, models$outcome_mod, .data = models$.data)
}

# Where the dose or the covariate is so far from zero beside its spread that
# the fitting function itself cannot tell its column from the intercept.
joint_scale_ratio <- function(d) {
  columns <- d[c("e", "x1")]
  max(abs(colMeans(columns)) / vapply(columns, stats::sd, numeric(1)))
}

# One cell of the grid: the fit on the moved data against the fit on the same
# values moved back. Each reported row is compared after undoing the scale of
# the dose, which a row carries as `1 / sa^power`: a level contrast of the
# first treatment has power 0, and the dose's slope and an interaction with the
# dose have power 1. A shift of the dose changes none of the rows compared
# here, and a move of a covariate changes no row at all.
#
# The two fits differ by the rounding of two well-conditioned solves in
# different coordinates, and deli differentiates by central differences with
# steps near 1e-9, so standard errors agree to about 1e-8 and no better. The
# tolerance leaves room above that for another linear algebra library.
#
# `convergence` says whether `ipw()` may report the first treatment's model as
# short of the root of its own score: `"none"` holds the call to no warning at
# all, `"allowed"` lets that one report through and no other, and `"required"`
# also requires it, once. A multinomial fit to a covariate far from zero is
# such a model, and the same fit near zero is not.
expect_joint_scale_cell <- function(
  make_models,
  base,
  moves,
  label,
  powers = c(0, 1),
  own = c("a", "e"),
  tolerance = 1e-7,
  convergence = c("none", "allowed", "required")
) {
  convergence <- rlang::arg_match(convergence)
  moved <- do.call(joint_move, c(list(base), moves))
  back <- do.call(joint_move_back, c(list(moved), moves))
  ratio <- joint_scale_ratio(moved)

  # `glm()` keeps a covariate near 1e8 that varies by 1e-3 rather than dropping
  # it, and then cannot settle on its coefficients. That happens only where the
  # covariate is that far from zero beside its spread.
  fitting <- new.env()
  fitting$unsettled <- FALSE
  models <- withCallingHandlers(
    make_models(moved),
    warning = function(w) {
      if (grepl("did not converge", conditionMessage(w), fixed = TRUE)) {
        fitting$unsettled <- TRUE
        invokeRestart("muffleWarning")
      }
    }
  )
  if (fitting$unsettled) {
    expect_gt(ratio, 1e10, label = label)
  }
  # A fit that dropped a column is refused by `ipw()` here as it is anywhere
  # else. That happens only far past a mean a million times the spread, where
  # the fitting function can no longer tell the column from the intercept.
  dropped <- any(vapply(models$fits, function(fit) anyNA(coef(fit)), NA)) ||
    anyNA(stats::coef(models$outcome_mod))
  if (dropped) {
    expect_gt(ratio, 1e6, label = label)
    expect_error(
      joint_scale_ipw(models),
      class = "propensity_ipw_rank_error"
    )
    return(invisible())
  }

  if (identical(convergence, "none")) {
    got <- expect_no_warning(joint_scale_ipw(models))
  } else {
    caught <- expect_no_warning(
      muffle_convergence_warning(joint_scale_ipw(models))
    )
    if (identical(convergence, "required")) {
      expect_length(caught$warnings, 1L)
    }
    got <- caught$value
  }
  # The weighted outcome model sits at the root of its own score, and the
  # weights `ipw()` rebuilds are the ones it was fit with, so the rows `ipw()`
  # reports are that model's own coefficients. This holds whatever the fit on
  # the data moved back says, so it catches a standardization that changes the
  # model as well as one that solves it badly.
  if (length(own)) {
    expect_equal(
      got$estimates$estimate,
      unname(stats::coef(models$outcome_mod)[own]),
      tolerance = tolerance,
      label = paste(label, "estimate against the outcome model")
    )
  }

  want <- joint_scale_ipw(make_models(back))
  unit <- (if (is.null(moves$sa)) 1 else moves$sa)^powers
  expect_equal(
    unit * got$estimates$estimate,
    want$estimates$estimate,
    tolerance = tolerance,
    label = paste(label, "estimates")
  )
  expect_equal(
    unit * got$estimates$std.err,
    want$estimates$std.err,
    tolerance = tolerance,
    label = paste(label, "standard errors")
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

# The moves of the grid: offsets from 0 to 1e8 by spreads from 1e-3 to 1e3, on
# the dose alone, the covariate alone, the outcome alone (offsets only), and on
# all three together.
joint_scale_grid <- function(target) {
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

joint_scale_label <- function(kind, target, moves) {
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
expect_joint_scale_map <- function(models, label) {
  spec <- ipw_spec_joint_models(
    models$models,
    models$outcome_mod,
    .data = models$.data
  )
  layout <- ipw_theta_layout(spec)
  psi <- build_ipw_psi(spec, layout)
  std <- ipw_standardize_spec(spec, layout)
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

# Data near zero, but with a dose, a covariate, and an outcome away from it,
# so that every shift in the map is exercised.
joint_map_data <- function() {
  d <- joint_scale_data()
  joint_move(d, ma = 3, sa = 2, mx = 1, sx = 2, my = 2)
}

test_that("the standardized joint system is the original one moved by an exact map", {
  d <- joint_map_data()
  expect_joint_scale_map(joint_scale_models()(d), "marginal numerators")
  expect_joint_scale_map(
    joint_scale_models(
      first_weights = function(ps, d) {
        wt_ate(ps, stabilize = glm(a ~ x2, data = d, family = binomial()))
      },
      dose_weights = function(ps, d) {
        wt_ate(ps, stabilize = lm(e ~ a + x2, data = d))
      }
    )(d),
    "numerator models for both treatments"
  )
})

test_that("the map holds for every component, numerator, and dose model the route stacks", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  skip_if_not_installed("mgcv")
  skip_if_not_installed("nnet")
  d <- joint_map_data()

  variants <- list(
    "binary numerator held at the marginal proportion" = joint_scale_models(
      first_weights = function(ps, d) wt_ate(ps, stabilize = TRUE)
    ),
    "integrated numerator" = joint_scale_models(
      dose_weights = function(ps, d) wt_ate(ps, numerator = "integrated")
    ),
    "integrated numerator with .data" = joint_scale_models(
      dose_weights = function(ps, d) wt_ate(ps, numerator = "integrated"),
      with_data = TRUE
    ),
    "numerator score" = joint_scale_models(
      dose_weights = function(ps, d) {
        wt_ate(
          ps,
          stabilization_score = stats::dnorm(d$e, mean(d$e), stats::sd(d$e))
        )
      }
    ),
    "t density" = joint_scale_models(
      dose_weights = function(ps, d) {
        wt_ate(ps, stabilize = TRUE, .density = dens_t(5))
      }
    ),
    "laplace density" = joint_scale_models(
      dose_weights = function(ps, d) {
        wt_ate(ps, stabilize = TRUE, .density = dens_laplace())
      }
    ),
    "fixed sigma" = joint_scale_models(
      dose_weights = function(ps, d) {
        wt_ate(ps, stabilize = TRUE, .sigma = 2.2)
      }
    ),
    "binomial outcome" = joint_scale_models(
      outcome = function(d) {
        glm(
          yb ~ a + e,
          data = d,
          weights = w,
          family = quasibinomial(),
          control = glm.control(epsilon = 1e-14, maxit = 200)
        )
      }
    ),
    "interaction of the treatments" = joint_scale_models(
      outcome = function(d) lm(y ~ a * e + x1, data = d, weights = w)
    ),
    "glm dose model" = joint_scale_models(
      dose = function(d) joint_scale_dose(d, "glm")
    ),
    "rlm dose model" = joint_scale_models(
      dose = function(d) joint_scale_dose(d, "rlm")
    ),
    "gam dose model" = joint_scale_models(
      dose = function(d) joint_scale_dose(d, "gam")
    ),
    "probit first treatment, cloglog numerator model" = joint_scale_models(
      first = function(d) {
        glm(
          a ~ x1 + x2,
          data = d,
          family = binomial("probit"),
          control = glm.control(epsilon = 1e-14, maxit = 100)
        )
      },
      first_weights = function(ps, d) {
        wt_ate(
          ps,
          stabilize = glm(a ~ x2, data = d, family = binomial("cloglog"))
        )
      }
    ),
    "categorical first treatment" = joint_scale_models(
      first = "categorical",
      outcome = function(d) lm(y ~ g + e + x1 + x2, data = d, weights = w)
    ),
    "categorical first treatment, numerator models" = joint_scale_models(
      first = "categorical",
      first_weights = function(ps, d) {
        joint_scale_categorical_weights(
          ps,
          d,
          stabilize = nnet::multinom(
            g ~ x2,
            data = d,
            trace = FALSE,
            reltol = 1e-14,
            maxit = 2000
          )
        )
      },
      dose_weights = function(ps, d) {
        wt_ate(ps, stabilize = lm(e ~ g + x2, data = d))
      },
      outcome = function(d) lm(y ~ g + e + x1 + x2, data = d, weights = w)
    )
  )
  for (variant in names(variants)) {
    expect_joint_scale_map(variants[[variant]](d), variant)
  }

  # A log link needs a dose that is positive everywhere.
  expect_joint_scale_map(
    joint_scale_models(
      dose = function(d) {
        glm(
          e ~ a + x1 + x2,
          data = d,
          family = gaussian("log"),
          control = glm.control(epsilon = 1e-14, maxit = 200)
        )
      }
    )(joint_move(d, ma = 20)),
    "glm dose model, log link"
  )
})

test_that("joint standardization is left out where it does not apply", {
  # Two discrete treatments hold cell means and contrasts, which have no map of
  # this kind, and are solved as they are.
  expect_null(ipw_standardize_spec(list(exposure_type = "binary"), NULL))
  expect_null(ipw_joint_models_standardize(
    list(ps = list(types = c("binary", "binary")), joint = list()),
    NULL
  ))

  # A design holding a value that is not finite cannot be decomposed, and the
  # system is solved as it is.
  models <- joint_scale_models()(joint_map_data())
  spec <- ipw_spec_joint_models(models$models, models$outcome_mod)
  layout <- ipw_theta_layout(spec)
  spec$outcome$X[1, 2] <- Inf
  expect_null(ipw_standardize_spec(spec, layout))
})

# ---- the grid ---------------------------------------------------------------

test_that("a binary treatment and an lm dose model give the same inference wherever the data sit", {
  skip_on_cran()
  base <- joint_scale_data()
  make_models <- joint_scale_models()
  for (target in c("dose", "covariate", "outcome", "all")) {
    for (moves in joint_scale_grid(target)) {
      expect_joint_scale_cell(
        make_models,
        base,
        moves,
        joint_scale_label("lm", target, moves)
      )
    }
  }
})

test_that("glm and gam dose models and a categorical treatment give the same inference wherever the data sit", {
  skip_on_cran()
  skip_if_not_installed("mgcv")
  skip_if_not_installed("nnet")
  base <- joint_scale_data()
  setups <- list(
    glm = joint_scale_models(dose = function(d) joint_scale_dose(d, "glm")),
    gam = joint_scale_models(dose = function(d) joint_scale_dose(d, "gam")),
    "categorical treatment" = joint_scale_models(
      first = "categorical",
      outcome = function(d) lm(y ~ g + e + x1 + z * x2, data = d, weights = w)
    )
  )
  # `nnet::multinom()` stops short of the root of the multinomial score, by a
  # little on data near zero and by much more with a covariate far from it, so
  # the outcome model is fit under weights from a model the stacked system then
  # solves further. Its coefficients are not what `ipw()` reports there, and
  # the fit on the data moved back is the only reference. Where the fit is far
  # enough short of that root, `ipw()` now says so.
  own <- list(
    glm = c("a", "e"),
    gam = c("a", "e"),
    "categorical treatment" = NULL
  )
  powers <- list(
    glm = c(0, 1),
    gam = c(0, 1),
    "categorical treatment" = c(0, 0, 1)
  )
  convergence <- list(
    glm = "none",
    gam = "none",
    "categorical treatment" = "allowed"
  )
  for (setup in names(setups)) {
    for (moves in joint_scale_grid("all")) {
      expect_joint_scale_cell(
        setups[[setup]],
        base,
        moves,
        joint_scale_label(setup, "all", moves),
        powers = powers[[setup]],
        own = own[[setup]],
        convergence = convergence[[setup]]
      )
    }
  }
})

# ---- every variant at one hard point ----------------------------------------

test_that("every weight and model the joint route stacks gives the same inference far from zero", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  skip_if_not_installed("nnet")
  base <- joint_scale_data()
  far <- list(ma = 1e6, mx = 1e6, my = 1e6)

  variants <- list(
    "numerator models for both treatments" = joint_scale_models(
      first_weights = function(ps, d) {
        wt_ate(
          ps,
          stabilize = glm(
            a ~ x2,
            data = d,
            family = binomial(),
            control = glm.control(epsilon = 1e-14, maxit = 100)
          )
        )
      },
      dose_weights = function(ps, d) {
        wt_ate(ps, stabilize = lm(e ~ a + x2, data = d))
      }
    ),
    "integrated numerator with .data" = joint_scale_models(
      dose_weights = function(ps, d) wt_ate(ps, numerator = "integrated"),
      with_data = TRUE
    ),
    "numerator score" = joint_scale_models(
      dose_weights = function(ps, d) {
        wt_ate(
          ps,
          stabilization_score = stats::dnorm(d$e, mean(d$e), stats::sd(d$e))
        )
      }
    ),
    "t density" = joint_scale_models(
      dose_weights = function(ps, d) {
        wt_ate(ps, stabilize = TRUE, .density = dens_t(5))
      }
    ),
    "fixed sigma" = joint_scale_models(
      dose_weights = function(ps, d) {
        wt_ate(ps, stabilize = TRUE, .sigma = 1.1)
      }
    ),
    "rlm dose model" = joint_scale_models(
      dose = function(d) joint_scale_dose(d, "rlm")
    ),
    "categorical treatment, numerator models" = joint_scale_models(
      first = "categorical",
      first_weights = function(ps, d) {
        joint_scale_categorical_weights(
          ps,
          d,
          stabilize = nnet::multinom(
            g ~ x2,
            data = d,
            trace = FALSE,
            reltol = 1e-14,
            maxit = 2000
          )
        )
      },
      dose_weights = function(ps, d) {
        wt_ate(ps, stabilize = lm(e ~ g + x2, data = d))
      },
      outcome = function(d) lm(y ~ g + e + x1 + x2, data = d, weights = w)
    )
  )
  # A multinomial's own fit is not at the root of its score (see the grid
  # above), so its outcome model's coefficients are not compared. This far from
  # zero `ipw()` says so, once.
  categorical <- "categorical treatment, numerator models"
  for (variant in names(variants)) {
    expect_joint_scale_cell(
      variants[[variant]],
      base,
      far,
      variant,
      powers = if (identical(variant, categorical)) c(0, 0, 1) else c(0, 1),
      own = if (identical(variant, categorical)) NULL else c("a", "e"),
      convergence = if (identical(variant, categorical)) "required" else "none"
    )
  }

  # A binomial outcome, and an interaction of the treatments, whose level
  # contrast is evaluated at a dose of zero: the dose is rescaled rather than
  # shifted, which moves that point nowhere.
  scaled <- list(sa = 1e3, mx = 1e6)
  expect_joint_scale_cell(
    joint_scale_models(
      outcome = function(d) {
        glm(
          yb ~ a + e,
          data = d,
          weights = w,
          family = quasibinomial(),
          control = glm.control(epsilon = 1e-14, maxit = 200)
        )
      }
    ),
    base,
    scaled,
    "binomial outcome"
  )
  expect_joint_scale_cell(
    joint_scale_models(
      outcome = function(d) lm(y ~ a * e + x1, data = d, weights = w)
    ),
    base,
    c(scaled, my = 1e6),
    "interaction of the treatments",
    powers = c(0, 1, 1),
    own = c("a", "e", "a:e")
  )
})
