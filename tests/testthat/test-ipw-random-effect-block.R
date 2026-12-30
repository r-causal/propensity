skip_on_cran()
skip_if_not_installed("mgcv")

# Tests for `ipw()` with a propensity score model whose random effects give
# each cluster a block of coefficients: a random intercept with a random slope,
# intercepts of wards nested in hospitals, and a factor-smooth. Each penalty of
# those terms is a variance parameter, and the stack has a row for each, read
# cluster by cluster. The rows are compared with the derivatives of each
# cluster's likelihood, with those of the whole data's criterion written with
# dense matrices, and with those of mgcv's own criterion, and the results of
# `ipw()` with the stacks of `helper-random-effect-block.R`.

# ---- the shapes --------------------------------------------------------------

# Every refusal of a model with a random effect carries the classes of the
# refusals that came before it, beside its own.
expect_re_refusal <- function(expr, class) {
  err <- expect_error(expr, class = class)
  if (is.null(err)) {
    return(invisible(err))
  }
  expect_true(
    all(
      inherits(
        err,
        c(
          "propensity_ipw_se_method_unavailable_error",
          "propensity_method_error"
        ),
        which = TRUE
      ) >
        0
    )
  )
  invisible(err)
}

# The right-hand sides of the block models, and the data each is fit to. The
# seeds put every variance of each fit in the interior, with no warning from
# mgcv. The factor-smooth needs clusters with a curve of their own and more
# units, or its smoothing parameters are at the boundary.
re_block_shapes <- function() {
  list(
    slope = ~ x + s(g, bs = "re") + s(g, x, bs = "re"),
    by_slope = ~ x + s(g, bs = "re") + s(g, by = x, bs = "re"),
    nested = ~ x + s(g, bs = "re") + s(ward, bs = "re"),
    fs = ~ s(x, g, bs = "fs", k = 5)
  )
}

re_block_data <- function(shape, response = "z") {
  dose <- identical(response, "dose")
  if (identical(shape, "fs")) {
    sim_re_block(if (dose) 4 else 2, sizes = 20, wiggle_sd = 1)
  } else if (dose) {
    sim_re_block(3)
  } else {
    sim_re_block(1)
  }
}

# A block model of `response` fit to a tight tolerance, so that the rows at
# the seed are at their root to within the precision the tests ask of them.
re_block_fit <- function(
  dat,
  rhs,
  response = "dose",
  method = "REML",
  ...,
  control = mgcv::gam.control(newton = list(conv.tol = 1e-10))
) {
  binary <- identical(response, "z")
  mgcv::gam(
    stats::update(rhs, stats::as.formula(paste(response, "~ ."))),
    data = dat,
    method = method,
    family = if (binary) stats::binomial() else stats::gaussian(),
    control = control,
    ...
  )
}

# The penalty of the shared columns in the form the stack reads it: the
# matrix, a root of it, its rank, and an orthonormal basis of its range.
re_block_penalty <- function(S) {
  p <- ncol(S)
  if (!any(S != 0)) {
    return(list(
      lambda = NA_real_,
      S = S,
      root = matrix(0, 0L, p),
      rank = 0L,
      range = matrix(0, p, 0L)
    ))
  }
  decomposition <- eigen(S, symmetric = TRUE)
  values <- decomposition$values
  keep <- values > 1e-10 * max(values)
  list(
    lambda = NA_real_,
    S = S,
    root = sqrt(pmax(values, 0)) * t(decomposition$vectors),
    rank = sum(keep),
    range = decomposition$vectors[, keep, drop = FALSE]
  )
}

# The block statistics of a fit read from its pieces, for the gaussian or the
# logistic rows.
re_block_dose_stats <- function(pieces, dat, aliased = 0L) {
  layout <- ipw_re_local_layout(pieces$Z, as.integer(dat$g), pieces$term)
  ipw_re_gaussian_local_stats(
    pieces$X,
    dat$dose,
    layout,
    aliased,
    re_block_penalty(pieces$S)
  )
}

re_block_binary_stats <- function(pieces, dat) {
  layout <- ipw_re_local_layout(pieces$Z, as.integer(dat$g), pieces$term)
  ipw_re_binary_local_stats(
    pieces$X,
    dat$z,
    layout,
    penalty = re_block_penalty(pieces$S)
  )
}

# Variances away from the fit's, so that no comparison is made only at a
# root.
re_block_displace <- function(v) v * rep_len(c(1.3, 0.8, 1.1), length(v))

expect_re_dose_matches_block <- function(result, hand, tolerance = 1e-6) {
  expect_equal(
    result$estimates$estimate[[1]],
    hand$slope,
    tolerance = tolerance
  )
  expect_equal(
    result$estimates$std.err[[1]],
    hand$slope_se,
    tolerance = tolerance
  )
}

expect_re_binary_matches_block <- function(result, hand, tolerance = 1e-6) {
  effect <- re_effect_row(result)
  expect_equal(effect$estimate, hand$effect, tolerance = tolerance)
  expect_equal(effect$std.err, hand$effect_se, tolerance = tolerance)
}

# ---- the rows of one cluster -------------------------------------------------

test_that("the gaussian block rows are the derivatives of each cluster's likelihood", {
  shapes <- re_block_shapes()
  for (shape in names(shapes)) {
    dat <- re_block_data(shape, "dose")
    fit <- re_block_fit(dat, shapes[[shape]], "dose", "ML")
    pieces <- re_block_pieces(fit)
    group <- as.integer(dat$g)
    stats <- re_block_dose_stats(pieces, dat)
    p <- ncol(pieces$X)
    K <- length(pieces$lambda)
    beta <- 0.9 * unname(stats::coef(fit)[-pieces$cols])
    v <- re_block_displace(unname(fit$sig2 / pieces$lambda))
    sigma2 <- 1.1 * fit$sig2

    rows <- ipw_re_gaussian_local_scores(stats, beta, v, sigma2, NA)$rows
    expect_identical(dim(rows), c(nlevels(dat$g), p + K + 1L), label = shape)
    for (j in c(1L, 7L)) {
      in_j <- group == j
      cols <- re_block_cluster_cols(pieces$Z, group, j)
      Xj <- pieces$X[in_j, , drop = FALSE]
      Zj <- pieces$Z[in_j, cols, drop = FALSE]
      term_j <- pieces$term[cols]
      loglik <- function(theta) {
        r <- dat$dose[in_j] - as.vector(Xj %*% theta[seq_len(p)])
        re_block_loglik(r, Zj, theta[p + term_j], theta[[p + K + 1L]])
      }
      expect_equal(
        rows[j, ],
        re_block_gradient(loglik, c(beta, v, sigma2)),
        tolerance = 1e-6,
        label = paste(shape, j)
      )
    }

    # The predicted coefficients are each cluster's best linear predictor.
    effects <- ipw_re_gaussian_local_scores(stats, beta, v, sigma2, NA)$effects
    expect_equal(
      effects,
      re_block_dose_rows(
        beta,
        v,
        sigma2,
        dat$dose,
        pieces$X,
        pieces$Z,
        pieces$term,
        group,
        NA
      )$blup,
      tolerance = 1e-10,
      label = shape
    )
  }
})

test_that("the gaussian block rows with the criterion's terms match the dense ones", {
  # The remainder of REML and ML, the penalty of a smooth beside the blocks,
  # and the aliased columns a REML criterion counts, against the rows of
  # `re_block_dose_rows()`, which inverts each cluster's covariance directly.
  dat <- sim_re_block(5, smooth = TRUE)
  rhs <- ~ x + s(x2) + s(g, bs = "re") + s(g, x, bs = "re")
  group <- as.integer(dat$g)
  for (method in c("REML", "ML")) {
    fit <- re_block_fit(dat, rhs, "dose", method)
    pieces <- re_block_pieces(fit)
    beta <- 0.9 * unname(stats::coef(fit)[-pieces$cols])
    v <- re_block_displace(unname(fit$sig2 / pieces$lambda))
    sigma2 <- 1.1 * fit$sig2
    for (aliased in c(0L, 2L)) {
      stats <- re_block_dose_stats(pieces, dat, aliased)
      expect_equal(
        ipw_re_gaussian_local_scores(stats, beta, v, sigma2, method)$rows,
        re_block_dose_rows(
          beta,
          v,
          sigma2,
          dat$dose,
          pieces$X,
          pieces$Z,
          pieces$term,
          group,
          method,
          pieces$S,
          aliased
        )$rows,
        tolerance = 1e-10,
        label = paste(method, aliased)
      )
    }
    stats <- re_block_dose_stats(pieces, dat)
    expect_equal(
      ipw_re_gaussian_local_gls(stats, v, sigma2),
      re_block_dose_gls(
        v,
        sigma2,
        dat$dose,
        pieces$X,
        pieces$Z,
        pieces$term,
        group,
        pieces$S
      ),
      tolerance = 1e-10,
      label = method
    )
  }
})

test_that("the logistic block rows are the derivatives of each cluster's Laplace approximation", {
  # With `delta` zero and no remainder, a variance row is the derivative of
  # the cluster's Laplace approximation in that variance at fixed shared
  # coefficients. With `delta` the unit vector of coefficient m in the column
  # of the first variance, that row gains the derivative of the approximation
  # in coefficient m.
  shapes <- re_block_shapes()
  for (shape in names(shapes)) {
    dat <- re_block_data(shape)
    fit <- re_block_fit(dat, shapes[[shape]], "z", "ML")
    pieces <- re_block_pieces(fit)
    group <- as.integer(dat$g)
    stats <- re_block_binary_stats(pieces, dat)
    p <- ncol(pieces$X)
    K <- length(pieces$lambda)
    beta <- 0.9 * unname(stats::coef(fit)[-pieces$cols])
    v <- re_block_displace(unname(1 / pieces$lambda))

    modes <- ipw_re_binary_local_modes(stats, beta, v)
    expect_equal(
      modes,
      re_block_binary_modes(
        as.vector(pieces$X %*% beta),
        dat$z,
        pieces$Z,
        group,
        1 / v[pieces$term]
      ),
      tolerance = 1e-8,
      label = shape
    )

    none <- matrix(0, p, K)
    rows <- ipw_re_binary_local_rows(stats, beta, v, none, FALSE, modes)$rows
    expect_identical(dim(rows), c(nlevels(dat$g), p + K + p * K), label = shape)
    for (j in c(1L, 7L)) {
      laplace_v <- function(vv) {
        re_block_binary_loglik(
          beta,
          vv,
          pieces$X,
          pieces$Z,
          pieces$term,
          dat$z,
          group,
          j,
          modes
        )
      }
      expect_equal(
        rows[j, p + seq_len(K)],
        re_block_gradient(laplace_v, v),
        tolerance = 1e-6,
        label = paste(shape, j)
      )

      laplace_beta <- function(b) {
        re_block_binary_loglik(
          b,
          v,
          pieces$X,
          pieces$Z,
          pieces$term,
          dat$z,
          group,
          j,
          modes
        )
      }
      d_beta <- vapply(
        seq_len(p),
        function(m) {
          unit <- none
          unit[m, 1] <- 1
          at <- ipw_re_binary_local_rows(stats, beta, v, unit, FALSE, modes)
          at$rows[j, p + 1L] - rows[j, p + 1L]
        },
        numeric(1)
      )
      expect_equal(
        d_beta,
        re_block_gradient(laplace_beta, beta),
        tolerance = 1e-6,
        label = paste(shape, j, "beta")
      )
    }
  }
})

test_that("the logistic block rows with the criterion's terms match the dense ones", {
  # The REML remainder, the derivatives of the joint mode, and the penalty of
  # a smooth beside the blocks, against the rows of `re_block_binary_rows()`,
  # which inverts each cluster's information directly.
  dat <- sim_re_block(5, smooth = TRUE)
  rhs <- ~ x + s(x2) + s(g, bs = "re") + s(g, x, bs = "re")
  group <- as.integer(dat$g)
  fit <- re_block_fit(dat, rhs, "z", "REML")
  pieces <- re_block_pieces(fit)
  stats <- re_block_binary_stats(pieces, dat)
  p <- ncol(pieces$X)
  K <- length(pieces$lambda)
  beta <- 0.9 * unname(stats::coef(fit)[-pieces$cols])
  v <- re_block_displace(unname(1 / pieces$lambda))
  modes <- ipw_re_binary_local_modes(stats, beta, v)
  delta <- matrix(withr::with_seed(7, stats::rnorm(p * K)), p, K)

  for (reml in c(TRUE, FALSE)) {
    dense <- re_block_binary_rows(
      beta,
      v,
      delta,
      pieces$X,
      pieces$Z,
      pieces$term,
      dat$z,
      group,
      reml = reml,
      start = modes,
      penalty = pieces$S
    )
    expect_equal(
      ipw_re_binary_local_rows(stats, beta, v, delta, reml, modes)$rows,
      dense$rows,
      tolerance = 1e-8,
      label = reml
    )
  }
  expect_equal(
    ipw_re_binary_local_held_rows(stats, beta, v, modes),
    re_block_binary_rows(
      beta,
      v,
      delta,
      pieces$X,
      pieces$Z,
      pieces$term,
      dat$z,
      group,
      reml = NA,
      start = modes,
      penalty = pieces$S
    )$rows,
    tolerance = 1e-10
  )
})

# ---- one coefficient per cluster ---------------------------------------------

test_that("with one coefficient per cluster the gaussian block rows are the random intercept's", {
  dat <- sim_re_smooth()
  group <- as.integer(dat$g)
  fit <- mgcv::gam(
    dose ~ x + s(x2) + s(g, bs = "re"),
    data = dat,
    method = "REML"
  )
  pieces <- re_block_pieces(fit)
  penalty <- re_block_penalty(pieces$S)
  beta <- 0.9 * unname(stats::coef(fit)[-pieces$cols])
  tau2 <- 1.3 * fit$sig2 / pieces$lambda[[1]]
  sigma2 <- 1.1 * fit$sig2
  layout <- ipw_re_local_layout(pieces$Z, group, pieces$term)
  n_j <- tabulate(group)

  for (aliased in c(0L, 2L)) {
    scalar <- ipw_re_gaussian_stats(pieces$X, dat$dose, group, aliased, penalty)
    block <- ipw_re_gaussian_local_stats(
      pieces$X,
      dat$dose,
      layout,
      aliased,
      penalty
    )
    for (criterion in c("REML", "ML", NA)) {
      expected <- ipw_re_gaussian_scores(scalar, beta, tau2, sigma2, criterion)
      got <- ipw_re_gaussian_local_scores(block, beta, tau2, sigma2, criterion)
      expect_equal(
        got$rows,
        unname(expected$rows),
        tolerance = 1e-12,
        label = paste(criterion, aliased)
      )
      expect_equal(got$effects, expected$blup, tolerance = 1e-12)
    }
    expect_equal(
      ipw_re_gaussian_local_gls(block, tau2, sigma2),
      ipw_re_gaussian_gls(scalar, tau2, sigma2),
      tolerance = 1e-12
    )
  }

  # The share of each cluster is `n_j tau2 / (sigma2 + n_j tau2)`.
  expect_equal(
    ipw_re_gaussian_local_share(block, tau2, sigma2),
    n_j * tau2 / (sigma2 + n_j * tau2),
    tolerance = 1e-12
  )

  # With no shared column the rows are those of the variances alone.
  none <- matrix(0, nrow(dat), 0L)
  scalar <- ipw_re_gaussian_stats(none, dat$dose, group)
  block <- ipw_re_gaussian_local_stats(none, dat$dose, layout)
  for (criterion in c("REML", "ML")) {
    expect_equal(
      ipw_re_gaussian_local_scores(
        block,
        numeric(0),
        tau2,
        sigma2,
        criterion
      )$rows,
      unname(
        ipw_re_gaussian_scores(scalar, numeric(0), tau2, sigma2, criterion)$rows
      ),
      tolerance = 1e-12,
      label = criterion
    )
  }
})

test_that("with one coefficient per cluster the logistic block rows are the random intercept's", {
  dat <- sim_re_smooth()
  group <- as.integer(dat$g)
  fit <- mgcv::gam(
    z ~ x + s(x2) + s(g, bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML"
  )
  pieces <- re_block_pieces(fit)
  penalty <- re_block_penalty(pieces$S)
  p <- ncol(pieces$X)
  beta <- 0.9 * unname(stats::coef(fit)[-pieces$cols])
  tau2 <- 1.3 / pieces$lambda[[1]]
  offset <- withr::with_seed(3, stats::rnorm(nrow(dat), sd = 0.1))
  layout <- ipw_re_local_layout(pieces$Z, group, pieces$term)
  scalar <- ipw_re_binary_stats(
    pieces$X,
    dat$z,
    group,
    offset,
    penalty = penalty
  )
  block <- ipw_re_binary_local_stats(
    pieces$X,
    dat$z,
    layout,
    offset,
    penalty = penalty
  )

  modes <- ipw_re_binary_modes(scalar, beta, tau2)
  expect_equal(
    ipw_re_binary_local_modes(block, beta, tau2),
    modes,
    tolerance = 1e-12
  )
  expect_equal(
    ipw_re_binary_local_modes(block, beta, tau2, start = 0.5 * modes),
    ipw_re_binary_modes(scalar, beta, tau2, start = 0.5 * modes),
    tolerance = 1e-12
  )

  delta <- withr::with_seed(8, stats::rnorm(p))
  for (reml in c(TRUE, FALSE)) {
    expect_equal(
      ipw_re_binary_local_rows(block, beta, tau2, delta, reml, modes)$rows,
      unname(ipw_re_binary_rows(scalar, beta, tau2, delta, reml, modes)$rows),
      tolerance = 1e-12,
      label = reml
    )
  }
  expect_equal(
    as.vector(ipw_re_binary_local_delta(block, beta, tau2, modes)),
    ipw_re_binary_delta(scalar, beta, tau2, modes),
    tolerance = 1e-12
  )
  expect_equal(
    ipw_re_binary_local_held_rows(block, beta, tau2, modes),
    unname(ipw_re_binary_held_rows(scalar, beta, tau2, modes)),
    tolerance = 1e-12
  )

  # The share of each cluster is `tau2 W_j / (tau2 W_j + 1)`.
  W <- ipw_re_binary_parts(scalar, beta, tau2, modes)$W
  expect_equal(
    ipw_re_binary_local_share(block, beta, tau2, modes),
    tau2 * W / (tau2 * W + 1),
    tolerance = 1e-12
  )
})

test_that("the block shares are those of the dense forms", {
  dat <- sim_re_block(1)
  group <- as.integer(dat$g)
  rhs <- re_block_shapes()$nested

  dose <- re_block_fit(dat, rhs, "dose")
  pieces <- re_block_pieces(dose)
  v <- re_block_displace(unname(dose$sig2 / pieces$lambda))
  kept <- ipw_re_gaussian_local_share(
    re_block_dose_stats(pieces, dat),
    v,
    dose$sig2
  )
  expect_equal(
    mean(kept[group]),
    re_block_dose_share(v, dose$sig2, pieces$Z, pieces$term, group),
    tolerance = 1e-10
  )

  binary <- re_block_fit(dat, rhs, "z")
  pieces <- re_block_pieces(binary)
  stats <- re_block_binary_stats(pieces, dat)
  beta <- unname(stats::coef(binary)[-pieces$cols])
  v <- re_block_displace(unname(1 / pieces$lambda))
  modes <- ipw_re_binary_local_modes(stats, beta, v)
  kept <- ipw_re_binary_local_share(stats, beta, v, modes)
  expect_equal(
    mean(kept[group]),
    re_block_binary_share(
      beta,
      v,
      modes,
      pieces$X,
      pieces$Z,
      pieces$term,
      group
    ),
    tolerance = 1e-10
  )
})

# ---- the whole data's criterion ----------------------------------------------

test_that("the summed gaussian block rows are the derivatives of the dense criterion", {
  # `re_block_dense_dose()` writes the criterion with the covariance of every
  # unit at once and no cluster structure. Its derivatives in the
  # coefficients, the variances, and the residual variance are the summed
  # rows, at the fit and away from it.
  cases <- list(
    slope = list(dat = sim_re_block(1), rhs = re_block_shapes()$slope),
    nested = list(dat = sim_re_block(1), rhs = re_block_shapes()$nested),
    smooth = list(
      dat = sim_re_block(5, smooth = TRUE),
      rhs = ~ x + s(x2) + s(g, bs = "re") + s(g, x, bs = "re")
    )
  )
  for (name in names(cases)) {
    dat <- cases[[name]]$dat
    for (method in c("REML", "ML")) {
      fit <- re_block_fit(dat, cases[[name]]$rhs, "dose", method)
      pieces <- re_block_pieces(fit)
      stats <- re_block_dose_stats(pieces, dat)
      p <- ncol(pieces$X)
      K <- length(pieces$lambda)
      beta_fit <- unname(stats::coef(fit)[-pieces$cols])
      v_fit <- unname(fit$sig2 / pieces$lambda)
      points <- list(
        fit = c(beta_fit, v_fit, fit$sig2),
        away = c(0.9 * beta_fit, re_block_displace(v_fit), 1.1 * fit$sig2)
      )
      for (at in names(points)) {
        theta <- points[[at]]
        dense <- function(th) {
          re_block_dense_dose(
            th[seq_len(p)],
            th[p + seq_len(K)],
            th[[p + K + 1L]],
            dat$dose,
            pieces$X,
            pieces$Z,
            pieces$term,
            method,
            pieces$S
          )
        }
        rows <- ipw_re_gaussian_local_scores(
          stats,
          theta[seq_len(p)],
          theta[p + seq_len(K)],
          theta[[p + K + 1L]],
          method
        )$rows
        expect_equal(
          unname(colSums(rows)),
          re_block_gradient(dense, theta),
          tolerance = 1e-6,
          label = paste(name, method, at)
        )
      }
    }
  }
})

test_that("the summed logistic block rows are the derivatives of the dense criterion", {
  # `re_block_dense_binary()` finds the joint mode over every coefficient at
  # once and writes the Laplace approximation there with no cluster
  # structure. The summed variance rows, with the derivatives of the joint
  # mode the stack solves for, are its derivatives in the variances, and the
  # summed coefficient rows are zero at the joint mode.
  cases <- list(
    slope = list(dat = sim_re_block(1), rhs = re_block_shapes()$slope),
    nested = list(dat = sim_re_block(1), rhs = re_block_shapes()$nested),
    smooth = list(
      dat = sim_re_block(5, smooth = TRUE),
      rhs = ~ x + s(x2) + s(g, bs = "re") + s(g, x, bs = "re")
    )
  )
  for (name in names(cases)) {
    dat <- cases[[name]]$dat
    for (method in c("REML", "ML")) {
      fit <- re_block_fit(dat, cases[[name]]$rhs, "z", method)
      pieces <- re_block_pieces(fit)
      stats <- re_block_binary_stats(pieces, dat)
      p <- ncol(pieces$X)
      K <- length(pieces$lambda)
      dense <- function(v) {
        re_block_dense_binary(
          v,
          pieces$X,
          pieces$Z,
          pieces$term,
          dat$z,
          method,
          pieces$S
        )
      }
      v_fit <- unname(1 / pieces$lambda)
      for (v in list(v_fit, re_block_displace(v_fit))) {
        joint <- dense(v)
        delta <- ipw_re_binary_local_delta(stats, joint$beta, v, joint$b)
        expect_equal(
          delta,
          re_hand_jacobian(function(vv) dense(vv)$beta, v),
          tolerance = 1e-6,
          label = paste(name, method, "delta")
        )
        rows <- ipw_re_binary_local_rows(
          stats,
          joint$beta,
          v,
          delta,
          method == "REML",
          joint$b
        )$rows
        summed <- unname(colSums(rows))
        expect_lt(max(abs(summed[seq_len(p)])), 1e-8)
        expect_equal(
          summed[p + seq_len(K)],
          re_block_gradient(function(vv) dense(vv)$value, v),
          tolerance = 1e-6,
          label = paste(name, method)
        )
        expect_lt(max(abs(summed[p + K + seq_len(p * K)])), 1e-8)
      }
    }
  }
})

test_that("the summed block rows are the derivatives of mgcv's criterion", {
  # With the scale and every smoothing parameter supplied, mgcv's REML and ML
  # scores are the criterion at those variances, with the coefficients at
  # their estimates. The summed variance rows there are its derivatives,
  # read by central differences of fits made around them.
  dat <- sim_re_block(1)
  rhs <- re_block_shapes()$slope
  for (method in c("REML", "ML")) {
    fit <- re_block_fit(dat, rhs, "dose", method)
    pieces <- re_block_pieces(fit)
    scale <- unname(pieces$lambda / fit$sp)
    p <- ncol(pieces$X)
    K <- length(pieces$lambda)
    fit_at <- function(theta) {
      v <- theta[seq_len(K)]
      sigma2 <- theta[[K + 1L]]
      re_block_fit(
        dat,
        rhs,
        "dose",
        method,
        sp = sigma2 / (v * scale),
        scale = sigma2
      )
    }
    score_at <- function(theta) -fit_at(theta)$gcv.ubre
    theta <- c(
      re_block_displace(unname(fit$sig2 / pieces$lambda)),
      1.1 * fit$sig2
    )
    numeric_rows <- vapply(
      seq_along(theta),
      function(k) {
        h <- 1e-5 * theta[[k]]
        up <- replace(theta, k, theta[[k]] + h)
        down <- replace(theta, k, theta[[k]] - h)
        (score_at(up) - score_at(down)) / (2 * h)
      },
      numeric(1)
    )
    at <- fit_at(theta)
    beta <- unname(stats::coef(at)[-pieces$cols])
    rows <- ipw_re_gaussian_local_scores(
      re_block_dose_stats(pieces, dat),
      beta,
      theta[seq_len(K)],
      theta[[K + 1L]],
      method
    )$rows
    summed <- unname(colSums(rows))
    expect_lt(max(abs(summed[seq_len(p)])), 1e-6)
    expect_equal(
      summed[p + seq_len(K + 1L)],
      numeric_rows,
      tolerance = 1e-6,
      label = method
    )

    binary <- re_block_fit(dat, rhs, "z", method)
    pieces <- re_block_pieces(binary)
    scale <- unname(pieces$lambda / binary$sp)
    stats <- re_block_binary_stats(pieces, dat)
    v <- re_block_displace(unname(1 / pieces$lambda))
    binary_at <- function(vv) {
      re_block_fit(dat, rhs, "z", method, sp = 1 / (vv * scale))
    }
    numeric_rows <- vapply(
      seq_along(v),
      function(k) {
        h <- 1e-5 * v[[k]]
        up <- replace(v, k, v[[k]] + h)
        down <- replace(v, k, v[[k]] - h)
        (binary_at(down)$gcv.ubre - binary_at(up)$gcv.ubre) / (2 * h)
      },
      numeric(1)
    )
    at <- binary_at(v)
    beta <- unname(stats::coef(at)[-pieces$cols])
    modes <- unname(stats::coef(at)[pieces$cols])
    delta <- ipw_re_binary_local_delta(stats, beta, v, modes)
    rows <- ipw_re_binary_local_rows(
      stats,
      beta,
      v,
      delta,
      method == "REML",
      modes
    )$rows
    expect_equal(
      unname(colSums(rows))[ncol(pieces$X) + seq_along(v)],
      numeric_rows,
      tolerance = 1e-5,
      label = paste("binomial", method)
    )
  }
})

# ---- the shapes through ipw() ------------------------------------------------

test_that("dose models with blocks are stacked by cluster at their root", {
  shapes <- re_block_shapes()
  for (shape in names(shapes)) {
    dat <- re_block_data(shape, "dose")
    for (method in c("REML", "ML")) {
      label <- paste(shape, method)
      ps_mod <- re_block_fit(dat, shapes[[shape]], "dose", method)
      pieces <- re_block_pieces(ps_mod)
      entry <- ipw_continuous_model(ps_mod)
      expect_identical(entry$kind, "gam_re", label = label)
      block <- entry$re
      expect_identical(block$route, "local", label = label)
      expect_identical(names(block$held), names(pieces$lambda), label = label)
      expect_true(all(is.na(block$held)), label = label)
      expect_lt(block$move, 1e-4, label = label)

      outcome_mod <- re_outcome_model(ps_mod, dat)
      result <- re_ipw(ps_mod, outcome_mod)
      expect_equal(
        result$estimates$estimate[[1]],
        unname(stats::coef(outcome_mod)[["dose"]]),
        tolerance = 1e-6,
        label = label
      )
      hand <- re_block_dose_stack(ps_mod, outcome_mod, dat, method)
      expect_re_dose_matches_block(result, hand)

      record <- result$random_intercept
      expect_identical(record$group, "g", label = label)
      expect_identical(record$n_groups, nlevels(dat$g), label = label)
      expect_identical(record$criterion, method, label = label)
      expect_equal(record$variance, hand$v, tolerance = 1e-6, label = label)
      expect_equal(record$std.error, hand$v_se, tolerance = 1e-6, label = label)
      # Under ML the residual variance at the fit is the penalized residual
      # sum of squares over the number of units, not mgcv's `sig2`.
      expect_equal(
        record$variance_fit,
        re_block_gam_init(ps_mod, outcome_mod, method)$v,
        tolerance = 1e-8,
        label = label
      )
      if (method == "REML") {
        expect_equal(
          record$variance_fit,
          ps_mod$sig2 / pieces$lambda,
          tolerance = 1e-8,
          label = label
        )
      }
      expect_equal(record$residual_variance, hand$sigma2, tolerance = 1e-6)
      expect_equal(record$share, hand$share, tolerance = 1e-6, label = label)
      expect_identical(
        rownames(stats::vcov(result$wt_mod)),
        c(
          pieces$shared,
          paste0("re_var_", names(pieces$lambda)),
          "resid_var",
          "sigma2_d"
        ),
        label = label
      )

      # The summed rows are zero at the seed, relative to the size of the
      # units' terms, since the rows of small variances are large. The seed
      # is only as close to the root as mgcv's convergence tolerance puts it:
      # the factor-smooth under ML is the farthest, at 1.0e-8.
      spec <- ipw_spec_continuous(ps_mod, outcome_mod)
      layout <- ipw_theta_layout(spec)
      rows <- spec$ps$re$rows(layout$init[layout$idx$ps])
      expect_identical(dim(rows), c(length(block$init), nrow(dat)))
      expect_lt(
        max(abs(rowSums(rows)) / rowSums(abs(rows))),
        1e-7,
        label = label
      )
    }
  }
})

test_that("binomial models with blocks are stacked by cluster at their root", {
  shapes <- re_block_shapes()
  for (shape in names(shapes)) {
    dat <- re_block_data(shape)
    for (method in c("REML", "ML")) {
      label <- paste(shape, method)
      ps_mod <- re_block_fit(dat, shapes[[shape]], "z", method)
      pieces <- re_block_pieces(ps_mod)
      model <- ipw_binary_gam_model(ps_mod)
      expect_identical(model$kind, "gam_re", label = label)
      block <- model$re
      expect_identical(block$route, "local", label = label)
      expect_true(all(is.na(block$held)), label = label)
      expect_lt(block$move, 1e-4, label = label)

      outcome_mod <- re_outcome_model(ps_mod, dat)
      result <- re_ipw(ps_mod, outcome_mod)
      expect_equal(
        re_effect_row(result)$estimate,
        unname(stats::coef(outcome_mod)[["z"]]),
        tolerance = 1e-6,
        label = label
      )
      record <- result$random_intercept
      expect_identical(record$criterion, method, label = label)
      expect_identical(names(record$variance), names(pieces$lambda))
      expect_equal(
        record$variance_fit,
        1 / pieces$lambda,
        tolerance = 1e-6,
        label = label
      )
      expect_true(all(record$std.error > 0), label = label)
      expect_null(record$residual_variance)
      expect_identical(
        rownames(stats::vcov(result$wt_mod)),
        c(pieces$shared, paste0("re_var_", names(pieces$lambda))),
        label = label
      )

      # The summed rows are zero at the seed, relative to the size of the
      # units' terms.
      spec <- ipw_spec_binary(ps_mod, outcome_mod)
      layout <- ipw_theta_layout(spec)
      rows <- spec$ps$re$rows(layout$init[layout$idx$ps])
      expect_identical(dim(rows), c(spec$ps$re$n_par, nrow(dat)))
      expect_lt(
        max(abs(rowSums(rows)) / rowSums(abs(rows))),
        1e-8,
        label = label
      )

      # The hand-built stack is slow, so it is run under REML, and under ML
      # for the random slope.
      if (method == "REML" || shape == "slope") {
        hand <- re_block_binary_stack(ps_mod, outcome_mod, dat, method)
        expect_re_binary_matches_block(result, hand)
        expect_equal(record$variance, hand$v, tolerance = 1e-6, label = label)
        expect_equal(record$std.error, hand$v_se, tolerance = 1e-6)
        expect_equal(record$share, hand$share, tolerance = 1e-6, label = label)
      }
    }
  }
})

test_that("block models with no shared coefficient are stacked by cluster", {
  # With no intercept and no other term, every coefficient belongs to a
  # cluster. With no shared coefficient to integrate out, REML and ML are the
  # same criterion.
  rhs <- ~ 0 + s(g, bs = "re") + s(g, x, bs = "re")
  for (method in c("REML", "ML")) {
    dat <- re_block_data("slope")
    binary <- re_block_fit(dat, rhs, "z", method)
    block <- ipw_binary_gam_model(binary)$re
    expect_identical(block$route, "local", label = method)
    expect_true(all(is.na(block$held)), label = method)
    expect_lt(block$move, 1e-4, label = method)
    outcome_mod <- re_outcome_model(binary, dat)
    result <- re_ipw(binary, outcome_mod)
    expect_equal(
      re_effect_row(result)$estimate,
      unname(stats::coef(outcome_mod)[["z"]]),
      tolerance = 1e-6,
      label = method
    )
    expect_identical(
      rownames(stats::vcov(result$wt_mod)),
      c("re_var_s(g)", "re_var_s(g,x)")
    )
    expect_re_binary_matches_block(
      result,
      re_block_binary_stack(binary, outcome_mod, dat, method)
    )

    dat <- re_block_data("slope", "dose")
    dose <- re_block_fit(dat, rhs, "dose", method)
    block <- ipw_continuous_model(dose)$re
    expect_identical(block$route, "local", label = method)
    expect_true(all(is.na(block$held)), label = method)
    expect_lt(block$move, 1e-4, label = method)
    outcome_mod <- re_outcome_model(dose, dat)
    result <- re_ipw(dose, outcome_mod)
    expect_identical(
      rownames(stats::vcov(result$wt_mod)),
      c("re_var_s(g)", "re_var_s(g,x)", "resid_var", "sigma2_d")
    )
    expect_re_dose_matches_block(
      result,
      re_block_dose_stack(dose, outcome_mod, dat, method)
    )
  }
})

test_that("dose models with blocks fit by bam() are stacked under REML", {
  # `bam()` chooses the smoothing parameters by its fast REML, whose optimum
  # is that of REML.
  dat <- re_block_data("slope", "dose")
  dose <- mgcv::bam(
    dose ~ x + s(g, bs = "re") + s(g, x, bs = "re"),
    data = dat,
    method = "fREML"
  )
  block <- ipw_continuous_model(dose)$re
  expect_identical(block$route, "local")
  expect_identical(block$criterion, "REML")
  expect_true(all(is.na(block$held)))
  expect_lt(block$move, 1e-4)
  outcome_mod <- re_outcome_model(dose, dat)
  result <- re_ipw(dose, outcome_mod)
  expect_identical(result$random_intercept$criterion, "REML")
  expect_re_dose_matches_block(
    result,
    re_block_dose_stack(dose, outcome_mod, dat, "REML")
  )
})

test_that("blocks beside another smooth are stacked with its smoothing parameter held", {
  dat <- sim_re_block(5, smooth = TRUE)
  rhs <- ~ x + s(x2) + s(g, bs = "re") + s(g, x, bs = "re")

  dose <- re_block_fit(dat, rhs, "dose")
  block <- ipw_continuous_model(dose)$re
  expect_identical(block$route, "local")
  expect_lt(block$move, 1e-4)
  outcome_mod <- re_outcome_model(dose, dat)
  result <- re_ipw(dose, outcome_mod)
  expect_re_dose_matches_block(
    result,
    re_block_dose_stack(dose, outcome_mod, dat)
  )

  binary <- re_block_fit(dat, rhs, "z")
  block <- ipw_binary_gam_model(binary)$re
  expect_identical(block$route, "local")
  expect_lt(block$move, 1e-4)
  outcome_mod <- re_outcome_model(binary, dat)
  result <- re_ipw(binary, outcome_mod)
  expect_re_binary_matches_block(
    result,
    re_block_binary_stack(binary, outcome_mod, dat)
  )
})

test_that("the variance of a supplied smoothing parameter is held", {
  dat <- sim_re_block(1)
  rhs <- re_block_shapes()$slope

  # The first smoothing parameter is supplied and the second estimated.
  dose <- re_block_fit(dat, rhs, "dose", sp = c(2, -1))
  block <- ipw_continuous_model(dose)$re
  expect_identical(unname(block$held), c("fixed", NA))
  outcome_mod <- re_outcome_model(dose, dat)
  result <- re_ipw(dose, outcome_mod)
  expect_re_dose_matches_block(
    result,
    re_block_dose_stack(dose, outcome_mod, dat, held = c(TRUE, FALSE))
  )
  record <- result$random_intercept
  expect_identical(is.na(record$std.error), c(`s(g)` = TRUE, `s(g,x)` = FALSE))
  pieces <- re_block_pieces(dose)
  expect_equal(
    record$variance[[1]],
    record$residual_variance / pieces$lambda[[1]],
    tolerance = 1e-10
  )

  binary <- re_block_fit(dat, rhs, "z", sp = c(2, -1))
  block <- ipw_binary_gam_model(binary)$re
  expect_identical(unname(block$held), c("fixed", NA))
  outcome_mod <- re_outcome_model(binary, dat)
  expect_re_binary_matches_block(
    re_ipw(binary, outcome_mod),
    re_block_binary_stack(binary, outcome_mod, dat, held = c(TRUE, FALSE))
  )

  # With every smoothing parameter supplied, nothing is chosen by a
  # criterion, and every variance is held.
  fixed <- mgcv::gam(
    dose ~ x + s(g, bs = "re") + s(g, x, bs = "re"),
    data = dat,
    sp = c(2, 0.5)
  )
  block <- ipw_continuous_model(fixed)$re
  expect_identical(unname(block$held), c("fixed", "fixed"))
  expect_true(is.na(block$criterion))
  outcome_mod <- re_outcome_model(fixed, dat)
  result <- re_ipw(fixed, outcome_mod)
  expect_re_dose_matches_block(
    result,
    re_block_dose_stack(fixed, outcome_mod, dat, held = c(TRUE, TRUE))
  )
  expect_identical(
    rownames(stats::vcov(result$wt_mod)),
    c("(Intercept)", "x", "sigma2_d")
  )
})

# ---- the boundary ------------------------------------------------------------

test_that("a ward variance at the boundary is held and the hospital variance estimated", {
  # The data have no ward effect, and the fits put the ward variance at the
  # boundary, with a smoothing parameter near 1e9, and the hospital variance
  # in the interior.
  rhs <- re_block_shapes()$nested

  dat <- sim_re_block(6, ward_sd = 0)
  dose <- re_block_fit(dat, rhs, "dose")
  block <- ipw_continuous_model(dose)$re
  expect_identical(block$held, c(`s(g)` = NA, `s(ward)` = "boundary"))
  outcome_mod <- re_outcome_model(dose, dat)
  caught <- re_caught_warnings(re_ipw(dose, outcome_mod))
  expect_identical(caught$classes, "propensity_ipw_re_boundary_warning")
  result <- caught$value
  expect_re_dose_matches_block(
    result,
    re_block_dose_stack(dose, outcome_mod, dat, held = c(FALSE, TRUE))
  )
  record <- result$random_intercept
  expect_identical(record$held, block$held)
  expect_gt(record$std.error[["s(g)"]], 0)
  expect_true(is.na(record$std.error[["s(ward)"]]))
  expect_identical(
    rownames(stats::vcov(result$wt_mod)),
    c("(Intercept)", "x", "re_var_s(g)", "resid_var", "sigma2_d")
  )
  expect_snapshot(invisible(re_ipw(dose, outcome_mod)))

  dat <- sim_re_block(5)
  binary <- re_block_fit(dat, rhs, "z")
  block <- ipw_binary_gam_model(binary)$re
  expect_identical(block$held, c(`s(g)` = NA, `s(ward)` = "boundary"))
  outcome_mod <- re_outcome_model(binary, dat)
  caught <- re_caught_warnings(re_ipw(binary, outcome_mod))
  expect_identical(caught$classes, "propensity_ipw_re_boundary_warning")
  expect_re_binary_matches_block(
    caught$value,
    re_block_binary_stack(binary, outcome_mod, dat, held = c(FALSE, TRUE))
  )
})

test_that("a random slope at the boundary is held where its steps run off", {
  # The criterion is close to linear in the slope's variance near zero, where
  # mgcv stopped, so Newton steps on it run off toward large values instead
  # of leaving the positive ones. The variance closest to zero against the
  # size of its columns is then the one held.
  dat <- sim_re_clusters()
  ps_mod <- mgcv::gam(
    z ~ x + s(g, bs = "re") + s(g, x, bs = "re"),
    family = binomial(),
    data = dat,
    method = "REML"
  )
  block <- ipw_binary_gam_model(ps_mod)$re
  expect_identical(block$held, c(`s(g)` = NA, `s(g,x)` = "boundary"))
  expect_lt(block$move, 1e-4)
  outcome_mod <- re_outcome_model(ps_mod, dat)
  caught <- re_caught_warnings(re_ipw(ps_mod, outcome_mod))
  expect_identical(caught$classes, "propensity_ipw_re_boundary_warning")
  expect_re_binary_matches_block(
    caught$value,
    re_block_binary_stack(ps_mod, outcome_mod, dat, held = c(FALSE, TRUE))
  )
})

test_that("a variance at the boundary is held when another falls below zero on the first step", {
  # mgcv reports full convergence for each fit, with one variance near zero
  # and no effect of its term in the data. The summed row of that variance is
  # far from zero at the fit, so the first Newton step is large, and after it
  # a variance well inside the positive values is below zero. Holding that
  # variance at zero would give a model whose fitted values are far from the
  # fit's, and the fit would be refused.
  dat <- sim_re_block(14, n_clusters = 30, ward_sd = 0)
  binary <- re_block_fit(dat, re_block_shapes()$nested, "z")
  block <- ipw_binary_gam_model(binary)$re
  expect_identical(block$held, c(`s(g)` = NA, `s(ward)` = "boundary"))
  expect_lt(block$move, 1e-4)
  outcome_mod <- re_outcome_model(binary, dat)
  caught <- re_caught_warnings(re_ipw(binary, outcome_mod))
  expect_identical(caught$classes, "propensity_ipw_re_boundary_warning")
  expect_re_binary_matches_block(
    caught$value,
    re_block_binary_stack(binary, outcome_mod, dat, held = c(FALSE, TRUE))
  )

  dat <- sim_re_block(12, n_clusters = 30, smooth = TRUE)
  dose <- re_block_fit(
    dat,
    ~ x + x2 + s(g, bs = "re") + s(g, x, bs = "re") + s(g, x2, bs = "re"),
    "dose"
  )
  block <- ipw_continuous_model(dose)$re
  expect_identical(
    block$held,
    c(`s(g)` = NA, `s(g,x)` = NA, `s(g,x2)` = "boundary")
  )
  expect_lt(block$move, 1e-4)
  outcome_mod <- re_outcome_model(dose, dat)
  caught <- re_caught_warnings(re_ipw(dose, outcome_mod))
  expect_identical(caught$classes, "propensity_ipw_re_boundary_warning")
  expect_re_dose_matches_block(
    caught$value,
    re_block_dose_stack(dose, outcome_mod, dat, held = c(FALSE, FALSE, TRUE))
  )
})

test_that("a block fit away from the optimum of its criterion is refused", {
  dat <- sim_re_block(1)
  rhs <- re_block_shapes()$slope

  dose <- re_block_fit(dat, rhs, "dose")
  displaced <- re_block_fit(dat, rhs, "dose", sp = 3 * dose$sp)
  for (i in seq_along(displaced$smooth)) {
    displaced$smooth[[i]]$sp <- -1
  }
  outcome_mod <- re_outcome_model(displaced, dat)
  err <- expect_re_refusal(
    ipw(displaced, outcome_mod),
    "propensity_ipw_re_score_error"
  )
  expect_match(conditionMessage(err), "residual standard deviations")

  binary <- re_block_fit(dat, rhs, "z")
  displaced <- re_block_fit(dat, rhs, "z", sp = 3 * binary$sp)
  for (i in seq_along(displaced$smooth)) {
    displaced$smooth[[i]]$sp <- -1
  }
  outcome_mod <- re_outcome_model(displaced, dat)
  err <- expect_re_refusal(
    ipw(displaced, outcome_mod),
    "propensity_ipw_re_score_error"
  )
  expect_match(conditionMessage(err), "on the logit scale")
})

# ---- the protections ---------------------------------------------------------

test_that("block fits to one cluster are refused", {
  # Wards nested in a single hospital: the hospital is the cluster, and with
  # one cluster there is no variation between clusters.
  dat <- sim_re_block(1, n_clusters = 1, sizes = 60)
  dat$g <- factor(dat$g, levels = c("1", "2"))
  rhs <- re_block_shapes()$nested

  dose <- re_block_fit(dat, rhs, "dose", drop.unused.levels = FALSE)
  outcome_mod <- re_outcome_model(dose, dat)
  expect_re_refusal(
    ipw(dose, outcome_mod),
    "propensity_ipw_re_groups_error"
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(dose, outcome_mod))

  binary <- re_block_fit(dat, rhs, "z", drop.unused.levels = FALSE)
  expect_re_refusal(
    ipw(binary, re_outcome_model(binary, dat)),
    "propensity_ipw_re_groups_error"
  )
})

test_that("block fits with shared columns dependent on one another are refused", {
  dat <- sim_re_block(1)
  dat$x3 <- dat$x + 1e-7 * withr::with_seed(4, stats::rnorm(nrow(dat)))
  rhs <- ~ x + x3 + s(g, bs = "re") + s(g, x, bs = "re")

  # The fits are made to mgcv's default tolerance, which a binomial fit with
  # columns this close to dependent can still meet.
  default <- mgcv::gam.control()
  dose <- re_block_fit(dat, rhs, "dose", control = default)
  expect_true(all(stats::coef(dose)[c("x", "x3")] != 0))
  expect_error(
    ipw(dose, re_outcome_model(dose, dat)),
    class = "propensity_ipw_rank_error"
  )
  binary <- re_block_fit(dat, rhs, "z", control = default)
  expect_true(all(stats::coef(binary)[c("x", "x3")] != 0))
  expect_error(
    ipw(binary, re_outcome_model(binary, dat)),
    class = "propensity_ipw_rank_error"
  )

  # A calendar year and its square are close to a combination of the
  # intercept and each other.
  dat$year <- 2015 + round(2 * dat$x)
  near <- re_block_fit(
    dat,
    ~ x + year + I(year^2) + s(g, bs = "re") + s(g, x, bs = "re"),
    "dose",
    control = default
  )
  expect_error(
    ipw(near, re_outcome_model(near, dat)),
    class = "propensity_ipw_rank_error"
  )
})

test_that("a random slope on a factor crossed with the clusters is refused", {
  # The slope's groups `h` cut across the groups of `g`, so there is no
  # coarsest factor whose groups the units of every term fall within.
  dat <- sim_re_block(1)
  dat$h <- factor(rep_len(1:3, nrow(dat)))
  for (response in c("dose", "z")) {
    ps_mod <- re_block_fit(
      dat,
      ~ x + s(g, bs = "re") + s(h, x, bs = "re"),
      response
    )
    expect_re_refusal(
      ipw(ps_mod, re_outcome_model(ps_mod, dat)),
      "propensity_ipw_re_crossed_error"
    )
  }
})

test_that("rows that are zero in every column of the blocks are given their cluster", {
  # Such a row is given the cluster the fit read for it.
  Z <- cbind(c(1, 0, 0, 0), c(0, 0, 2, 0))
  expect_identical(
    ipw_re_local_group(
      Z,
      list(column_group = c(5L, 7L), group = c(5L, 5L, 7L, 7L))
    ),
    c(1L, 1L, 2L, 2L)
  )

  # A random slope alone, with a slope covariate of zero in every fifth row
  # and in every row of the first cluster, whose block then has no column.
  rhs <- ~ x + s(g, by = x0, bs = "re")
  for (response in c("dose", "z")) {
    dat <- re_block_data("slope", response)
    dat$x0 <- dat$x
    dat$x0[seq(1, nrow(dat), by = 5)] <- 0
    dat$x0[dat$g == "1"] <- 0
    ps_mod <- re_block_fit(dat, rhs, response)
    outcome_mod <- re_outcome_model(ps_mod, dat)
    result <- re_ipw(ps_mod, outcome_mod)
    expect_identical(result$n_clusters, nlevels(dat$g), label = response)
    expect_identical(
      result$random_intercept$n_groups,
      nlevels(dat$g),
      label = response
    )
    if (response == "dose") {
      expect_re_dose_matches_block(
        result,
        re_block_dose_stack(ps_mod, outcome_mod, dat)
      )
    } else {
      expect_re_binary_matches_block(
        result,
        re_block_binary_stack(ps_mod, outcome_mod, dat)
      )
    }
  }
})

test_that("without .cluster a nested block clusters on the coarsest factor", {
  dat <- sim_re_block(1)
  ps_mod <- re_block_fit(dat, re_block_shapes()$nested, "dose")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  inferred <- re_ipw(ps_mod, outcome_mod)
  expect_s3_class(inferred, "ipw_clustered")
  expect_identical(inferred$n_clusters, nlevels(dat$g))
  named <- re_ipw(ps_mod, outcome_mod, .data = dat, .cluster = g)
  expect_equal(inferred$estimates, named$estimates)
  expect_error(
    ipw(ps_mod, outcome_mod, .data = dat, .cluster = ward),
    class = "propensity_ipw_re_cluster_error"
  )

  withr::local_options(propensity.quiet = FALSE)
  expect_message(
    re_ipw(ps_mod, outcome_mod),
    class = "propensity_ipw_re_cluster_message"
  )
  expect_snapshot(invisible(re_ipw(ps_mod, outcome_mod)))
})

test_that("the order of the rows does not change a block result", {
  dat <- sim_re_block(1)
  rhs <- re_block_shapes()$nested
  shuffled <- dat[withr::with_seed(9, sample(nrow(dat))), ]

  dose <- re_ipw(
    re_block_fit(dat, rhs, "dose"),
    re_outcome_model(re_block_fit(dat, rhs, "dose"), dat)
  )
  dose_shuffled <- re_ipw(
    re_block_fit(shuffled, rhs, "dose"),
    re_outcome_model(re_block_fit(shuffled, rhs, "dose"), shuffled)
  )
  expect_equal(dose$estimates, dose_shuffled$estimates, tolerance = 1e-6)
})

test_that("a failed search for the predicted effects of a block is an error", {
  dat <- sim_re_block(1)
  ps_mod <- re_block_fit(dat, re_block_shapes()$slope, "z")
  outcome_mod <- re_outcome_model(ps_mod, dat)

  local_mocked_bindings(ipw_re_mode_iterations = 1L)
  expect_re_refusal(
    ipw(ps_mod, outcome_mod),
    "propensity_ipw_re_mode_error"
  )
  expect_snapshot(error = TRUE, cnd_class = TRUE, ipw(ps_mod, outcome_mod))
})

test_that("ipw() keeps the penalized route for a block it has no stacked rows for", {
  # A random slope fit by the default criterion is refused, and one fit with
  # case weights keeps the penalized score until it is refused for them.
  dat <- sim_re_block(1)
  default <- mgcv::gam(
    dose ~ x + s(g, bs = "re") + s(g, x, bs = "re"),
    data = dat
  )
  expect_re_refusal(
    ipw(default, re_outcome_model(default, dat)),
    "propensity_ipw_re_method_error"
  )

  dat$w <- rep_len(c(1, 2), nrow(dat))
  weighted <- mgcv::gam(
    dose ~ x + s(g, bs = "re") + s(g, x, bs = "re"),
    data = dat,
    weights = w,
    method = "REML"
  )
  expect_identical(ipw_continuous_model(weighted)$kind, "gam")
})

# ---- the shrinkage warning ---------------------------------------------------

test_that("ipw() warns about shrunk predicted effects of a block", {
  dat <- sim_re_block(1)
  rhs <- re_block_shapes()$slope

  dose <- re_block_fit(dat, rhs, "dose")
  outcome_mod <- re_outcome_model(dose, dat)
  cnd <- expect_warning(
    result <- ipw(dose, outcome_mod),
    class = "propensity_ipw_re_shrinkage_warning"
  )
  hand <- re_block_dose_stack(dose, outcome_mod, dat)
  expect_lt(hand$share, 0.95)
  expect_equal(result$random_intercept$share, hand$share, tolerance = 1e-6)
  expect_match(
    cli::ansi_strip(conditionMessage(cnd)),
    "lm(dose ~ x + factor(g))",
    fixed = TRUE
  )
  expect_snapshot(invisible(ipw(dose, outcome_mod)))

  # A factor-smooth is replaced by the smooth of its covariate.
  fs_dat <- re_block_data("fs", "dose")
  fs <- re_block_fit(fs_dat, re_block_shapes()$fs, "dose")
  cnd <- expect_warning(
    ipw(fs, re_outcome_model(fs, fs_dat)),
    class = "propensity_ipw_re_shrinkage_warning"
  )
  expect_match(
    cli::ansi_strip(conditionMessage(cnd)),
    "mgcv::gam(dose ~ s(x) + factor(g))",
    fixed = TRUE
  )

  # Nested intercepts are left out together.
  binary <- re_block_fit(dat, re_block_shapes()$nested, "z")
  binary_outcome <- re_outcome_model(binary, dat)
  cnd <- expect_warning(
    binary_result <- ipw(binary, binary_outcome),
    class = "propensity_ipw_re_shrinkage_warning"
  )
  expect_match(
    cli::ansi_strip(conditionMessage(cnd)),
    "within_logit(z ~ x, cluster = g)",
    fixed = TRUE
  )
  hand <- re_block_binary_stack(binary, binary_outcome, dat)
  expect_equal(
    binary_result$random_intercept$share,
    hand$share,
    tolerance = 1e-6
  )

  # The robust diagnostic reads the share at the fit.
  pieces <- re_block_pieces(binary)
  coefs <- unname(stats::coef(binary))
  share <- re_block_binary_share(
    coefs[-pieces$cols],
    unname(1 / pieces$lambda),
    coefs[pieces$cols],
    pieces$X,
    pieces$Z,
    pieces$term,
    as.integer(dat$g)
  )
  cnd <- expect_warning(
    ipw(binary, binary_outcome, se_method = "robust"),
    class = "propensity_ipw_re_shrinkage_warning"
  )
  kept <- ceiling(round(100 * share, 8))
  expect_match(
    cli::ansi_strip(conditionMessage(cnd)),
    paste0(kept, "% of a group's departure"),
    fixed = TRUE
  )
})

test_that("random effects written with by are left out of the within-cluster model", {
  # mgcv labels a fitted term with a `by` variable `s(g):x`, or `s(g):arma`
  # for each level of a factor, so the label of the term as written is not
  # the label of any fitted smooth.
  dat <- sim_re_block(1)
  dat$arm <- factor(rep_len(c("a", "b"), nrow(dat)))
  shapes <- list(
    slope = ~ x + s(g, by = x, bs = "re"),
    ward_slope = ~ x + s(g, bs = "re") + s(ward, by = x, bs = "re"),
    factor_by = ~ x + s(g, by = arm, bs = "re")
  )
  remedies <- c(
    dose = "lm(dose ~ x + factor(g))",
    z = "within_logit(z ~ x, cluster = g)"
  )
  for (shape in names(shapes)) {
    for (response in names(remedies)) {
      ps_mod <- re_block_fit(dat, shapes[[shape]], response)
      cnd <- expect_warning(
        ipw(ps_mod, re_outcome_model(ps_mod, dat)),
        class = "propensity_ipw_re_shrinkage_warning"
      )
      expect_match(
        cli::ansi_strip(conditionMessage(cnd)),
        remedies[[response]],
        fixed = TRUE,
        label = paste(shape, response)
      )
    }
  }
})

test_that("ipw() warns about shrinkage when one variance of a block is at the boundary", {
  dat <- sim_re_block(6, ward_sd = 0)
  dose <- re_block_fit(dat, re_block_shapes()$nested, "dose")
  outcome_mod <- re_outcome_model(dose, dat)
  classes <- re_warning_classes(ipw(dose, outcome_mod))
  expect_identical(
    classes,
    c(
      "propensity_ipw_re_boundary_warning",
      "propensity_ipw_re_shrinkage_warning"
    )
  )
})
