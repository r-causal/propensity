# A random intercept whose smoothing parameter was chosen by mgcv's default
# criterion.
#
# `mgcv::gam()` chooses smoothing parameters by GCV for a gaussian model with an
# estimated scale and by UBRE for a binomial model unless it is told otherwise.
# Neither is the root of a likelihood score, but each is the stationary point
# of a function of sums over the groups, so the fit is stacked by the
# derivative of that function in the smoothing parameter `lambda`. With
# `lambda = sigma2 / tau2`, the weights depend on the variances only through
# `lambda`, so `lambda` is the parameter of the stack: it is finite at both
# ends of its range, the variance of zero (`lambda` large) and intercepts that
# are not shrunk at all (`lambda` near zero), where a variance parameter would
# not be.
#
# The derivative of the criterion along the fit needs the derivative of the
# shared coefficients in `lambda`, which is carried as helper parameters
# `delta` with rows of their own, as the binomial rows of ML and REML carry
# theirs. The GCV rows have two more helpers, the residual sum of squares and
# the effective degrees of freedom per unit.

# The smallest shrinkage share, averaged over the units, at which a fit whose
# Newton steps fail is read at the end where its intercepts are not shrunk
# rather than at the end where its variance is zero. The two ends are a share
# of 1 and a share of 0, and a fit sits close to one of them when its steps
# fail, so the end is the one its share is nearer.
ipw_re_end_share <- 0.5

# The relative size of a Newton step on the smoothing parameter at which the
# steps have converged. The summed row is a sum over the groups of terms that
# cancel. With large groups its rounding error is large enough that the root
# is only determined to about 1e-7 of its value, so a tighter test can fail at
# steps that are already at the root.
ipw_re_root_tolerance <- 1e-7

# The relative distance from a point the Newton steps stall at within which
# the root is searched for by bisection.
ipw_re_root_reach <- 1e-4

# The relative step of the central difference that gives the slope of the
# summed row of the smoothing parameter. The row is the difference of terms
# that are large next to it, and with large groups its rounding error can be
# near 1e-8 even well away from its root, where a step of 1e-6 of the
# smoothing parameter can give a slope of the wrong sign. A step of 1e-4 keeps
# the rounding well below the slope, and the error it adds from the curvature
# of the row is about 1e-8 of the slope.
ipw_re_slope_step <- 1e-4

# The number of times `ipw_re_lambda_below()` halves the smoothing parameter
# toward zero in search of a point where the summed row is not positive.
ipw_re_halvings <- 50L

# Newton steps on the summed row of the smoothing parameter, `summed`, from
# the fit's `lambda`, with the slope taken by `ipw_re_lambda_slope()`. The
# steps have converged when one is within `ipw_re_root_tolerance` of the
# smoothing parameter. Where the rounding error of the row is larger, the
# steps no longer get smaller once the root is reached: they are of similar
# size and change sign at random. When a step is no smaller than the one
# before it and within `ipw_re_root_reach` of the smoothing parameter, or the
# last step is that small, the root is taken to be near, and it is found by
# bisection between two points on either side of it (see
# `ipw_re_lambda_bracket()`). When a step would leave the positive values and
# the row is positive where it starts, the root lies between zero and that
# point, and it is found by halving toward zero (see `ipw_re_lambda_below()`).
# The root, or `NULL` when a step leaves the positive values from a point
# where the row is not positive, when no root is found below such a point,
# when a step cannot be computed, when the steps neither converge nor get that
# small, when no root lies within that reach, or when the row is not resolved
# at the root (see `ipw_re_lambda_resolved()`).
ipw_re_lambda_root <- function(summed, lambda) {
  root <- ipw_re_lambda_newton(summed, lambda)
  if (is.null(root) || !ipw_re_lambda_resolved(summed, root)) {
    return(NULL)
  }
  root
}

# The Newton steps and bisection of `ipw_re_lambda_root()`, before the root
# they find is checked.
ipw_re_lambda_newton <- function(summed, lambda) {
  v <- lambda
  previous <- Inf
  for (step in seq_len(ipw_re_judge_steps)) {
    row <- tryCatch(summed(v), error = function(cnd) NA_real_)
    change <- tryCatch(
      row / ipw_re_lambda_slope(summed, v),
      error = function(cnd) NULL
    )
    if (is.null(change) || !is.finite(change)) {
      return(NULL)
    }
    near <- abs(change) <= ipw_re_root_reach * v
    if (near && abs(change) >= abs(previous)) {
      return(ipw_re_lambda_bracket(summed, v, abs(change)))
    }
    v_next <- v - change
    if (!is.finite(v_next) || v_next <= 0) {
      if (row > 0) {
        return(ipw_re_lambda_below(summed, v, row))
      }
      return(NULL)
    }
    if (abs(change) <= ipw_re_root_tolerance * v_next) {
      return(v_next)
    }
    v <- v_next
    previous <- change
  }
  if (abs(previous) <= ipw_re_root_reach * v) {
    return(ipw_re_lambda_bracket(summed, v, abs(previous)))
  }
  NULL
}

# The root of the summed row `summed` between zero and the smoothing parameter
# `v`, at which the row is `row`, positive. The row rises in the smoothing
# parameter there, so its root lies below `v`, but the row is much flatter at
# `v` than near the root, and a Newton step from `v` passes zero. This happens
# when mgcv stops well above the root. The point is halved toward zero until
# the row is not positive, which brackets the root between that point and the
# one before it, and the root is found by bisection there. With a group in
# which every unit has the same exposure, the row of a binomial fit is large
# and negative near zero, so such a bracket exists whenever the row is
# positive at `v`. The point is halved at most `ipw_re_halvings` times, which
# reaches about 1e-15 of `v`. The root, or `NULL` when the row stays positive,
# cannot be computed at a point, or the bisection fails.
ipw_re_lambda_below <- function(summed, v, row) {
  upper <- v
  at_upper <- row
  for (halving in seq_len(ipw_re_halvings)) {
    lower <- upper / 2
    at_lower <- tryCatch(summed(lower), error = function(cnd) NA_real_)
    if (!is.finite(at_lower)) {
      return(NULL)
    }
    if (at_lower == 0) {
      return(lower)
    }
    if (at_lower < 0) {
      return(tryCatch(
        stats::uniroot(
          summed,
          c(lower, upper),
          f.lower = at_lower,
          f.upper = at_upper,
          tol = ipw_re_root_tolerance * lower * 1e-3
        )$root,
        error = function(cnd) NULL
      ))
    }
    upper <- lower
    at_upper <- at_lower
  }
  NULL
}

# The slope of the summed row `summed` at the smoothing parameter `v`, by a
# central difference with a step of `step` of `v`.
ipw_re_lambda_slope <- function(summed, v, step = ipw_re_slope_step) {
  h <- step * v
  (summed(v + h) - summed(v - h)) / (2 * h)
}

# Whether the summed row `summed` is resolved at the smoothing parameter `v`:
# its slopes by central differences with steps of `ipw_re_slope_step` and ten
# times that are finite, have the same sign, and are within 10% of each other.
# Where the row is resolved the two differ only by its curvature, about 1e-6
# of the slope. Very close to zero, the row of a binomial fit is computed with
# a variance so large that its rounding swamps it, and a sign change between
# rounding errors would otherwise be taken for a root.
ipw_re_lambda_resolved <- function(summed, v) {
  slopes <- tryCatch(
    c(
      ipw_re_lambda_slope(summed, v),
      ipw_re_lambda_slope(summed, v, 10 * ipw_re_slope_step)
    ),
    error = function(cnd) c(NA_real_, NA_real_)
  )
  all(is.finite(slopes)) &&
    sign(slopes[[1]]) == sign(slopes[[2]]) &&
    abs(slopes[[1]] - slopes[[2]]) <= 0.1 * max(abs(slopes))
}

# The root of the summed row `summed` near the smoothing parameter `v`, found
# by bisection between two points on either side of `v` at which the row has
# opposite signs. The points are first `width` from `v`, and no closer than
# `ipw_re_root_tolerance` of it, and their distance from `v` is multiplied by
# four until the row has opposite signs at them or the distance passes
# `ipw_re_root_reach` of `v`. The root, or `NULL` when the row has the same
# sign at every pair of points or cannot be computed at one of them.
ipw_re_lambda_bracket <- function(summed, v, width) {
  width <- max(width, ipw_re_root_tolerance * v)
  value <- function(at) {
    tryCatch(summed(at), error = function(cnd) NA_real_)
  }
  while (width <= ipw_re_root_reach * v) {
    lower <- v - width
    upper <- v + width
    at_lower <- value(lower)
    at_upper <- value(upper)
    if (!is.finite(at_lower) || !is.finite(at_upper)) {
      return(NULL)
    }
    if (at_lower == 0) {
      return(lower)
    }
    if (at_upper == 0) {
      return(upper)
    }
    if (sign(at_lower) != sign(at_upper)) {
      found <- tryCatch(
        stats::uniroot(
          summed,
          c(lower, upper),
          f.lower = at_lower,
          f.upper = at_upper,
          tol = ipw_re_root_tolerance * v * 1e-3
        )$root,
        error = function(cnd) NULL
      )
      return(found)
    }
    width <- 4 * width
  }
  NULL
}

# ---- GCV, gaussian ------------------------------------------------------------

# The pieces of each group of a gaussian random intercept at the shared
# coefficients `beta` and the smoothing parameter `lambda`. With `r` the
# residuals about the shared part, `S1` and `S2` the sums of `r` and of `r^2`
# over the group, `Xr` the sums of `x r`, `d = n_j + lambda`, and the
# information of the shared coefficients with the intercepts profiled out
# `H = sum_j (C_j - x_j+ x_j+' / d_j)`:
#
#   u_j     = Xr_j - x_j+ S1_j / d_j                  the shared coefficients
#   RSS_j   = S2_j - S1_j^2 (n_j + 2 lambda) / d_j^2  the residual sum of squares
#   trA_j   = p n_j / n + n_j / d_j - lambda q_j / d_j^2
#
# with `q_j = x_j+' H^-1 x_j+`. `RSS_j` and `trA_j` total the residual sum of
# squares and the effective degrees of freedom of the fit at those values, and
# `xNx` is `x_j+' N x_j+` with `N = H^-1 (sum_j x_j+ x_j+' / d_j^2) H^-1`, the
# change of `q_j` in `lambda` with its sign reversed.
ipw_re_gcv_parts <- function(stats, beta, lambda) {
  X <- stats$X
  group <- stats$group
  n_j <- stats$n_j
  X1 <- stats$X1
  n <- sum(n_j)
  p <- ncol(X)

  r <- as.vector(stats$a - X %*% beta)
  S1 <- as.vector(rowsum(r, group, reorder = TRUE))
  S2 <- as.vector(rowsum(r^2, group, reorder = TRUE))
  Xr <- rowsum(X * r, group, reorder = TRUE)
  d <- n_j + lambda

  q <- numeric(length(n_j))
  xNx <- numeric(length(n_j))
  H_inv <- matrix(0, p, p)
  if (p > 0L) {
    H_inv <- ipw_re_solve(stats$XtX - crossprod(X1, X1 / d))
    q <- rowSums((X1 %*% H_inv) * X1)
    N <- H_inv %*% crossprod(X1 / d) %*% H_inv
    xNx <- rowSums((X1 %*% N) * X1)
  }

  list(
    S1 = S1,
    Xr = Xr,
    d = d,
    H_inv = H_inv,
    q = q,
    xNx = xNx,
    u = Xr - X1 * (S1 / d),
    rss = S2 - S1^2 * (n_j + 2 * lambda) / d^2,
    trace = p * n_j / n + n_j / d - lambda * q / d^2
  )
}

# The rows of each group of a gaussian random intercept chosen by GCV, one row
# per group, in the columns `(beta, lambda, delta, rho, nu)`:
#
#   beta    u_j
#   lambda  ((d RSS_j / d beta)' delta + d RSS_j / d lambda) (1 - nu)
#             + 2 rho d trA_j / d lambda
#   delta   -(C_j - x_j+ x_j+' / d_j) delta + x_j+ S1_j / d_j^2
#   rho     RSS_j - n_j rho
#   nu      trA_j - n_j nu
#
# in the notation of `ipw_re_gcv_parts()`, with
#
#   d RSS_j / d beta    = -2 Xr_j + 2 S1_j x_j+ (n_j + 2 lambda) / d_j^2
#   d RSS_j / d lambda  = 2 lambda S1_j^2 / d_j^3
#   d trA_j / d lambda  = -n_j / d_j^2 - q_j / d_j^2 + 2 lambda q_j / d_j^3
#                         + lambda x_j+' N x_j+ / d_j^2
#
# GCV is `n RSS / (n - trA)^2`, and at the roots of the `delta`, `rho`, and
# `nu` rows, with `rho = RSS / n` and `nu = trA / n`, the summed `lambda` row
# is `(n - trA)^3 / n^2` times its derivative in `lambda` along the fit, the
# shared coefficients moving with `lambda` by `delta`. `H` depends on every
# group, so a group's share of `trA` is not a function of its own data alone,
# but each share is O(1 / G) of a sum that is O(1).
ipw_re_gcv_rows <- function(stats, beta, lambda, delta, rho, nu) {
  X <- stats$X
  X1 <- stats$X1
  group <- stats$group
  n_j <- stats$n_j
  parts <- ipw_re_gcv_parts(stats, beta, lambda)
  S1 <- parts$S1
  d <- parts$d
  q <- parts$q

  X1_delta <- as.vector(X1 %*% delta)
  C_delta <- rowsum(X * as.vector(X %*% delta), group, reorder = TRUE)
  delta_rows <- -(C_delta - X1 * (X1_delta / d)) + X1 * (S1 / d^2)

  rss_beta <- -2 *
    as.vector(parts$Xr %*% delta) +
    2 * S1 * X1_delta * (n_j + 2 * lambda) / d^2
  rss_lambda <- 2 * lambda * S1^2 / d^3
  trace_lambda <- -n_j /
    d^2 -
    q / d^2 +
    2 * lambda * q / d^3 +
    lambda * parts$xNx / d^2
  lambda_row <- (rss_beta + rss_lambda) * (1 - nu) + 2 * rho * trace_lambda

  cbind(
    parts$u,
    lambda_row,
    delta_rows,
    parts$rss - n_j * rho,
    parts$trace - n_j * nu
  )
}

# The helper parameters at the shared coefficients `beta` and the smoothing
# parameter `lambda`: `delta`, the root of the summed `delta` rows,
# `H delta = sum_j x_j+ S1_j / d_j^2`, and `rho` and `nu`, the residual sum of
# squares and the effective degrees of freedom per unit.
ipw_re_gcv_helpers <- function(stats, beta, lambda) {
  parts <- ipw_re_gcv_parts(stats, beta, lambda)
  n <- sum(stats$n_j)
  delta <- as.vector(
    parts$H_inv %*% colSums(stats$X1 * (parts$S1 / parts$d^2))
  )
  list(
    delta = delta,
    rho = sum(parts$rss) / n,
    nu = sum(parts$trace) / n
  )
}

# The fitted values of a gaussian model with an unpenalized intercept for each
# group, which is the random intercept at `lambda = 0`: the mean of each group
# plus the least squares fit of the deviations from the group means. A shared
# column that is constant within groups, such as the intercept, has no
# deviations and is absorbed by the group means.
ipw_re_gaussian_fixed_effect_fitted <- function(stats) {
  group <- stats$group
  n_j <- stats$n_j
  means <- as.vector(rowsum(stats$a, group, reorder = TRUE)) / n_j
  fitted <- means[group]
  if (ncol(stats$X) > 0L) {
    X_within <- stats$X - (stats$X1 / n_j)[group, , drop = FALSE]
    fitted <- fitted + qr.fitted(qr(X_within), stats$a - means[group])
  }
  as.vector(fitted)
}

# Whether a gaussian fit chosen by GCV is at the optimum of its criterion,
# judged by the fitted values the weights depend on, as `ipw_re_judge()`
# judges a likelihood criterion. Newton steps are taken in `lambda` on the
# summed `lambda` row with the shared coefficients and the helpers profiled
# out.
#
# - The steps converge to a positive root. `move` is the largest change in a
#   fitted value between the fit and the root, in residual standard deviations
#   of the fit (`sd_fit`), and the fit is accepted (`"interior"`) when it is at
#   most the tolerance.
# - The steps fail. The fit is read at the end it is nearer, by its shrinkage
#   share (see `ipw_re_end_share`). At the end where the variance is zero, the
#   model without the random intercept is fit by least squares, and zero is
#   the constrained optimum when the summed `lambda` row, scaled by
#   `lambda^2`, is not positive in the limit of a large `lambda`:
#
#     (1 - p / n) sum_j S1_j^2 + (RSS / n) (sum_j x_j+' (X'X)^-1 x_j+ - n)
#
#   with the residuals of that model. At the end where the intercepts are not
#   shrunk, the model with an unpenalized intercept for each group is the
#   limit, and GCV has no condition there to check. Either way the fit is held
#   (`"boundary"`) when its fitted values are within the tolerance of that
#   model's, and `end` is the end it was held at.
# - Otherwise the fit is refused (`"refuse"`).
ipw_re_gcv_judge <- function(stats, beta, lambda, sd_fit) {
  X <- stats$X
  group <- stats$group
  n_j <- stats$n_j
  n <- sum(n_j)
  p <- ncol(X)

  fitted <- function(b, lam) {
    parts <- ipw_re_gcv_parts(stats, b, lam)
    as.vector(X %*% b) + (parts$S1 / parts$d)[group]
  }
  fitted_fit <- fitted(beta, lambda)
  summed <- function(lam) {
    b <- ipw_re_gaussian_gls(stats, 1, lam)
    at <- ipw_re_gcv_helpers(stats, b, lam)
    rows <- ipw_re_gcv_rows(stats, b, lam, at$delta, at$rho, at$nu)
    sum(rows[, p + 1L])
  }

  root <- ipw_re_lambda_root(summed, lambda)
  if (!is.null(root)) {
    b <- ipw_re_gaussian_gls(stats, 1, root)
    move <- max(abs(fitted(b, root) - fitted_fit)) / sd_fit
    kind <- if (isTRUE(move <= ipw_re_move_tolerance)) "interior" else "refuse"
    return(list(kind = kind, end = NA_character_, move = move, root = root))
  }

  share <- mean((n_j / (n_j + lambda))[group])
  if (share >= ipw_re_end_share) {
    fixed_effect <- ipw_re_gaussian_fixed_effect_fitted(stats)
    move <- max(abs(fixed_effect - fitted_fit)) / sd_fit
    held <- isTRUE(move <= ipw_re_move_tolerance)
    return(list(
      kind = if (held) "boundary" else "refuse",
      end = "unshrunk",
      move = move,
      root = lambda
    ))
  }

  fitted_zero <- numeric(n)
  leverage <- 0
  if (p > 0L) {
    fitted_zero <- as.vector(qr.fitted(qr(X), stats$a))
    leverage <- sum((stats$X1 %*% ipw_re_solve(stats$XtX)) * stats$X1)
  }
  residual <- stats$a - fitted_zero
  S1 <- as.vector(rowsum(residual, group, reorder = TRUE))
  limit <- (1 - p / n) * sum(S1^2) + sum(residual^2) / n * (leverage - n)
  move <- max(abs(fitted_zero - fitted_fit)) / sd_fit
  held <- isTRUE(limit <= 0) && isTRUE(move <= ipw_re_move_tolerance)

  list(
    kind = if (held) "boundary" else "refuse",
    end = "zero",
    move = move,
    root = lambda
  )
}

# The block of a gaussian dose model with one random intercept whose smoothing
# parameter was chosen by GCV, from the columns `ipw_re_columns()` read
# (`reading`). It holds what the block of `ipw_re_gaussian_block()` holds, with
# the residual variance mgcv reports, `sig2 = RSS / (n - trA)`, and the
# variance `sig2 / lambda`. `init` is the seed of the stack: the shared
# coefficients, then, where the smoothing parameter is estimated, `re_sp`, the
# smoothing parameter, and the helpers `delta`, `rss_per_unit`, and
# `edf_per_unit` at their roots. Under GCV the other smooths are refused when
# the criterion is read, so the shared columns carry no penalty.
ipw_re_gcv_block <- function(ps_mod, re, reading, design) {
  shared <- reading$shared
  lambda <- reading$lambda
  coefs <- stats::coef(ps_mod)
  offset <- ipw_re_fit_offset(ps_mod)

  stats <- ipw_re_gaussian_stats(
    design[, shared, drop = FALSE],
    as.double(ps_mod$y) - offset,
    reading$group
  )
  beta <- unname(coefs[shared])
  sigma2 <- as.double(ps_mod$sig2)
  judged <- ipw_re_gcv_judge(stats, beta, lambda, sqrt(sigma2))

  held <- if (identical(judged$kind, "boundary")) "boundary" else NA_character_
  names_shared <- names(coefs)[shared]
  init <- stats::setNames(beta, names_shared)
  if (is.na(held)) {
    at <- ipw_re_gcv_helpers(stats, beta, lambda)
    init <- c(
      init,
      re_sp = lambda,
      stats::setNames(
        at$delta,
        paste0("delta_", names_shared, recycle0 = TRUE)
      ),
      rss_per_unit = at$rho,
      edf_per_unit = at$nu
    )
  }

  block <- list(
    criterion = "GCV",
    intercept_columns = reading$columns,
    shared_columns = shared,
    aliased = 0L,
    lambda = lambda,
    penalty = reading$penalty,
    scale_fixed = FALSE,
    variance_fit = sigma2 / lambda,
    residual_variance_fit = sigma2,
    init = init,
    held = held,
    end = judged$end,
    move = judged$move,
    root = judged$root,
    refusal = if (identical(judged$kind, "refuse")) "score" else NA_character_,
    tolerance = ipw_re_move_tolerance
  )
  re[names(block)] <- block
  re
}

# The functions the stacked system reads a GCV block through, as
# `ipw_re_gaussian_fns()` describes them, with `helpers`, the positions of
# `delta`, `rss_per_unit`, and `edf_per_unit` in `th`, which the result does
# not report, and the readings of the result: `variance(th)`, the variance of
# the random intercept `rho / ((1 - nu) lambda)` with its gradient in `th`,
# `residual_variance(th)`, `rho / (1 - nu)`, and `share(th)`, the shrinkage
# share `n_j / (n_j + lambda)` averaged over the units. A held smoothing
# parameter is read from the block. Where it is estimated, `steps(th)` gives
# the steps the bread's columns of the block are taken with (see
# `ipw_re_steps()`).
ipw_re_gcv_fns <- function(block, X, exposure, group, offset) {
  stats <- ipw_re_gaussian_stats(X, exposure - offset, group)
  p <- ncol(X)
  n_j <- stats$n_j
  estimated <- is.na(block$held)
  n_par <- if (estimated) 2L * p + 3L else p

  unpack <- function(th) {
    if (!estimated) {
      return(list(beta = th[seq_len(p)], lambda = block$lambda))
    }
    list(
      beta = th[seq_len(p)],
      lambda = th[[p + 1L]],
      delta = th[p + 1L + seq_len(p)],
      rho = th[[2L * p + 2L]],
      nu = th[[2L * p + 3L]]
    )
  }

  list(
    n_par = n_par,
    group = group,
    n_j = n_j,
    helpers = if (estimated) p + 1L + seq_len(p + 2L) else integer(0),
    steps = if (estimated) {
      function(th) {
        scale <- sqrt(th[[2L * p + 2L]] / (1 - th[[2L * p + 3L]]))
        ipw_re_steps(th, X, p + 1L + seq_len(p + 2L), scale)
      }
    },
    rows = function(th) {
      u <- unpack(th)
      rows <- if (estimated) {
        ipw_re_gcv_rows(stats, u$beta, u$lambda, u$delta, u$rho, u$nu)
      } else {
        ipw_re_gcv_parts(stats, u$beta, u$lambda)$u
      }
      t(rows[group, , drop = FALSE] / n_j[group])
    },
    fitted = function(th) {
      u <- unpack(th)
      parts <- ipw_re_gcv_parts(stats, u$beta, u$lambda)
      offset + as.vector(X %*% u$beta) + (parts$S1 / parts$d)[group]
    },
    variance = function(th) {
      u <- unpack(th)
      gradient <- numeric(n_par)
      gradient[[p + 1L]] <- -u$rho / ((1 - u$nu) * u$lambda^2)
      gradient[[2L * p + 2L]] <- 1 / ((1 - u$nu) * u$lambda)
      gradient[[2L * p + 3L]] <- u$rho / ((1 - u$nu)^2 * u$lambda)
      list(value = u$rho / ((1 - u$nu) * u$lambda), gradient = gradient)
    },
    residual_variance = function(th) {
      u <- unpack(th)
      u$rho / (1 - u$nu)
    },
    share = function(th) {
      u <- unpack(th)
      mean((n_j / (n_j + u$lambda))[group])
    }
  )
}

# ---- UBRE, binomial -----------------------------------------------------------

# The rows of each group of a logistic random intercept chosen by UBRE, one
# row per group, in the columns `(beta, lambda, delta)`, at the modes `modes`,
# which have to be those of `beta` and `lambda`. UBRE is
# `deviance / n + 2 trA / n - 1` at the joint mode, with
#
#   trA = p + sum_j W_j / D_j - lambda sum_j q_j' M^-1 q_j / D_j^2,
#
# `W_j = sum w`, `q_j = sum w x`, `D_j = W_j + lambda`, and
# `M = sum_j (C_j - q_j q_j' / D_j)`, the information of the shared
# coefficients with the modes profiled out. The `lambda` row is half the
# derivative of `deviance + 2 trA` along the joint mode:
#
#   t_j = lambda b_j (q_j' delta + b_j) / D_j + (lambda Wdot_j - W_j) / D_j^2
#         - s_j / D_j^2 - 2 lambda qdot_j' M^-1 q_j / D_j^2
#         + 2 lambda s_j Ddot_j / D_j^3
#         + lambda (sum_i wdot_i x_i' N x_i - 2 qdot_j' N q_j / D_j
#                   + q_j' N q_j Ddot_j / D_j^2)
#
# with `bdot_j = -(q_j' delta + b_j) / D_j` the change of the mode,
# `wdot_i = w_i (1 - 2 e_i) (x_i' delta + bdot_j)` the change of the weight,
# `Wdot_j` and `qdot_j` its sums, `Ddot_j = Wdot_j + 1`,
# `s_j = q_j' M^-1 q_j`, and `N = M^-1 (sum_j q_j q_j' / D_j^2) M^-1`. The
# deviance changes only through the modes, by the mode equations, and the last
# line is the change of `M` inside its inverse. `delta`, the derivative of the
# shared coefficients in `lambda`, has the rows
# `-(C_j - q_j q_j' / D_j) delta + q_j b_j / D_j`. `M` depends on every group,
# so a group's share of the row is not a function of its own data alone, but
# each share is O(1 / G) of a sum that is O(1).
ipw_re_ubre_rows <- function(stats, beta, lambda, delta, modes) {
  X <- stats$X
  group <- stats$group
  n_groups <- stats$n_groups
  p <- ncol(X)
  parts <- ipw_re_binary_parts(stats, beta, 1 / lambda, modes)
  W <- parts$W
  q <- parts$q
  b <- modes
  D <- W + lambda

  X_delta <- as.vector(X %*% delta)
  q_delta <- as.vector(q %*% delta)
  b_dot <- -(q_delta + b) / D
  w_dot <- parts$w1 * (X_delta + b_dot[group])
  W_dot <- ipw_re_group_sums(w_dot, group, n_groups)
  q_dot <- ipw_re_group_sums(X * w_dot, group, n_groups)
  D_dot <- W_dot + 1

  lambda_row <- lambda * b * (q_delta + b) / D + (lambda * W_dot - W) / D^2
  if (p > 0L) {
    M_inv <- ipw_re_solve(parts$M)
    qM <- q %*% M_inv
    s <- rowSums(qM * q)
    N <- M_inv %*% crossprod(q / D) %*% M_inv
    qN <- q %*% N
    xNx <- ipw_re_group_sums(w_dot * rowSums((X %*% N) * X), group, n_groups)
    lambda_row <- lambda_row -
      s / D^2 -
      2 * lambda * rowSums(q_dot * qM) / D^2 +
      2 * lambda * s * D_dot / D^3 +
      lambda *
        (xNx - 2 * rowSums(q_dot * qN) / D + rowSums(qN * q) * D_dot / D^2)
  }

  delta_rows <- -ipw_re_group_sums(X * (parts$w * X_delta), group, n_groups) +
    q * ((q_delta + b) / D)

  list(rows = cbind(parts$u, lambda_row, delta_rows), parts = parts)
}

# The derivative of the shared coefficients of the joint mode in `lambda`, the
# root of the summed `delta` rows: `M delta = sum_j q_j b_j / D_j`.
ipw_re_ubre_delta <- function(stats, beta, lambda, modes) {
  if (ncol(stats$X) == 0L) {
    return(numeric(0))
  }
  parts <- ipw_re_binary_parts(stats, beta, 1 / lambda, modes)
  as.vector(ipw_re_solve(
    parts$M,
    colSums(parts$q * (modes / (parts$W + lambda)))
  ))
}

# The linear predictors of a logistic model with an unpenalized intercept for
# each group, which is the random intercept at `lambda = 0`, or `NULL` when
# Newton's method does not reach a finite fit. A shared column that is
# constant within groups, such as the intercept, is absorbed by the
# intercepts of the groups, so only the columns that vary within groups and
# are not combinations of one another are kept.
ipw_re_binary_fixed_effect_linear <- function(stats) {
  group <- stats$group
  n_groups <- stats$n_groups
  n_j <- stats$n_j
  z <- stats$z
  X <- stats$X
  if (ncol(X) > 0L) {
    means <- ipw_re_group_sums(X, group, n_groups) / n_j
    decomposition <- qr(X - means[group, , drop = FALSE])
    X <- X[, decomposition$pivot[seq_len(decomposition$rank)], drop = FALSE]
  }
  p <- ncol(X)

  beta <- numeric(p)
  b <- stats::qlogis((stats$sum_z + 0.5) / (n_j + 1))
  for (iteration in seq_len(ipw_re_mode_iterations)) {
    e <- stats::plogis(stats$offset + as.vector(X %*% beta) + b[group])
    w <- e * (1 - e)
    S <- ipw_re_group_sums(z - e, group, n_groups)
    W <- ipw_re_group_sums(w, group, n_groups)
    step_beta <- numeric(0)
    step_b <- S / W
    if (p > 0L) {
      q <- ipw_re_group_sums(X * w, group, n_groups)
      step_beta <- tryCatch(
        as.vector(ipw_re_solve(
          crossprod(X, w * X) - crossprod(q, q / W),
          colSums(X * (z - e)) - colSums(q * (S / W))
        )),
        error = function(cnd) rep(NA_real_, p)
      )
      step_b <- step_b - as.vector(q %*% step_beta) / W
    }
    step <- c(step_beta, step_b)
    if (!all(is.finite(step))) {
      return(NULL)
    }
    # A step longer than a few units on the logit scale is shortened, so that
    # an intercept far from its group's level is approached rather than
    # passed.
    size <- max(abs(step))
    if (size > 5) {
      step <- step * 5 / size
    }
    beta <- beta + step[seq_len(p)]
    b <- b + step[p + seq_len(n_groups)]
    if (size <= 1e-10 * (1 + max(abs(c(beta, b))))) {
      return(stats$offset + as.vector(X %*% beta) + b[group])
    }
  }
  NULL
}

# Whether a binomial fit chosen by UBRE is at the optimum of its criterion, by
# the rule of `ipw_re_gcv_judge()`, read on the scale of the linear predictor.
# At each `lambda` the shared coefficients and the modes are profiled out as
# `ipw_re_binary_judge()` profiles them. At the end where the variance is zero
# the model without the random intercept is the logistic fit, and zero is the
# constrained optimum when the summed `lambda` row, scaled by `lambda^2`, is
# not positive in the limit of a large `lambda`,
#
#   sum_j (S_j^2 - W_j + q_j' M^-1 q_j)
#
# with the sums and the information `M = sum_i w_i x_i x_i'` of that fit. At
# the end where the intercepts are not shrunk, the model with an unpenalized
# intercept for each group has no finite fit when a group has one exposure
# level. A fit read at that end with such a group is a model with a fixed
# effect for each group in all but name, and it is refused
# (`"single_exposure"`), with the labels of those groups recorded as
# `single_exposure` and the fit's shrinkage share as `share`. A fit whose
# Newton steps reach a positive root is judged by its move to that root
# whatever its groups, as every other fit is, so a fit is refused for a group
# of one exposure only when no root is found.
#
# When the search for the modes fails, the Newton steps end there and its
# error is not raised, since the modes have no finite limit as `lambda`
# approaches zero when a group has one exposure level, which is the end the
# fit is then read at.
ipw_re_ubre_judge <- function(
  stats,
  beta,
  lambda,
  modes,
  label = "wt_mod",
  call = rlang::caller_env()
) {
  X <- stats$X
  group <- stats$group
  p <- ncol(X)
  linear <- function(b, m) {
    stats$offset + as.vector(X %*% b) + m[group]
  }
  eta_fit <- linear(beta, modes)
  profile <- ipw_re_binary_profiler(stats, beta, modes, label, call)
  summed <- function(lam) {
    at <- profile(1 / lam)
    delta <- ipw_re_ubre_delta(stats, at$beta, lam, at$modes)
    rows <- ipw_re_ubre_rows(stats, at$beta, lam, delta, at$modes)$rows
    sum(rows[, p + 1L])
  }

  W_fit <- ipw_re_binary_parts(stats, beta, 1 / lambda, modes)$W
  share <- mean((W_fit / (W_fit + lambda))[group])
  single <- stats$sum_z == 0 | stats$sum_z == stats$n_j

  root <- ipw_re_lambda_root(summed, lambda)
  if (!is.null(root)) {
    at <- profile(1 / root)
    move <- max(abs(linear(at$beta, at$modes) - eta_fit))
    kind <- if (isTRUE(move <= ipw_re_move_tolerance)) "interior" else "refuse"
    return(list(kind = kind, end = NA_character_, move = move, root = root))
  }

  if (share >= ipw_re_end_share) {
    if (any(single)) {
      return(list(
        kind = "single_exposure",
        end = "unshrunk",
        move = NA_real_,
        root = lambda,
        share = share,
        single_exposure = stats$levels[single]
      ))
    }
    eta_fixed <- ipw_re_binary_fixed_effect_linear(stats)
    move <- if (is.null(eta_fixed)) Inf else max(abs(eta_fixed - eta_fit))
    held <- isTRUE(move <= ipw_re_move_tolerance)
    return(list(
      kind = if (held) "boundary" else "refuse",
      end = "unshrunk",
      move = move,
      root = lambda
    ))
  }

  at_zero <- profile(0)
  parts <- ipw_re_binary_parts(stats, at_zero$beta, 0, at_zero$modes)
  limit <- sum(parts$S^2 - parts$W)
  if (p > 0L) {
    limit <- limit + sum((parts$q %*% ipw_re_solve(parts$M)) * parts$q)
  }
  move <- max(abs(linear(at_zero$beta, at_zero$modes) - eta_fit))
  held <- isTRUE(limit <= 0) && isTRUE(move <= ipw_re_move_tolerance)

  list(
    kind = if (held) "boundary" else "refuse",
    end = "zero",
    move = move,
    root = lambda
  )
}

# ---- conditions ---------------------------------------------------------------

# The warning for a smoothing parameter held at or near zero, where the
# intercepts are not shrunk.
warn_ipw_re_unshrunk <- function(
  group,
  label = "wt_mod",
  call = rlang::caller_env()
) {
  warn(
    c(
      "The intercepts of {.arg {label}} for the groups of {.code {group}} are \\
      not shrunk: the smoothing parameter is estimated at or near zero.",
      i = "The standard errors are computed as if it were known.",
      i = "The weights are close to those of the same model with a fixed \\
      effect for each group."
    ),
    warning_class = "propensity_ipw_re_boundary_warning",
    call = call
  )
}

# The refusal of a binomial fit read at the end where its intercepts are not
# shrunk, with a group in which every unit has the same exposure, glued where
# `check_ipw_continuous_model()` raises it. The block names at most five of
# those groups and counts the rest (`single_exposure_shown` and
# `single_exposure_rest`), and gives how far the fit shrinks its intercepts,
# one minus its shrinkage share, as a percentage
# (`single_exposure_shrinkage`).
ipw_re_single_exposure_reason <- function() {
  c(
    "{.arg {entry$label}} must not have a cluster in which every unit has the \\
    same exposure when its random intercept is treated as a fixed effect for \\
    each cluster.",
    x = "Every unit has the same exposure in \\
    {length(entry$re$single_exposure)} cluster{?s} of \\
    {.code {entry$re$group_name}}: \\
    {.val {entry$re$single_exposure_shown}}{entry$re$single_exposure_rest}.",
    i = "No smoothing parameter above zero was found at which UBRE is at its \\
    optimum, and the predicted intercepts are shrunk toward zero by about \\
    {entry$re$single_exposure_shrinkage} on average, so the model is treated \\
    as unshrunk, with a fixed effect for each cluster.",
    i = single_exposure_reason("cluster", binary = TRUE),
    i = "Refit {.arg {entry$label}} with {.code method = \"REML\"}, fit the \\
    model to the other clusters and report the estimate as describing them, \\
    merge each such cluster with another in the model, or use a model without \\
    a fixed effect per cluster, such as one with the cluster means of the \\
    covariates (a Mundlak model)."
  )
}

# A proportion `x` as a percentage to two significant digits.
ipw_re_percent <- function(x) {
  digits <- format(signif(100 * x, 2), scientific = FALSE, trim = TRUE)
  paste0(digits, "%")
}

# The groups a refusal names, as `ipw_re_single_exposure_reason()` reads
# them: the first five, and the count of the rest.
ipw_re_single_exposure_names <- function(levels) {
  rest <- length(levels) - 5L
  list(
    single_exposure_shown = utils::head(levels, 5L),
    single_exposure_rest = if (rest > 0L) {
      paste0(", and ", rest, " more")
    } else {
      ""
    }
  )
}

# The refusal of a default fit whose criterion is not the one the stacked
# system has rows for: GCV for a gaussian model with a known scale, which
# mgcv reads as UBRE, and UBRE for a binomial model with an estimated scale,
# which it reads as GCV. `scale_estimated` is whether the scale of the fit
# was estimated: mgcv uses GCV when it was and UBRE when it was not.
abort_ipw_re_default_scale <- function(scale_estimated, label, call) {
  described <- if (!isTRUE(scale_estimated)) {
    "{.arg {label}} was fit with {.code method = \"GCV.Cp\"} and a known \\
    scale, so mgcv chose its smoothing parameters by UBRE."
  } else {
    "{.arg {label}} was fit with {.code method = \"GCV.Cp\"} and an estimated \\
    scale, so mgcv chose its smoothing parameters by GCV."
  }

  abort(
    c(
      "{.fun ipw} does not support the criterion {.arg {label}} was fit with \\
      for this model.",
      x = described,
      i = "Refit {.arg {label}} without {.arg scale}, or with \\
      {.code method = \"REML\"}.",
      i = ipw_re_resample_hint()
    ),
    error_class = ipw_re_error_class("propensity_ipw_re_method_error"),
    call = call
  )
}

# ---- the result ---------------------------------------------------------------

# The covariance of the propensity score model without the helper parameters
# of a random intercept, `fns$helpers`, which describe no part of the model.
ipw_re_drop_helpers <- function(ps_vcov, fns) {
  if (is.null(fns) || length(fns$helpers) == 0L) {
    return(ps_vcov)
  }
  keep <- setdiff(seq_len(nrow(ps_vcov)), fns$helpers)
  ps_vcov[keep, keep, drop = FALSE]
}

# The columns of the bread that are taken one parameter at a time for the
# block of a random effect, `fns` (see `ipw_solve_columns()`): those of the
# block, at their positions in the stacked system, with the steps
# `fns$steps()` gives. `NULL` for a block that gives no steps, which is one
# whose variance is held or one of a route that has not needed them.
ipw_re_bread_columns <- function(fns, layout) {
  if (is.null(fns) || is.null(fns$steps)) {
    return(NULL)
  }
  positions <- layout$idx$ps[seq_len(fns$n_par)]
  list(
    positions = positions,
    steps = function(theta) fns$steps(theta[positions])
  )
}

# The steps of the derivatives of a random intercept's block at `th`, which
# differ by column because the rows each column moves differ.
#
# A shared coefficient moves the linear predictor of every unit, and the
# outcome rows read it through weights that are exponential in it: on the
# logit scale for a binary exposure, and in residual standard deviations of
# the dose, `scale`, for a dose. Its step is a ten-thousandth of the larger of
# the coefficient and the change in it that moves the linear predictor by
# about one at its column's root mean square in `X`, and no more than the
# change that moves the linear predictor of any unit by a tenth of `scale`,
# which is the change that does so at the column's largest absolute value. A
# step that is a fixed fraction of a coefficient far from zero, or of a dose
# with a small residual standard deviation, otherwise moves the weights so far
# that the difference no longer measures the derivative of the outcome rows.
# The bound is taken at the largest value rather than at the root mean square
# because the two differ widely for a rare indicator. For an indicator that
# five of 2000 units have, a bound at the root mean square lets a step move the
# linear predictor of those units by about two `scale`.
#
# A helper's rows are linear in it, so its differences are exact at any step,
# and its step is a thousandth of the larger of it and 1. The smoothing
# parameter moves the rows of the random intercept, and through the predicted
# intercepts it also moves the weights and the outcome rows. Its step is a
# thousandth of it, which keeps it positive. At fixed coefficients, a small
# relative increase in the smoothing parameter shrinks each predicted
# intercept by that increase times `1 - share` times the intercept, and a small
# relative increase in the variance grows it by the same amount, where `share`
# is its group's shrinkage share. To first order, the step therefore moves each
# predicted intercept by at most a thousandth of itself, whatever
# the location, units, or coefficients of the model, which is less than the
# tenth of `scale` allowed a shared coefficient for any predicted intercept
# smaller than a hundred times `scale`. With groups of several hundred units,
# the rounding error of the rows of a smoothing parameter chosen by GCV moves
# its standard error by about 1e-3 at steps of a ten-thousandth, and by less
# than 1e-4 at steps of a thousandth, where the Richardson step leaves an error
# from the curvature of the rows far smaller than either.
ipw_re_steps <- function(th, X, helpers, scale = 1) {
  size <- sqrt(colMeans(X^2))
  unit <- ifelse(size > 0, 1 / size, 1)
  largest <- apply(abs(X), 2, max)
  reach <- ifelse(largest > 0, 1 / largest, 1)
  shared <- seq_len(ncol(X))
  steps <- 1e-3 * abs(th)
  steps[shared] <- pmin(
    1e-4 * pmax(abs(th[shared]), unit),
    0.1 * scale * reach
  )
  steps[helpers] <- 1e-3 * pmax(abs(th[helpers]), 1)
  steps
}
