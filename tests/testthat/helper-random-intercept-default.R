# Independent stacks for propensity score models with a random intercept fit
# by `mgcv::gam()`'s default criterion: GCV for a gaussian dose model, whose
# scale is estimated, and UBRE for a binomial model, whose scale is known.
#
# Under both criteria the stack's parameter is the smoothing parameter
# `lambda` of the random intercept, the inverse of the variance on the scale
# of the residual variance. Each group's pieces are written out one group at a
# time, from the criterion's definition.

# The smoothing parameter of the random intercept of a `mgcv::gam()` fit, on
# the scale of its penalty.
re_hand_lambda <- function(ps_mod) {
  is_re <- vapply(ps_mod$smooth, inherits, logical(1), "random.effect")
  re <- ps_mod$smooth[[which(is_re)]]
  sp <- if (length(ps_mod$full.sp) > 0) ps_mod$full.sp else ps_mod$sp
  unname(sp[[1]] * re$S[[1]][1, 1])
}

# A copy of a fit at the smoothing parameter `sp`, which reads as estimated:
# a default fit whose criterion stopped at `sp`, wherever its optimum lies.
re_pushed_gam <- function(formula, data, sp, ...) {
  ps_mod <- mgcv::gam(formula, data = data, sp = sp, ...)
  ps_mod$smooth[[1]]$sp <- -1
  ps_mod
}

# ---- GCV -------------------------------------------------------------------

# The rows of each group for a gaussian model with a random intercept whose
# smoothing parameter is chosen by GCV, `n RSS / (n - tr A)^2`, with `RSS` the
# residual sum of squares of the fitted values and `A` the influence matrix.
# One row per group, in the columns `(beta, delta, rho, nu, lambda)`:
#
# - `beta`: the score of the shared coefficients at the ratio `lambda`,
#   `X_j' r_j - x_j S_j / d_j`, with `r` the residuals of the fixed part,
#   `S_j` their sum over the group, `x_j` the column sums of the group's
#   design, and `d_j = n_j + lambda`;
# - `delta`: the derivative of `beta` in `lambda`, with rows from the
#   derivative of the summed score;
# - `rho` and `nu`: the residual sum of squares and the trace of `A` per unit,
#   with rows `RSS_j - n_j rho` and `tr_j - n_j nu`. The group's share of the
#   trace is `p n_j / n + n_j / d_j - lambda x_j' H^-1 x_j / d_j^2`, with `H`
#   the summed information of `beta`;
# - `lambda`: the group's share of the derivative of the GCV score in
#   `lambda` along `beta`, `RSS_j' (1 - nu) + 2 rho tr_j'`, up to a positive
#   factor. The derivative of `H` in `lambda` is part of `tr A'` through
#   every group, and each group's row has the part from its own term of `H`.
re_hand_gcv_rows <- function(theta, a, X, group) {
  p <- ncol(X)
  n <- length(a)
  n_groups <- max(group)
  beta <- theta[seq_len(p)]
  delta <- theta[p + seq_len(p)]
  rho <- theta[[2 * p + 1]]
  nu <- theta[[2 * p + 2]]
  lambda <- theta[[2 * p + 3]]
  r <- as.vector(a - X %*% beta)

  pieces <- lapply(seq_len(n_groups), function(j) {
    rows <- group == j
    Xj <- X[rows, , drop = FALSE]
    list(
      n = sum(rows),
      r = r[rows],
      S = sum(r[rows]),
      x = colSums(Xj),
      C = crossprod(Xj),
      Xr = as.vector(crossprod(Xj, r[rows])),
      d = sum(rows) + lambda
    )
  })
  H <- matrix(0, p, p)
  H_dot <- matrix(0, p, p)
  for (pc in pieces) {
    H <- H + pc$C - tcrossprod(pc$x) / pc$d
    H_dot <- H_dot + tcrossprod(pc$x) / pc$d^2
  }
  H_inv <- solve(H)
  N <- H_inv %*% H_dot %*% H_inv

  out <- lapply(pieces, function(pc) {
    u <- pc$Xr - pc$x * pc$S / pc$d
    delta_row <- -as.vector((pc$C - tcrossprod(pc$x) / pc$d) %*% delta) +
      pc$x * pc$S / pc$d^2
    e <- pc$r - pc$S / pc$d
    rss <- sum(e^2)
    q <- sum(pc$x * (H_inv %*% pc$x))
    trace <- p * pc$n / n + pc$n / pc$d - lambda * q / pc$d^2
    rss_beta <- -2 * pc$Xr + 2 * pc$x * pc$S * (pc$n + 2 * lambda) / pc$d^2
    rss_lambda <- 2 * lambda * pc$S^2 / pc$d^3
    trace_lambda <- -pc$n /
      pc$d^2 -
      q / pc$d^2 +
      2 * lambda * q / pc$d^3 +
      lambda * sum(pc$x * (N %*% pc$x)) / pc$d^2
    lambda_row <- (sum(rss_beta * delta) + rss_lambda) *
      (1 - nu) +
      2 * rho * trace_lambda
    c(u, delta_row, rss - pc$n * rho, trace - pc$n * nu, lambda_row)
  })
  do.call(rbind, out)
}

# The fitted dose of the GCV model at `theta`: the fixed part plus each
# group's predicted intercept `S_j / d_j`.
re_hand_gcv_fitted <- function(theta, a, X, group) {
  p <- ncol(X)
  beta <- theta[seq_len(p)]
  lambda <- theta[[2 * p + 3]]
  r <- as.vector(a - X %*% beta)
  S <- as.vector(rowsum(r, group, reorder = TRUE))
  n_j <- tabulate(group)
  as.vector(X %*% beta) + (S / (n_j + lambda))[group]
}

# The GCV score of the gaussian random-intercept model at `lambda`, from its
# definition: the fit at that ratio, its residual sum of squares, and the
# trace of its influence matrix, built in full.
re_hand_gcv_score <- function(lambda, a, X, group) {
  n <- length(a)
  Z <- stats::model.matrix(~ factor(group) - 1)
  design <- cbind(X, Z)
  penalty <- diag(c(rep(0, ncol(X)), rep(lambda, ncol(Z))))
  A <- design %*% solve(crossprod(design) + penalty, t(design))
  rss <- sum((a - A %*% a)^2)
  n * rss / (n - sum(diag(A)))^2
}

# The stacked system of `ipw()` for a gaussian random-intercept dose model
# fit by GCV and a weighted linear outcome model, solved by Newton's method
# from the fit, with a CR1 sandwich over the groups. The weights are
# stabilized normal weights with the dose density's spread estimated, as
# `re_hand_dose_stack()` builds them. `init` holds the fit's `beta`,
# `lambda`, and the outcome model's `gamma`; the helpers `delta`, `rho`, and
# `nu`, the spread, and the marginal moments are seeded at their roots.
re_hand_gcv_dose_stack <- function(dose, X, group, y, X_out, init) {
  group <- as.integer(factor(group))
  p <- ncol(X)
  n <- length(dose)
  n_model <- 2 * p + 3

  contributions <- function(theta) {
    model <- theta[seq_len(n_model)]
    sigma2_d <- theta[[n_model + 1]]
    stab <- theta[n_model + 2:3]
    gamma <- theta[n_model + 3 + seq_len(ncol(X_out))]
    mu <- re_hand_gcv_fitted(model, dose, X, group)
    w <- stats::dnorm(dose, stab[[1]], sqrt(stab[[2]])) /
      stats::dnorm(dose, mu, sqrt(sigma2_d))
    unit_rows <- cbind(
      (dose - mu)^2 - sigma2_d,
      dose - stab[[1]],
      (dose - stab[[1]])^2 - stab[[2]],
      w * X_out * as.vector(y - X_out %*% gamma)
    )
    cbind(
      re_hand_gcv_rows(model, dose, X, group),
      rowsum(unit_rows, group, reorder = TRUE)
    )
  }
  sums <- function(theta) colSums(contributions(theta))

  # The helpers are linear in their own rows, so one step from zero reaches
  # their roots at the fit's `beta` and `lambda`.
  model <- c(init$beta, numeric(p), 0, 0, init$lambda)
  helpers <- p + seq_len(p + 2)
  model_sums <- function(m) colSums(re_hand_gcv_rows(m, dose, X, group))
  J <- re_hand_jacobian(model_sums, model)
  model[helpers] <- model[helpers] -
    solve(J[helpers, helpers], model_sums(model)[helpers])
  mu <- re_hand_gcv_fitted(model, dose, X, group)
  theta <- c(
    model,
    mean((dose - mu)^2),
    mean(dose),
    mean((dose - mean(dose))^2),
    init$gamma
  )

  for (iteration in 1:50) {
    step <- solve(re_hand_jacobian(sums, theta), sums(theta))
    theta <- theta - step
    if (max(abs(step) / (abs(theta) + 1e-8)) < 1e-12) {
      break
    }
  }

  psi <- contributions(theta)
  bread_inv <- solve(re_hand_jacobian(sums, theta))
  n_clusters <- nrow(psi)
  q <- length(theta)
  vcov <- bread_inv %*%
    crossprod(psi) %*%
    t(bread_inv) *
    n_clusters /
    (n_clusters - 1) *
    (n - 1) /
    (n - q)
  position <- 2 * p + 3

  list(
    theta = theta,
    vcov = vcov,
    slope = theta[[q]],
    slope_se = sqrt(vcov[q, q]),
    lambda = theta[[position]],
    lambda_se = sqrt(vcov[position, position]),
    rho = theta[[2 * p + 1]],
    nu = theta[[2 * p + 2]]
  )
}

# The stack of `re_hand_gcv_dose_stack()` for the data `dat` with the dose
# model `ps_mod`, the outcome `y ~ dose`, and the model's covariates `~ x`.
re_hand_gcv_dose_fit <- function(ps_mod, outcome_mod, dat) {
  re_hand_gcv_dose_stack(
    dose = dat$dose,
    X = stats::model.matrix(~x, dat),
    group = dat$g,
    y = dat$y,
    X_out = stats::model.matrix(~dose, dat),
    init = list(
      beta = unname(stats::coef(ps_mod)[c("(Intercept)", "x")]),
      lambda = re_hand_lambda(ps_mod),
      gamma = unname(stats::coef(outcome_mod))
    )
  )
}

# ---- UBRE ------------------------------------------------------------------

# The joint mode of a logistic model with a random intercept penalized by
# `lambda b' b / 2`, by Newton's method on all of its coefficients at once,
# with steps no longer than 5.
re_hand_joint_mode <- function(lambda, X, z, group, tol = 1e-13) {
  n_groups <- max(group)
  Z <- stats::model.matrix(~ factor(group) - 1)
  design <- cbind(X, Z)
  penalty <- diag(c(rep(0, ncol(X)), rep(lambda, n_groups)))
  coefs <- numeric(ncol(design))
  for (iteration in 1:500) {
    e <- stats::plogis(as.vector(design %*% coefs))
    score <- as.vector(crossprod(design, z - e)) -
      as.vector(penalty %*% coefs)
    info <- crossprod(design, e * (1 - e) * design) + penalty
    step <- solve(info, score)
    if (max(abs(step)) > 5) {
      step <- step * 5 / max(abs(step))
    }
    coefs <- coefs + step
    if (max(abs(step)) < tol) {
      break
    }
  }
  list(
    beta = coefs[seq_len(ncol(X))],
    b = coefs[ncol(X) + seq_len(n_groups)],
    design = design,
    penalty = penalty,
    coefs = coefs
  )
}

# The UBRE score of the logistic random-intercept model at `lambda`, from its
# definition at the joint mode: `dev / n + 2 tr A / n - 1`, with the
# influence matrix of the penalized working fit built in full.
re_hand_ubre_score <- function(lambda, X, z, group) {
  mode <- re_hand_joint_mode(lambda, X, z, group)
  e <- stats::plogis(as.vector(mode$design %*% mode$coefs))
  w <- e * (1 - e)
  info <- crossprod(mode$design, w * mode$design) + mode$penalty
  trace <- sum(diag(solve(info, crossprod(mode$design, w * mode$design))))
  deviance <- -2 * sum(z * log(e) + (1 - z) * log(1 - e))
  n <- length(z)
  deviance / n + 2 * trace / n - 1
}

# The rows of each group for a logistic model with a random intercept whose
# smoothing parameter is chosen by UBRE, at the shared coefficients `beta`,
# the predicted intercepts `b` of each group given `beta` and `lambda`, and
# the derivative `delta` of the joint-mode coefficients in `lambda`. One row
# per group, in the columns `(beta, lambda, delta)`:
#
# - `beta`: the score `X_j' (z_j - e_j)`;
# - `lambda`: the group's share of `n / 2` times the derivative of the UBRE
#   score along the joint mode: of half the deviance, `-sum_i (z_i - e_i)
#   eta_i'` with `eta' = X delta + b_j'` and `b_j' = -(q_j' delta + b_j) /
#   D_j`, and of the trace `p n_j / n + W_j / D_j - lambda s_j / D_j^2`, with
#   `s_j = q_j' M^-1 q_j`. As for GCV, each group's row has the part of the
#   derivative of `M` from its own term;
# - `delta`: `q_j b_j / D_j - (C_j - q_j q_j' / D_j) delta`.
#
# Here `w = e (1 - e)`, `W_j` and `q_j` are the group's sums of `w` and of
# `w x`, `C_j = X_j' diag(w) X_j`, `D_j = W_j + lambda`, and `M` is the sum of
# `C_j - q_j q_j' / D_j`.
re_hand_ubre_rows <- function(beta, lambda, delta, b, X, z, group) {
  p <- ncol(X)
  n_groups <- max(group)
  eta0 <- as.vector(X %*% beta)

  pieces <- lapply(seq_len(n_groups), function(j) {
    rows <- group == j
    Xj <- X[rows, , drop = FALSE]
    e <- stats::plogis(eta0[rows] + b[[j]])
    w <- e * (1 - e)
    W <- sum(w)
    q <- colSums(w * Xj)
    D <- W + lambda
    b_dot <- -(sum(q * delta) + b[[j]]) / D
    eta_dot <- as.vector(Xj %*% delta) + b_dot
    w_dot <- w * (1 - 2 * e) * eta_dot
    list(
      Xj = Xj,
      z = z[rows],
      e = e,
      w = w,
      W = W,
      q = q,
      D = D,
      C = crossprod(Xj, w * Xj),
      b = b[[j]],
      eta_dot = eta_dot,
      w_dot = w_dot,
      W_dot = sum(w_dot),
      q_dot = colSums(w_dot * Xj),
      D_dot = sum(w_dot) + 1
    )
  })
  M <- matrix(0, p, p)
  for (pc in pieces) {
    M <- M + pc$C - tcrossprod(pc$q) / pc$D
  }
  M_inv <- solve(M)
  N <- M_inv %*%
    Reduce(
      `+`,
      lapply(pieces, function(pc) {
        tcrossprod(pc$q) / pc$D^2
      })
    ) %*%
    M_inv

  out <- lapply(pieces, function(pc) {
    resid <- pc$z - pc$e
    u <- colSums(resid * pc$Xj)
    half_deviance <- -sum(resid * pc$eta_dot)
    s <- sum(pc$q * (M_inv %*% pc$q))
    s_dot_own <- 2 * sum(pc$q_dot * (M_inv %*% pc$q))
    M_dot_own <- crossprod(pc$Xj, pc$w_dot * pc$Xj) -
      (tcrossprod(pc$q_dot, pc$q) + tcrossprod(pc$q, pc$q_dot)) / pc$D +
      tcrossprod(pc$q) * pc$D_dot / pc$D^2
    trace <- (pc$W_dot * pc$D - pc$W * pc$D_dot) /
      pc$D^2 -
      s / pc$D^2 -
      lambda * s_dot_own / pc$D^2 +
      2 * lambda * s * pc$D_dot / pc$D^3 +
      lambda * sum(M_dot_own * N)
    delta_row <- pc$q *
      pc$b /
      pc$D -
      as.vector((pc$C - tcrossprod(pc$q) / pc$D) %*% delta)
    c(u, half_deviance + trace, delta_row)
  })
  do.call(rbind, out)
}

# The stacked system of `ipw()` for a logistic random-intercept propensity
# score model fit by UBRE and a weighted linear outcome model for the ATE,
# solved by Newton's method from the fit, with a CR1 sandwich over the
# groups. The predicted intercepts are the modes of `re_hand_binary_modes()`
# at the variance `1 / lambda`. `init` holds the fit's `beta`, `lambda`, and
# predicted intercepts `b`, and the outcome model's `gamma`; `delta` is
# seeded at the root of its rows.
re_hand_ubre_binary_stack <- function(z, X, group, y, init) {
  group <- as.integer(factor(group))
  p <- ncol(X)
  n <- length(z)
  X_out <- cbind(1, z)
  X1 <- cbind(1, rep(1, n))
  X0 <- cbind(1, rep(0, n))
  k <- ncol(X_out)
  last <- new.env(parent = emptyenv())
  last$modes <- init$b

  contributions <- function(theta) {
    beta <- theta[seq_len(p)]
    lambda <- theta[[p + 1]]
    delta <- theta[p + 1 + seq_len(p)]
    pos <- 2 * p + 1
    gamma <- theta[pos + seq_len(k)]
    mu <- theta[pos + k + 1:2]
    d <- theta[[pos + k + 3]]
    eta0 <- as.vector(X %*% beta)
    b <- re_hand_binary_modes(eta0, z, group, 1 / lambda, last$modes)
    last$modes <- b
    e <- stats::plogis(eta0 + b[group])
    w <- 1 / (z * e + (1 - z) * (1 - e))
    unit_rows <- cbind(
      w * X_out * as.vector(y - X_out %*% gamma),
      as.vector(X1 %*% gamma) - mu[[1]],
      as.vector(X0 %*% gamma) - mu[[2]],
      (mu[[1]] - mu[[2]] - d) / n
    )
    cbind(
      re_hand_ubre_rows(beta, lambda, delta, b, X, z, group),
      rowsum(unit_rows, group, reorder = TRUE)
    )
  }
  sums <- function(theta) colSums(contributions(theta))

  delta_sums <- function(delta) {
    rows <- re_hand_ubre_rows(
      init$beta,
      init$lambda,
      delta,
      init$b,
      X,
      z,
      group
    )
    colSums(rows[, p + 1 + seq_len(p), drop = FALSE])
  }
  c0 <- delta_sums(numeric(p))
  A <- vapply(
    seq_len(p),
    function(j) delta_sums(replace(numeric(p), j, 1)) - c0,
    numeric(p)
  )
  delta <- -solve(matrix(A, p, p), c0)
  pred1 <- mean(X1 %*% init$gamma)
  pred0 <- mean(X0 %*% init$gamma)
  theta <- c(
    init$beta,
    init$lambda,
    delta,
    init$gamma,
    pred1,
    pred0,
    pred1 - pred0
  )

  for (iteration in 1:50) {
    step <- solve(re_hand_jacobian(sums, theta), sums(theta))
    theta <- theta - step
    if (max(abs(step) / (abs(theta) + 1e-8)) < 1e-12) {
      break
    }
  }

  psi <- contributions(theta)
  bread_inv <- solve(re_hand_jacobian(sums, theta))
  n_clusters <- nrow(psi)
  q <- length(theta)
  vcov <- bread_inv %*%
    crossprod(psi) %*%
    t(bread_inv) *
    n_clusters /
    (n_clusters - 1) *
    (n - 1) /
    (n - q)

  list(
    theta = theta,
    vcov = vcov,
    effect = theta[[q]],
    effect_se = sqrt(vcov[q, q]),
    lambda = theta[[p + 1]],
    lambda_se = sqrt(vcov[p + 1, p + 1])
  )
}

# The stack of `re_hand_ubre_binary_stack()` for the data `dat` with the
# propensity score model `ps_mod`, the outcome `y ~ z`, and the model's
# covariates `~ x`.
re_hand_ubre_binary_fit <- function(ps_mod, outcome_mod, dat) {
  intercepts <- grepl("^s\\(g\\)", names(stats::coef(ps_mod)))
  re_hand_ubre_binary_stack(
    z = dat$z,
    X = stats::model.matrix(~x, dat),
    group = dat$g,
    y = dat$y,
    init = list(
      beta = unname(stats::coef(ps_mod)[!intercepts]),
      lambda = re_hand_lambda(ps_mod),
      b = unname(stats::coef(ps_mod)[intercepts]),
      gamma = unname(stats::coef(outcome_mod))
    )
  )
}

# The reported slope of a dose model's result and its standard error, beside
# a hand-built stack's.
expect_re_default_matches_hand <- function(result, hand, tolerance = 1e-6) {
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
