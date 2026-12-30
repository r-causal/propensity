# Independent computations for propensity score models whose random effects
# give each cluster a block of coefficients: a random intercept with a random
# slope, intercepts of wards nested in hospitals, and a factor-smooth. Every
# cluster's marginal covariance, or its Laplace approximation, is written out
# with dense matrices and inverted directly, so none of these shares code with
# the forms `ipw()` uses.

# Clustered data in which each cluster `g` has a random intercept, a random
# slope on `x`, and two wards `ward` with an effect of their own. `wiggle_sd`
# adds a curve in `x` to each cluster, for a factor-smooth. The exposure `z`
# and the dose share the cluster terms, the dose with less of them, so that
# its marginal variance is below twice its conditional one and stabilized
# normal weights have a finite variance. The outcome carries the cluster's
# intercept. `sizes` is recycled to one size per cluster. With `smooth`, a
# second covariate `x2` enters both exposures as a curve, for a smooth beside
# the cluster terms.
sim_re_block <- function(
  seed = 3321,
  n_clusters = 20,
  sizes = 12,
  intercept_sd = 0.8,
  slope_sd = 0.5,
  ward_sd = 0.5,
  wiggle_sd = 0,
  smooth = FALSE
) {
  withr::with_seed(seed, {
    sizes <- rep_len(sizes, n_clusters)
    g <- factor(rep(seq_len(n_clusters), times = sizes))
    n <- length(g)
    ward <- interaction(
      g,
      unlist(lapply(sizes, function(m) rep(1:2, length.out = m))),
      drop = TRUE,
      sep = "_"
    )
    u <- stats::rnorm(n_clusters, sd = intercept_sd)
    s <- stats::rnorm(n_clusters, sd = slope_sd)
    v <- stats::rnorm(nlevels(ward), sd = ward_sd)
    wiggle <- stats::rnorm(n_clusters, sd = wiggle_sd)
    x <- stats::rnorm(n)
    base <- u[g] + s[g] * x + v[ward]
    curve <- wiggle[g] * sin(2 * x)
    lp <- base + curve
    if (smooth) {
      x2 <- stats::runif(n, -2, 2)
      lp <- lp + 0.8 * sin(1.5 * x2)
    }
    z <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.6 * x + lp))
    dose <- 1 + 0.3 * x + 0.7 * base + 0.35 * curve + stats::rnorm(n)
    y <- 1 + 0.5 * z + 0.3 * dose + 0.3 * x + u[g] + stats::rnorm(n)
    dat <- data.frame(g, ward, x, z, dose, y)
    if (smooth) {
      dat$x2 <- x2
    }
    dat
  })
}

# The pieces of a fitted `mgcv::gam()` whose random-effect and factor-smooth
# terms are the terms of the clusters, read from the fit: the columns of those
# terms (`cols`) and their design `Z`, the variance parameter each column
# belongs to (`term`, one per penalty of those terms), the smoothing parameter
# of each variance parameter on the scale of its penalty (`lambda`), named as
# mgcv names its smoothing parameters, the design of every other column (`X`),
# and the penalty of those columns at their smoothing parameters (`S`).
re_block_pieces <- function(ps_mod) {
  sp <- if (length(ps_mod$full.sp) > 0) ps_mod$full.sp else ps_mod$sp
  coef_names <- names(stats::coef(ps_mod))
  full <- matrix(0, length(coef_names), length(coef_names))
  cols <- integer(0)
  term <- integer(0)
  lambda <- numeric(0)
  term_names <- character(0)
  k <- 0
  for (smooth in ps_mod$smooth) {
    idx <- smooth$first.para:smooth$last.para
    local <- inherits(smooth, c("random.effect", "fs.interaction"))
    for (m in seq_along(smooth$S)) {
      k <- k + 1
      S <- as.matrix(smooth$S[[m]])
      full[idx, idx] <- full[idx, idx] + sp[[k]] * S
      if (local) {
        support <- idx[diag(S) != 0]
        cols <- c(cols, support)
        term <- c(term, rep(length(lambda) + 1L, length(support)))
        first <- which(diag(S) != 0)[[1]]
        lambda <- c(lambda, sp[[k]] * S[first, first])
        term_names <- c(
          term_names,
          if (length(smooth$S) == 1) smooth$label else paste0(smooth$label, m)
        )
      }
    }
  }
  names(lambda) <- term_names
  design <- unname(stats::model.matrix(ps_mod))
  ord <- order(cols)
  list(
    cols = cols[ord],
    term = term[ord],
    lambda = lambda,
    Z = design[, cols[ord], drop = FALSE],
    X = design[, -cols, drop = FALSE],
    S = full[-cols, -cols, drop = FALSE],
    shared = coef_names[-cols]
  )
}

# The columns of `Z` that are non-zero in the rows of cluster `j`.
re_block_cluster_cols <- function(Z, group, j) {
  which(colSums(Z[group == j, , drop = FALSE] != 0) > 0)
}

# ---- the gaussian block, one cluster at a time -----------------------------

# The marginal covariance of a cluster's dose, `sigma2 I + Z diag(v) Z'`, with
# `v_col` the variance of each of its coefficients.
re_block_V <- function(Zj, v_col, sigma2) {
  sigma2 * diag(nrow(Zj)) + Zj %*% (v_col * t(Zj))
}

# A cluster's marginal log-likelihood, up to a constant.
re_block_loglik <- function(r, Zj, v_col, sigma2) {
  V <- re_block_V(Zj, v_col, sigma2)
  -0.5 *
    (as.double(determinant(V)$modulus) + sum(r * solve(V, r)))
}

# A cluster's score of its marginal log-likelihood in `(beta, v, sigma2)`,
# with `term` the variance parameter of each of its columns and `K` the
# number of variance parameters.
re_block_group_score <- function(r, Xj, Zj, term, v, sigma2, K) {
  Vinv <- solve(re_block_V(Zj, v[term], sigma2))
  Vr <- as.vector(Vinv %*% r)
  s_v <- vapply(
    seq_len(K),
    function(k) {
      Zk <- Zj[, term == k, drop = FALSE]
      0.5 * (sum(crossprod(Zk, Vr)^2) - sum(Zk * (Vinv %*% Zk)))
    },
    numeric(1)
  )
  c(
    as.vector(crossprod(Xj, Vr)),
    s_v,
    0.5 * (sum(Vr^2) - sum(diag(Vinv)))
  )
}

# A cluster's share of the derivative of `-0.5 log |H|` in `(v, sigma2)`,
# with `P` the matrix that derivative is traced against.
re_block_group_reml <- function(Xj, Zj, term, v, sigma2, P, K) {
  Vinv <- solve(re_block_V(Zj, v[term], sigma2))
  VX <- Vinv %*% Xj
  d_v <- vapply(
    seq_len(K),
    function(k) {
      ZkVX <- crossprod(Zj[, term == k, drop = FALSE], VX)
      0.5 * sum(P * crossprod(ZkVX))
    },
    numeric(1)
  )
  c(d_v, 0.5 * sum(P * crossprod(VX)))
}

re_block_group_info <- function(Xj, Zj, v_col, sigma2) {
  if (ncol(Xj) == 0L) {
    return(matrix(0, 0L, 0L))
  }
  crossprod(Xj, solve(re_block_V(Zj, v_col, sigma2), Xj))
}

# A cluster's predicted coefficients, `diag(v) Z' V^-1 r`.
re_block_blup <- function(r, Zj, v_col, sigma2) {
  v_col * as.vector(crossprod(Zj, solve(re_block_V(Zj, v_col, sigma2), r)))
}

# The rows of each cluster of a gaussian block model in
# `(beta, v_1, ..., v_K, sigma2)`, one row per cluster, with the terms of the
# REML or ML criterion and of the penalty `S` of the other smooths, which are
# spread over the units as `re_hand_dose_stack()` spreads them, and the
# predicted coefficient of every column of `Z`. With `criterion = NA` the
# variance rows are those of the marginal likelihood alone.
re_block_dose_rows <- function(
  beta,
  v,
  sigma2,
  a,
  X,
  Z,
  term,
  group,
  criterion = "REML",
  S = NULL,
  aliased = 0
) {
  K <- max(term)
  p <- ncol(X)
  n <- length(a)
  G <- max(group)
  if (is.null(S)) {
    S <- matrix(0, p, p)
  }
  rank_S <- re_hand_penalty_rank(S)
  share <- tabulate(group, G) / n
  r <- as.vector(a - X %*% beta)
  rows <- matrix(0, G, p + K + 1L)
  blup <- numeric(ncol(Z))
  info <- matrix(0, p, p)
  for (j in seq_len(G)) {
    in_j <- group == j
    cj <- re_block_cluster_cols(Z, group, j)
    Xj <- X[in_j, , drop = FALSE]
    Zj <- Z[in_j, cj, drop = FALSE]
    rows[j, ] <- re_block_group_score(r[in_j], Xj, Zj, term[cj], v, sigma2, K)
    blup[cj] <- re_block_blup(r[in_j], Zj, v[term[cj]], sigma2)
    info <- info + re_block_group_info(Xj, Zj, v[term[cj]], sigma2)
  }
  integrates <- !is.na(criterion) &&
    p > 0 &&
    (identical(criterion, "REML") || rank_S > 0)
  P <- matrix(0, p, p)
  if (integrates) {
    P <- re_hand_remainder(info + S / sigma2, S, criterion)
    for (j in seq_len(G)) {
      in_j <- group == j
      cj <- re_block_cluster_cols(Z, group, j)
      rows[j, p + seq_len(K + 1L)] <- rows[j, p + seq_len(K + 1L)] +
        re_block_group_reml(
          X[in_j, , drop = FALSE],
          Z[in_j, cj, drop = FALSE],
          term[cj],
          v,
          sigma2,
          P,
          K
        )
    }
  }
  if (rank_S > 0) {
    S_beta <- as.vector(S %*% beta)
    rows[, seq_len(p)] <- rows[, seq_len(p), drop = FALSE] -
      outer(share, S_beta) / sigma2
    if (!is.na(criterion)) {
      rows[, p + K + 1L] <- rows[, p + K + 1L] +
        share *
          (sum(beta * S_beta) /
            (2 * sigma2^2) -
            rank_S / (2 * sigma2) +
            0.5 * sum(P * S) / sigma2^2)
    }
  }
  if (identical(criterion, "REML") && aliased > 0) {
    rows[, p + K + 1L] <- rows[, p + K + 1L] + 0.5 * aliased / sigma2 * share
  }
  list(rows = rows, blup = blup)
}

# The penalized generalized least squares coefficients of a gaussian block
# model at given variances, with the covariance of every cluster inverted
# directly.
re_block_dose_gls <- function(v, sigma2, a, X, Z, term, group, S = NULL) {
  p <- ncol(X)
  if (p == 0L) {
    return(numeric(0))
  }
  if (is.null(S)) {
    S <- matrix(0, p, p)
  }
  lhs <- S / sigma2
  rhs <- numeric(p)
  for (j in seq_len(max(group))) {
    in_j <- group == j
    cj <- re_block_cluster_cols(Z, group, j)
    Vinv <- solve(re_block_V(Z[in_j, cj, drop = FALSE], v[term[cj]], sigma2))
    Xj <- X[in_j, , drop = FALSE]
    lhs <- lhs + crossprod(Xj, Vinv %*% Xj)
    rhs <- rhs + as.vector(crossprod(Xj, Vinv %*% a[in_j]))
  }
  as.vector(solve(lhs, rhs))
}

# The fraction of a constant shift in a cluster's residuals that the predicted
# coefficients of a gaussian block model absorb, averaged over the units:
# `1' Z_j D_j^-1 Z_j' 1 / n_j` with `D_j = Z_j' Z_j + sigma2 diag(v)^-1`.
re_block_dose_share <- function(v, sigma2, Z, term, group) {
  kept <- numeric(length(group))
  for (j in seq_len(max(group))) {
    in_j <- group == j
    cj <- re_block_cluster_cols(Z, group, j)
    # A cluster whose rows are zero in every column has a share of zero.
    if (length(cj) == 0L) {
      next
    }
    Zj <- Z[in_j, cj, drop = FALSE]
    D <- crossprod(Zj) + diag(sigma2 / v[term[cj]], length(cj))
    one <- colSums(Zj)
    kept[in_j] <- sum(one * solve(D, one)) / sum(in_j)
  }
  mean(kept)
}

# The whole data's gaussian criterion with no cluster structure: the marginal
# log-likelihood `-0.5 log |V| - 0.5 r' V^-1 r` with `V` the covariance of
# every unit at once, less the penalty of the other smooths, and with the
# log-determinant of the information of `beta`, `H = X' V^-1 X + S / sigma2`:
# over every coefficient under REML, and over the range of `S` under ML.
re_block_dense_dose <- function(
  beta,
  v,
  sigma2,
  a,
  X,
  Z,
  term,
  criterion = "REML",
  S = NULL,
  aliased = 0
) {
  p <- ncol(X)
  if (is.null(S)) {
    S <- matrix(0, p, p)
  }
  V <- re_block_V(Z, v[term], sigma2)
  r <- as.vector(a - X %*% beta)
  rank_S <- re_hand_penalty_rank(S)
  value <- -0.5 *
    as.double(determinant(V)$modulus) -
    0.5 * sum(r * solve(V, r)) -
    0.5 * sum(beta * (S %*% beta)) / sigma2 -
    0.5 * rank_S * log(sigma2)
  H <- crossprod(X, solve(V, X)) + S / sigma2
  if (identical(criterion, "REML")) {
    value <- value -
      0.5 * as.double(determinant(H)$modulus) +
      0.5 * aliased * log(sigma2)
  } else if (rank_S > 0) {
    decomposition <- eigen(S, symmetric = TRUE)
    values <- decomposition$values
    Q <- decomposition$vectors[, values > 1e-10 * max(values), drop = FALSE]
    value <- value - 0.5 * as.double(determinant(crossprod(Q, H %*% Q))$modulus)
  }
  value
}

# Derivatives of a scalar function by central differences with one
# Richardson step.
re_block_gradient <- function(f, theta) {
  as.vector(re_hand_jacobian(f, theta))
}

# ---- the binomial block, one cluster at a time -----------------------------

# The predicted coefficients of each cluster of a logistic block model, the
# mode of the cluster's log posterior with the coefficients' precisions
# `lambda_col`, found by Newton's method with `D = Z' W Z + diag(lambda_col)`
# and step halving, one cluster at a time.
re_block_binary_modes <- function(eta0, z, Z, group, lambda_col, start = NULL) {
  b <- if (is.null(start)) numeric(ncol(Z)) else as.double(start)
  posterior <- function(eta, zj, bj, lam) {
    sum(zj * eta - log1p(exp(eta))) - 0.5 * sum(lam * bj^2)
  }
  for (j in seq_len(max(group))) {
    in_j <- group == j
    cj <- re_block_cluster_cols(Z, group, j)
    if (length(cj) == 0) {
      next
    }
    Zj <- Z[in_j, cj, drop = FALSE]
    zj <- z[in_j]
    lam <- lambda_col[cj]
    bj <- b[cj]
    for (iteration in 1:200) {
      eta <- eta0[in_j] + as.vector(Zj %*% bj)
      e <- stats::plogis(eta)
      score <- as.vector(crossprod(Zj, zj - e)) - lam * bj
      D <- crossprod(Zj, e * (1 - e) * Zj) + diag(lam, length(cj))
      step <- as.vector(solve(D, score))
      current <- posterior(eta, zj, bj, lam)
      for (halving in 1:30) {
        trial <- bj + step
        if (
          posterior(eta0[in_j] + as.vector(Zj %*% trial), zj, trial, lam) >=
            current - 1e-12 * abs(current)
        ) {
          break
        }
        step <- step / 2
      }
      bj <- bj + step
      if (max(abs(step)) <= 1e-14 * (1 + max(abs(bj)))) {
        break
      }
    }
    b[cj] <- bj
  }
  b
}

# A cluster's Laplace approximation to its marginal log-likelihood at the
# shared coefficients `beta`, with its predicted coefficients at their mode.
re_block_binary_loglik <- function(beta, v, X, Z, term, z, group, j, start) {
  in_j <- group == j
  cj <- re_block_cluster_cols(Z, group, j)
  eta0 <- as.vector(X %*% beta)
  lambda_col <- 1 / v[term]
  b <- re_block_binary_modes(eta0, z, Z, group, lambda_col, start)
  Zj <- Z[in_j, cj, drop = FALSE]
  eta <- eta0[in_j] + as.vector(Zj %*% b[cj])
  e <- stats::plogis(eta)
  D <- crossprod(Zj, e * (1 - e) * Zj) + diag(lambda_col[cj], length(cj))
  sum(z[in_j] * eta - log1p(exp(eta))) -
    0.5 * sum(lambda_col[cj] * b[cj]^2) +
    0.5 * sum(log(lambda_col[cj])) -
    0.5 * as.double(determinant(D)$modulus)
}

# The rows of each cluster of a logistic block model in
# `(beta, v_1, ..., v_K, delta_1, ..., delta_K)`, one row per cluster, where
# `delta_k`, the k-th column of the matrix `delta`, is the derivative of the
# joint-mode coefficients in `v_k`. Each cluster's pieces are written with
# `D = Z' W Z + diag(1 / v)` inverted directly. With `reml = NA` the rows are
# those of `beta` alone. `penalty` is the penalty `S` of the other smooths.
re_block_binary_rows <- function(
  beta,
  v,
  delta,
  X,
  Z,
  term,
  z,
  group,
  offset = 0,
  reml = FALSE,
  start = NULL,
  penalty = NULL
) {
  K <- max(term)
  p <- ncol(X)
  G <- max(group)
  n <- length(z)
  S <- if (is.null(penalty)) matrix(0, p, p) else penalty
  rank_S <- re_hand_penalty_rank(S)
  share <- tabulate(group, G) / n
  S_beta <- as.vector(S %*% beta)
  delta <- matrix(delta, p, K)
  eta0 <- offset + as.vector(X %*% beta)
  lambda_col <- 1 / v[term]
  b <- re_block_binary_modes(eta0, z, Z, group, lambda_col, start)

  pieces <- lapply(seq_len(G), function(j) {
    in_j <- group == j
    cj <- re_block_cluster_cols(Z, group, j)
    Xj <- X[in_j, , drop = FALSE]
    Zj <- Z[in_j, cj, drop = FALSE]
    bj <- b[cj]
    e <- stats::plogis(eta0[in_j] + as.vector(Zj %*% bj))
    w <- e * (1 - e)
    D <- crossprod(Zj, w * Zj) + diag(lambda_col[cj], length(cj))
    Dinv <- if (length(cj) == 0L) D else solve(D)
    Q <- crossprod(Zj, w * Xj)
    list(
      Xj = Xj,
      Zj = Zj,
      tj = term[cj],
      bj = bj,
      w = w,
      w1 = w * (1 - 2 * e),
      Dinv = Dinv,
      Q = Q,
      u = as.vector(crossprod(Xj, z[in_j] - e)),
      M = crossprod(Xj, w * Xj) - crossprod(Q, Dinv %*% Q)
    )
  })
  if (is.na(reml)) {
    out <- do.call(rbind, lapply(pieces, function(pc) pc$u))
    return(list(rows = matrix(out, G, p) - outer(share, S_beta), modes = b))
  }

  M <- Reduce(`+`, lapply(pieces, function(pc) pc$M), matrix(0, p, p))
  integrates <- p > 0 && (isTRUE(reml) || rank_S > 0)
  P <- if (integrates) {
    re_hand_remainder(M + S, S, if (isTRUE(reml)) "REML" else "ML")
  }
  rows <- lapply(pieces, function(pc) {
    h <- rowSums((pc$Zj %*% pc$Dinv) * pc$Zj)
    db_beta <- -pc$Dinv %*% pc$Q
    x_tilde <- pc$Xj + pc$Zj %*% db_beta
    d_beta <- pc$u - 0.5 * as.vector(crossprod(x_tilde, pc$w1 * h))
    tau <- numeric(K)
    delta_rows <- matrix(0, p, K)
    for (k in seq_len(K)) {
      in_k <- as.double(pc$tj == k)
      d_lambda <- -in_k / v[[k]]^2
      db_v <- -as.vector(pc$Dinv %*% (d_lambda * pc$bj))
      deta_v <- as.vector(pc$Zj %*% db_v)
      dD_v <- crossprod(pc$Zj, pc$w1 * deta_v * pc$Zj) +
        diag(d_lambda, length(in_k))
      d_v <- -0.5 *
        sum(d_lambda * pc$bj^2) -
        0.5 * sum(in_k) / v[[k]] -
        0.5 * sum(pc$Dinv * dD_v)
      tau[[k]] <- d_v + sum(d_beta * delta[, k])
      if (integrates) {
        deta <- as.vector(x_tilde %*% delta[, k]) + deta_v
        dw <- pc$w1 * deta
        dD <- crossprod(pc$Zj, dw * pc$Zj) + diag(d_lambda, length(in_k))
        dQ <- crossprod(pc$Zj, dw * pc$Xj)
        DQ <- pc$Dinv %*% pc$Q
        dM <- crossprod(pc$Xj, dw * pc$Xj) -
          crossprod(dQ, DQ) -
          crossprod(DQ, dQ) +
          crossprod(DQ, dD %*% DQ)
        tau[[k]] <- tau[[k]] - 0.5 * sum(P * dM)
      }
      delta_rows[, k] <- -as.vector(pc$M %*% delta[, k]) -
        as.vector(crossprod(pc$Q, db_v))
    }
    c(pc$u, tau, as.vector(delta_rows))
  })
  rows <- do.call(rbind, rows)
  if (rank_S > 0) {
    rows[, seq_len(p)] <- rows[, seq_len(p), drop = FALSE] -
      outer(share, S_beta)
    rows[, p + seq_len(K)] <- rows[, p + seq_len(K), drop = FALSE] -
      outer(share, as.vector(crossprod(S_beta, delta)))
    S_delta <- as.vector(S %*% delta)
    rows[, p + K + seq_len(p * K)] <- rows[, p + K + seq_len(p * K)] -
      outer(share, S_delta)
  }
  list(rows = rows, modes = b)
}

# The fraction of a constant shift in a cluster's linear predictor that the
# predicted coefficients of a logistic block model absorb, averaged over the
# units: `1' W Z D^-1 Z' W 1 / 1' W 1` at the modes `b`.
re_block_binary_share <- function(beta, v, b, X, Z, term, group, offset = 0) {
  e <- stats::plogis(offset + as.vector(X %*% beta) + as.vector(Z %*% b))
  w <- e * (1 - e)
  kept <- numeric(length(group))
  for (j in seq_len(max(group))) {
    in_j <- group == j
    cj <- re_block_cluster_cols(Z, group, j)
    if (length(cj) == 0L) {
      next
    }
    Zj <- Z[in_j, cj, drop = FALSE]
    D <- crossprod(Zj, w[in_j] * Zj) + diag(1 / v[term[cj]], length(cj))
    zw <- as.vector(crossprod(Zj, w[in_j]))
    kept[in_j] <- sum(zw * solve(D, zw)) / sum(w[in_j])
  }
  mean(kept)
}

# The joint mode of a logistic block model over every coefficient at once, the
# shared ones and the predicted ones, with the precisions `1 / v` of the
# predicted ones and the penalty `S` of the shared ones, and the Laplace
# approximation to the criterion there with no cluster structure: over every
# coefficient under REML, and over the coefficients a penalty reaches under ML.
re_block_dense_binary <- function(
  v,
  X,
  Z,
  term,
  z,
  criterion = "REML",
  S = NULL,
  start = NULL
) {
  p <- ncol(X)
  q <- ncol(Z)
  if (is.null(S)) {
    S <- matrix(0, p, p)
  }
  A <- cbind(X, Z)
  S_full <- matrix(0, p + q, p + q)
  S_full[seq_len(p), seq_len(p)] <- S
  S_full[p + seq_len(q), p + seq_len(q)] <- diag(1 / v[term], q)
  theta <- if (is.null(start)) numeric(p + q) else start
  objective <- function(th) {
    eta <- as.vector(A %*% th)
    sum(z * eta - log1p(exp(eta))) - 0.5 * sum(th * (S_full %*% th))
  }
  for (iteration in 1:200) {
    e <- stats::plogis(as.vector(A %*% theta))
    score <- as.vector(crossprod(A, z - e)) - as.vector(S_full %*% theta)
    H <- crossprod(A, e * (1 - e) * A) + S_full
    step <- as.vector(solve(H, score))
    current <- objective(theta)
    for (halving in 1:30) {
      if (objective(theta + step) >= current - 1e-12 * abs(current)) {
        break
      }
      step <- step / 2
    }
    theta <- theta + step
    if (max(abs(step)) <= 1e-14 * (1 + max(abs(theta)))) {
      break
    }
  }
  e <- stats::plogis(as.vector(A %*% theta))
  H <- crossprod(A, e * (1 - e) * A) + S_full
  if (identical(criterion, "REML")) {
    log_det <- as.double(determinant(H)$modulus)
  } else {
    decomposition <- eigen(S_full, symmetric = TRUE)
    values <- decomposition$values
    Q <- decomposition$vectors[, values > 1e-10 * max(values), drop = FALSE]
    log_det <- as.double(determinant(crossprod(Q, H %*% Q))$modulus)
  }
  list(
    value = objective(theta) + 0.5 * sum(log(1 / v[term])) - 0.5 * log_det,
    beta = theta[seq_len(p)],
    b = theta[p + seq_len(q)],
    theta = theta
  )
}

# ---- the stacks --------------------------------------------------------------

# The seeds of the block stacks read from a fitted `mgcv::gam()`: the shared
# coefficients, the variances in the form the criterion's root is read in,
# the predicted coefficients, the penalty of the shared coefficients, and the
# outcome model's coefficients. The residual variance of a gaussian fit is
# the penalized residual sum of squares over `n - p + r` under REML, with `r`
# the rank of the penalty, and over `n` under ML.
re_block_gam_init <- function(ps_mod, outcome_mod, criterion = "REML") {
  pieces <- re_block_pieces(ps_mod)
  coefs <- unname(stats::coef(ps_mod))
  alpha <- coefs[-pieces$cols]
  b <- coefs[pieces$cols]
  lambda_col <- pieces$lambda[pieces$term]
  binary <- identical(ps_mod$family$family, "binomial")
  sigma2 <- NA_real_
  if (!binary) {
    n <- length(ps_mod$y)
    p <- ncol(pieces$X)
    denom <- if (identical(criterion, "ML")) {
      n
    } else {
      n - p + re_hand_penalty_rank(pieces$S)
    }
    sigma2 <- (sum(stats::residuals(ps_mod)^2) +
      sum(alpha * (pieces$S %*% alpha)) +
      sum(lambda_col * b^2)) /
      denom
  }
  list(
    pieces = pieces,
    beta = alpha,
    v = if (binary) 1 / pieces$lambda else sigma2 / pieces$lambda,
    sigma2 = sigma2,
    b = b,
    penalty = unname(pieces$S),
    gamma = unname(stats::coef(outcome_mod))
  )
}

# The stacked system of `ipw()` for a gaussian block dose model and the
# outcome `y ~ dose` weighted by stabilized normal weights, solved by Newton's
# method from the fit, with a CR1 sandwich over the clusters `group`.
# `held` marks the variance parameters held at the fit's smoothing
# parameters, each at `sigma2 / lambda_k`. With every one held the residual
# variance is held as well. The result holds the slope, its standard error,
# the variances at the root, and the share there.
re_block_dose_stack <- function(
  ps_mod,
  outcome_mod,
  dat,
  criterion = "REML",
  held = NULL,
  group = as.integer(dat$g)
) {
  init <- re_block_gam_init(ps_mod, outcome_mod, criterion)
  pieces <- init$pieces
  X <- pieces$X
  Z <- pieces$Z
  term <- pieces$term
  lambda <- unname(pieces$lambda)
  S <- init$penalty
  K <- length(lambda)
  if (is.null(held)) {
    held <- rep(FALSE, K)
  }
  estimated <- !held
  free_sigma2 <- any(estimated)
  rows_criterion <- if (free_sigma2) criterion else NA
  dose <- dat$dose
  y <- dat$y
  X_out <- cbind(1, dose)
  p <- ncol(X)
  n <- length(dose)
  n_est <- sum(estimated)

  unpack <- function(theta) {
    beta <- theta[seq_len(p)]
    pos <- p
    sigma2 <- init$sigma2
    v_est <- theta[pos + seq_len(n_est)]
    pos <- pos + n_est
    if (free_sigma2) {
      pos <- pos + 1L
      sigma2 <- theta[[pos]]
    }
    v <- sigma2 / lambda
    v[estimated] <- v_est
    list(
      beta = beta,
      v = v,
      sigma2 = sigma2,
      sigma2_d = theta[[pos + 1L]],
      stab = theta[pos + 2:3],
      gamma = theta[pos + 3L + 1:2]
    )
  }

  contributions <- function(theta) {
    th <- unpack(theta)
    model <- re_block_dose_rows(
      th$beta,
      th$v,
      th$sigma2,
      dose,
      X,
      Z,
      term,
      group,
      rows_criterion,
      S
    )
    rows <- model$rows
    if (free_sigma2 && any(held)) {
      rows[, p + K + 1L] <- rows[, p + K + 1L] +
        as.vector(rows[, p + which(held), drop = FALSE] %*% (1 / lambda[held]))
    }
    keep <- c(seq_len(p), p + which(estimated), if (free_sigma2) p + K + 1L)
    mu <- as.vector(X %*% th$beta) + as.vector(Z %*% model$blup)
    w <- stats::dnorm(dose, th$stab[[1]], sqrt(th$stab[[2]])) /
      stats::dnorm(dose, mu, sqrt(th$sigma2_d))
    unit_rows <- cbind(
      (dose - mu)^2 - th$sigma2_d,
      dose - th$stab[[1]],
      (dose - th$stab[[1]])^2 - th$stab[[2]],
      w * X_out * as.vector(y - X_out %*% th$gamma)
    )
    cbind(
      rows[, keep, drop = FALSE],
      rowsum(unit_rows, group, reorder = TRUE)
    )
  }
  sums <- function(theta) colSums(contributions(theta))

  mu0 <- as.vector(X %*% init$beta) + as.vector(Z %*% init$b)
  theta <- c(
    init$beta,
    init$v[estimated],
    if (free_sigma2) init$sigma2,
    mean((dose - mu0)^2),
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
  G <- nrow(psi)
  q <- length(theta)
  vcov <- bread_inv %*%
    crossprod(psi) %*%
    t(bread_inv) *
    G /
    (G - 1) *
    (n - 1) /
    (n - q)
  th <- unpack(theta)
  list(
    theta = theta,
    slope = theta[[q]],
    slope_se = sqrt(vcov[q, q]),
    v = stats::setNames(th$v, names(pieces$lambda)),
    v_se = stats::setNames(
      replace(
        rep(NA_real_, K),
        estimated,
        sqrt(diag(vcov))[p + seq_len(n_est)]
      ),
      names(pieces$lambda)
    ),
    sigma2 = th$sigma2,
    share = re_block_dose_share(th$v, th$sigma2, Z, term, group)
  )
}

# The stacked system of `ipw()` for a logistic block propensity score model
# and the outcome `y ~ z` weighted by ATE weights, with the counterfactual
# means and their difference, solved by Newton's method from the fit, with a
# CR1 sandwich over the clusters `group`. `held` marks the variance
# parameters held at the fit's. The derivatives `delta` of the joint mode are
# seeded at the root of their rows.
re_block_binary_stack <- function(
  ps_mod,
  outcome_mod,
  dat,
  criterion = "REML",
  held = NULL,
  group = as.integer(dat$g)
) {
  init <- re_block_gam_init(ps_mod, outcome_mod, criterion)
  pieces <- init$pieces
  X <- pieces$X
  Z <- pieces$Z
  term <- pieces$term
  K <- length(pieces$lambda)
  if (is.null(held)) {
    held <- rep(FALSE, K)
  }
  estimated <- !held
  n_est <- sum(estimated)
  reml <- if (n_est > 0) identical(criterion, "REML") else NA
  z <- dat$z
  y <- dat$y
  X_out <- cbind(1, z)
  p <- ncol(X)
  n <- length(z)
  last <- new.env(parent = emptyenv())
  last$modes <- init$b

  unpack <- function(theta) {
    v <- init$v
    v[estimated] <- theta[p + seq_len(n_est)]
    delta <- matrix(0, p, K)
    delta[, estimated] <- theta[p + n_est + seq_len(p * n_est)]
    pos <- p + n_est + p * n_est
    list(
      beta = theta[seq_len(p)],
      v = v,
      delta = delta,
      gamma = theta[pos + 1:2],
      mu = theta[pos + 3:4],
      d = theta[[pos + 5L]]
    )
  }
  keep <- c(
    seq_len(p),
    p + which(estimated),
    p + K + as.vector(outer(seq_len(p), (which(estimated) - 1L) * p, `+`))
  )

  contributions <- function(theta) {
    th <- unpack(theta)
    model <- re_block_binary_rows(
      th$beta,
      th$v,
      th$delta,
      X,
      Z,
      term,
      z,
      group,
      reml = reml,
      start = last$modes,
      penalty = init$penalty
    )
    last$modes <- model$modes
    rows <- if (is.na(reml)) model$rows else model$rows[, keep, drop = FALSE]
    e <- stats::plogis(
      as.vector(X %*% th$beta) + as.vector(Z %*% model$modes)
    )
    w <- 1 / (z * e + (1 - z) * (1 - e))
    unit_rows <- cbind(
      w * X_out * as.vector(y - X_out %*% th$gamma),
      th$gamma[[1]] + th$gamma[[2]] - th$mu[[1]],
      th$gamma[[1]] - th$mu[[2]],
      (th$mu[[1]] - th$mu[[2]] - th$d) / n
    )
    cbind(rows, rowsum(unit_rows, group, reorder = TRUE))
  }
  sums <- function(theta) colSums(contributions(theta))

  theta <- c(init$beta, init$v[estimated], numeric(p * n_est))
  if (n_est > 0 && p > 0) {
    delta_sums <- function(d) {
      delta <- matrix(0, p, K)
      delta[, estimated] <- d
      rows <- re_block_binary_rows(
        init$beta,
        init$v,
        delta,
        X,
        Z,
        term,
        z,
        group,
        reml = FALSE,
        start = init$b,
        penalty = init$penalty
      )$rows
      colSums(rows[, keep[-seq_len(p + n_est)], drop = FALSE])
    }
    c0 <- delta_sums(numeric(p * n_est))
    A <- vapply(
      seq_len(p * n_est),
      function(m) delta_sums(replace(numeric(p * n_est), m, 1)) - c0,
      numeric(p * n_est)
    )
    theta[p + n_est + seq_len(p * n_est)] <- -solve(
      matrix(A, p * n_est, p * n_est),
      c0
    )
  }
  gamma <- init$gamma
  theta <- c(theta, gamma, sum(gamma), gamma[[1]], gamma[[2]])

  for (iteration in 1:50) {
    step <- solve(re_hand_jacobian(sums, theta), sums(theta))
    theta <- theta - step
    if (max(abs(step) / (abs(theta) + 1e-8)) < 1e-12) {
      break
    }
  }

  psi <- contributions(theta)
  bread_inv <- solve(re_hand_jacobian(sums, theta))
  G <- nrow(psi)
  q <- length(theta)
  vcov <- bread_inv %*%
    crossprod(psi) %*%
    t(bread_inv) *
    G /
    (G - 1) *
    (n - 1) /
    (n - q)
  th <- unpack(theta)
  list(
    theta = theta,
    effect = theta[[q]],
    effect_se = sqrt(vcov[q, q]),
    v = stats::setNames(th$v, names(pieces$lambda)),
    v_se = stats::setNames(
      replace(
        rep(NA_real_, K),
        estimated,
        sqrt(diag(vcov))[p + seq_len(n_est)]
      ),
      names(pieces$lambda)
    ),
    share = re_block_binary_share(
      th$beta,
      th$v,
      last$modes,
      X,
      Z,
      term,
      group
    )
  )
}
