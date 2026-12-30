# The stacked system for propensity score models whose random effects give
# each cluster a block of coefficients: a random intercept with a random slope
# (`s(g, bs = "re") + s(g, x, bs = "re")` or `s(g, by = x, bs = "re")`),
# intercepts of wards nested in hospitals (`s(h, bs = "re") + s(w, bs = "re")`),
# and a factor-smooth (`s(x, g, bs = "fs")`).
#
# Each of these is a sum of penalties that are diagonal, constant on the
# columns they reach, and reach disjoint sets of columns. Each penalty is then
# a variance parameter: the coefficients it reaches are independent with
# variance `v_k = sigma2 / lambda_k` for a gaussian model and `1 / lambda_k`
# for a logistic one, with `lambda_k` the smoothing parameter on the scale of
# the penalty. Every coefficient belongs to the units of one cluster, the
# coarsest grouping factor, so the coefficients of cluster j form a block
# `b_j`, with design `Z_j`, that is independent of the other clusters' blocks
# given the shared coefficients. The rows of the stack are written cluster by
# cluster in those variances, with every covariance of a block formed with
# `G = diag(sqrt(v))` so that it is finite when a variance is zero:
#
#   gaussian   V_j = sigma2 I + Z_j G G Z_j'
#              V_j^-1 = (I - Z_j G M_j^-1 G Z_j') / sigma2,
#              M_j = sigma2 I + G Z_j' Z_j G
#   logistic   D_j^-1 = (Z_j' W_j Z_j + G^-2)^-1 = G (I + G Z_j' W_j Z_j G)^-1 G
#
# With one coefficient per cluster, a column of ones, these are the forms of
# the scalar random intercept, and the rows below equal those of
# `ipw_re_gaussian_scores()` and `ipw_re_binary_rows()`.

# ---- which models ------------------------------------------------------------

# The relative size below which an entry of a penalty of a cluster term is
# read as zero, and the relative spread within which its diagonal is read as
# constant.
ipw_re_local_tolerance <- 1e-8

# The route a model with a random effect is stacked by: `"scalar"` for a
# single random intercept (`ipw_re_scalar()`), `"local"` for the blocks this
# file stacks, and `NULL` for any other, which is left on the penalized
# route.
ipw_re_route <- function(ps_mod, re) {
  if (ipw_re_scalar(re)) {
    return("scalar")
  }
  if (!is.null(ipw_re_local_terms(ps_mod, re))) {
    return("local")
  }
  NULL
}

# The variance parameters of a model whose cluster terms are all blocks of the
# kinds this file stacks, or `NULL` for any other model. Every cluster term
# has to be a random intercept, nested or not, a random slope, or a
# factor-smooth, estimated rather than fixed, with each of its penalties
# diagonal and constant on the columns it reaches, the penalties reaching
# disjoint sets of columns that together are every column of the term, and a
# positive smoothing parameter. The criterion has to be ML or REML, or none
# for a fit whose smoothing parameters were all supplied.
#
# What comes back describes the columns of the cluster terms, in the order of
# the design: `columns`, their positions; `term`, the variance parameter each
# belongs to; and for each variance parameter its smoothing parameter on the
# scale of its penalty (`lambda`), its name as mgcv names smoothing parameters
# (`names`), and whether the caller supplied it (`supplied`). `labels` are the
# labels of the cluster terms.
ipw_re_local_terms <- function(ps_mod, re) {
  if (is.null(re) || length(re$terms) == 0L) {
    return(NULL)
  }
  criterion <- re$criterion
  if (
    !is.null(criterion) &&
      !(is.na(criterion) || criterion %in% c("REML", "ML", "fREML"))
  ) {
    return(NULL)
  }
  kinds <- vapply(re$terms, function(term) term$kind, character(1))
  fixed <- vapply(re$terms, function(term) term$fixed, logical(1))
  if (!all(kinds %in% c("intercept", "nested", "slope", "fs")) || any(fixed)) {
    return(NULL)
  }

  smoothing <- ipw_gam_smoothing_parameters(ps_mod)
  if (is.null(smoothing)) {
    return(NULL)
  }
  n_penalties <- vapply(ps_mod$smooth, function(s) length(s$S), integer(1))
  offsets <- cumsum(c(0L, n_penalties))

  columns <- integer(0)
  term <- integer(0)
  lambda <- numeric(0)
  names <- character(0)
  supplied <- logical(0)
  for (entry in re$terms) {
    smooth <- ps_mod$smooth[[entry$index]]
    idx <- smooth$first.para:smooth$last.para
    covered <- integer(0)
    for (m in seq_along(smooth$S)) {
      S <- as.matrix(smooth$S[[m]])
      size <- max(abs(S))
      sp <- smoothing[[offsets[[entry$index]] + m]]
      if (size == 0 || !is.finite(sp) || sp <= 0) {
        return(NULL)
      }
      diagonal <- diag(S)
      if (
        max(abs(S - diag(diagonal, nrow(S)))) > ipw_re_local_tolerance * size
      ) {
        return(NULL)
      }
      support <- which(abs(diagonal) > ipw_re_local_tolerance * size)
      values <- diagonal[support]
      if (
        any(support %in% covered) ||
          max(abs(values - values[[1]])) > ipw_re_local_tolerance * size
      ) {
        return(NULL)
      }
      covered <- c(covered, support)
      lambda <- c(lambda, sp * values[[1]])
      names <- c(
        names,
        if (length(smooth$S) == 1L) smooth$label else paste0(smooth$label, m)
      )
      given <- if (length(entry$sp) >= m) entry$sp[[m]] else -1
      supplied <- c(supplied, isTRUE(given >= 0))
      columns <- c(columns, idx[support])
      term <- c(term, rep(length(lambda), length(support)))
    }
    if (!setequal(covered, seq_along(idx))) {
      return(NULL)
    }
  }

  ord <- order(columns)
  list(
    columns = columns[ord],
    term = term[ord],
    lambda = stats::setNames(lambda, names),
    names = names,
    supplied = stats::setNames(supplied, names),
    labels = vapply(re$terms, function(term) term$label, character(1))
  )
}

# The cluster of each row of a design, read from the columns of the cluster
# terms `Z`, whose clusters the block records (`column_group`): each row is
# non-zero only in columns of its own cluster. A row that is zero in every
# such column, such as a row whose slope covariate is zero in a model with a
# slope alone, is given the cluster the fit read for it when the design has
# the fit's rows. The clusters are numbered in the order of their codes.
ipw_re_local_group <- function(Z, block) {
  group <- rep(NA_integer_, nrow(Z))
  nonzero <- Z != 0
  for (col in rev(seq_len(ncol(Z)))) {
    group[nonzero[, col]] <- block$column_group[[col]]
  }
  missing <- is.na(group)
  if (any(missing) && length(block$group) == nrow(Z)) {
    group[missing] <- block$group[missing]
  }
  match(group, sort(unique(group)))
}

# The labels of the cluster terms of a fit whose cluster terms are blocks
# rather than a single random intercept, or `NULL` for any other fit. The
# criterion is not read, so a structure from `ipw_cluster_terms()` can be
# given.
ipw_re_local_labels <- function(ps_mod, terms) {
  single <- length(terms$terms) == 1L &&
    identical(terms$terms[[1]]$kind, "intercept")
  if (single) {
    return(NULL)
  }
  ipw_re_local_terms(ps_mod, terms)$labels
}

# ---- the layout of the blocks ------------------------------------------------

# The blocks of the clusters: for each cluster coded 1 to G, its rows, the
# columns of `Z` that are non-zero in them, their design, and the variance
# parameter of each of those columns (`term`, one code from 1 to `n_terms`
# per column of `Z`). Every cluster code has to be present.
ipw_re_local_layout <- function(Z, group, term, n_terms = max(term)) {
  n_groups <- max(group)
  nonzero <- Z != 0
  clusters <- lapply(seq_len(n_groups), function(j) {
    rows <- which(group == j)
    cols <- which(colSums(nonzero[rows, , drop = FALSE]) > 0)
    list(
      rows = rows,
      cols = cols,
      Z = Z[rows, cols, drop = FALSE],
      term = term[cols]
    )
  })
  list(
    group = group,
    n_groups = n_groups,
    n_j = tabulate(group, n_groups),
    term = term,
    n_terms = n_terms,
    n_cols = ncol(Z),
    clusters = clusters
  )
}

# The sums of `x` over the columns of each variance parameter.
ipw_re_term_sums <- function(x, term, n_terms) {
  out <- numeric(n_terms)
  if (length(x) == 0L) {
    return(out)
  }
  sums <- rowsum(as.double(x), term, reorder = TRUE)
  out[as.integer(rownames(sums))] <- sums[, 1]
  out
}

# `G A G` and `G A` for a vector `g`, the diagonal of `G`.
ipw_re_scale_both <- function(A, g) g * t(g * A)

# The inverse of a symmetric positive definite matrix, which may have no rows.
ipw_re_local_inverse <- function(A) {
  if (nrow(A) == 0L) {
    return(A)
  }
  chol2inv(chol(A))
}

# ---- the gaussian block ------------------------------------------------------

# The statistics of the clusters that do not depend on the parameters, as
# `ipw_re_gaussian_stats()` holds them for a random intercept, with the
# cross-products of each cluster's block design with itself, the shared
# design, and the dose.
ipw_re_gaussian_local_stats <- function(
  X,
  a,
  layout,
  aliased = 0L,
  penalty = ipw_re_no_penalty(ncol(X))
) {
  clusters <- lapply(layout$clusters, function(cl) {
    Xj <- X[cl$rows, , drop = FALSE]
    aj <- a[cl$rows]
    c(
      cl,
      list(
        X = Xj,
        a = aj,
        XX = crossprod(Xj),
        ZZ = crossprod(cl$Z),
        ZX = crossprod(cl$Z, Xj),
        Za = as.vector(crossprod(cl$Z, aj)),
        Z1 = colSums(cl$Z)
      )
    )
  })
  list(
    X = X,
    a = a,
    group = layout$group,
    n_groups = layout$n_groups,
    n_j = layout$n_j,
    n_terms = layout$n_terms,
    n_cols = layout$n_cols,
    aliased = aliased,
    penalty = penalty,
    XtX = crossprod(X),
    clusters = clusters
  )
}

# `G M^-1 G` of a cluster, with `M = sigma2 I + G Z' Z G`, and the trace of
# `M^-1`.
ipw_re_gaussian_local_kernel <- function(cl, v, sigma2) {
  g <- sqrt(v[cl$term])
  M <- ipw_re_scale_both(cl$ZZ, g) + diag(sigma2, length(g))
  M_inv <- ipw_re_local_inverse(M)
  list(GMG = ipw_re_scale_both(M_inv, g), trace = sum(diag(M_inv)))
}

# The score of each cluster's marginal log-likelihood in
# `(beta, v_1, ..., v_K, sigma2)`, one row per cluster, with the remainder of
# the criterion, the penalty of the other smooths, and the aliased columns of
# a REML criterion as `ipw_re_gaussian_scores()` adds them. With
# `r = a - X beta`, `w = G M^-1 G Z' r` the predicted coefficients, and
# `z_c` the column c of the block design,
#
#   beta:    X' V^-1 r = (X' r - X' Z w) / sigma2
#   v_k:     sum_{c in k} 0.5 ((z_c' V^-1 r)^2 - z_c' V^-1 z_c)
#   sigma2:  0.5 |V^-1 r|^2 - 0.5 tr(V^-1)
#
# with `Z' V^-1 r = (Z' r - Z' Z w) / sigma2`,
# `Z' V^-1 Z = (Z' Z - Z' Z G M^-1 G Z' Z) / sigma2`, and
# `tr(V^-1) = (n_j - q_j + sigma2 tr(M^-1)) / sigma2`. The remainder is the
# cluster's share of the derivative of `-0.5 log |H_s|`, traced against `P` of
# `ipw_re_remainder_matrix()`: `0.5 U_c' P U_c` for column c, with
# `U = X' V^-1 Z`, and `0.5 tr(P X' V^-2 X)` for `sigma2`. `effects` are the
# predicted coefficients of every column of the block design.
ipw_re_gaussian_local_scores <- function(stats, beta, v, sigma2, criterion) {
  p <- ncol(stats$X)
  K <- stats$n_terms
  G <- stats$n_groups
  penalty <- stats$penalty
  share <- stats$n_j / sum(stats$n_j)

  rows <- matrix(0, G, p + K + 1L)
  effects <- numeric(stats$n_cols)
  integrated <- vector("list", G)
  H <- stats$XtX + penalty$S
  for (j in seq_len(G)) {
    cl <- stats$clusters[[j]]
    kernel <- ipw_re_gaussian_local_kernel(cl, v, sigma2)
    GMG <- kernel$GMG
    r <- cl$a - as.vector(cl$X %*% beta)
    Zr <- as.vector(crossprod(cl$Z, r))
    w <- as.vector(GMG %*% Zr)
    ZZw <- as.vector(cl$ZZ %*% w)
    zr <- (Zr - ZZw) / sigma2
    ZVZ <- (diag(cl$ZZ) - rowSums((cl$ZZ %*% GMG) * cl$ZZ)) / sigma2
    s_v <- ipw_re_term_sums(0.5 * (zr^2 - ZVZ), cl$term, K)
    s_beta <- (as.vector(crossprod(cl$X, r)) - as.vector(crossprod(cl$ZX, w))) /
      sigma2
    q <- length(w)
    s_sigma2 <- 0.5 *
      (sum(r^2) - 2 * sum(Zr * w) + sum(w * ZZw)) /
      sigma2^2 -
      0.5 * (length(r) - q + sigma2 * kernel$trace) / sigma2
    rows[j, ] <- c(s_beta, s_v, s_sigma2)
    effects[cl$cols] <- w

    W <- GMG %*% cl$ZX
    H <- H - crossprod(cl$ZX, W)
    integrated[[j]] <- list(W = W)
  }

  penalized <- penalty$rank > 0L
  if (penalized) {
    S_beta <- as.vector(penalty$S %*% beta)
    rows[, seq_len(p)] <- rows[, seq_len(p), drop = FALSE] -
      outer(share, S_beta) / sigma2
  }
  if (is.na(criterion)) {
    return(list(rows = rows, effects = effects))
  }

  reml <- identical(criterion, "REML")
  P <- if (p > 0L) ipw_re_remainder_matrix(H / sigma2, penalty, reml)
  if (!is.null(P)) {
    for (j in seq_len(G)) {
      cl <- stats$clusters[[j]]
      W <- integrated[[j]]$W
      U <- (t(cl$ZX) - crossprod(W, cl$ZZ)) / sigma2
      remainder_v <- 0.5 * colSums(U * (P %*% U))
      XZW <- crossprod(cl$ZX, W)
      remainder_sigma2 <- 0.5 *
        (sum(P * cl$XX) -
          2 * sum(P * XZW) +
          sum(P * crossprod(W, cl$ZZ %*% W))) /
        sigma2^2
      rows[j, p + seq_len(K + 1L)] <- rows[j, p + seq_len(K + 1L)] +
        c(ipw_re_term_sums(remainder_v, cl$term, K), remainder_sigma2)
    }
  }
  if (penalized) {
    rows[, p + K + 1L] <- rows[, p + K + 1L] +
      share *
        (sum(beta * S_beta) /
          (2 * sigma2^2) -
          penalty$rank / (2 * sigma2) +
          0.5 * sum(P * penalty$S) / sigma2^2)
  }
  if (reml && stats$aliased > 0L) {
    rows[, p + K + 1L] <- rows[, p + K + 1L] +
      0.5 * stats$aliased / sigma2 * share
  }

  list(rows = rows, effects = effects)
}

# The penalized generalized least squares coefficients at given variances,
# which are the root of the coefficient rows of
# `ipw_re_gaussian_local_scores()`.
ipw_re_gaussian_local_gls <- function(stats, v, sigma2) {
  if (ncol(stats$X) == 0L) {
    return(numeric(0))
  }
  lhs <- stats$XtX + stats$penalty$S
  rhs <- as.vector(crossprod(stats$X, stats$a))
  for (cl in stats$clusters) {
    GMG <- ipw_re_gaussian_local_kernel(cl, v, sigma2)$GMG
    lhs <- lhs - crossprod(cl$ZX, GMG %*% cl$ZX)
    rhs <- rhs - as.vector(crossprod(cl$ZX, GMG %*% cl$Za))
  }
  as.vector(ipw_re_solve(lhs, rhs))
}

# The shrinkage share of each cluster: the fraction of a constant shift in its
# residuals that its predicted coefficients absorb,
# `1' Z_j D_j^-1 Z_j' 1 / n_j` with `D_j = Z_j' Z_j + sigma2 G^-2`, which is
# `(Z_j' 1)' G M_j^-1 G (Z_j' 1) / n_j`. With a random intercept alone it is
# `n_j tau2 / (sigma2 + n_j tau2)`.
ipw_re_gaussian_local_share <- function(stats, v, sigma2) {
  vapply(
    stats$clusters,
    function(cl) {
      GMG <- ipw_re_gaussian_local_kernel(cl, v, sigma2)$GMG
      sum(cl$Z1 * as.vector(GMG %*% cl$Z1)) / length(cl$rows)
    },
    numeric(1)
  )
}

# The variances of a gaussian block at the parameters `par` of a search or of
# the stack: the variances of the parameters estimated (`free`) and then the
# residual variance unless it is held. A variance held through its smoothing
# parameter (`through`) is `sigma2 / lambda_k`, as mgcv holds a supplied
# smoothing parameter, and one set to zero (`zero`) is zero.
ipw_re_gaussian_local_variances <- function(
  par,
  free,
  through,
  zero,
  lambda,
  sigma2_held
) {
  n_free <- sum(free)
  sigma2 <- if (length(par) > n_free) par[[n_free + 1L]] else sigma2_held
  v <- sigma2 / lambda
  v[free] <- par[seq_len(n_free)]
  v[zero] <- 0
  list(v = unname(v), sigma2 = sigma2)
}

# The summed rows of the variances in `par`, with the coefficients at `beta`:
# the rows of the free variances, and the row of the residual variance, which
# gains the rows of the variances held through their smoothing parameters,
# each divided by its smoothing parameter.
ipw_re_gaussian_local_summed <- function(
  rows,
  p,
  free,
  through,
  lambda,
  sigma2_free
) {
  summed <- colSums(rows)
  K <- length(free)
  out <- summed[p + which(free)]
  if (sigma2_free) {
    out <- c(
      out,
      summed[[p + K + 1L]] +
        sum(summed[p + which(through)] / lambda[through])
    )
  }
  unname(out)
}

# Newton's method on the summed variance rows `summed(par)` from `par`, at
# most `ipw_re_judge_steps` steps. What comes back is the root, or `NULL` when
# a step leaves the positive values, the Jacobian is singular, or the steps
# do not converge.
ipw_re_local_search <- function(summed, par) {
  if (length(par) == 0L) {
    return(list(root = par))
  }
  for (step in seq_len(ipw_re_judge_steps)) {
    change <- tryCatch(
      as.vector(solve(ipw_re_jacobian(summed, par), summed(par))),
      error = function(cnd) {
        if (inherits(cnd, "propensity_ipw_re_mode_error")) {
          rlang::cnd_signal(cnd)
        }
        NULL
      }
    )
    if (is.null(change)) {
      return(list(root = NULL))
    }
    par_next <- par - change
    if (any(!is.finite(par_next) | par_next <= 0)) {
      return(list(root = NULL))
    }
    par <- par_next
    if (max(abs(change) / abs(par)) < 1e-10) {
      return(list(root = par))
    }
  }
  list(root = NULL)
}

# The variance parameter to hold at zero next, after a search that did not
# reach a root: the one that is smallest against the size of its columns,
# `start_k * size_k`, which is the one closest to the model without its term.
# It is chosen this way whichever coordinate fell below zero. At a fit with
# one variance at the boundary, the summed row of that variance is far from
# zero, so the first Newton step is large, and after it a different variance,
# one well inside the positive values, can be below zero. Under Newton steps
# a variance at the boundary, where the criterion is nearly linear in it, can
# also grow toward large values, so which variance fell the most from the
# start is no guide either. A wrong choice cannot give a wrong standard
# error, since the variance held must still have a summed row at zero that is
# not positive and the fitted values must be within the tolerance.
ipw_re_local_leaving <- function(start, n_free, size) {
  if (n_free == 0L) {
    return(integer(0))
  }
  which.min(start[seq_len(n_free)] * size)
}

# The size of the columns of each variance parameter, `sum_c sum_i Z_ic^2`
# over the columns `c` of its term in every cluster, against which
# `ipw_re_local_leaving()` reads how close a variance is to zero.
ipw_re_local_size <- function(stats) {
  size <- numeric(stats$n_terms)
  for (cl in stats$clusters) {
    size <- size + ipw_re_term_sums(colSums(cl$Z^2), cl$term, stats$n_terms)
  }
  size
}

# Whether a gaussian block fit is at the optimum of its criterion, by the rule
# of `ipw_re_judge()` applied to the vector of variance parameters: Newton
# steps are taken on the summed rows of the variances estimated and of the
# residual variance, with the coefficients profiled out by generalized least
# squares. When the steps leave the positive values or do not converge, the
# variance `ipw_re_local_leaving()` picks is set to zero, which is the model
# without the term it belongs to, and the steps are repeated for the rest.
# Once they converge, `move` is the largest change in a fitted value between
# the fit and that root, in residual standard deviations of the fit. With no
# variance at zero the fit is accepted when the move is at most the tolerance
# (`"interior"`). Otherwise each variance at zero has to have a summed row
# that is not positive there, so that zero is its constrained optimum, and
# the fit is held at its variances for those (`"boundary"`) when the move is
# at most the tolerance. Any other fit is refused (`"refuse"`). A variance
# whose smoothing parameter was supplied is held through it throughout, as is
# `sigma2` when the fit was given a scale.
ipw_re_gaussian_local_judge <- function(
  stats,
  beta,
  v,
  sigma2,
  criterion,
  scale_fixed,
  supplied,
  lambda
) {
  K <- length(v)
  p <- ncol(stats$X)
  sd_fit <- sqrt(sigma2)
  fitted <- function(b, vv, s2) {
    effects <- ipw_re_gaussian_local_scores(stats, b, vv, s2, NA)$effects
    effects_unit <- numeric(length(stats$a))
    for (cl in stats$clusters) {
      effects_unit[cl$rows] <- as.vector(cl$Z %*% effects[cl$cols])
    }
    as.vector(stats$X %*% b) + effects_unit
  }
  fitted_fit <- fitted(beta, v, sigma2)
  size <- ipw_re_local_size(stats)

  zero <- rep(FALSE, K)
  repeat {
    free <- !supplied & !zero
    start <- c(v[free], if (!scale_fixed) sigma2)
    at <- function(par) {
      ipw_re_gaussian_local_variances(
        par,
        free,
        supplied,
        zero,
        lambda,
        sigma2
      )
    }
    summed <- function(par) {
      vv <- at(par)
      b <- ipw_re_gaussian_local_gls(stats, vv$v, vv$sigma2)
      rows <- ipw_re_gaussian_local_scores(
        stats,
        b,
        vv$v,
        vv$sigma2,
        criterion
      )$rows
      ipw_re_gaussian_local_summed(
        rows,
        p,
        free,
        supplied,
        lambda,
        !scale_fixed
      )
    }
    search <- ipw_re_local_search(summed, start)
    if (!is.null(search$root)) {
      break
    }
    leaving <- ipw_re_local_leaving(start, sum(free), size[free])
    if (length(leaving) == 0L) {
      return(list(kind = "refuse", move = Inf, root = NULL, zero = zero))
    }
    zero[which(free)[leaving]] <- TRUE
  }

  vv <- at(search$root)
  b <- ipw_re_gaussian_local_gls(stats, vv$v, vv$sigma2)
  move <- max(abs(fitted(b, vv$v, vv$sigma2) - fitted_fit)) / sd_fit
  within <- isTRUE(move <= ipw_re_move_tolerance)
  root <- c(vv$v, vv$sigma2)
  if (!any(zero)) {
    kind <- if (within) "interior" else "refuse"
    return(list(kind = kind, move = move, root = root, zero = zero))
  }

  rows <- ipw_re_gaussian_local_scores(
    stats,
    b,
    vv$v,
    vv$sigma2,
    criterion
  )$rows
  at_zero <- colSums(rows)[p + which(zero)]
  boundary <- all(at_zero <= 0) && within
  list(
    kind = if (boundary) "boundary" else "refuse",
    move = move,
    root = root,
    zero = zero
  )
}

# The columns of a fit with blocks, read as `ipw_re_columns()` reads those of
# a random intercept, with the cluster of each row read from the fit's
# grouping factor, and the cluster of each column of the blocks.
ipw_re_local_reading <- function(ps_mod, re, design, local) {
  columns <- local$columns
  column_group <- vapply(
    columns,
    function(col) {
      rows <- which(design[, col] != 0)
      if (length(rows) == 0L) NA_integer_ else re$group[[rows[[1]]]]
    },
    integer(1)
  )
  reading <- ipw_re_columns(
    ps_mod,
    re,
    design,
    columns = columns,
    group = ipw_re_local_group(
      design[, columns, drop = FALSE],
      list(column_group = column_group, group = re$group)
    )
  )
  reading$column_group <- column_group
  reading
}

# The block of a gaussian dose model whose cluster terms are blocks (see
# `ipw_re_local_terms()`), read from the fit over the rows it was fit to. It
# holds what `ipw_re_gaussian_block()` holds for a random intercept, with a
# variance, a fit's value, and a held state for each variance parameter, named
# as mgcv names the smoothing parameters. The residual variance is seeded as
# there, with the penalty of every block in the penalized residual sum of
# squares, and each variance is `sigma2 / lambda_k`. A variance whose
# smoothing parameter was supplied is held through it (`"fixed"`), and one
# set to zero by the rule of `ipw_re_gaussian_local_judge()` is held at the
# fit (`"boundary"`). The residual variance is held when every variance is
# held or the fit was given a scale. `init` holds the shared coefficients,
# then `re_var_<name>` for each variance estimated, then `resid_var` where it
# is estimated.
ipw_re_gaussian_local_block <- function(ps_mod, re, design) {
  local <- ipw_re_local_terms(ps_mod, re)
  reading <- ipw_re_local_reading(ps_mod, re, design, local)
  if (!is.null(reading$refusal)) {
    return(ipw_re_refused(c(re, list(route = "local")), reading))
  }

  columns <- reading$columns
  shared <- reading$shared
  dropped <- reading$dropped
  group <- reading$group
  penalty <- reading$penalty
  coefs <- stats::coef(ps_mod)
  lambda <- local$lambda
  names <- local$names
  K <- length(lambda)

  criterion <- if (identical(re$criterion, "fREML")) "REML" else re$criterion
  aliased <- if (identical(re$criterion, "REML")) length(dropped) else 0L
  y <- as.double(ps_mod$y)
  offset <- ipw_re_fit_offset(ps_mod)
  n <- length(y)
  p <- length(shared)

  scale_fixed <- !isTRUE(ps_mod$scale.estimated)
  b <- coefs[columns]
  beta <- coefs[shared]
  penalized_rss <- sum((y - as.double(ps_mod$fitted.values))^2) +
    ipw_re_penalty_value(penalty, beta) +
    sum(lambda[local$term] * b^2)
  sigma2 <- if (scale_fixed) {
    as.double(ps_mod$scale)
  } else if (is.na(criterion)) {
    as.double(ps_mod$sig2)
  } else if (identical(criterion, "REML")) {
    penalized_rss / (n - p - aliased + penalty$rank)
  } else {
    penalized_rss / n
  }
  v <- stats::setNames(sigma2 / lambda, names)

  layout <- ipw_re_local_layout(
    design[, columns, drop = FALSE],
    group,
    local$term,
    K
  )
  stats <- ipw_re_gaussian_local_stats(
    design[, shared, drop = FALSE],
    y - offset,
    layout,
    aliased,
    penalty
  )

  supplied <- unname(local$supplied)
  judged <- if (is.na(criterion)) {
    list(
      kind = "fixed",
      move = NA_real_,
      root = c(v, sigma2),
      zero = rep(FALSE, K)
    )
  } else {
    ipw_re_gaussian_local_judge(
      stats,
      unname(beta),
      unname(v),
      sigma2,
      criterion,
      scale_fixed,
      supplied,
      unname(lambda)
    )
  }

  held <- rep(NA_character_, K)
  held[supplied] <- "fixed"
  if (identical(judged$kind, "boundary")) {
    held[judged$zero] <- "boundary"
  }
  held <- stats::setNames(held, names)
  estimated <- is.na(held)
  init <- c(
    stats::setNames(as.double(beta), names(coefs)[shared]),
    stats::setNames(
      unname(v[estimated]),
      paste0("re_var_", names[estimated], recycle0 = TRUE)
    ),
    if (any(estimated) && !scale_fixed) c(resid_var = sigma2)
  )

  block <- list(
    route = "local",
    criterion = criterion,
    local_columns = columns,
    local_term = local$term,
    local_labels = local$labels,
    column_group = reading$column_group,
    variance_names = names,
    shared_columns = shared,
    aliased = aliased,
    lambda = lambda,
    penalty = penalty,
    scale_fixed = scale_fixed,
    variance_fit = v,
    residual_variance_fit = sigma2,
    init = init,
    held = held,
    move = judged$move,
    root = judged$root,
    refusal = if (identical(judged$kind, "refuse")) "score" else NA_character_,
    tolerance = ipw_re_move_tolerance
  )
  re[names(block)] <- block
  re
}

# The functions the stacked system reads a gaussian block through, over the
# analyzed rows, as `ipw_re_gaussian_fns()` gives them for a random intercept,
# with `Z` the columns of the cluster terms of the analyzed design.
# `variances(th)` gives every variance and the residual variance at `th`, and
# `share(th)` the shrinkage share averaged over units.
ipw_re_gaussian_local_fns <- function(block, X, Z, exposure, group, offset) {
  K <- length(block$lambda)
  layout <- ipw_re_local_layout(Z, group, block$local_term, K)
  stats <- ipw_re_gaussian_local_stats(
    X,
    exposure - offset,
    layout,
    block$aliased,
    block$penalty
  )
  p <- ncol(X)
  n_j <- stats$n_j
  estimated <- unname(is.na(block$held))
  through <- !estimated
  sigma2_free <- any(estimated) && !block$scale_fixed
  criterion <- if (any(estimated)) block$criterion else NA_character_
  lambda <- unname(block$lambda)
  keep <- c(seq_len(p), p + which(estimated), if (sigma2_free) p + K + 1L)

  unpack <- function(th) {
    vv <- ipw_re_gaussian_local_variances(
      th[p + seq_len(length(th) - p)],
      estimated,
      through,
      rep(FALSE, K),
      lambda,
      block$residual_variance_fit
    )
    c(list(beta = th[seq_len(p)]), vv)
  }

  list(
    n_par = length(keep),
    group = group,
    n_j = n_j,
    rows = function(th) {
      u <- unpack(th)
      rows <- ipw_re_gaussian_local_scores(
        stats,
        u$beta,
        u$v,
        u$sigma2,
        criterion
      )$rows
      if (sigma2_free && any(through)) {
        rows[, p + K + 1L] <- rows[, p + K + 1L] +
          as.vector(
            rows[, p + which(through), drop = FALSE] %*% (1 / lambda[through])
          )
      }
      t(rows[group, keep, drop = FALSE] / n_j[group])
    },
    fitted = function(th) {
      u <- unpack(th)
      effects <- ipw_re_gaussian_local_scores(
        stats,
        u$beta,
        u$v,
        u$sigma2,
        NA
      )$effects
      offset + as.vector(X %*% u$beta) + as.vector(Z %*% effects)
    },
    variances = function(th) {
      u <- unpack(th)
      list(v = stats::setNames(u$v, block$variance_names), sigma2 = u$sigma2)
    },
    share = function(th) {
      u <- unpack(th)
      kept <- ipw_re_gaussian_local_share(stats, u$v, u$sigma2)
      mean(kept[group])
    }
  )
}

# ---- the logistic block ------------------------------------------------------

# The statistics of the clusters of a logistic block model that do not depend
# on the parameters, as `ipw_re_binary_stats()` holds them for a random
# intercept, with the layout of the blocks.
ipw_re_binary_local_stats <- function(
  X,
  z,
  layout,
  offset = 0,
  levels = NULL,
  group_name = "group",
  penalty = ipw_re_no_penalty(ncol(X))
) {
  n_groups <- layout$n_groups
  if (is.null(levels)) {
    levels <- as.character(seq_len(n_groups))
  }
  z <- as.double(z)
  offset <- rep_len(as.double(offset), length(z))
  clusters <- lapply(layout$clusters, function(cl) {
    c(
      cl,
      list(
        X = X[cl$rows, , drop = FALSE],
        z = z[cl$rows],
        offset = offset[cl$rows]
      )
    )
  })
  list(
    X = X,
    z = z,
    group = layout$group,
    offset = offset,
    n_groups = n_groups,
    n_j = layout$n_j,
    n_terms = layout$n_terms,
    n_cols = layout$n_cols,
    levels = levels,
    group_name = group_name,
    penalty = penalty,
    clusters = clusters
  )
}

# The mode of one cluster's log posterior in its coefficients `b`, with the
# linear predictor `eta0 + Z b` and the coefficients independent with
# standard deviations `g`, found by the search of `ipw_re_binary_modes()`
# written in `c = b / g`:
#
#   maximize  sum_i [z_i eta_i - log(1 + exp eta_i)] - 0.5 c' c
#
# whose Newton step solves `(I + G Z' W Z G) s = G Z' (z - e) - c`. The
# information is at least the identity, so the mode is unique, and the form
# is finite where a standard deviation is zero, whose coefficient is then
# zero. Steps are halved and the search stops by the rules of
# `ipw_re_binary_modes()`, read on the coefficients `b`. What comes back is
# the mode, or the number of iterations and whether a value that is not
# finite ended the search.
ipw_re_local_mode <- function(Z, z, eta0, g, b, iterations) {
  q <- length(g)
  c <- ifelse(g > 0, b / g, 0)
  Zg <- Z * rep(g, each = nrow(Z))
  rounding <- 4 * .Machine$double.eps
  small <- sqrt(.Machine$double.eps)
  rise <- function(eta, e, step) {
    s <- as.vector(Zg %*% step)
    unit <- log1p(e * expm1(s))
    upper <- e > 0.5
    if (any(upper)) {
      unit[upper] <- s[upper] +
        log1p(
          stats::plogis(eta[upper], lower.tail = FALSE) * expm1(-s[upper])
        )
    }
    sum(z * s) - sum(unit) - sum(step * (2 * c + step)) / 2
  }

  quiet <- 0L
  for (iteration in seq_len(iterations)) {
    eta <- eta0 + as.vector(Zg %*% c)
    e <- stats::plogis(eta)
    gradient <- as.vector(crossprod(Zg, z - e)) - c
    information <- crossprod(Zg, (e * (1 - e)) * Zg) + diag(1, q)
    step <- tryCatch(
      as.vector(solve(information, gradient)),
      error = function(cnd) rep(NA_real_, q)
    )
    if (!all(is.finite(step))) {
      return(list(b = NULL, iterations = iteration, finite = FALSE))
    }

    b_now <- abs(g * c)
    for (halving in seq_len(ipw_re_mode_halvings)) {
      if (all(abs(g * step) <= small * (1 + b_now))) {
        break
      }
      change <- rise(eta, e, step)
      if (!is.na(change) && change >= 0) {
        break
      }
      step <- step / 2
    }

    c <- c + step
    if (!all(is.finite(c))) {
      return(list(b = NULL, iterations = iteration, finite = FALSE))
    }
    b_step <- abs(g * step)
    b_new <- abs(g * c)
    quiet <- if (all(b_step <= small * (1 + b_new))) quiet + 1L else 0L
    if (all(b_step <= rounding * (1 + b_new)) || quiet >= 2L) {
      return(list(b = g * c, iterations = iteration, finite = TRUE))
    }
  }
  list(b = NULL, iterations = iterations, finite = TRUE)
}

# The predicted coefficients of every column of the block design at the shared
# coefficients `beta` and the variances `v`, which are each cluster's mode
# (`ipw_re_local_mode()`). `start` holds the coefficients to start from, and
# zero is used without it. A search that does not finish is an error that
# names the first cluster whose search did not.
ipw_re_binary_local_modes <- function(
  stats,
  beta,
  v,
  start = NULL,
  iterations = ipw_re_mode_iterations,
  label = "wt_mod",
  call = rlang::caller_env()
) {
  b <- if (is.null(start)) numeric(stats$n_cols) else as.double(start)
  for (j in seq_len(stats$n_groups)) {
    cl <- stats$clusters[[j]]
    if (length(cl$cols) == 0L) {
      next
    }
    g <- sqrt(v[cl$term])
    eta0 <- cl$offset + as.vector(cl$X %*% beta)
    found <- ipw_re_local_mode(cl$Z, cl$z, eta0, g, b[cl$cols], iterations)
    if (is.null(found$b)) {
      abort_ipw_re_mode(
        stats$levels[[j]],
        stats$group_name,
        found$iterations,
        label,
        call,
        finite = found$finite,
        local = TRUE
      )
    }
    b[cl$cols] <- found$b
  }
  b
}

# The pieces of each cluster at the modes `modes`: the probability `e`, the
# binomial variance `w` and its derivative `w1 = w (1 - 2 e)`, and
#
#   A = Z' W Z,  Q = Z' W X,  D_inv = D^-1 = G (I + G A G)^-1 G,
#   s_z = Z' (z - e),  u = X' (z - e),  R = D_inv Q,  X~ = X - Z R,
#   Y = Q - A R,  K = A - A D_inv A,  h_i = z_i' D_inv z_i,
#   M_j = X' W X - Q' R,
#
# with `M = sum_j M_j` the information of the shared coefficients with the
# modes profiled out. `D_inv` and `K` are finite at a variance of zero, where
# `D_inv` is zero and `K` is `A`.
ipw_re_binary_local_parts <- function(stats, beta, v, modes) {
  p <- ncol(stats$X)
  clusters <- lapply(stats$clusters, function(cl) {
    b <- modes[cl$cols]
    e <- stats::plogis(
      cl$offset + as.vector(cl$X %*% beta) + as.vector(cl$Z %*% b)
    )
    w <- e * (1 - e)
    g <- sqrt(v[cl$term])
    A <- crossprod(cl$Z, w * cl$Z)
    Q <- crossprod(cl$Z, w * cl$X)
    N <- ipw_re_local_inverse(ipw_re_scale_both(A, g) + diag(1, length(g)))
    D_inv <- ipw_re_scale_both(N, g)
    R <- D_inv %*% Q
    list(
      e = e,
      w = w,
      w1 = w * (1 - 2 * e),
      W = sum(w),
      Zw = as.vector(crossprod(cl$Z, w)),
      A = A,
      Q = Q,
      D_inv = D_inv,
      s_z = as.vector(crossprod(cl$Z, cl$z - e)),
      u = as.vector(crossprod(cl$X, cl$z - e)),
      R = R,
      X_tilde = cl$X - cl$Z %*% R,
      Y = Q - A %*% R,
      K = A - A %*% D_inv %*% A,
      h = rowSums((cl$Z %*% D_inv) * cl$Z),
      M = crossprod(cl$X, w * cl$X) - crossprod(Q, R)
    )
  })
  M <- Reduce(`+`, lapply(clusters, function(part) part$M), matrix(0, p, p))
  list(clusters = clusters, M = M)
}

# The derivative of each cluster's modes in each variance at fixed shared
# coefficients, `(I - D_inv A) E_k s_z` for the variance k, with `E_k` the
# columns of that variance, one column per variance.
ipw_re_binary_local_dmodes <- function(cl, part, K) {
  q <- length(cl$cols)
  E <- matrix(0, q, K)
  E[cbind(seq_len(q), cl$term)] <- part$s_z
  E - part$D_inv %*% (part$A %*% E)
}

# The rows of each cluster in `(beta, v_1, ..., v_K, delta_1, ..., delta_K)`,
# one row per cluster, at the modes `modes`, which have to be those of `beta`
# and `v`, with `delta` the derivatives of the shared coefficients of the
# joint mode in each variance (a matrix with one column per variance). The
# variance rows are the total derivatives of each cluster's Laplace
# approximation along the joint mode,
#
#   v_k:  0.5 sum_{c in k} s_z,c^2 - 0.5 sum_{c in k} K_cc + u' delta_k
#         - 0.5 sum_i w1_i h_i d eta_i,   d eta = X~ delta_k + Z e_k,
#
# with `e_k` the derivative of the modes in `v_k` at fixed shared
# coefficients (`ipw_re_binary_local_dmodes()`), and under REML, or under ML
# with a penalty, they lose the cluster's share of the derivative of
# `0.5 log |M + S|`,
#
#   0.5 (sum_i w1_i d eta_i x~_i' P x~_i - sum_{c in k} Y_c' P Y_c).
#
# The `delta` rows are the implicit derivatives of the coefficient rows,
# `-M_j delta_k - Q' e_k`, in the order of the columns of `delta`. The
# penalty of the other smooths is included as `ipw_re_binary_rows()`
# describes.
ipw_re_binary_local_rows <- function(stats, beta, v, delta, reml, modes) {
  parts <- ipw_re_binary_local_parts(stats, beta, v, modes)
  p <- ncol(stats$X)
  K <- stats$n_terms
  G <- stats$n_groups
  penalty <- stats$penalty
  delta <- matrix(delta, p, K)
  P <- ipw_re_remainder_matrix(parts$M + penalty$S, penalty, reml)

  rows <- matrix(0, G, p + K + p * K)
  for (j in seq_len(G)) {
    cl <- stats$clusters[[j]]
    part <- parts$clusters[[j]]
    e_k <- ipw_re_binary_local_dmodes(cl, part, K)
    d_eta <- part$X_tilde %*% delta + cl$Z %*% e_k
    tau <- 0.5 *
      ipw_re_term_sums(part$s_z^2, cl$term, K) -
      0.5 * ipw_re_term_sums(diag(part$K), cl$term, K) +
      as.vector(crossprod(delta, part$u)) -
      0.5 * colSums((part$w1 * part$h) * d_eta)
    if (!is.null(P)) {
      leverage <- rowSums((part$X_tilde %*% P) * part$X_tilde)
      Y_P <- rowSums((part$Y %*% P) * part$Y)
      tau <- tau -
        0.5 *
          (colSums((part$w1 * leverage) * d_eta) -
            ipw_re_term_sums(Y_P, cl$term, K))
    }
    delta_rows <- -part$M %*% delta - crossprod(part$Q, e_k)
    rows[j, ] <- c(part$u, tau, as.vector(delta_rows))
  }

  if (penalty$rank > 0L) {
    share <- stats$n_j / sum(stats$n_j)
    S_beta <- as.vector(penalty$S %*% beta)
    rows[, seq_len(p)] <- rows[, seq_len(p), drop = FALSE] -
      outer(share, S_beta)
    rows[, p + seq_len(K)] <- rows[, p + seq_len(K), drop = FALSE] -
      outer(share, as.vector(crossprod(delta, S_beta)))
    rows[, p + K + seq_len(p * K)] <- rows[, p + K + seq_len(p * K)] -
      outer(share, as.vector(penalty$S %*% delta))
  }

  list(rows = rows, parts = parts)
}

# The rows of the shared coefficients of each cluster with every variance
# held, as `ipw_re_binary_held_rows()` gives them for a random intercept.
ipw_re_binary_local_held_rows <- function(stats, beta, v, modes) {
  parts <- ipw_re_binary_local_parts(stats, beta, v, modes)
  u <- matrix(0, stats$n_groups, ncol(stats$X))
  for (j in seq_len(stats$n_groups)) {
    u[j, ] <- parts$clusters[[j]]$u
  }
  penalty <- stats$penalty
  if (penalty$rank == 0L) {
    return(u)
  }
  share <- stats$n_j / sum(stats$n_j)
  u - outer(share, as.vector(penalty$S %*% beta))
}

# The derivatives of the shared coefficients of the joint mode in each
# variance, the root of the summed `delta` rows:
# `(M + S) delta_k = -sum_j Q_j' e_k,j`, one column per variance.
ipw_re_binary_local_delta <- function(stats, beta, v, modes) {
  p <- ncol(stats$X)
  K <- stats$n_terms
  if (p == 0L) {
    return(matrix(0, 0L, K))
  }
  parts <- ipw_re_binary_local_parts(stats, beta, v, modes)
  rhs <- matrix(0, p, K)
  for (j in seq_len(stats$n_groups)) {
    cl <- stats$clusters[[j]]
    part <- parts$clusters[[j]]
    rhs <- rhs - crossprod(part$Q, ipw_re_binary_local_dmodes(cl, part, K))
  }
  ipw_re_solve(parts$M + stats$penalty$S, rhs)
}

# The shrinkage share of each cluster at the modes: the fraction of a constant
# shift in its linear predictor that its predicted coefficients absorb,
# `1' W Z D^-1 Z' W 1 / 1' W 1`. With a random intercept alone it is
# `tau2 W_j / (tau2 W_j + 1)`.
ipw_re_binary_local_share <- function(stats, beta, v, modes) {
  parts <- ipw_re_binary_local_parts(stats, beta, v, modes)
  vapply(
    parts$clusters,
    function(part) sum(part$Zw * as.vector(part$D_inv %*% part$Zw)) / part$W,
    numeric(1)
  )
}

# Whether a logistic block fit is at the optimum of its criterion, by the rule
# of `ipw_re_gaussian_local_judge()` read on the scale of the linear
# predictor. At each set of variances the shared coefficients and the modes
# are profiled out by Newton's method on the penalized score, as
# `ipw_re_binary_judge()` profiles them, and Newton steps are taken on the
# summed rows of the variances estimated. A variance whose smoothing parameter
# was supplied is held at the fit's.
ipw_re_binary_local_judge <- function(
  stats,
  beta,
  v,
  criterion,
  modes,
  supplied,
  label = "wt_mod",
  call = rlang::caller_env()
) {
  reml <- identical(criterion, "REML")
  K <- length(v)
  p <- ncol(stats$X)
  linear <- function(b, m) {
    stats$offset + as.vector(stats$X %*% b) + ipw_re_local_unit(stats, m)
  }
  eta_fit <- linear(beta, modes)
  size <- ipw_re_local_size(stats)

  current <- new.env(parent = emptyenv())
  current$beta <- beta
  current$modes <- modes
  profile <- function(vv) {
    b <- current$beta
    m <- current$modes
    for (step in seq_len(50L)) {
      m <- ipw_re_binary_local_modes(
        stats,
        b,
        vv,
        m,
        label = label,
        call = call
      )
      if (p == 0L) {
        break
      }
      parts <- ipw_re_binary_local_parts(stats, b, vv, m)
      u <- Reduce(`+`, lapply(parts$clusters, function(part) part$u))
      move <- as.vector(ipw_re_solve(
        parts$M + stats$penalty$S,
        u - as.vector(stats$penalty$S %*% b)
      ))
      b <- b + move
      if (max(abs(move) / (1 + abs(b))) < 1e-12) {
        m <- ipw_re_binary_local_modes(
          stats,
          b,
          vv,
          m,
          label = label,
          call = call
        )
        break
      }
    }
    current$beta <- b
    current$modes <- m
    list(beta = b, modes = m)
  }
  all_rows <- function(vv) {
    at <- profile(vv)
    delta <- ipw_re_binary_local_delta(stats, at$beta, vv, at$modes)
    ipw_re_binary_local_rows(stats, at$beta, vv, delta, reml, at$modes)$rows
  }

  zero <- rep(FALSE, K)
  repeat {
    free <- !supplied & !zero
    start <- v[free]
    at <- function(par) {
      vv <- v
      vv[free] <- par
      vv[zero] <- 0
      vv
    }
    summed <- function(par) {
      unname(colSums(all_rows(at(par)))[p + which(free)])
    }
    search <- ipw_re_local_search(summed, start)
    if (!is.null(search$root)) {
      break
    }
    leaving <- ipw_re_local_leaving(start, sum(free), size[free])
    if (length(leaving) == 0L) {
      return(list(kind = "refuse", move = Inf, root = NULL, zero = zero))
    }
    zero[which(free)[leaving]] <- TRUE
    current$beta <- beta
    current$modes <- modes
  }

  vv <- at(search$root)
  rows <- all_rows(vv)
  move <- max(abs(linear(current$beta, current$modes) - eta_fit))
  within <- isTRUE(move <= ipw_re_move_tolerance)
  if (!any(zero)) {
    kind <- if (within) "interior" else "refuse"
    return(list(kind = kind, move = move, root = vv, zero = zero))
  }
  at_zero <- colSums(rows)[p + which(zero)]
  boundary <- all(at_zero <= 0) && within
  list(
    kind = if (boundary) "boundary" else "refuse",
    move = move,
    root = vv,
    zero = zero
  )
}

# What the predicted coefficients `b` add to the linear predictor of each
# unit.
ipw_re_local_unit <- function(stats, b) {
  out <- numeric(length(stats$group))
  for (cl in stats$clusters) {
    out[cl$rows] <- as.vector(cl$Z %*% b[cl$cols])
  }
  out
}

# The block of a logistic propensity score model whose cluster terms are
# blocks, read from the fit over the rows it was fit to, as
# `ipw_re_gaussian_local_block()` reads a dose model, with each variance
# `1 / lambda_k`, the predicted coefficients of the fit (`modes_fit`), and the
# label of each cluster. A variance whose smoothing parameter was supplied, or
# that was set to zero by the rule of `ipw_re_binary_local_judge()`, is held
# at the fit's. `init` holds the shared coefficients, then `re_var_<name>` for
# each variance estimated, then for each of those the derivative of the
# shared coefficients of the joint mode in it, `delta_<name>_<coefficient>`,
# at their root.
ipw_re_binary_local_block <- function(
  ps_mod,
  re,
  design,
  label = "wt_mod",
  call = rlang::caller_env()
) {
  local <- ipw_re_local_terms(ps_mod, re)
  reading <- ipw_re_local_reading(ps_mod, re, design, local)
  if (!is.null(reading$refusal)) {
    return(ipw_re_refused(c(re, list(route = "local")), reading))
  }

  columns <- reading$columns
  shared <- reading$shared
  group <- reading$group
  penalty <- reading$penalty
  coefs <- stats::coef(ps_mod)
  lambda <- local$lambda
  names <- local$names
  K <- length(lambda)
  v <- stats::setNames(1 / lambda, names)

  first_row <- match(seq_len(max(group)), group)
  levels <- ipw_re_group_labels(ps_mod$model, re$group_vars)[first_row]
  modes <- unname(coefs[columns])
  beta <- unname(coefs[shared])
  layout <- ipw_re_local_layout(
    design[, columns, drop = FALSE],
    group,
    local$term,
    K
  )
  stats <- ipw_re_binary_local_stats(
    design[, shared, drop = FALSE],
    ps_mod$y,
    layout,
    ipw_re_fit_offset(ps_mod),
    levels,
    re$group_name,
    penalty
  )

  supplied <- unname(local$supplied)
  criterion <- re$criterion
  judged <- if (is.na(criterion)) {
    list(
      kind = "fixed",
      move = NA_real_,
      root = unname(v),
      zero = rep(FALSE, K)
    )
  } else {
    ipw_re_binary_local_judge(
      stats,
      beta,
      unname(v),
      criterion,
      modes,
      supplied,
      label,
      call
    )
  }

  held <- rep(NA_character_, K)
  held[supplied] <- "fixed"
  if (identical(judged$kind, "boundary")) {
    held[judged$zero] <- "boundary"
  }
  held <- stats::setNames(held, names)
  estimated <- is.na(held)

  names_shared <- names(coefs)[shared]
  init <- stats::setNames(beta, names_shared)
  if (any(estimated)) {
    delta <- ipw_re_binary_local_delta(stats, beta, unname(v), modes)
    # Named in the order of `as.vector()` on the columns of `delta`: every
    # shared coefficient for the first variance estimated, then for the next.
    # With no shared coefficient there are no names.
    delta_names <- sprintf(
      "delta_%s_%s",
      rep(names[estimated], each = length(names_shared)),
      rep(names_shared, times = sum(estimated))
    )
    init <- c(
      init,
      stats::setNames(
        unname(v[estimated]),
        paste0("re_var_", names[estimated])
      ),
      stats::setNames(
        as.vector(delta[, estimated, drop = FALSE]),
        delta_names
      )
    )
  }

  block <- list(
    route = "local",
    criterion = criterion,
    local_columns = columns,
    local_term = local$term,
    local_labels = local$labels,
    column_group = reading$column_group,
    variance_names = names,
    shared_columns = shared,
    lambda = lambda,
    penalty = penalty,
    variance_fit = v,
    modes_fit = modes,
    group_levels = levels,
    init = init,
    held = held,
    move = judged$move,
    root = judged$root,
    refusal = if (identical(judged$kind, "refuse")) "score" else NA_character_,
    tolerance = ipw_re_move_tolerance
  )
  re[names(block)] <- block
  re
}

# The functions the stacked system reads a logistic block through, over the
# analyzed rows, as `ipw_re_binary_fns()` gives them for a random intercept,
# with `Z` the columns of the cluster terms of the analyzed design, and
# `variances(th)` every variance at `th`.
ipw_re_binary_local_fns <- function(
  block,
  X,
  Z,
  z,
  group,
  offset,
  label = "wt_mod",
  call = rlang::caller_env()
) {
  K <- length(block$lambda)
  layout <- ipw_re_local_layout(Z, group, block$local_term, K)
  stats <- ipw_re_binary_local_stats(
    X,
    z,
    layout,
    offset,
    block$group_levels,
    block$group_name,
    block$penalty
  )
  p <- ncol(X)
  n_j <- stats$n_j
  estimated <- unname(is.na(block$held))
  n_est <- sum(estimated)
  reml <- identical(block$criterion, "REML")
  n_par <- p + n_est + p * n_est
  delta_columns <- as.vector(outer(
    seq_len(p),
    (which(estimated) - 1L) * p,
    `+`
  ))
  keep <- c(seq_len(p), p + which(estimated), p + K + delta_columns)

  unpack <- function(th) {
    v <- unname(block$variance_fit)
    v[estimated] <- th[p + seq_len(n_est)]
    delta <- matrix(0, p, K)
    delta[, estimated] <- th[p + n_est + seq_len(p * n_est)]
    list(beta = th[seq_len(p)], v = v, delta = delta)
  }

  last <- new.env(parent = emptyenv())
  last$th <- NULL
  last$modes <- block$modes_fit
  modes_at <- function(th) {
    if (!identical(th, last$th)) {
      u <- unpack(th)
      modes <- ipw_re_binary_local_modes(
        stats,
        u$beta,
        u$v,
        last$modes,
        label = label,
        call = call
      )
      last$th <- th
      last$modes <- modes
    }
    last$modes
  }

  list(
    n_par = n_par,
    group = group,
    n_j = n_j,
    helpers = if (n_est > 0L) p + n_est + seq_len(p * n_est) else integer(0),
    rows = function(th) {
      u <- unpack(th)
      modes <- modes_at(th)
      rows <- if (n_est > 0L) {
        ipw_re_binary_local_rows(
          stats,
          u$beta,
          u$v,
          u$delta,
          reml,
          modes
        )$rows[, keep, drop = FALSE]
      } else {
        ipw_re_binary_local_held_rows(stats, u$beta, u$v, modes)
      }
      t(rows[group, , drop = FALSE] / n_j[group])
    },
    fitted = function(th) {
      u <- unpack(th)
      stats::plogis(
        stats$offset +
          as.vector(X %*% u$beta) +
          as.vector(Z %*% modes_at(th))
      )
    },
    modes = modes_at,
    variances = function(th) {
      list(v = stats::setNames(unpack(th)$v, block$variance_names))
    },
    share = function(th) {
      u <- unpack(th)
      kept <- ipw_re_binary_local_share(stats, u$beta, u$v, modes_at(th))
      mean(kept[group])
    }
  )
}

# ---- what the result reports -------------------------------------------------

# What the result reports about the blocks, as `ipw_re_record()` reports a
# random intercept, with the variance, the fit's value, the standard error,
# and the held state of each variance parameter named as mgcv names the
# smoothing parameters. A held variance has no standard error.
ipw_re_local_record <- function(block, fns, ps_theta, ps_vcov) {
  th <- ps_theta[seq_len(fns$n_par)]
  at <- fns$variances(th)
  names <- block$variance_names
  estimated <- is.na(block$held)
  std_error <- stats::setNames(rep(NA_real_, length(names)), names)
  if (any(estimated)) {
    est_names <- paste0("re_var_", names[estimated])
    std_error[estimated] <- sqrt(diag(ps_vcov)[est_names])
  }

  record <- list(
    group = block$group_name,
    n_groups = block$n_groups,
    variance = at$v,
    variance_fit = block$variance_fit,
    std.error = std_error
  )
  if (!is.null(at$sigma2)) {
    record$residual_variance <- at$sigma2
  }
  c(
    record,
    list(
      criterion = block$criterion,
      held = block$held,
      share = fns$share(th)
    )
  )
}

# The shrinkage share of a logistic fit whose cluster terms are blocks, read
# at the fit and averaged over the rows it was fit to, or `NULL` for any
# other fit, for the robust diagnostic, as `ipw_re_binary_fit_share()` reads
# that of a random intercept.
ipw_re_binary_local_fit_share <- function(ps_mod, terms) {
  local <- ipw_re_local_terms(ps_mod, terms)
  if (is.null(local) || !identical(ps_mod$family$link, "logit")) {
    return(NULL)
  }
  design <- stats::model.matrix(ps_mod)
  e <- as.vector(ps_mod$fitted.values)
  if (length(e) != nrow(design) || length(terms$group) != nrow(design)) {
    return(NULL)
  }
  prior <- ps_mod$prior.weights
  if (length(prior) != length(e)) {
    prior <- 1
  }
  w <- prior * e * (1 - e)
  group <- match(terms$group, sort(unique(terms$group)))
  layout <- ipw_re_local_layout(
    design[, local$columns, drop = FALSE],
    group,
    local$term,
    length(local$lambda)
  )
  g_all <- sqrt(1 / unname(local$lambda))
  kept <- vapply(
    layout$clusters,
    function(cl) {
      wj <- w[cl$rows]
      g <- g_all[cl$term]
      A <- crossprod(cl$Z, wj * cl$Z)
      D_inv <- ipw_re_scale_both(
        ipw_re_local_inverse(ipw_re_scale_both(A, g) + diag(1, length(g))),
        g
      )
      Zw <- as.vector(crossprod(cl$Z, wj))
      sum(Zw * as.vector(D_inv %*% Zw)) / sum(wj)
    },
    numeric(1)
  )
  mean(kept[group])
}
