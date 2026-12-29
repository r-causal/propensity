# Fixed-effect propensity models and the sums of their stacked equations.
#
# A propensity model with a fixed effect per cluster, `a ~ x + factor(cluster)`,
# has one indicator column per cluster in its design, so the stacked equations
# hold one propensity row per cluster, and that row is zero outside its own
# cluster. With p parameters and n units the full matrix of equations is p by
# n, and with p near the number of clusters every evaluation of it costs work
# that grows with the square of the number of clusters. The solver and the
# derivatives evaluate it several times per parameter, which makes a fit with a
# few hundred clusters take minutes.
#
# What the solver and the derivatives read is only the sums of the equations
# over the units. Here those sums are taken from the structure: the linear
# predictor adds each unit's own fixed effect instead of multiplying the whole
# design, the indicator rows are summed over their own cluster's units only,
# and the other rows are evaluated in full, which costs work in proportion to
# n. The full matrix is still formed where deli needs the equations unit by
# unit, at the initial values and at the root, for the meat.
#
# Every sum is taken in the order the full matrix is summed in, with the same
# arithmetic, so the two agree to the last bit and every estimate and standard
# error is the one the full matrix gives. That matters beyond tidiness: the
# derivatives are finite differences, which turn a change in the last bit of a
# sum into a change of about one part in ten million in a standard error. The
# terms a sum over the full matrix adds outside a cluster are all zero, and
# adding a zero leaves a sum unchanged, so a sum over the cluster's own units
# in their order is the same sum. The one product whose order rests on the
# BLAS is the linear predictor, and a design whose linear predictor the
# structure does not reproduce exactly is left to the full matrix.

# ---- detection ---------------------------------------------------------------

# The indicator structure of a propensity design `X`, fit at `coefs`, or `NULL`
# where there is none to exploit. A term of the design qualifies when its
# columns, at least two of them, hold only zeros and ones with at most one 1
# per unit: the columns a factor takes under treatment contrasts, whatever the
# factor and wherever it sits among the terms. Such a term adds to each unit's
# linear predictor the coefficient of the one column the unit falls in, or
# nothing, so each unit's contribution is read off its own level.
#
# The result holds, in the order of the design's columns, `pieces` that rebuild
# the linear predictor (see `ipw_fixed_effect_eta()`), the positions of the
# indicator columns, `dummy_cols`, the units each of them holds, `dummy_units`,
# and the other columns, `X_dense`.
ipw_fixed_effect_design <- function(X, coefs) {
  assign <- attr(X, "assign", exact = TRUE)
  if (
    !is.matrix(X) ||
      !is.double(X) ||
      is.null(assign) ||
      length(assign) != ncol(X) ||
      length(coefs) != ncol(X) ||
      anyNA(X) ||
      !all(is.finite(coefs))
  ) {
    return(NULL)
  }

  n <- nrow(X)
  blocks <- list()
  for (term in unique(assign[assign > 0])) {
    cols <- which(assign == term)
    contiguous <- identical(cols, seq(cols[[1]], cols[[length(cols)]]))
    if (length(cols) < 2L || !contiguous) {
      next
    }
    block <- X[, cols, drop = FALSE]
    if (!all(block == 0 | block == 1) || any(rowSums(block) > 1)) {
      next
    }
    level <- as.vector(block %*% seq_along(cols))
    blocks[[length(blocks) + 1L]] <- list(cols = cols, level = level)
  }
  if (!length(blocks)) {
    return(NULL)
  }

  # The design's columns in runs, each run either one indicator term or the
  # other columns between two of them.
  block_of <- integer(ncol(X))
  for (b in seq_along(blocks)) {
    block_of[blocks[[b]]$cols] <- b
  }
  run <- cumsum(c(TRUE, diff(block_of) != 0L))
  pieces <- lapply(unname(split(seq_len(ncol(X)), run)), function(cols) {
    b <- block_of[[cols[[1]]]]
    if (b == 0L) {
      return(list(cols = cols, X = unname(X[, cols, drop = FALSE])))
    }
    level <- blocks[[b]]$level
    units <- which(level > 0)
    list(cols = cols, units = units, level = level[units])
  })
  dummy_cols <- which(block_of > 0L)

  dummy_units <- unlist(
    lapply(blocks, function(b) {
      unname(split(seq_len(n), factor(b$level, levels = seq_along(b$cols))))
    }),
    recursive = FALSE
  )
  design <- list(
    n = n,
    width = ncol(X),
    pieces = pieces,
    dummy_cols = dummy_cols,
    dummy_units = dummy_units,
    X_dense = X[, -dummy_cols, drop = FALSE]
  )

  # The linear predictor is checked against the product the full design gives,
  # at the fitted coefficients and away from them, before anything is built on
  # it. A BLAS that sums the columns of a product in another order than one
  # after the other gives a linear predictor that differs in its last bits,
  # and the design is then left to the full matrix.
  beta <- unname(as.vector(coefs))
  points <- list(beta, beta * (1 + 2^-7) + 2^-9)
  for (point in points) {
    structured <- ipw_fixed_effect_eta(design, point)
    if (!identical(structured, as.vector(X %*% point))) {
      return(NULL)
    }
  }

  design
}

# ---- evaluation --------------------------------------------------------------

# The linear predictor `X %*% beta` of a design with indicator columns, taken
# column by column in the order of the design, as the matrix product takes it:
# each run of other columns through the matrix product, with the predictor so
# far carried in as a first column with coefficient 1, and each indicator term
# by adding each unit's own coefficient, which is what its row of the product
# adds, since every other column of the term contributes a zero. `NULL` where
# the coefficients or the predictor are not finite: the matrix product treats
# such values on another path, and the full matrix is used there instead.
ipw_fixed_effect_eta <- function(design, beta) {
  beta <- as.vector(beta)
  if (!all(is.finite(beta))) {
    return(NULL)
  }

  eta <- NULL
  for (piece in design$pieces) {
    b <- beta[piece$cols]
    if (is.null(piece$units)) {
      eta <- if (is.null(eta)) {
        as.vector(piece$X %*% b)
      } else {
        as.vector(cbind(eta, piece$X) %*% c(1, b))
      }
    } else {
      if (is.null(eta)) {
        eta <- numeric(design$n)
      }
      eta[piece$units] <- eta[piece$units] + b[piece$level]
    }
  }

  if (!all(is.finite(eta))) {
    return(NULL)
  }
  eta
}

# The factor every unit's propensity score equations share at the linear
# predictor `eta`: the score of the binomial model is that factor times the
# unit's row of the design. It is read from deli's own score, as the row for a
# column of ones in a design whose first column carries `eta` itself, so that
# it is the factor deli multiplies the design by, to the last bit.
ipw_fixed_effect_scores <- function(eta, z, link) {
  deli::ee_glm(
    c(1, 0),
    X = cbind(eta, 1),
    y = z,
    distribution = "binomial",
    link = link
  )[2L, ]
}

# The same factor for a multinomial propensity model, one column per level
# beyond the reference, at the linear predictors `etas` of those levels. It is
# read from deli's multinomial score, at a design whose columns carry the
# linear predictors themselves and then a column of ones, with each level's
# coefficients picking out its own predictor.
ipw_fixed_effect_mlogit_scores <- function(etas, z) {
  m <- length(etas)
  X <- cbind(do.call(cbind, etas), 1)
  picks <- as.vector(diag(1, m + 1L)[, seq_len(m), drop = FALSE])
  rows <- deli::ee_mlogit(picks, X = X, y = z)
  t(rows[seq_len(m) * (m + 1L), , drop = FALSE])
}

# ---- the sums ----------------------------------------------------------------

# `stacked` with the sums of its equations attached, as the attribute
# `ipw_summed`, where `psi`, the equations before clustering, carries the
# structure to take them from. The solver reads them from there; see
# `ipw_solve_balanced()`.
ipw_attach_summed <- function(stacked, psi, cluster) {
  partial <- attr(psi, "ipw_partial", exact = TRUE)
  if (is.null(partial)) {
    return(stacked)
  }
  attr(stacked, "ipw_summed") <- ipw_fixed_effect_summed(
    partial,
    stacked,
    cluster
  )
  stacked
}

# The sums over the units, or over the clusters, of the stacked equations
# `stacked`, taken from the structure `partial` describes. `partial$evaluate`
# evaluates every equation but the indicator rows, and returns those rows
# along with the factor the indicator rows share, a column of it for each set
# of propensity equations (see `ipw_fixed_effect_scores()`).
#
# The result is a function of the parameters and of an optional scale for each
# row, the row scaling of the solve in balanced coordinates, and it returns
# what `ipw_dense_sums(stacked)` returns, to the last bit:
#
# * An indicator row of the full matrix holds the shared factor at the units of
#   its level and zero elsewhere, scaled by its row's scale. Without clusters
#   its sum is that of its level's units, in the order of the units. With
#   clusters, each cluster's column is first the sum of its units, as
#   `deli::aggregate_efuncs()` takes it, and the scaled cluster sums are then
#   summed in the order of the clusters; here the units of each level within
#   each cluster are summed in their order, and the scaled sums of the
#   clusters each level reaches in the order of the clusters. Each sum is
#   taken by `rowSums()` or `rowsum()`, the functions the full matrix is summed
#   by, over the terms that are not zero, and laid out as rows of a matrix
#   (see `ipw_ragged_groups()`).
# * The other rows are aggregated, scaled, and summed exactly as the full
#   matrix is.
#
# A value that is not finite anywhere is where the full matrix and its
# structure part: there the full matrix multiplies it by the zeros of the
# indicator rows, and scaling it as a matrix product spreads it further (see
# `ipw_scale_rows()`). The full matrix is summed at such a value instead.
ipw_fixed_effect_summed <- function(partial, stacked, cluster) {
  dense_sums <- ipw_dense_sums(stacked)
  design <- partial$design
  n <- design$n

  # The propensity block holds one set of equations per column of the shared
  # factor, `n_blocks` of them, each a row per column of the design: one for a
  # binary exposure and one per level beyond the reference for a categorical
  # one. The indicator rows of each set are laid out one after another, and
  # each term of their sums is read from its own set's column of the factor.
  n_blocks <- partial$n_blocks
  shift <- (seq_len(n_blocks) - 1L) * design$width
  dummy <- as.vector(outer(design$dummy_cols, shift, `+`))
  units <- rep(design$dummy_units, n_blocks)
  entry_unit <- unlist(units, use.names = FALSE)
  entry_score <- entry_unit +
    rep((seq_len(n_blocks) - 1L) * n, each = length(entry_unit) / n_blocks)
  entry_col <- rep.int(seq_along(units), lengths(units))

  if (is.null(cluster)) {
    sum_col <- entry_col
    groups <- ipw_ragged_groups(lengths(units))
    gather <- function(scores) scores[entry_score]
    aggregate <- function(rows) rows
  } else {
    id <- cluster$id
    code <- match(as.vector(id), sort(unique(as.vector(id))))
    n_codes <- as.double(max(code))
    key <- (entry_col - 1) * n_codes + code[entry_unit]
    keys <- sort(unique(key))
    pair <- match(key, keys)
    sum_col <- as.integer((keys - 1) %/% n_codes + 1)
    groups <- ipw_ragged_groups(tabulate(sum_col, nbins = length(units)))
    gather <- function(scores) {
      as.vector(rowsum(matrix(scores[entry_score]), pair, reorder = TRUE))
    }
    # The cluster sums `deli::aggregate_efuncs()` takes, by the same
    # `rowsum()` over the same cluster codes, without recoding the clusters at
    # every evaluation.
    aggregate <- function(rows) t(rowsum(t(rows), code, reorder = TRUE))
  }

  reduce <- function(part, row_scale) {
    scores <- part$scores
    if (!all(is.finite(scores))) {
      return(NULL)
    }
    rows <- aggregate(part$rows)
    entries <- gather(scores)
    if (!all(is.finite(rows)) || !all(is.finite(entries))) {
      return(NULL)
    }
    p <- nrow(rows) + length(dummy)
    dense <- seq_len(p)[-dummy]
    if (!is.null(row_scale)) {
      if (!all(is.finite(row_scale))) {
        return(NULL)
      }
      rows <- row_scale[dense] * rows
      entries <- row_scale[dummy][sum_col] * entries
    }
    out <- numeric(p)
    out[dense] <- rowSums(rows)
    out[dummy] <- ipw_ragged_sums(entries, groups, length(dummy))
    out
  }

  function(theta, row_scale = NULL) {
    part <- partial$evaluate(theta)
    out <- if (!is.null(part)) reduce(part, row_scale)
    if (is.null(out)) {
      return(dense_sums(theta, row_scale))
    }
    out
  }
}

# Sums of runs of a vector of uneven lengths, laid out for `rowSums()`. The
# vector holds `counts[[i]]` terms for the i-th sum, one sum after another.
# Sums with the same number of terms become the rows of one matrix, whose row
# sums take each sum's terms in their order. A sum with no terms is zero.
ipw_ragged_groups <- function(counts) {
  offsets <- cumsum(c(0L, counts))[seq_along(counts)]
  by_count <- split(seq_along(counts), counts)
  by_count <- by_count[as.integer(names(by_count)) > 0L]
  lapply(by_count, function(rows) {
    k <- counts[[rows[[1]]]]
    list(
      rows = rows,
      index = matrix(
        offsets[rows] + rep(seq_len(k), each = length(rows)),
        nrow = length(rows)
      )
    )
  })
}

ipw_ragged_sums <- function(values, groups, n) {
  out <- numeric(n)
  for (group in groups) {
    out[group$rows] <- rowSums(
      matrix(values[group$index], nrow = length(group$rows))
    )
  }
  out
}
