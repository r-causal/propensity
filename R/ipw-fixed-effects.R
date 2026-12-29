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
# arithmetic. The terms a sum over the full matrix adds outside a cluster are
# all zero, and adding a zero leaves a sum unchanged, so a sum over the
# cluster's own units in their order is the same sum. The one product whose
# order rests on the BLAS is the linear predictor. Where the structure
# reproduces it exactly, as with R's reference BLAS, the structured sums agree
# with the full ones to the last bit, and the solves that difference them
# give every estimate and standard error the full matrix gives. That matters
# beyond tidiness: finite differences turn a change in the last bit of a sum
# into a change of about one part in ten million in a standard error, so
# those solves are handed the structured sums only where the agreement is
# exact.
#
# A model with one indicator term is solved instead with the derivatives
# taken from the structure (see `ipw_fixed_effect_jacobian()`), which needs
# the linear predictor only to rounding, a few units in the last place of the
# terms it sums, as any BLAS gives it. That solve is held to an accuracy rule
# rather than to the bit: its estimates agree with the differenced solve to
# about ten significant digits and its standard errors with the exact
# derivatives to about nine, and a system it cannot solve that accurately is
# left to the differenced solve (see `ipw_arrow_factor()`).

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
    n_terms = length(blocks),
    pieces = pieces,
    dummy_cols = dummy_cols,
    dummy_units = dummy_units,
    X_dense = X[, -dummy_cols, drop = FALSE]
  )

  # The linear predictor is checked against the product the full design gives,
  # at the fitted coefficients and away from them, before anything is built on
  # it. Each unit's structured predictor has to agree with the product to a
  # few units in the last place of the terms it sums, `|x_i|' |beta|`, which
  # is all a change in the order of summation can move it by; a design that
  # misses that is not what the structure says, and is left to the full
  # matrix. The two agree to the last bit where the BLAS sums the columns of a
  # product one after the other, as R's reference BLAS does. `exact` records
  # whether they do: only then do the structured sums stand in for the full
  # ones in the solves that difference them (see `ipw_attach_summed()`),
  # where a change in the last bit of a sum moves a standard error by about
  # one part in ten million. Other BLAS libraries, such as Accelerate, sum in
  # blocks and miss by a unit or two in the last place.
  beta <- unname(as.vector(coefs))
  points <- list(beta, beta * (1 + 2^-7) + 2^-9)
  design$exact <- TRUE
  for (point in points) {
    structured <- ipw_fixed_effect_eta(design, point)
    product <- as.vector(X %*% point)
    if (is.null(structured) || !all(is.finite(product))) {
      return(NULL)
    }
    terms <- as.vector(abs(X) %*% abs(point))
    if (any(abs(structured - product) > 8 * .Machine$double.eps * terms)) {
      return(NULL)
    }
    design$exact <- design$exact && identical(structured, product)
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

# `stacked` with what its structure gives attached, where `psi`, the
# equations before clustering, carries the structure to take it from.
#
# * `ipw_summed`, the sums of the equations, where the structure reproduces
#   them to the last bit. The solves that difference the sums read them from
#   there; see `ipw_solve_balanced()`.
# * `ipw_structured_sums`, the same sums, `ipw_jacobian`, their derivatives,
#   and `ipw_meat`, the meat, where the structure gives the derivatives. The
#   solve that takes the derivatives from the structure reads these; see
#   `ipw_solve_structured()`. Its derivatives are not differences, so sums
#   that agree with the full ones only to rounding serve it.
ipw_attach_summed <- function(stacked, psi, cluster) {
  partial <- attr(psi, "ipw_partial", exact = TRUE)
  if (is.null(partial)) {
    return(stacked)
  }
  summed <- ipw_fixed_effect_summed(partial, stacked, cluster)
  if (isTRUE(partial$design$exact)) {
    attr(stacked, "ipw_summed") <- summed
  }
  jacobian <- ipw_fixed_effect_jacobian(partial)
  if (!is.null(jacobian)) {
    attr(stacked, "ipw_structured_sums") <- summed
    attr(stacked, "ipw_jacobian") <- jacobian
    attr(stacked, "ipw_meat") <- ipw_fixed_effect_meat(partial, cluster)
  }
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

# ---- the derivatives ---------------------------------------------------------

# The derivatives of the summed equations of a fixed-effect system, taken from
# its structure rather than by differencing the sums along every parameter.
#
# Write the parameters as the propensity coefficients of each set of
# propensity equations, one set for a binary exposure and one per level beyond
# the reference for a categorical one, and the rest: the numerator's
# coefficients, the outcome model, the marginal means, and the contrasts. Each
# unit enters the equations through its own linear predictor in each set,
# `eta_ic = x_i' beta_c`, and through the other parameters, and through nothing
# else of the propensity coefficients. So, for a unit's column `psi_i` of the
# stacked equations, the chain rule gives
#
#   d psi_i / d beta_c = (d psi_i / d eta_ic) x_i'.
#
# The derivative with respect to a unit's own linear predictor is one vector
# per unit, and every column of the propensity block of the Jacobian is a sum
# over units of that vector times a column of the design. For a column of the
# design that indicates a level, only that level's units enter the sum. That
# gives the Jacobian, with the rows and columns of the indicator coefficients
# put last, the shape of an arrow:
#
#   J = [ A  B ]
#       [ C  D ]
#
# `A` is square in the parameters that are not indicator coefficients, about
# eight of them whatever the number of levels. `B` holds the derivatives of
# those parameters' equations with respect to the indicator coefficients, one
# column per level and set, each a sum over that level's units. `C` holds the
# derivatives of the indicator equations with respect to the other propensity
# coefficients; the indicator equations do not involve the other parameters.
# `D` holds the derivatives of the indicator equations with respect to the
# indicator coefficients, and it is zero between levels, since a level's
# equation sums only its own units: block diagonal, with one block per level,
# as wide as the number of sets.
#
# The derivatives with respect to each unit's linear predictor are read off
# six evaluations of the equations, with every unit's linear predictor in one
# set moved at once by `+h`, `-h`, `+h/2`, `-h/2`, `+h/4`, and `-h/4`. Each
# unit's equations depend on its own linear predictor alone, so one set of
# evaluations gives every unit's derivative. A central difference with step
# `h` carries an error in `h^2`, `h^4`, and higher even powers, and two
# rounds of Richardson extrapolation over the three steps cancel the first
# two, leaving an error in `h^6`. The step `h = 2^-7` on the scale of a linear
# predictor leaves that error far below `1e-12` relative to the curvature of
# the equations, and rounding of about `eps / h`, near `3e-14`, relative to
# their size. Where the
# propensity model is a logit, binary or multinomial, the derivatives of the
# propensity equations themselves are taken in closed form: they make up the
# matrix `-X' W X` of the model, with `W` the variance of the exposure at each
# unit.
#
# The other parameters enter only the equations of the parameters that are
# not indicator coefficients, the rows of `A` and `B`. Their columns of `A`
# are taken by the same extrapolation of central differences
# of the summed equations, one parameter at a time, with steps of `2^-7`
# relative to the parameter. Most of these equations are linear in these
# parameters, and the rest are smooth on that scale. A column whose two rounds
# of extrapolation disagree beyond what that smoothness allows marks
# equations the step does not resolve, and the derivatives are then left to
# the solve that differences the sums in balanced coordinates.
#
# The result is a function of the parameters that returns the arrow, or `NULL`
# where the structure does not apply: a design with more than one indicator
# term, whose indicator blocks are not diagonal between levels; a tilt with a
# kink, the matching weights' `min(e, 1 - e)`, which a step can straddle; or
# equations that are not finite near the point.
ipw_fixed_effect_jacobian <- function(partial) {
  design <- partial$design
  n_blocks <- partial$n_blocks
  width <- design$width
  n_ps <- n_blocks * width
  if (
    !isTRUE(partial$smooth) ||
      !identical(design$n_terms, 1L) ||
      !identical(as.integer(partial$ps), seq_len(n_ps))
  ) {
    return(NULL)
  }

  n <- design$n
  dummy_cols <- design$dummy_cols
  n_levels <- length(dummy_cols)
  dense_cols <- seq_len(width)[-dummy_cols]
  x_dense <- unname(design$X_dense)
  level <- integer(n)
  for (l in seq_len(n_levels)) {
    level[design$dummy_units[[l]]] <- l
  }
  in_level <- which(level > 0L)
  level_of <- level[in_level]
  offsets <- (seq_len(n_blocks) - 1L) * width
  dummy <- as.vector(outer(dummy_cols, offsets, `+`))

  # The sums over each level's units of the columns of `values`, a matrix with
  # a row per unit, as a matrix with a row per level.
  level_sums <- function(values) {
    out <- matrix(0, n_levels, ncol(values))
    sums <- rowsum(values[in_level, , drop = FALSE], level_of, reorder = TRUE)
    out[as.integer(rownames(sums)), ] <- sums
    out
  }

  # Central differences at the steps `h`, `h / 2`, and `h / 4`, from the
  # values at `+h`, `-h`, `+h / 2`, `-h / 2`, `+h / 4`, and `-h / 4`, combined
  # by two rounds of Richardson extrapolation (see above). The two results of
  # the first round differ by about their own error, which bounds that of the
  # second, and that difference is returned as `error`.
  step <- 2^-7
  fractions <- c(1, -1, 1 / 2, -1 / 2, 1 / 4, -1 / 4)
  shifts <- step * fractions
  richardson <- function(values, h) {
    central <- lapply(c(1L, 3L, 5L), function(i) {
      (values[[i]] - values[[i + 1L]]) / (2 * fractions[[i]] * h)
    })
    first <- (4 * central[[2]] - central[[1]]) / 3
    second <- (4 * central[[3]] - central[[2]]) / 3
    list(value = (16 * second - first) / 15, error = abs(second - first))
  }
  # Differences the step resolves agree across the two rounds to far better
  # than a millionth of the size of what they estimate. A kink in the
  # equations within the step, or curvature too strong for it, shows as a
  # larger disagreement, and the derivatives are then left to the balanced
  # solve.
  resolved <- function(estimate, size) {
    all(is.finite(estimate$value)) && all(estimate$error <= 1e-6 * size)
  }

  # The derivatives of the factor the propensity equations share with respect
  # to each set's linear predictor, in closed form, as a list over the sets of
  # matrices with a row per unit and a column per set of equations. A binary
  # logit's factor is `z - e`, whose derivative is `-e (1 - e)`. deli writes
  # the multinomial factor of level `j` as `(y_0 - p_0) + (y_j - p_j)`, with
  # `0` the reference, and the derivative of `p_j` with respect to `eta_c` is
  # `p_j (1[j = c] - p_c)`, which gives `p_c (p_0 + p_j) - 1[j = c] p_j`.
  # `NULL` for a link that has no closed form here.
  score_derivatives <- function(etas) {
    if (identical(partial$model, "logit")) {
      e <- stats::plogis(etas[[1]])
      return(list(matrix(-e * (1 - e))))
    }
    if (!identical(partial$model, "multinomial")) {
      return(NULL)
    }
    probs <- ipw_categorical_softmax(etas, n_blocks + 1L)
    lapply(seq_len(n_blocks), function(c) {
      p_c <- probs[, c + 1L]
      out <- (probs[, 1L] + probs[, -1L, drop = FALSE]) * p_c
      out[, c] <- out[, c] - p_c
      out
    })
  }

  function(theta) {
    theta <- unname(as.vector(theta))
    p <- length(theta)
    if (p < n_ps || !all(is.finite(theta))) {
      return(NULL)
    }
    rest <- seq_len(p)[-dummy]
    ps_dense <- lapply(offsets, function(o) match(o + dense_cols, rest))
    others <- match(seq_len(p)[-seq_len(n_ps)], rest)
    m <- length(rest)

    etas <- lapply(offsets, function(o) {
      ipw_fixed_effect_eta(design, theta[o + seq_len(width)])
    })
    if (any(vapply(etas, is.null, logical(1)))) {
      return(NULL)
    }
    closed <- score_derivatives(etas)

    A <- matrix(0, m, m)
    B <- matrix(0, m, length(dummy))
    C <- matrix(0, length(dummy), m)
    D <- array(0, c(n_blocks, n_blocks, n_levels))

    for (c in seq_len(n_blocks)) {
      parts <- lapply(shifts, function(h) {
        shift <- as.list(numeric(n_blocks))
        shift[[c]] <- h
        partial$evaluate(theta, shift = shift)
      })
      if (any(vapply(parts, is.null, logical(1)))) {
        return(NULL)
      }
      rows <- richardson(lapply(parts, `[[`, "rows"), step)
      if (!resolved(rows, apply(abs(rows$value), 1, max))) {
        return(NULL)
      }
      rows <- rows$value
      scores <- closed[[c]]
      if (is.null(scores)) {
        scores <- richardson(lapply(parts, `[[`, "scores"), step)
        if (!resolved(scores, max(abs(scores$value)))) {
          return(NULL)
        }
        scores <- as.matrix(scores$value)
      }
      # The rows of the other propensity coefficients are `x_ij` times the
      # shared factor, so their derivatives are `x_ij` times its derivative.
      if (length(dense_cols)) {
        for (b in seq_len(n_blocks)) {
          rows[ps_dense[[b]], ] <- t(x_dense * scores[, b])
        }
        A[, ps_dense[[c]]] <- rows %*% x_dense
      }
      B[, (c - 1L) * n_levels + seq_len(n_levels)] <- t(level_sums(t(rows)))
      for (b in seq_len(n_blocks)) {
        level_rows <- (b - 1L) * n_levels + seq_len(n_levels)
        if (length(dense_cols)) {
          C[level_rows, ps_dense[[c]]] <- level_sums(x_dense * scores[, b])
        }
        D[b, c, ] <- level_sums(scores[, b, drop = FALSE])
      }
    }

    for (j in others) {
      position <- rest[[j]]
      h <- 2^-7 * max(abs(theta[[position]]), 2^-7)
      sums <- lapply(fractions * h, function(d) {
        moved <- theta
        moved[[position]] <- moved[[position]] + d
        part <- partial$evaluate(moved)
        if (is.null(part)) NULL else rowSums(part$rows)
      })
      if (any(vapply(sums, is.null, logical(1)))) {
        return(NULL)
      }
      column <- richardson(sums, h)
      if (!resolved(column, max(abs(column$value)))) {
        return(NULL)
      }
      A[, j] <- column$value
    }

    list(
      p = p,
      rest = rest,
      dummy = dummy,
      A = A,
      B = B,
      C = C,
      D = D,
      n_levels = n_levels,
      n_blocks = n_blocks
    )
  }
}

# ---- algebra with the arrow --------------------------------------------------

# The Jacobian as a dense matrix, in the order of the parameters.
ipw_arrow_dense <- function(arrow) {
  out <- matrix(0, arrow$p, arrow$p)
  rest <- arrow$rest
  dummy <- arrow$dummy
  out[rest, rest] <- arrow$A
  out[rest, dummy] <- arrow$B
  out[dummy, rest] <- arrow$C
  L <- arrow$n_levels
  for (b in seq_len(arrow$n_blocks)) {
    for (c in seq_len(arrow$n_blocks)) {
      cells <- cbind(
        dummy[(b - 1L) * L + seq_len(L)],
        dummy[(c - 1L) * L + seq_len(L)]
      )
      out[cells] <- arrow$D[b, c, ]
    }
  }
  out
}

# The product of the Jacobian with the columns of `x`, a matrix with a row per
# parameter.
ipw_arrow_multiply <- function(arrow, x) {
  x <- as.matrix(x)
  rest <- arrow$rest
  dummy <- arrow$dummy
  out <- matrix(0, arrow$p, ncol(x))
  out[rest, ] <- arrow$A %*%
    x[rest, , drop = FALSE] +
    arrow$B %*% x[dummy, , drop = FALSE]
  out[dummy, ] <- arrow$C %*%
    x[rest, , drop = FALSE] +
    ipw_arrow_blocks(arrow$D, x[dummy, , drop = FALSE], arrow$n_levels)
  out
}

# The product of the block-diagonal part `D`, held as an array with one
# `n_blocks` by `n_blocks` slice per level, with the rows of `x` it acts on,
# which are laid out one set after another, the levels in order within each.
ipw_arrow_blocks <- function(D, x, n_levels) {
  n_blocks <- dim(D)[[1]]
  out <- matrix(0, nrow(x), ncol(x))
  for (b in seq_len(n_blocks)) {
    rows_b <- (b - 1L) * n_levels + seq_len(n_levels)
    for (c in seq_len(n_blocks)) {
      rows_c <- (c - 1L) * n_levels + seq_len(n_levels)
      out[rows_b, ] <- out[rows_b, ] + D[b, c, ] * x[rows_c, , drop = FALSE]
    }
  }
  out
}

# The arrow factored for solves, or `NULL` where it is singular or too close
# to it for the solve to meet the accuracy the structured route promises.
#
# With the indicator coefficients last, `J x = r` splits into
#
#   A x1 + B x2 = r1
#   C x1 + D x2 = r2,
#
# so `x2 = D^-1 (r2 - C x1)` and `S x1 = r1 - B D^-1 r2`, where
# `S = A - B D^-1 C` is the Schur complement of `D`, square in the few
# parameters that are not indicator coefficients. `D` inverts one level's
# block at a time. A solve then costs work in proportion to the number of
# levels times the square of the number of other parameters, against the
# cube of the number of parameters a dense solve costs.
#
# `S` is solved after its rows and columns are scaled to bring its entries near
# 1, `S = R S_e C` with `R` and `C` diagonal (see `ipw_equilibrate()`), so that
# a solve with data on any scale, a covariate near `1e8` or an outcome near
# `1e-8`, is as accurate as one on the scale of its spread. The scaled matrix's
# reciprocal condition number bounds what rounding in the derivatives, about
# `1e-12` of their size, can do to a solve: an error of about that times the
# condition number. A matrix whose reciprocal condition number is below
# `ipw_arrow_rcond_floor` is one where that could exceed the accuracy the route
# promises, as with a covariate far from zero beside its spread, whose
# coefficient and the intercept are then nearly the same direction. Such a
# system is left to the solve in balanced coordinates, which measures what its
# own differences resolve and refuses a fit it cannot.
ipw_arrow_factor <- function(arrow) {
  D <- arrow$D
  n_blocks <- dim(D)[[1]]
  L <- arrow$n_levels
  D_inv <- D
  if (n_blocks == 1L) {
    D_inv[1L, 1L, ] <- 1 / D[1L, 1L, ]
  } else {
    for (l in seq_len(L)) {
      inverse <- tryCatch(solve(D[,, l]), error = function(e) NULL)
      if (is.null(inverse)) {
        return(NULL)
      }
      D_inv[,, l] <- inverse
    }
  }
  if (!all(is.finite(D_inv))) {
    return(NULL)
  }

  D_inv_C <- ipw_arrow_blocks(D_inv, arrow$C, L)
  S <- arrow$A - arrow$B %*% D_inv_C
  if (!all(is.finite(S))) {
    return(NULL)
  }
  candidates <- list(ipw_equilibrate(S), ipw_equilibrate_max(S))
  conditions <- vapply(
    candidates,
    function(x) tryCatch(rcond(x$matrix), error = function(e) 0),
    numeric(1)
  )
  if (!isTRUE(max(conditions) > ipw_arrow_rcond_floor)) {
    return(NULL)
  }
  equilibrated <- candidates[[which.max(conditions)]]
  scaled <- equilibrated$matrix
  row_scale <- equilibrated$row_scale
  col_scale <- equilibrated$col_scale
  qr_factor <- tryCatch(qr(scaled), error = function(e) NULL)
  if (is.null(qr_factor) || qr_factor$rank < nrow(scaled)) {
    return(NULL)
  }

  list(
    arrow = arrow,
    D_inv = D_inv,
    D_inv_C = D_inv_C,
    S = S,
    S_qr = qr_factor,
    row_scale = row_scale,
    col_scale = col_scale
  )
}

# `M` scaled as `t(t(M / r) / c)`, with `r` and `c` the row and column scales
# whose logarithms fit those of the entries of `M` in least squares, so that
# the scaled entries are as near 1 as diagonal scaling can bring them. The
# fit is the same for `M` and for any diagonal scaling of `M`, so the scaled
# matrix and its conditioning do not depend on the units of the data. Scaling
# rows to a largest entry of 1 and then columns does not have that property:
# for a covariate near `1e8`, the rows of the other equations take their
# largest entry from that covariate's column, and dividing by it leaves their
# other entries near `1e-8`. Entries that are zero but for rounding, below
# `1e-12` once scaled, would pull the fit toward themselves, so they are left
# out and the fit taken again. The scales are rounded to powers of 2, so that
# the scaling itself is exact.
ipw_equilibrate <- function(M) {
  m <- nrow(M)
  kept <- M != 0
  for (round in seq_len(4L)) {
    nonzero <- which(kept, arr.ind = TRUE)
    terms <- matrix(0, nrow(nonzero), m + ncol(M))
    terms[cbind(seq_len(nrow(nonzero)), nonzero[, 1])] <- 1
    terms[cbind(seq_len(nrow(nonzero)), m + nonzero[, 2])] <- 1
    fit <- qr.coef(qr(terms), log2(abs(M[nonzero])))
    fit[is.na(fit)] <- 0
    row_scale <- 2^round(fit[seq_len(m)])
    col_scale <- 2^round(fit[m + seq_len(ncol(M))])
    scaled <- t(t(M / row_scale) / col_scale)
    negligible <- kept & abs(scaled) < 1e-12
    if (!any(negligible)) {
      break
    }
    kept <- kept & !negligible
  }
  list(matrix = scaled, row_scale = row_scale, col_scale = col_scale)
}

# `M` with its rows scaled to a largest entry of 1 and then its columns, the
# scales rounded to powers of 2. Where some equations carry far smaller
# entries than others for reasons other than units, this can condition `M`
# better than `ipw_equilibrate()`, and `ipw_arrow_factor()` takes whichever of
# the two is better conditioned.
ipw_equilibrate_max <- function(M) {
  power_of_two <- function(x) {
    x[!is.finite(x) | x == 0] <- 1
    2^round(log2(x))
  }
  row_scale <- power_of_two(apply(abs(M), 1, max))
  scaled <- M / row_scale
  col_scale <- power_of_two(apply(abs(scaled), 2, max))
  list(
    matrix = t(t(scaled) / col_scale),
    row_scale = row_scale,
    col_scale = col_scale
  )
}

# The reciprocal condition number of the scaled Schur complement below which
# the arrow is not solved; see `ipw_arrow_factor()`.
ipw_arrow_rcond_floor <- 1e-6

# The solution of `J x = rhs` for the columns of `rhs`, from the factored
# arrow, or `NULL` where the solve fails; see `ipw_arrow_factor()`.
ipw_arrow_solve <- function(factored, rhs) {
  arrow <- factored$arrow
  rhs <- as.matrix(rhs)
  rest <- arrow$rest
  dummy <- arrow$dummy
  y2 <- ipw_arrow_blocks(
    factored$D_inv,
    rhs[dummy, , drop = FALSE],
    arrow$n_levels
  )
  scaled_rhs <- (rhs[rest, , drop = FALSE] - arrow$B %*% y2) /
    factored$row_scale
  x1 <- tryCatch(
    qr.coef(factored$S_qr, scaled_rhs) / factored$col_scale,
    error = function(e) NULL
  )
  if (is.null(x1) || !all(is.finite(x1))) {
    return(NULL)
  }
  out <- matrix(0, arrow$p, ncol(rhs))
  out[rest, ] <- x1
  out[dummy, ] <- y2 - factored$D_inv_C %*% x1
  out
}

# ---- the meat ----------------------------------------------------------------

# The meat of a fixed-effect system, the sum over clusters (or over units,
# without clusters) of the outer products of each cluster's sums of the
# equations, taken from the structure, as a function of the parameters. It
# returns `NULL` where the equations are not finite, and otherwise the sum
# `U`, the number of columns `n_obs` the sum runs over, and the number of
# units, which is what the CR1 correction reads (see `ipw_solve_structured()`).
#
# A unit's equations are zero in every indicator row but those of its own
# level, one per set of propensity equations, where they hold the shared
# factor. A cluster's sums are therefore the sums of the other rows over its
# units, `s_c`, and for each level the cluster reaches, the sums of the shared
# factor over the cluster's units at that level, `v_cl`, one per set. With the
# indicator rows last, the outer products sum to
#
#   U = [ sum_c s_c s_c'           sum_(c, l) s_c v_cl'                ]
#       [ sum_(c, l) v_cl s_c'     sum_c sum_(l, l' in c) v_cl v_cl''  ]
#
# where the last block pairs the levels a cluster reaches with each other, so
# it is diagonal when each cluster reaches one level, as a cluster fixed
# effect and no clustering both give. That costs work in proportion to the
# number of units times the square of the number of other parameters, against
# the number of units times the square of all of them that the full matrix's
# `tcrossprod()` costs.
ipw_fixed_effect_meat <- function(partial, cluster) {
  design <- partial$design
  n_blocks <- partial$n_blocks
  n <- design$n
  n_levels <- length(design$dummy_cols)
  level <- integer(n)
  for (l in seq_len(n_levels)) {
    level[design$dummy_units[[l]]] <- l
  }
  offsets <- (seq_len(n_blocks) - 1L) * design$width
  dummy <- as.vector(outer(design$dummy_cols, offsets, `+`))

  # The clusters coded as `deli::aggregate_efuncs()` codes them, in sorted
  # order, and the pairs of a cluster and a level that some unit falls in.
  if (is.null(cluster)) {
    code <- seq_len(n)
  } else {
    id <- as.vector(cluster$id)
    code <- match(id, sort(unique(id)))
  }
  n_codes <- max(code)
  has <- which(level > 0L)
  key <- (as.double(code[has]) - 1) * n_levels + level[has]
  keys <- sort(unique(key))
  pair <- match(key, keys)
  pair_cluster <- as.integer((keys - 1) %/% n_levels + 1)
  pair_level <- as.integer((keys - 1) %% n_levels + 1)
  # Every pair of pairs that share a cluster, the terms of the last block.
  by_cluster <- unname(split(seq_along(keys), pair_cluster))
  left <- unlist(
    lapply(by_cluster, function(ix) rep(ix, times = length(ix))),
    use.names = FALSE
  )
  right <- unlist(
    lapply(by_cluster, function(ix) rep(ix, each = length(ix))),
    use.names = FALSE
  )
  cell <- (as.double(pair_level[left]) - 1) * n_levels + pair_level[right]
  cell_keys <- sort(unique(cell))
  reached_levels <- sort(unique(pair_level))

  function(theta) {
    part <- partial$evaluate(theta)
    if (is.null(part)) {
      return(NULL)
    }
    rows <- part$rows
    scores <- as.matrix(part$scores)
    if (!all(is.finite(rows)) || !all(is.finite(scores))) {
      return(NULL)
    }
    p <- nrow(rows) + length(dummy)
    rest <- seq_len(p)[-dummy]
    sums <- if (is.null(cluster)) {
      rows
    } else {
      t(rowsum(t(rows), code, reorder = TRUE))
    }
    values <- rowsum(scores[has, , drop = FALSE], pair, reorder = TRUE)

    U <- matrix(0, p, p)
    U[rest, rest] <- tcrossprod(sums)
    for (b in seq_len(n_blocks)) {
      level_b <- dummy[(b - 1L) * n_levels + seq_len(n_levels)]
      cross <- rowsum(
        t(sums[, pair_cluster, drop = FALSE]) * values[, b],
        pair_level,
        reorder = TRUE
      )
      reached <- level_b[reached_levels]
      U[reached, rest] <- cross
      U[rest, reached] <- t(cross)
      for (c in seq_len(n_blocks)) {
        level_c <- dummy[(c - 1L) * n_levels + seq_len(n_levels)]
        terms <- rowsum(
          values[left, b] * values[right, c],
          cell,
          reorder = TRUE
        )
        at <- cell_keys - 1
        U[cbind(level_b[at %/% n_levels + 1], level_c[at %% n_levels + 1])] <-
          as.vector(terms)
      }
    }

    list(
      meat = U,
      n_obs = n_codes,
      n_units = n,
      correction = if (identical(cluster$correction, "CR1")) "CR1"
    )
  }
}
