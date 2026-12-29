# ---- standardized solve for a continuous exposure ---------------------------

# The stacked system for a continuous exposure, solved on standardized data and
# read back in the units the user supplied.
#
# The system holds two designs that set an intercept beside a column that can
# sit far from zero: the dose model's `(1, x, ...)` and the marginal structural
# model's `(1, a, ...)`. The derivatives of their score rows are `X'X`-shaped
# blocks, whose condition number is about the square of the column's mean over
# its spread, so a dose near 1e6 that varies by 1 puts it near 1e12. Balancing
# rows and columns, which is what `ipw_solve_scaled()` does, removes
# differences of scale between parameters, but an intercept and a column that
# is nearly a multiple of it stay nearly parallel whatever they are multiplied
# by. The solve in balanced coordinates then does not settle, the direct solve
# behind it differentiates equations whose linear predictors are differences of
# large numbers, and the standard errors it reports are wrong by orders of
# magnitude.
#
# Changing the parameters inside the solver cannot repair that, because every
# evaluation of the original equations still forms the linear predictor from
# the far column. The equations are instead rebuilt on standardized data: each
# design is replaced by an orthonormal basis of the same column space, the dose
# is centered and scaled where the models allow it, and a gaussian outcome is
# centered and scaled. The large numbers are then subtracted once, here, and
# what rounding that leaves is a fixed and tiny change to the data rather than
# noise at every evaluation.
#
# The standardized equations are the original ones under an exact affine map,
# `psi_s(phi) = R psi(c + T phi)`, with `R` and `T` constant, block diagonal,
# and invertible. Their roots correspond, `theta = c + T phi`, and the sandwich
# of one is the sandwich of the other moved by `T`: with `A_s = R A T` and
# `B_s = R B R'`, `A_s^-1 B_s A_s^-T = T^-1 A^-1 B A^-T T^-T`. That is the
# identity `ipw_solve_balanced()` relies on, with `T` and `R` written from the
# standardization rather than read from the derivatives.

# An orthonormal basis for the column space of a design, and the matrices that
# move coefficients between the two.
#
# With the pivoted decomposition `X P = Q R`, the standardized design is
# `Xs = sqrt(n) Q`, so `Xs'Xs = n I`, and `X = Xs Ginv` with
# `Ginv = R P' / sqrt(n)`. Any linear predictor is then unchanged under any
# link, `X alpha = Xs (Ginv alpha)`, and the inverse map is
# `G = sqrt(n) P R^-1`. This one step centers and scales every column, and
# handles factors, interactions, polynomials, splines, and designs with no
# intercept alike, because no column is treated differently from another.
#
# A penalized design can be rank deficient on its own, as an additive model
# with a random effect beside its intercept is, and the penalty is what then
# pins its coefficients down. With rank `r < p` and `X P = Q [R11 R12]` over the
# first `r` columns of `Q`, the map is
# `G = P [sqrt(n) R11^-1, -R11^-1 R12; 0, I]` and `Xs = X G = [sqrt(n) Q1, 0]`:
# the first `r` coordinates carry the column space, the last `p - r` move only
# along directions the design does not see, and the penalty `G' S G` settles
# them. An unpenalized design that is rank deficient has no such penalty and
# no unique fit, and the result is `NULL`.
#
# `Xs` is read from the decomposition rather than computed as `X G`, which would
# subtract the large numbers this exists to avoid, and `Ginv` is read from `R`
# directly. `G` is built from the inverse of a triangular matrix, computed by
# back substitution. Nothing here inverts a general matrix: where the design is
# close to collinear, which is the case this is for, a general inversion is the
# step that fails.
#
# `constant` holds the coefficients that reproduce the constant column,
# `X constant = 1`, and `e = Ginv constant` the same in the standardized basis;
# both are `NULL` when the design does not span the constant. A design that is
# not finite, or that has at least as many columns as rows, is not standardized,
# and the result is `NULL`.
ipw_standardize_design <- function(X, penalized = FALSE) {
  if (!is.matrix(X) || !all(is.finite(X))) {
    return(NULL)
  }
  n <- nrow(X)
  p <- ncol(X)
  if (p == 0L || n <= p) {
    return(NULL)
  }

  # Each pivot is read against the length of its own column: their ratio is the
  # sine of the angle between that column and the ones pivoted before it, which
  # is what separates a column that is rounding beside the others from one
  # measured in larger units. A ratio against the largest pivot would refuse a
  # covariate near 1e9 beside an intercept for its units alone. The columns
  # kept have to come first, which pivoting on the largest remaining column
  # gives whenever the columns left over are rounding.
  decomposition <- qr(X, LAPACK = TRUE)
  R <- qr.R(decomposition)
  if (!all(is.finite(R))) {
    return(NULL)
  }
  pivot <- decomposition$pivot
  lengths <- sqrt(colSums(X^2))[pivot]
  kept <- abs(diag(R)) > n * .Machine$double.eps * lengths
  rank <- sum(kept)
  if (rank == 0L || !all(kept[seq_len(rank)])) {
    return(NULL)
  }
  if (rank < p && !penalized) {
    return(NULL)
  }
  lead <- seq_len(rank)
  rest <- setdiff(seq_len(p), lead)

  root_n <- sqrt(n)
  R11 <- R[lead, lead, drop = FALSE]
  R12 <- R[lead, rest, drop = FALSE]
  Xs <- matrix(0, n, p)
  Xs[, lead] <- qr.Q(decomposition)[, lead, drop = FALSE] * root_n
  dimnames(Xs) <- dimnames(X)

  # Both maps are written in the pivoted order and then placed: `Ginv` maps
  # original coefficients to standardized ones, so its columns follow the
  # pivot, and `G` maps back, so its rows do.
  Ginv_pivoted <- matrix(0, p, p)
  Ginv_pivoted[lead, ] <- R[lead, , drop = FALSE] / root_n
  Ginv_pivoted[rest, rest] <- diag(p - rank)
  Ginv <- matrix(0, p, p)
  Ginv[, pivot] <- Ginv_pivoted

  G_pivoted <- matrix(0, p, p)
  G_pivoted[lead, lead] <- backsolve(R11, diag(rank)) * root_n
  G_pivoted[lead, rest] <- -backsolve(R11, R12)
  G_pivoted[rest, rest] <- diag(p - rank)
  G <- matrix(0, p, p)
  G[pivot, ] <- G_pivoted

  design <- list(
    X = Xs,
    G = G,
    Ginv = Ginv,
    R11 = R11,
    R12 = R12,
    lead = lead,
    rest = rest,
    pivot = pivot,
    root_n = root_n
  )

  # A column of one repeated value gives the constant exactly: one over that
  # value in its own place and zero elsewhere, which a penalty that leaves the
  # intercept alone multiplies to exactly zero. Without one, the constant is
  # projected onto the basis, and a design spans it only where the projection
  # reproduces it to within `max(n, 100)` times machine epsilon. The floor of
  # 100 keeps a small design, whose projection can miss by more than `n` times
  # epsilon even where the constant is an exact sum of its columns, from being
  # refused. A design that comes close without spanning it, such as a covariate
  # near 1e9 in a model with no intercept, misses by far more than that. Its
  # dose is not centered: centering it would move every residual by the mean of
  # the dose times what the projection misses.
  literal <- which(vapply(
    seq_len(p),
    function(j) X[[1L, j]] != 0 && all(X[, j] == X[[1L, j]]),
    logical(1)
  ))
  if (length(literal)) {
    constant <- numeric(p)
    constant[[literal[[1L]]]] <- 1 / X[[1L, literal[[1L]]]]
    design$constant <- constant
    design$e <- drop(Ginv %*% constant)
  } else {
    e <- drop(crossprod(Xs, rep(1, n))) / n
    if (max(abs(drop(Xs %*% e) - 1)) <= max(n, 100) * .Machine$double.eps) {
      design$e <- e
      design$constant <- ipw_design_apply_g(design, e)
    }
  }

  design
}

# `G v`, as one triangular solve. Reading coefficients back this way adds the
# centering and the scaled part before they are multiplied, so an intercept
# that is the difference of two large numbers is formed once rather than as
# the sum of two products that each carry the large numbers' rounding.
ipw_design_apply_g <- function(design, v) {
  lead <- design$lead
  rest <- design$rest
  right <- design$root_n * v[lead]
  if (length(rest)) {
    right <- right - drop(design$R12 %*% v[rest])
  }
  out <- numeric(length(v))
  out[design$pivot] <- c(backsolve(design$R11, right), v[rest])
  out
}

# Another set of rows of the same model in the standardized basis, `X2 G`, by a
# triangular solve against `R11` rather than a product with `G`.
ipw_design_rows <- function(design, X2) {
  pivoted <- X2[, design$pivot, drop = FALSE]
  lead <- pivoted[, design$lead, drop = FALSE]
  scaled <- t(backsolve(design$R11, t(lead), transpose = TRUE))
  out <- matrix(0, nrow(X2), ncol(X2))
  out[, design$lead] <- design$root_n * scaled
  if (length(design$rest)) {
    out[, design$rest] <- pivoted[, design$rest, drop = FALSE] -
      scaled %*% design$R12
  }
  dimnames(out) <- dimnames(X2)
  out
}

# Whether a penalty leaves the constant alone, so that centering the dose
# changes the coefficients without changing the penalized score. mgcv leaves
# the intercept unpenalized and centers every smooth, so for its fits
# `S constant` is exactly zero; it is checked on each fit rather than assumed,
# and anything beyond rounding leaves the dose uncentered.
ipw_penalty_spares_constant <- function(penalty, design) {
  if (is.null(penalty)) {
    return(TRUE)
  }
  constant <- design$constant
  size <- max(abs(penalty)) * max(abs(constant))
  max(abs(penalty %*% constant)) <= nrow(design$X) * .Machine$double.eps * size
}

# The factor the row that estimates a squared scale picks up when the dose is
# divided by `s`: the root-mean-square row is a difference of squares, the
# Laplace maximum likelihood row a difference of absolute values, and the t
# maximum likelihood row a ratio that the scale cancels out of.
ipw_scale_row_factor <- function(density, s) {
  if (!density_sigma_is_mle(density)) {
    return(1 / s^2)
  }
  switch(density$family, t = 1, laplace = 1 / s, 1 / s^2)
}

# The standardized copy of a continuous spec and the map back, or `NULL` where
# the system is solved as it is: any other exposure type, a dose or outcome
# that is not finite, and any design `ipw_standardize_design()` does not
# standardize.
#
# The fields of the result are `spec`, the standardized copy, which every
# builder reads as it reads the original; `shift` and `T`, which move its
# parameters back, `theta = shift + T phi`; `R`, which combines the original
# rows into the standardized ones; `T_inv` and `R_inv`, written from the same
# pieces rather than computed by inverting `T` and `R`; and `designs`, the
# coefficient blocks, which `ipw_standardized_read_back()` reads back one
# triangular solve at a time.
ipw_continuous_standardize <- function(spec, layout) {
  if (!identical(spec$exposure_type, "continuous")) {
    return(NULL)
  }

  a <- spec$exposure
  y <- spec$outcome$y
  if (!all(is.finite(a)) || !all(is.finite(y))) {
    return(NULL)
  }

  model <- spec$stab$model
  has_model <- identical(spec$numerator, "model") && !is.null(model)
  density <- spec$density
  if (is.null(density)) {
    density <- dens_normal()
  }

  ps <- ipw_standardize_design(
    spec$ps$X,
    penalized = !is.null(spec$ps$penalty)
  )
  num <- if (has_model) {
    ipw_standardize_design(model$X, penalized = !is.null(model$penalty))
  }
  out_design <- ipw_standardize_design(spec$outcome$X)
  if (is.null(ps) || is.null(out_design) || (has_model && is.null(num))) {
    return(NULL)
  }
  if (!is.null(spec$ps$fit_X) && !all(is.finite(spec$ps$fit_X))) {
    return(NULL)
  }

  # Under the identity link, dividing the dose by its spread divides every
  # coefficient by it. Subtracting its mean needs more: every design that
  # models the dose has to span the constant, so that the coefficients can
  # absorb the shift, and every penalty has to leave the constant alone.
  #
  # Under a log link the dose is left as it is. Subtracting its mean is not
  # possible, since `exp(X alpha) - m` is not of the form `exp(X beta)`.
  # Dividing it by its spread would be, `a / s = exp(X alpha - log s)` where the
  # design spans the constant, but the dose's size is then only a difference
  # of scale between the dose block and the others, which the balanced solve
  # already removes, so scaling the dose would gain nothing. The designs are
  # still standardized, which is what a covariate far from zero needs.
  identity_ps <- identical(spec$ps$link, "identity")
  identity_num <- !has_model || identical(model$link, "identity")
  can_scale <- identity_ps && identity_num
  can_center <- can_scale &&
    !is.null(ps$e) &&
    ipw_penalty_spares_constant(spec$ps$penalty, ps) &&
    (!has_model ||
      (!is.null(num$e) && ipw_penalty_spares_constant(model$penalty, num)))

  m <- if (can_center) mean(a) else 0
  s <- if (can_scale) stats::sd(a) else 1
  if (!is.finite(s) || s <= 0) {
    s <- 1
  }
  rho <- ipw_scale_row_factor(density, s)

  idx <- layout$idx
  blocks <- list()
  out <- spec

  # A coefficient block of a model of the dose: `phi = (Ginv alpha - m e) / s`,
  # so `alpha = G (m e + s phi)`, and the score rows, which are `X'` times
  # residuals in the dose's units, become `G' / s` times the original ones.
  dose_center <- function(design, coefs) {
    if (can_center) m * design$e else numeric(length(coefs))
  }
  dose_coefs <- function(design, coefs) {
    stats::setNames(
      (drop(design$Ginv %*% coefs) - dose_center(design, coefs)) / s,
      names(coefs)
    )
  }

  # The dose model, and the squared scale of its density, which is divided by
  # `s^2` while the row that estimates it picks up `rho`.
  n_alpha <- ncol(spec$ps$X)
  blocks <- c(
    blocks,
    list(ipw_design_map_block(
      idx$ps[seq_len(n_alpha)],
      ps,
      center = dose_center(ps, spec$ps$coefs),
      scale = s,
      row_factor = 1 / s
    ))
  )
  out$ps$X <- ps$X
  out$ps$coefs <- dose_coefs(ps, spec$ps$coefs)
  if (!is.null(spec$ps$penalty)) {
    out$ps$penalty <- t(ps$G) %*% spec$ps$penalty %*% ps$G
  }
  # deli's robust losses clip the raw residual at these constants, so they
  # carry the dose's units.
  if (!is.null(spec$ps$psi_k)) {
    out$ps$psi_k <- spec$ps$psi_k / s
  }
  if (!is.null(spec$ps$fit_exposure)) {
    out$ps$fit_exposure <- (spec$ps$fit_exposure - m) / s
  }
  if (!is.null(spec$ps$fit_residuals)) {
    out$ps$fit_residuals <- spec$ps$fit_residuals / s
  }
  if (!is.null(spec$ps$fit_X)) {
    out$ps$fit_X <- ipw_design_rows(ps, spec$ps$fit_X)
  }
  out$exposure <- (a - m) / s
  if (identical(spec$sigma$kind, "fixed")) {
    out$sigma$value <- spec$sigma$value / s
  } else {
    blocks <- c(
      blocks,
      list(ipw_scalar_map_block(
        idx$ps[[n_alpha + 1L]],
        shift = 0,
        scale = s^2,
        row_factor = rho
      ))
    )
  }

  # The numerator: a model of the dose, whose block has the dose model's shape,
  # or the marginal density of the dose, whose mean moves with it.
  if (length(idx$stab)) {
    if (has_model) {
      p_n <- ncol(model$X)
      blocks <- c(
        blocks,
        list(ipw_design_map_block(
          idx$stab[seq_len(p_n)],
          num,
          center = dose_center(num, model$coefs),
          scale = s,
          row_factor = 1 / s
        ))
      )
      out$stab$model$X <- num$X
      out$stab$model$coefs <- dose_coefs(num, model$coefs)
      if (!is.null(model$penalty)) {
        out$stab$model$penalty <- t(num$G) %*% model$penalty %*% num$G
      }
      if (!is.null(model$psi_k)) {
        out$stab$model$psi_k <- model$psi_k / s
      }
      if (!is.null(model$sigma2_fit)) {
        out$stab$model$sigma2_fit <- model$sigma2_fit / s^2
      }
      scale_position <- idx$stab[[p_n + 1L]]
    } else {
      blocks <- c(
        blocks,
        list(ipw_scalar_map_block(
          idx$stab[[1]],
          shift = m,
          scale = s,
          row_factor = 1 / s
        ))
      )
      scale_position <- idx$stab[[2]]
    }
    blocks <- c(
      blocks,
      list(ipw_scalar_map_block(
        scale_position,
        shift = 0,
        scale = s^2,
        row_factor = rho
      ))
    )
  }

  # The outcome model. A gaussian outcome is centered where its design spans
  # the constant and scaled always; a binomial outcome is left as it is, since
  # its values are already 0 and 1.
  #
  # The weights are a ratio of two densities of the dose, which the scale of
  # the dose cancels out of, except where the numerator holds no density: the
  # unstabilized weights and a fixed score are the reciprocal of one, so they
  # carry the dose's units and are divided by `s`. The outcome rows are linear
  # in the weights, so they pick up the same factor.
  gaussian <- identical(spec$outcome$family, "gaussian") &&
    identical(spec$outcome$link, "identity")
  m_y <- if (gaussian && !is.null(out_design$e)) mean(y) else 0
  s_y <- if (gaussian) stats::sd(y) else 1
  if (!is.finite(s_y) || s_y <= 0) {
    s_y <- 1
  }
  numerator <- spec$numerator
  if (is.null(numerator)) {
    numerator <- ipw_continuous_numerator(spec$stab$stabilized, spec$stab$score)
  }
  kappa <- if (numerator %in% c("none", "score")) 1 / s else 1

  center <- if (!is.null(out_design$e)) {
    m_y * out_design$e
  } else {
    numeric(ncol(out_design$X))
  }
  blocks <- c(
    blocks,
    list(ipw_design_map_block(
      idx$out,
      out_design,
      center = center,
      scale = s_y,
      row_factor = kappa / s_y
    ))
  )
  out$outcome$X <- out_design$X
  out$outcome$y <- (y - m_y) / s_y
  out$outcome$coefs <- stats::setNames(
    (drop(out_design$Ginv %*% spec$outcome$coefs) - center) / s_y,
    names(spec$outcome$coefs)
  )

  c(list(spec = out), ipw_assemble_map(blocks, length(layout$init)))
}

# One block of the map for a coefficient block: `beta = G (center + scale phi)`
# and the rows of its score multiplied by `row_factor G'`. Its inverses are
# written from `Ginv`, which the decomposition gives directly.
ipw_design_map_block <- function(positions, design, center, scale, row_factor) {
  list(
    positions = positions,
    design = design,
    center = center,
    scale = scale,
    shift = ipw_design_apply_g(design, center),
    T = scale * design$G,
    R = row_factor * t(design$G),
    T_inv = design$Ginv / scale,
    R_inv = t(design$Ginv) / row_factor
  )
}

# One block of the map for a single parameter: `theta = shift + scale phi`,
# with its row multiplied by `row_factor`.
ipw_scalar_map_block <- function(position, shift, scale, row_factor) {
  list(
    positions = position,
    shift = shift,
    T = scale,
    R = row_factor,
    T_inv = 1 / scale,
    R_inv = 1 / row_factor
  )
}

# The blocks of the map placed along the diagonals of `T`, `R`, and their
# inverses. A parameter no block names keeps the identity, and the coefficient
# blocks are kept as well, so that their values are read back by one
# triangular solve each rather than through `T`.
ipw_assemble_map <- function(blocks, p) {
  shift <- numeric(p)
  Tm <- diag(p)
  Rm <- diag(p)
  T_inv <- diag(p)
  R_inv <- diag(p)
  for (block in blocks) {
    i <- block$positions
    shift[i] <- block$shift
    Tm[i, i] <- block$T
    Rm[i, i] <- block$R
    T_inv[i, i] <- block$T_inv
    R_inv[i, i] <- block$R_inv
  }
  designs <- Filter(function(block) !is.null(block$design), blocks)

  list(
    shift = shift,
    T = Tm,
    R = Rm,
    T_inv = T_inv,
    R_inv = R_inv,
    designs = designs
  )
}

# The solve on the standardized copy, by the solver every other route uses, and
# the fit read back. A fit that built no variance, or whose variance no step
# resolves, is handed on as it is: `ipw_mestimation()` refuses both before
# anything is read from the fit, so nothing in it is reported.
ipw_solve_standardized <- function(
  standardized,
  build_psi,
  init,
  call = rlang::caller_env()
) {
  layout_s <- ipw_theta_layout(standardized$spec, call = call)
  build_psi_s <- function() {
    build_ipw_psi(standardized$spec, layout_s, call = call)
  }
  solved <- ipw_solve_scaled(build_psi_s, layout_s$init)
  if (solved$no_variance || isTRUE(solved$imprecise)) {
    return(solved)
  }

  solved$fit <- ipw_standardized_read_back(
    solved$fit,
    standardized,
    build_psi(),
    init
  )
  solved
}

# A fit of the standardized equations, handed on in the coordinates the
# original equations were written in, so that everything downstream reads it
# as it would a direct solve: `theta = shift + T phi`, the variance `T V T'`,
# the bread `R^-1 A T^-1`, and the meat `R^-1 B R^-T`.
ipw_standardized_read_back <- function(fit, standardized, psi, init) {
  phi <- unname(fit@theta)
  Tm <- standardized$T
  R_inv <- standardized$R_inv
  theta <- standardized$shift + drop(Tm %*% phi)
  for (block in standardized$designs) {
    theta[block$positions] <- ipw_design_apply_g(
      block$design,
      block$center + block$scale * phi[block$positions]
    )
  }
  names(theta) <- names(init)

  dims <- list(names(init), names(init))
  moved <- function(v, left, right) {
    if (is.null(v)) {
      return(v)
    }
    out <- left %*% v %*% right
    dimnames(out) <- dims
    out
  }
  asymptotic_variance <- moved(fit@asymptotic_variance, Tm, t(Tm))

  fit@stacked_equations <- psi
  fit@init <- init
  fit@theta <- theta
  fit@bread <- moved(fit@bread, R_inv, standardized$T_inv)
  fit@meat <- moved(fit@meat, R_inv, t(R_inv))
  fit@asymptotic_variance <- asymptotic_variance
  fit@variance <- if (!is.null(asymptotic_variance)) {
    asymptotic_variance / fit@n_obs
  }
  fit
}
