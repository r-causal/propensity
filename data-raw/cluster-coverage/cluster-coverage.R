# Coverage of `ipw(.cluster = )` under cluster-level confounding.
#
# Usage (from the package root, with propensity and deli installed in the
# library R uses):
#   Rscript data-raw/cluster-coverage/cluster-coverage.R <G> <m> <n_rep> \
#     <cores> <b_u> <fe_pure> [out_dir]
#
# Writes <out_dir>/results-G<G>-m<m>-b<b_u>.rds holding one row per replicate
# and propensity score model. `out_dir` defaults to
# data-raw/cluster-coverage/results, which is not committed.
#
# Data: clusters j = 1..G of m units, u_j ~ N(0, 1) unmeasured,
# x = 0.5 u_j + N(0, 1), A ~ Bernoulli(plogis(-0.2 + 0.5 x + b_u u_j)),
# Y = A + 0.5 x + 1.5 u_j + N(0, 1). True ATE = 1.
#
# A cluster whose units are all treated or all untreated ("pure") leaves the
# fixed-effects propensity model without a maximum likelihood estimate: its
# dummy diverges. `fe_pure = "skip"` records such a fixed-effects fit as a
# failure ("skipped: k pure clusters") without calling ipw(); `fe_pure = "run"`
# calls ipw() anyway and records what happens. Every ipw() call is capped at
# `time_limit` seconds of elapsed time; a timeout is recorded as an error.
#
# Standard errors for the ATE (difference), M-estimation:
#   se_ind  ipw() without .cluster, normal intervals
#   se_cr1  ipw(.cluster = cl), CR1, intervals from ipw() itself (t(G - 1))
#   se_none ipw(.cluster = cl) with the internal ipw_cluster_correction()
#           replaced by one returning "none" (assignInNamespace in the worker),
#           which drops the CR1 factor and refers to the normal
#   se_div  se_cr1 divided by sqrt(G / (G - 1) * (n - 1) / (n - p)) with
#           p = length(coef(result$fit)), a cross-check on se_none

suppressPackageStartupMessages({
  library(propensity)
  library(parallel)
})
options(propensity.quiet = TRUE)

args <- commandArgs(trailingOnly = TRUE)
G <- as.integer(args[[1]])
m <- as.integer(args[[2]])
n_rep <- as.integer(args[[3]])
cores <- as.integer(args[[4]])
b_u <- as.numeric(args[[5]])
fe_pure <- match.arg(args[[6]], c("run", "skip"))
out_dir <- if (length(args) >= 7) {
  args[[7]]
} else {
  file.path("data-raw", "cluster-coverage", "results")
}
time_limit <- 300
root_seed <- 20261228L

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
lib_info <- c(
  propensity = find.package("propensity"),
  deli = find.package("deli"),
  deli_version = as.character(packageVersion("deli"))
)

simulate_data <- function(G, m) {
  cl <- rep(seq_len(G), each = m)
  u <- stats::rnorm(G)[cl]
  x <- 0.5 * u + stats::rnorm(G * m)
  a <- stats::rbinom(G * m, 1, stats::plogis(-0.2 + 0.5 * x + b_u * u))
  y <- a + 0.5 * x + 1.5 * u + stats::rnorm(G * m)
  d <- data.frame(cl = cl, x = x, a = a, y = y)
  d$x_bar <- stats::ave(d$x, d$cl)
  d
}

ps_formulas <- list(
  naive = a ~ x,
  fixed = a ~ x + factor(cl),
  mundlak = a ~ x + x_bar
)

# Evaluate `expr`, collecting warning messages; returns list(value, warnings,
# error).
capture <- function(expr, limit = Inf) {
  # The handler records into an environment, which it can modify in place.
  seen <- new.env()
  seen$warns <- character()
  setTimeLimit(elapsed = limit, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf), add = TRUE)
  value <- tryCatch(
    withCallingHandlers(
      expr,
      warning = function(w) {
        first <- strsplit(conditionMessage(w), "\n", fixed = TRUE)[[1]][[1]]
        seen$warns <- c(seen$warns, paste0("[", class(w)[[1]], "] ", first))
        invokeRestart("muffleWarning")
      },
      message = function(msg) invokeRestart("muffleMessage")
    ),
    error = function(e) structure(conditionMessage(e), class = "sim_error")
  )
  if (inherits(value, "sim_error")) {
    return(list(value = NULL, warnings = seen$warns, error = unclass(value)))
  }
  list(value = value, warnings = seen$warns, error = NA_character_)
}

ns <- asNamespace("propensity")
original_correction <- get("ipw_cluster_correction", envir = ns)

ipw_uncorrected <- function(ps, om, cl) {
  utils::assignInNamespace(
    "ipw_cluster_correction",
    function() "none",
    ns = "propensity"
  )
  on.exit(
    utils::assignInNamespace(
      "ipw_cluster_correction",
      original_correction,
      ns = "propensity"
    ),
    add = TRUE
  )
  ipw(ps, om, .cluster = cl)
}

diff_row <- function(res) {
  est <- res$estimates
  est[est$effect == "diff", , drop = FALSE]
}

one_fit <- function(d, model) {
  ps_fit <- capture(stats::glm(
    ps_formulas[[model]],
    data = d,
    family = stats::binomial()
  ))
  base <- data.frame(model = model, ps_warning = NA_character_)
  base$ps_warning <- paste(unique(ps_fit$warnings), collapse = " | ")
  if (!is.na(ps_fit$error)) {
    base$error <- paste("glm:", ps_fit$error)
    return(base)
  }
  ps <- ps_fit$value
  wt <- capture(wt_ate(ps, .exposure = d$a))
  if (!is.na(wt$error)) {
    base$error <- paste("wt_ate:", wt$error)
    return(base)
  }
  d$w <- wt$value
  om <- stats::lm(y ~ a, data = d, weights = w)

  treated_share <- tapply(d$a, d$cl, mean)
  n_pure <- sum(treated_share %in% c(0, 1))
  base$n_pure_clusters <- n_pure
  base$max_abs_coef <- max(abs(stats::coef(ps)), na.rm = TRUE)
  base$n_na_coef <- sum(is.na(stats::coef(ps)))
  base$ps_converged <- ps$converged
  base$min_ps <- min(stats::fitted(ps))
  base$max_ps <- max(stats::fitted(ps))
  base$max_w <- max(as.numeric(d$w))
  base$wt_warning <- paste(unique(wt$warnings), collapse = " | ")
  if (model == "fixed" && n_pure > 0 && fe_pure == "skip") {
    base$error <- sprintf("skipped: %d pure clusters", n_pure)
    return(base)
  }

  t0 <- proc.time()[["elapsed"]]
  r_ind <- capture(ipw(ps, om), time_limit)
  r_cr1 <- capture(ipw(ps, om, .cluster = d$cl), time_limit)
  r_none <- capture(ipw_uncorrected(ps, om, d$cl), time_limit)
  base$secs <- proc.time()[["elapsed"]] - t0

  errs <- c(ind = r_ind$error, cr1 = r_cr1$error, none = r_none$error)
  errs <- errs[!is.na(errs)]
  base$error <- if (length(errs)) {
    paste(names(errs), errs, sep = ": ", collapse = " | ")
  } else {
    NA_character_
  }
  collapse_warns <- function(x) paste(unique(x), collapse = " | ")
  base$warn_ind <- collapse_warns(r_ind$warnings)
  base$warn_cr1 <- collapse_warns(r_cr1$warnings)
  base$warn_none <- collapse_warns(r_none$warnings)
  if (length(errs)) {
    return(base)
  }

  ind <- diff_row(r_ind$value)
  cr1 <- diff_row(r_cr1$value)
  none <- diff_row(r_none$value)
  n <- nrow(d)
  p <- length(stats::coef(r_cr1$value$fit))
  factor <- G / (G - 1) * (n - 1) / (n - p)

  base$p <- p
  base$est <- ind$estimate
  base$est_cr1 <- cr1$estimate
  base$est_none <- none$estimate
  base$se_ind <- ind$std.err
  base$se_cr1 <- cr1$std.err
  base$se_none <- none$std.err
  base$se_div <- cr1$std.err / sqrt(factor)
  base$cr1_lo <- cr1$ci.lower
  base$cr1_hi <- cr1$ci.upper
  base$ind_lo <- ind$ci.lower
  base$ind_hi <- ind$ci.upper
  base$none_lo <- none$ci.lower
  base$none_hi <- none$ci.upper
  base$df_cr1 <- stats::df.residual(r_cr1$value)
  base
}

one_rep <- function(i, seeds) {
  assign(".Random.seed", seeds[[i]], envir = globalenv())
  d <- simulate_data(G, m)
  rows <- lapply(names(ps_formulas), function(model) one_fit(d, model))
  out <- do.call(rbind_fill, rows)
  out$rep <- i
  out$prop_treated <- mean(d$a)
  out
}

rbind_fill <- function(...) {
  dfs <- list(...)
  cols <- unique(unlist(lapply(dfs, names)))
  dfs <- lapply(dfs, function(df) {
    missing <- setdiff(cols, names(df))
    for (col in missing) {
      df[[col]] <- NA
    }
    df[cols]
  })
  do.call(rbind, dfs)
}

RNGkind("L'Ecuyer-CMRG")
seed <- root_seed + 1000L * G + m + round(100 * b_u)
set.seed(seed)
seeds <- vector("list", n_rep)
seeds[[1]] <- .Random.seed
for (i in seq_len(n_rep)[-1]) {
  seeds[[i]] <- nextRNGStream(seeds[[i - 1]])
}

started <- Sys.time()
res <- mclapply(
  seq_len(n_rep),
  one_rep,
  seeds = seeds,
  mc.cores = cores,
  mc.preschedule = TRUE
)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) {
  stop("worker failures: ", paste(unlist(res[bad]), collapse = "; "))
}
res <- do.call(rbind_fill, res)
res$G <- G
res$m <- m
res$b_u <- b_u
elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
attr(res, "lib_info") <- lib_info
attr(res, "elapsed_secs") <- elapsed
attr(res, "seed") <- seed
attr(res, "fe_pure") <- fe_pure
saveRDS(
  res,
  file.path(out_dir, sprintf("results-G%d-m%d-b%s.rds", G, m, format(b_u)))
)
cat(sprintf(
  "G = %d, m = %d, b_u = %s, reps = %d, %.1f s; propensity %s; deli %s (%s)\n",
  G,
  m,
  format(b_u),
  n_rep,
  elapsed,
  lib_info[["propensity"]],
  lib_info[["deli"]],
  lib_info[["deli_version"]]
))
