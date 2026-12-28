# Summarize the results-*.rds files that cluster-coverage.R writes into
# Markdown tables, printed to stdout.
#
# Usage (from the package root):
#   Rscript data-raw/cluster-coverage/summarize.R [subset] [results_dir]
# where `subset` is "all" (default), "clean" (the fits, for every model, from
# data sets in which every cluster had both treated and untreated units), or
# "ok" (fits with no ipw() warning), and
# `results_dir` defaults to data-raw/cluster-coverage/results.

args <- commandArgs(trailingOnly = TRUE)
subset_rule <- if (length(args) >= 1) args[[1]] else "all"
results_dir <- if (length(args) >= 2) {
  args[[2]]
} else {
  file.path("data-raw", "cluster-coverage", "results")
}
files <- sort(Sys.glob(file.path(results_dir, "results-*.rds")))
truth <- 1
z <- stats::qnorm(0.975)

fmt <- function(x, d = 3) formatC(x, format = "f", digits = d)
cov_cell <- function(hit) {
  p <- mean(hit)
  se <- sqrt(p * (1 - p) / length(hit))
  sprintf("%s (%s)", fmt(p, 3), fmt(se, 3))
}
nonempty <- function(x) !is.na(x) & nzchar(x)

for (f in files) {
  r <- readRDS(f)
  cat(sprintf(
    "\n### G = %d, m = %d, b_u = %s (%d replicates, %.0f s, fe_pure = %s)\n\n",
    r$G[[1]],
    r$m[[1]],
    format(r$b_u[[1]]),
    length(unique(r$rep)),
    attr(r, "elapsed_secs"),
    attr(r, "fe_pure")
  ))
  if (subset_rule != "all") {
    cat(sprintf("Subset: %s\n\n", subset_rule))
  }
  cat(paste0(
    "| PS model | n ok | bias | emp SD | mean SE ind | mean SE CR1 |",
    " mean SE none | SE/SD ind | SE/SD CR1 | cov ind (z) | cov CR1 (t) |",
    " cov CR1 (z) | cov none (z) |\n"
  ))
  cat(paste0(
    "|---|---|---|---|---|---|---|---|---|---|---|---|---|\n"
  ))
  fail_lines <- character()
  for (model in c("naive", "fixed", "mundlak")) {
    s <- r[r$model == model, ]
    ok <- is.na(s$error)
    if (subset_rule == "clean") {
      ok <- ok & s$n_pure_clusters == 0
    }
    any_warn <- nonempty(s$warn_ind) |
      nonempty(s$warn_cr1) |
      nonempty(s$warn_none)
    if (subset_rule == "ok") {
      ok <- ok & !any_warn
    }
    k <- s[ok, ]
    stopifnot(isTRUE(all.equal(k$se_none, k$se_div, tolerance = 1e-8)))
    stopifnot(isTRUE(all.equal(k$est, k$est_cr1)))
    hit_ind <- abs(k$est - truth) <= z * k$se_ind
    hit_cr1_t <- k$cr1_lo <= truth & truth <= k$cr1_hi
    hit_cr1_z <- abs(k$est - truth) <= z * k$se_cr1
    hit_none <- k$none_lo <= truth & truth <= k$none_hi
    stopifnot(all(hit_none == (abs(k$est - truth) <= z * k$se_none)))
    sd_est <- stats::sd(k$est)
    cat(sprintf(
      "| %s | %d | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |\n",
      model,
      nrow(k),
      fmt(mean(k$est) - truth),
      fmt(sd_est),
      fmt(mean(k$se_ind)),
      fmt(mean(k$se_cr1)),
      fmt(mean(k$se_none)),
      fmt(mean(k$se_ind) / sd_est, 2),
      fmt(mean(k$se_cr1) / sd_est, 2),
      cov_cell(hit_ind),
      cov_cell(hit_cr1_t),
      cov_cell(hit_cr1_z),
      cov_cell(hit_none)
    ))

    errs <- s$error[!is.na(s$error)]
    errs <- sub("^skipped: .*", "skipped (pure clusters)", errs)
    errs <- substr(gsub("\n", " ", errs), 1, 90)
    err_tab <- table(errs)
    warn_ps <- sum(nonempty(s$ps_warning))
    warn_ipw <- sum(any_warn)
    warn_kinds <- table(unlist(lapply(
      strsplit(c(s$warn_ind, s$warn_cr1, s$warn_none), " | ", fixed = TRUE),
      unique
    )))
    fail_lines <- c(
      fail_lines,
      sprintf(
        paste0(
          "- %s: errors %d%s; glm warnings %d; ipw() warnings in %d fits;",
          " data sets with a pure cluster %d; glm not converged %d;",
          " median ipw() time %.2f s, max %.1f s"
        ),
        model,
        length(errs),
        if (length(err_tab)) {
          paste0(
            " (",
            paste(names(err_tab), err_tab, sep = ": ", collapse = "; "),
            ")"
          )
        } else {
          ""
        },
        warn_ps,
        warn_ipw,
        sum(s$n_pure_clusters > 0, na.rm = TRUE),
        sum(!s$ps_converged, na.rm = TRUE),
        stats::median(s$secs, na.rm = TRUE),
        max(s$secs, na.rm = TRUE)
      )
    )
    if (length(warn_kinds)) {
      fail_lines <- c(
        fail_lines,
        paste0(
          "  - ",
          substr(names(warn_kinds), 1, 110),
          " (",
          warn_kinds,
          " warnings over the three calls)"
        )
      )
    }
    glm_kinds <- table(unlist(strsplit(
      s$ps_warning[nonempty(s$ps_warning)],
      " | ",
      fixed = TRUE
    )))
    if (length(glm_kinds)) {
      fail_lines <- c(
        fail_lines,
        paste0("  - glm: ", names(glm_kinds), " (", glm_kinds, ")")
      )
    }
  }
  cat("\nFailures and warnings:\n\n")
  cat(fail_lines, sep = "\n")
  cat("\n")
}
