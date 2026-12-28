# Cross-tabulate the outcome of each fit (ok, warned, errored, or skipped)
# against whether its data set had a pure cluster, one in which every unit was
# treated or none was, for each results-*.rds file that cluster-coverage.R
# writes.
#
# Usage (from the package root):
#   Rscript data-raw/cluster-coverage/crosstab.R [results_dir]
# where `results_dir` defaults to data-raw/cluster-coverage/results.

args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args) >= 1) {
  args[[1]]
} else {
  file.path("data-raw", "cluster-coverage", "results")
}

ne <- function(x) !is.na(x) & nzchar(x)
call_names <- function(e) {
  parts <- strsplit(e, " | ", fixed = TRUE)[[1]]
  parts <- parts[grepl("^(ind|cr1|none): ", parts)]
  paste(sub(":.*", "", parts), collapse = "+")
}
for (f in sort(Sys.glob(file.path(results_dir, "results-*.rds")))) {
  r <- readRDS(f)
  cat("\n==", basename(f), "\n")
  for (mod in c("fixed", "mundlak", "naive")) {
    s <- r[r$model == mod, ]
    status <- ifelse(
      !is.na(s$error),
      ifelse(
        grepl("^skipped", s$error),
        "skipped",
        paste0("error[", vapply(s$error, call_names, ""), "]")
      ),
      ifelse(ne(s$warn_ind) | ne(s$warn_cr1) | ne(s$warn_none), "warned", "ok")
    )
    cat(mod, "\n")
    print(table(pure = s$n_pure_clusters > 0, status))
    if (mod == "fixed") {
      w <- is.na(s$error)
      cat(
        "warned calls among non-error fits: ind",
        sum(ne(s$warn_ind[w])),
        " cr1",
        sum(ne(s$warn_cr1[w])),
        " none",
        sum(ne(s$warn_none[w])),
        "\n"
      )
      e <- s$error[!is.na(s$error) & !grepl("^skipped", s$error)]
      if (length(e)) {
        print(unique(substr(gsub("\n", " ", e), 1, 500)))
      }
    }
  }
}
