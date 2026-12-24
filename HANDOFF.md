# Handoff: propensity 0.2.0 CRAN update

State as of 2026-12-24. Branch `cran-prep`, committed locally, not pushed.
HANDOFF.md is build-ignored.

## Status

Ready for submission once causalgenerics 0.2.0 is on CRAN.

- `R CMD check --as-cran` (macOS, R 4.6.2): 0 errors, 0 warnings, 0 notes.
- Tests in CRAN mode: 19 s CPU, 20 s elapsed, under heavy machine load. That
  is about 13 s of test time on a quiet machine. Every example runs in under
  0.5 s, and the whole check takes about 1.5 minutes.
- Full suite with `NOT_CRAN=true`: 16893 tests pass with no warnings.
- Reverse dependencies on CRAN, checked against propensity 0.2.0 and 0.1.0:
  - halfmoon 0.2.0: OK in both. With `NOT_CRAN=true`, two vdiffr snapshot
    tests in its `test-plot_calibration.R` fail identically against 0.1.0, so
    propensity is not the cause, and CRAN skips them.
  - tidysmd 0.2.1: OK in both.
- Sibling packages, run against propensity 0.2.0: balancing cran-prep
  (7e91c23) passes 5453 tests and positively cran-prep (aadee85) passes 4379.

## Before submission (you)

1. Get causalgenerics 0.2.0 accepted on CRAN. propensity requires
   `causalgenerics (>= 0.2.0)`; CRAN has 0.1.0, which lacks the generics
   propensity uses.
2. Push `cran-prep`, let CI run (it cannot resolve causalgenerics 0.2.0 until
   that release is on CRAN or r-universe), and merge.
3. Run win-builder and R-hub checks, and confirm that `urlchecker::url_check()`
   still passes.
4. Submit with `devtools::submit_cran()`; cran-comments.md already describes
   the update and the revdep results.
5. Then balancing can require `propensity (>= 0.2.0)` and drop its Remotes.

## Decisions made in your place

- The version is 0.2.0, given the breaking changes listed first in NEWS.
- The Imports bounds are `causalgenerics (>= 0.2.0)` and `deli (>= 0.1.0)`,
  both from CRAN, and the Remotes field is removed.
- roxygen2 8.1.2 is accepted in `Config/roxygen2/version`.
- The Title "A Toolkit for ..." is kept. CRAN accepted it in 0.1.0.
- NEWS was condensed from about 3000 lines to about 300, grouped by area,
  with breaking changes against 0.1.0 first. A `# propensity 0.1.0` entry
  was added.
- CRAN-mode tests were cut from about 121 s to about 13 s by `skip_on_cran()`
  on deep, redundant, and cross-package comparison tests. The tests still call
  every export and registered method on CRAN, and no assertion was changed.
- `tidy()` on `.by` and joint `ipw()` results now repeats `group` as a
  `component` column, so `mice::pool()` keeps subgroups apart. Before, it
  silently averaged them. Repeating the label was chosen over folding the
  group into `contrast` or detecting calls from mice.
- `<<-` uses were replaced with environments to satisfy jarl 0.7.1.
- The Codex documentation findings were each verified against the code and
  the literature; 25 were accepted, 4 partly, and 4 declined. The declined
  ones are D23 (handled by the NEWS rewrite), D32 (a large restructuring),
  and parts of D33 (taste).

## Open questions for you

- `propensity_ipw_by_stabilizer_warning` fires for default-stabilized weights
  with `.by` even when the outcome model is saturated in exposure and
  modifier, where stabilizing on the modifier changes neither the estimates
  nor the standard errors. The behavior is unchanged; should it still warn
  there?
- `wt_cens()` accepts continuous exposures. That is now documented, but the
  intended use is unclear.
- `propensity_density_variance_message` is not silenced by
  `options(propensity.quiet = TRUE)`.
- `ps_calibrate()` defaults to `smooth = TRUE`, which needs mgcv, a suggested
  package; it is guarded with `check_installed()`.
- The `ipw()` breaking changes against 0.1.0 include refusing outcome weights
  that differ from the rebuilt weights (for example `w / mean(w)`) and refusing
  unweighted outcome models. Both are listed in NEWS; confirm you want them.
- Some tests draw random numbers without a seed, and they are filed as an
  open tracker strand. Across five global seeds in CRAN mode they never warned
  or failed, so they are not a submission risk. Seeding them with
  `withr::local_seed()` is a small follow-up.
