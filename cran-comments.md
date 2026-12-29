## Submission

This is an update of propensity from 0.1.0 to 0.2.0.

propensity 0.2.0 requires causalgenerics (>= 0.2.0), which was submitted to
CRAN before this package. Please process causalgenerics 0.2.0 first:
propensity cannot be installed against causalgenerics 0.1.0, the version now on
CRAN.

## R CMD check results

0 errors | 0 warnings | 0 notes

* Local: macOS (aarch64-apple-darwin23), R 4.6.2, `R CMD check --as-cran`,
  with causalgenerics 0.2.0 installed.

The word "estimands" in the Description is spelled correctly.

## Reverse dependencies

We checked the 2 reverse dependencies on CRAN, comparing R CMD check results
for propensity 0.2.0 with those for propensity 0.1.0.

* halfmoon 0.2.0: OK. No new problems.
* tidysmd 0.2.1: OK. No new problems.
