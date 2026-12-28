# Coverage simulation for `ipw(.cluster = )`

These scripts produced the coverage results reported in the Clustered data
section of `vignette("propensity")` and in the `.cluster` entry of NEWS. Those
results came from propensity at commit 2ff9f09 with deli 0.1.0.9000.

## Design

Each data set has G clusters of m = 20 units. For cluster j, u_j ~ N(0, 1) is
an unmeasured cluster effect. Each unit has

- a covariate x = 0.5 u_j + N(0, 1),
- a treatment A ~ Bernoulli(plogis(-0.2 + 0.5 x + b_u u_j)), and
- an outcome Y = A + 0.5 x + 1.5 u_j + N(0, 1).

The true average treatment effect is 1. Three propensity score models are fit
to every data set: `a ~ x` (naive), `a ~ x + factor(cl)` (fixed effects), and
`a ~ x + x_bar`, where `x_bar` is the cluster mean of x (cluster means). The
weights come from `wt_ate()`, the outcome model is `lm(y ~ a, weights = w)`,
and `ipw()` estimates the effect by M-estimation three times:

- without `.cluster`, with normal intervals;
- with `.cluster`, which applies the CR1 correction and uses t intervals on
  G - 1 degrees of freedom; and
- with `.cluster` but without the CR1 factor, with normal intervals. This call
  replaces the internal `ipw_cluster_correction()` for its duration, so it
  depends on that internal function and may need updating for later versions
  of propensity.

A cluster in which every unit is treated, or none is, leaves the fixed-effects
model with no finite estimate. The last argument of `cluster-coverage.R`
chooses what happens then: `run` fits `ipw()` anyway and records any error or
warning, and `skip` records the fit as a failure without calling `ipw()`.

Each replicate has its own L'Ecuyer-CMRG random number stream, drawn from a
seed that depends on G, m, and b_u, so the results do not depend on the number
of cores.

## Running the scripts

Install propensity and deli into the library that R uses. To reproduce the
reported numbers, install propensity from commit 2ff9f09 and deli
0.1.0.9000. Run every script from the package root.

`cluster-coverage.R` takes the number of clusters, the cluster size, the
number of replicates, the number of cores, b_u, and `run` or `skip`, and an
optional output folder. The settings behind the vignette and NEWS were:

```sh
Rscript data-raw/cluster-coverage/cluster-coverage.R 15 20 1000 4 0.5 run
Rscript data-raw/cluster-coverage/cluster-coverage.R 30 20 1000 4 0.5 run
Rscript data-raw/cluster-coverage/cluster-coverage.R 100 20 500 4 0.5 skip
```

The 100-cluster setting uses `skip` because fixed-effects fits on data sets
with a cluster in which every unit is treated, or none is, were very slow at
that size. That is why the vignette
reports the fixed-effects coverage there from 371 of 500 data sets. A fourth
setting, `30 20 1000 4 1 run`, was run as a check with stronger cluster-level
confounding of the treatment and is not reported in the vignette.

The workers are forked with `parallel::mclapply()`, so on Windows, set the
number of cores to 1.

After the runs finish, print the coverage tables and the failure counts, and
then the cross-tabulation of each fit's outcome against whether its data set
had a cluster in which every unit is treated, or none is:

```sh
Rscript data-raw/cluster-coverage/summarize.R all
Rscript data-raw/cluster-coverage/crosstab.R
```

`summarize.R` also takes `clean`, which keeps only the fits, for every model,
from data sets in which every cluster had both treated and untreated units, and
`ok`, which keeps only the fits for which `ipw()` raised no warning. Both
scripts take the results folder as their last argument.

## Results files

`cluster-coverage.R` writes one `results-G<G>-m<m>-b<b_u>.rds` file per
setting to `data-raw/cluster-coverage/results/` unless another folder is
given. That folder is ignored by git. The results files and run logs are not
committed, and `data-raw` is excluded from the package build, so none of this
is part of the package.
