# within_logit fits print, tidy, and glance

    Code
      print(fit)
    Output
      Within-cluster propensity score model (conditional logistic)
      z ~ x + x2, within g
      30 clusters, 26 with treated and untreated units (136 of 145 units)
      Coefficients: x 0.862, x2 -0.324

---

    Code
      glanced
    Output
      # A tibble: 1 x 3
         nobs n_clusters n_clusters_used
        <int>      <int>           <int>
      1   145         30              26

# within_logit() refuses a covariate constant within every cluster

    Code
      expr
    Condition <propensity_within_logit_constant_error>
      Error in `within_logit()`:
      ! `within_logit()` cannot estimate a coefficient for `size`.
      x `size` has the same value for every unit of a cluster, in every cluster of `g`.
      i Units are compared only with others of the same cluster, so anything that differs only between clusters is already held fixed. Remove it from the formula.

---

    Code
      expr
    Condition <propensity_within_logit_constant_error>
      Error in `within_logit()`:
      ! `within_logit()` cannot estimate a coefficient for `x3`.
      x `x3` is a combination of the other covariates within every cluster of `g`.
      i Units are compared only with others of the same cluster, so anything that differs only between clusters is already held fixed. Remove it from the formula.

# within_logit() refuses data with no cluster holding both exposures

    Code
      expr
    Condition <propensity_within_logit_no_variation_error>
      Error in `within_logit()`:
      ! No cluster of `g` has treated and untreated units, so the within-cluster model has nothing to compare.

# within_logit() refuses smooth terms

    Code
      expr
    Condition <propensity_within_logit_smooth_error>
      Error in `within_logit()`:
      ! `within_logit()` takes parametric terms only.
      x `formula` has the smooth term `s(x2)`.
      i Write it as parametric terms, such as a polynomial or a spline basis from `splines::ns()`.

# within_logit() refuses a cluster vector of the wrong length

    Code
      expr
    Condition <propensity_within_logit_cluster_length_error>
      Error in `within_logit()`:
      ! `cluster` must have one value per row of `data`.
      x `cluster` has length 144.
      i `data` has 145 rows.

# within_logit() refuses data with one cluster holding both exposures

    Code
      expr
    Condition <propensity_within_logit_too_few_clusters_error>
      Error in `within_logit()`:
      ! `within_logit()` needs at least two clusters with treated and untreated units.
      x Only 1 cluster of `g` has treated and untreated units.
      i The covariance of the coefficients is estimated from the variation between those clusters.

# ps_refit() refuses a within_logit fit

    Code
      expr
    Condition <propensity_method_error>
      Error in `ps_refit()`:
      ! `ps_refit()` does not refit a within-cluster propensity score model.
      x `model` is a `within_logit()` fit, whose scores compare each unit with the other units of its cluster.
      i Fit `within_logit()` again to the units you keep, for example with its `subset` argument.

