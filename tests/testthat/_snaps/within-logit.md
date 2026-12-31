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

