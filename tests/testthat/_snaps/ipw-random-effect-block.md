# a ward variance at the boundary is held and the hospital variance estimated

    Code
      invisible(re_ipw(dose, outcome_mod))
    Condition
      Warning in `ipw()`:
      The variance of `s(ward)` in `wt_mod` is estimated at or near zero.
      i The standard errors are computed as if it were known.
      i The predicted effects of that term are close to zero, so the weights are close to those of the same model without it.

# block fits to one cluster are refused

    Code
      ipw(dose, outcome_mod)
    Condition <propensity_ipw_re_groups_error>
      Error in `ipw()`:
      ! `ipw()` needs at least two groups of `g` in `wt_mod`.
      x Every unit `wt_mod` was fit to is in the same group of `g`.
      i The groups of the coarsest grouping factor of the random effects are the independent clusters of the standard errors, and with a single cluster there is no variation between clusters to estimate a variance from. Fit `wt_mod` without the random effects of `g`.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# without .cluster a nested block clusters on the coarsest factor

    Code
      invisible(re_ipw(ps_mod, outcome_mod))
    Message
      Clustering on `g`, the coarsest grouping factor of the random effects in `wt_mod`.
      i `ipw()` computed the standard errors with the 20 groups of `g` as independent clusters. Pass `.cluster` to cluster on a coarser grouping.

# a failed search for the predicted effects of a block is an error

    Code
      ipw(ps_mod, outcome_mod)
    Condition <propensity_ipw_re_mode_error>
      Error in `ipw()`:
      ! `ipw()` could not compute the predicted effects of `wt_mod`.
      x The search for the effects of group "1" of `g` did not converge in 1 iteration.
      i This should not happen for a model that has converged. Please report it with an example.

# ipw() warns about shrunk predicted effects of a block

    Code
      invisible(ipw(dose, outcome_mod))
    Condition
      Warning in `ipw()`:
      The random effects of `wt_mod` for the groups of `g` are shrunk toward their average, so confounding by `g` is only partly removed.
      i On average 79% of a group's departure from the average is kept, so 21% or more of such confounding remains, however many groups there are.
      i To remove it, fit the within-cluster model: `lm(dose ~ x + factor(g))` with `.cluster = g`.
      i This is expected unless groups are large. If `g` is not a confounder, the bias that remains is small. See `?propensity::ipw.glm()` for how to silence this warning.

