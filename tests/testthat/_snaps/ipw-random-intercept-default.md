# a gaussian smoothing parameter near zero is held unshrunk

    Code
      invisible(re_ipw(ps_mod, outcome_mod))
    Condition
      Warning in `ipw()`:
      The intercepts of `wt_mod` for the groups of `g` are not shrunk: the smoothing parameter is estimated at or near zero.
      i The standard errors are computed as if it were known.
      i The weights are close to those of the same model with a fixed effect for each group.

# a gaussian default fit with a known scale is refused

    Code
      ipw(ps_mod, outcome_mod)
    Condition <propensity_ipw_re_method_error>
      Error in `ipw()`:
      ! `ipw()` does not support the criterion `wt_mod` was fit with for this model.
      x `wt_mod` was fit with `method = "GCV.Cp"` and a known scale, so mgcv chose its smoothing parameters by UBRE.
      i Refit `wt_mod` without `scale`, or with `method = "REML"`.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# a binomial smoothing parameter near zero is held unshrunk

    Code
      invisible(re_ipw(ps_mod, outcome_mod))
    Condition
      Warning in `ipw()`:
      The intercepts of `wt_mod` for the groups of `g` are not shrunk: the smoothing parameter is estimated at or near zero.
      i The standard errors are computed as if it were known.
      i The weights are close to those of the same model with a fixed effect for each group.

# a binomial smoothing parameter near zero with a cluster of one exposure is refused

    Code
      ipw(ps_mod, outcome_mod)
    Condition <propensity_ipw_single_exposure_cluster_error>
      Error in `ipw()`:
      ! `wt_mod` must not have a cluster in which every unit has the same exposure when its random intercept is read as a fixed effect for each cluster.
      x Every unit has the same exposure in 2 clusters of `g`: "3" and "8".
      i No smoothing parameter above zero was found at which UBRE is at its optimum, and the predicted intercepts are shrunk toward zero by about 0.00048% on average, so the model is read at the limit of no shrinkage, which has a fixed effect for each cluster.
      i No unit in such a cluster has the missing exposure, so the model has no finite maximum likelihood estimate, even when the fit converges without a warning. The fitted probability of the missing exposure is nearly 0 in such a cluster.
      i Refit `wt_mod` with `method = "REML"`, fit the model to the other clusters and report the estimate as describing them, merge each such cluster with another in the model, or use a model without a fixed effect per cluster, such as one with the cluster means of the covariates (a Mundlak model).

# a binomial default fit with an estimated scale is refused

    Code
      ipw(ps_mod, outcome_mod)
    Condition <propensity_ipw_re_method_error>
      Error in `ipw()`:
      ! `ipw()` does not support the criterion `wt_mod` was fit with for this model.
      x `wt_mod` was fit with `method = "GCV.Cp"` and an estimated scale, so mgcv chose its smoothing parameters by GCV.
      i Refit `wt_mod` without `scale`, or with `method = "REML"`.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

