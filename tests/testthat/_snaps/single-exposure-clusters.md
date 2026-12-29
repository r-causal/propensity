# ipw() refuses a fixed effect for a cluster with one exposure

    Code
      expr
    Condition <propensity_ipw_single_exposure_cluster_error>
      Error in `ipw()`:
      ! `wt_mod` must not have a cluster in which every unit has the same exposure.
      x Every unit has the same exposure in 2 clusters of `factor(cl)`: "3" and "8".
      i No unit in such a cluster has the missing exposure, so the model has no finite maximum likelihood estimate, even when the fit converges without a warning. The fitted probability of the missing exposure is nearly 0 in such a cluster.
      i Some of the cluster's units may keep weights of about 1 or more, and they can bias the estimate.
      i Fit the model to the other clusters and report the estimate as describing them, merge each such cluster with another in the model, or use a model without a fixed effect per cluster, such as one with the cluster means of the covariates (a Mundlak model).

# the refusal does not depend on `.cluster`

    Code
      expr
    Condition <propensity_ipw_single_exposure_cluster_error>
      Error in `ipw()`:
      ! `wt_mod` must not have a factor level at which every unit has the same exposure.
      x Every unit has the same exposure in 2 levels of `factor(cl)`: "3" and "8".
      i No unit at such a level has the missing exposure, so the model has no finite maximum likelihood estimate, even when the fit converges without a warning. The fitted probability of the missing exposure is nearly 0 at such a level.
      i Some of the level's units may keep weights of about 1 or more, and they can bias the estimate.
      i Fit the model to the units at the other levels and report the estimate as describing them, or merge each such level with another. For a fixed effect per cluster, a model with the cluster means of the covariates (a Mundlak model) is another choice.

# the refusal names the first five clusters and counts the rest

    Code
      expr
    Condition <propensity_ipw_single_exposure_cluster_error>
      Error in `ipw()`:
      ! `wt_mod` must not have a cluster in which every unit has the same exposure.
      x Every unit has the same exposure in 7 clusters of `factor(cl)`: "1", "2", "3", "4", "5", and 2 more.
      i No unit in such a cluster has the missing exposure, so the model has no finite maximum likelihood estimate, even when the fit converges without a warning. The fitted probability of the missing exposure is nearly 0 in such a cluster.
      i Some of the cluster's units may keep weights of about 1 or more, and they can bias the estimate.
      i Fit the model to the other clusters and report the estimate as describing them, merge each such cluster with another in the model, or use a model without a fixed effect per cluster, such as one with the cluster means of the covariates (a Mundlak model).

# a binary component of a joint model is refused by name

    Code
      expr
    Condition <propensity_ipw_single_exposure_cluster_error>
      Error in `ipw()`:
      ! `z` must not have a cluster in which every unit has the same exposure.
      x Every unit has the same exposure in 2 clusters of `factor(cl)`: "3" and "8".
      i No unit in such a cluster has the missing exposure, so the model has no finite maximum likelihood estimate, even when the fit converges without a warning. The fitted probability of the missing exposure is nearly 0 in such a cluster.
      i Some of the cluster's units may keep weights of about 1 or more, and they can bias the estimate.
      i Fit the model to the other clusters and report the estimate as describing them, merge each such cluster with another in the model, or use a model without a fixed effect per cluster, such as one with the cluster means of the covariates (a Mundlak model).

# a categorical model with an exposure level absent from a cluster is refused

    Code
      expr
    Condition <propensity_ipw_single_exposure_cluster_error>
      Error in `ipw()`:
      ! `wt_mod` must not have a cluster in which an exposure level does not occur.
      x At least one exposure level does not occur in 1 cluster of `factor(cl)`: "5".
      i No unit in such a cluster has any missing exposure level, so the model has no finite maximum likelihood estimate, even when the fit converges without a warning. The fitted probability of each missing exposure level is nearly 0 in such a cluster.
      i Some of the cluster's units may keep weights of about 1 or more, and they can bias the estimate.
      i Fit the model to the other clusters and report the estimate as describing them, merge each such cluster with another in the model, or use a model without a fixed effect per cluster, such as one with the cluster means of the covariates (a Mundlak model).

# every weight function warns about a fitted model with a pure cluster

    Code
      out <- wt_ate(ps_mod)
    Condition <propensity_wt_single_exposure_cluster_warning>
      Warning in `wt_ate()`:
      `.propensity` has a factor level at which every unit has the same exposure.
      x Every unit has the same exposure in 2 levels of `factor(cl)`: "3" and "8".
      i No unit at such a level has the missing exposure, so the model has no finite maximum likelihood estimate, even when the fit converges without a warning. The fitted probability of the missing exposure is nearly 0 at such a level.
      i Some of the level's units may keep weights of about 1 or more, and they can bias an estimate from these weights.
      i `ipw()` refuses such a model. Fit the model to the units at the other levels and report the estimate as describing them, or merge each such level with another. For a fixed effect per cluster, a model with the cluster means of the covariates (a Mundlak model) is another choice.

# the weight functions warn about a categorical model too

    Code
      out <- wt_ate(ps_mod)
    Condition <propensity_wt_single_exposure_cluster_warning>
      Warning in `wt_ate()`:
      `.propensity` has a factor level at which an exposure level does not occur.
      x At least one exposure level does not occur in 1 level of `factor(cl)`: "5".
      i No unit at such a level has any missing exposure level, so the model has no finite maximum likelihood estimate, even when the fit converges without a warning. The fitted probability of each missing exposure level is nearly 0 at such a level.
      i Some of the level's units may keep weights of about 1 or more, and they can bias an estimate from these weights.
      i `ipw()` refuses such a model. Fit the model to the units at the other levels and report the estimate as describing them, or merge each such level with another. For a fixed effect per cluster, a model with the cluster means of the covariates (a Mundlak model) is another choice.

# the warning and the refusal describe what the estimand does to those units

    Code
      out <- wt_ato(ps_mod)
    Condition <propensity_wt_single_exposure_cluster_warning>
      Warning in `wt_ato()`:
      `.propensity` has a factor level at which every unit has the same exposure.
      x Every unit has the same exposure in 2 levels of `factor(cl)`: "3" and "8".
      i No unit at such a level has the missing exposure, so the model has no finite maximum likelihood estimate, even when the fit converges without a warning. The fitted probability of the missing exposure is nearly 0 at such a level.
      i The level's units get weights near 0, so these weights describe only the levels at which both exposures occur.
      i `ipw()` refuses such a model. Fit the model to the units at the other levels and report the estimate as describing them, or merge each such level with another. For a fixed effect per cluster, a model with the cluster means of the covariates (a Mundlak model) is another choice.

---

    Code
      expr
    Condition <propensity_ipw_single_exposure_cluster_error>
      Error in `ipw()`:
      ! `wt_mod` must not have a cluster in which every unit has the same exposure.
      x Every unit has the same exposure in 2 clusters of `factor(cl)`: "3" and "8".
      i No unit in such a cluster has the missing exposure, so the model has no finite maximum likelihood estimate, even when the fit converges without a warning. The fitted probability of the missing exposure is nearly 0 in such a cluster.
      i Fit the model to the other clusters and report the estimate as describing them, merge each such cluster with another in the model, or use a model without a fixed effect per cluster, such as one with the cluster means of the covariates (a Mundlak model).

