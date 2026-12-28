# the linearization and the robust diagnostic are refused

    Code
      expr
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` does not support "linearization" standard errors for a <wt_models> record.
      x The linearization method has no influence functions for the censoring models, so its standard errors cannot account for estimating them.
      i Use `se_method = "mestimation"`.

---

    Code
      expr
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` does not support "robust" standard errors for a <wt_models> record.
      x The robust method has no influence functions for the censoring models, so its standard errors cannot account for estimating them.
      i Use `se_method = "mestimation"`.

# a mixed treatment or censoring model is refused

    Code
      expr
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` cannot stack a <glmerMod> model from a <wt_models> record.
      x In the record, the treatment model is a mixed model.
      i The stacked estimating equations have no score for the random effects, so the standard errors cannot account for them.
      i Refit the model with `glm()`, with the cluster as a fixed effect or with the cluster means of its covariates (a Mundlak model), or estimate the standard errors with a cluster bootstrap.

---

    Code
      expr
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` cannot stack a <glmerMod> model from a <wt_models> record.
      x In the record, the censoring model for interval "1" is a mixed model.
      i The stacked estimating equations have no score for the random effects, so the standard errors cannot account for them.
      i Refit the model with `glm()`, with the cluster as a fixed effect or with the cluster means of its covariates (a Mundlak model), or estimate the standard errors with a cluster bootstrap.

# a categorical or continuous treatment is refused for now

    Code
      expr
    Condition <propensity_ipw_censoring_exposure_error>
      Error in `ipw()`:
      ! `ipw()` does not yet support a <wt_models> record of a categorical treatment.
      i A record of a binary treatment is stacked with its censoring models.

---

    Code
      expr
    Condition <propensity_ipw_censoring_exposure_error>
      Error in `ipw()`:
      ! `ipw()` does not yet support a <wt_models> record of a continuous treatment.
      i A record of a binary treatment is stacked with its censoring models.

# a .data other than the record's is refused

    Code
      expr
    Condition <propensity_ipw_data_error>
      Error in `ipw()`:
      ! `ipw()` reads `.data` from the <wt_models> record, so a different `.data` cannot be supplied.
      x The `.data` supplied is not identical to the data the record holds.
      i Leave `.data` out, or record the data the models were fit to with `wt_models()`.

# weights from another record are refused

    Code
      expr
    Condition <propensity_ipw_weights_mismatch_error>
      Error in `ipw()`:
      ! The "ate" weights recomputed from `wt_mod` differ from the weights supplied to `outcome_mod` (compared at relative tolerance 1e-6).
      i The estimand or the focal level the weights were built for may differ from the ones `ipw()` resolved.
      i A non-default `.focal_level` or `.reference_level` in the weights is one cause: `ipw()` treats the second sorted level of a binary exposure as focal.
      i Weights trimmed, truncated, or normalized after `wt_mod` was fit differ from the ones rebuilt here, which come from that model alone.
      i `.data` values that differ from the data the models were fit to move the recomputed weights on their own and leave the supplied weights exactly right.
      i Refit `outcome_mod` with weights from this propensity score model and estimand if the weights are the cause.

# a censoring probability of 1 for an uncensored unit is refused

    Code
      expr
    Condition <propensity_ipw_censoring_separation_error>
      Error in `ipw()`:
      ! Each censoring model must give every unit that remained uncensored a probability of remaining uncensored above 0.
      x Rebuilding the censoring probabilities gives a probability of exactly 1 for 6 units that remained uncensored, whose weights are then undefined.
      x The saturated probabilities are in interval "1".
      i This is usually separation: some covariate pattern predicts censoring without error. Check the censoring model for a covariate that separates, and drop, combine, or penalize it.

