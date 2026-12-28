# plain numeric weights are read with the estimand argument

    Code
      expr
    Condition <propensity_ipw_estimand_error>
      Error in `ipw()`:
      ! Can't determine the estimand from weights.
      i Please specify `estimand`.

---

    Code
      expr
    Condition <propensity_ipw_estimand_error>
      Error in `ipw()`:
      ! `estimand` must name a treatment estimand.
      x "uncensored" names censoring alone.
      i Supply the estimand the treatment weights were built for, such as `estimand = "ate"`.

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

---

    Code
      expr
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` cannot stack a <glmerMod> model from a <wt_models> record.
      x In the record, the treatment model is a mixed model.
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

# a censoring model with an offset is refused, naming the offset

    Code
      expr
    Condition <propensity_ipw_offset_error>
      Error in `ipw()`:
      ! `ipw()` cannot stack a censoring model fit with an offset.
      x In the record, the censoring model for interval "1" was fit with an offset.
      i The stacked estimating equations rebuild each censoring model's probabilities from its coefficients and covariates, without the offset.
      i Refit each such model without the offset, such as with the offset's variable as a covariate.

---

    Code
      expr
    Condition <propensity_ipw_offset_error>
      Error in `ipw()`:
      ! `ipw()` cannot stack a censoring model fit with an offset.
      x In the record, the censoring models for intervals "first" and "second" were fit with an offset.
      i The stacked estimating equations rebuild each censoring model's probabilities from its coefficients and covariates, without the offset.
      i Refit each such model without the offset, such as with the offset's variable as a covariate.

# an outcome model reading a column the record's data lacks is refused

    Code
      expr
    Condition <propensity_columns_exist_error>
      Error in `ipw()`:
      ! The data in the <wt_models> record must hold every column `outcome_mod` reads.
      x The record's data is missing the "q" column.
      i `ipw()` reads the data from the record. Fit `outcome_mod` to the data the record holds, or build the record with `wt_models()` from a data frame that holds every column `outcome_mod` reads.

---

    Code
      expr
    Condition <propensity_columns_exist_error>
      Error in `ipw()`:
      ! The data in the <wt_models> record must hold every column `outcome_mod` reads.
      x The record's data is missing the "yq" column.
      i `ipw()` reads the data from the record. Fit `outcome_mod` to the data the record holds, or build the record with `wt_models()` from a data frame that holds every column `outcome_mod` reads.

---

    Code
      expr
    Condition <propensity_columns_exist_error>
      Error in `ipw()`:
      ! The data in the <wt_models> record must hold every column `outcome_mod` reads.
      x The record's data is missing the "q" column.
      i `ipw()` reads the data from the record. Fit `outcome_mod` to the data the record holds, or build the record with `wt_models()` from a data frame that holds every column `outcome_mod` reads.

# a model fit with case weights that vary is refused without sampling weights

    Code
      expr
    Condition <propensity_sampling_weights_model_error>
      Error in `ipw()`:
      ! `ipw()` cannot stack a model fit with case weights that vary unless the <wt_models> record holds them as `.sampling_weights`.
      x In the record, the censoring model for interval "2" was fit with case weights that vary, and the record has no `.sampling_weights`.
      i Build the record with `wt_models()` with the case weights as `.sampling_weights`, and fit every model with them.

---

    Code
      expr
    Condition <propensity_sampling_weights_model_error>
      Error in `ipw()`:
      ! `ipw()` cannot stack a model fit with case weights that vary unless the <wt_models> record holds them as `.sampling_weights`.
      x In the record, the treatment model and the censoring model for interval "2" were fit with case weights that vary, and the record has no `.sampling_weights`.
      i Build the record with `wt_models()` with the case weights as `.sampling_weights`, and fit every model with them.

---

    Code
      expr
    Condition <propensity_sampling_weights_model_error>
      Error in `ipw()`:
      ! `ipw()` cannot stack a model fit with case weights that vary unless the <wt_models> record holds them as `.sampling_weights`.
      x In the record, the treatment model was fit with case weights that vary, and the record has no `.sampling_weights`.
      i Build the record with `wt_models()` with the case weights as `.sampling_weights`, and fit every model with them.

