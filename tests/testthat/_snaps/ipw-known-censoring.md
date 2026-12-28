# a continuous treatment is refused on this route

    Code
      expr
    Condition <propensity_ipw_censoring_exposure_error>
      Error in `ipw()`:
      ! `ipw()` does not yet support weights labeled "ate, uncensored" for a continuous exposure.
      i Weights with a censoring factor are read for a binary or a categorical exposure.

# the warning is given once per call

    Code
      out <- ipw(ps, om, .data = d)
    Condition <propensity_ipw_censoring_known_warning>
      Warning in `ipw()`:
      The standard errors treat the censoring weights as known.
      i They account for estimating the treatment model, and not the censoring model behind `wt_cens()`.
      i `wt_models()` records the censoring models, and `ipw()` stacks them so that the standard errors account for them as well.

# an estimand argument names the treatment estimand or the label

    Code
      expr
    Condition <propensity_ipw_estimand_error>
      Error in `ipw()`:
      ! Estimand in weights different from `estimand`: "ate, uncensored" vs. "att"
      i Weights labeled "ate, uncensored" target the "ate" estimand among the units that remained uncensored, reweighted to the population of every unit. Supply `estimand = "ate"`, or leave `estimand` out.

# an uncensored unit with a missing outcome is refused

    Code
      expr
    Condition <propensity_ipw_censoring_rows_error>
      Error in `ipw()`:
      ! The outcome must be known for every uncensored unit.
      x The outcome is missing for 2 units the censoring record lists as uncensored, at rows 1 and 2 of the rows `wt_mod` was fit to.
      i Only censoring explains a missing outcome here. A unit that remained uncensored needs its outcome, or a censoring indicator that says it was censored.

# a covariate of the outcome model missing for a unit is refused

    Code
      expr
    Condition <propensity_ipw_censoring_rows_error>
      Error in `ipw()`:
      ! Every covariate `outcome_mod` reads must be known for every unit `wt_mod` was fit to.
      x "z" is missing for 1 unit.
      i The counterfactual means are averaged over every unit, censored units included, so the outcome model's predictions are needed for each of them.

# a record shortened by [ is refused

    Code
      expr
    Condition <propensity_ipw_censoring_record_error>
      Error in `ipw()`:
      ! `outcome_mod` must be fit to the units named in the censoring record of its weights.
      x The censoring record holds 499 units, and `wt_mod` was fit to 500 rows of `.data`. A record shortened by `[` describes other units.
      i Fit `outcome_mod` to the data `wt_mod` was fit to, with the outcome missing for the censored units, so that the fit drops them, or with the censored units kept at weight 0.
      i Supply the data frame the models were fit to as `.data`.
      i Build the weights from the whole data, so that the record covers every unit the treatment model was fit to.

# an outcome model fit with subset = is refused

    Code
      expr
    Condition <propensity_ipw_censoring_record_error>
      Error in `ipw()`:
      ! `outcome_mod` must be fit to the units named in the censoring record of its weights.
      x `outcome_mod` was fit with `subset`, so its rows cannot be placed against the censoring record.
      i Fit `outcome_mod` to the data `wt_mod` was fit to, with the outcome missing for the censored units, so that the fit drops them, or with the censored units kept at weight 0.
      i Supply the data frame the models were fit to as `.data`.
      i Build the weights from the whole data, so that the record covers every unit the treatment model was fit to.

# weights labeled uncensored with no record are refused

    Code
      expr
    Condition <propensity_ipw_censoring_record_error>
      Error in `ipw()`:
      ! Weights labeled "ate, uncensored" must carry the censoring record `wt_cens()` writes.
      x The weights supplied to `outcome_mod` carry no censoring record, so the censoring factor cannot be told apart from the treatment weights.
      i Build the weights as treatment weights times `wt_cens()` weights for a binary censoring indicator, such as `wt_ate(ps_mod) * wt_cens(cens_mod)`, and fit the outcome model with the product.
      i A record is dropped when the weights are reordered or combined, as by `dplyr::arrange()` or `c()`; build the weights after such steps.
      i `wt_models()` records the censoring models themselves, and `ipw()` stacks them.

# a censored unit kept with a weight other than 0 is refused

    Code
      expr
    Condition <propensity_ipw_censoring_record_error>
      Error in `ipw()`:
      ! `outcome_mod` must be fit to the units named in the censoring record of its weights.
      x `outcome_mod` kept 150 censored units with a weight other than 0.
      i Fit `outcome_mod` to the data `wt_mod` was fit to, with the outcome missing for the censored units, so that the fit drops them, or with the censored units kept at weight 0.
      i Supply the data frame the models were fit to as `.data`.
      i Build the weights from the whole data, so that the record covers every unit the treatment model was fit to.

# .data is required when the outcome model dropped the censored units

    Code
      expr
    Condition <propensity_ipw_data_error>
      Error in `ipw()`:
      ! `ipw()` requires `.data` for weights labeled "ate, uncensored" when `outcome_mod` dropped the censored units.
      x `wt_mod` was fit to 500 units and `outcome_mod` to 350.
      i The treatment model's equations and the marginal means are read over every unit, censored units included, so their rows are rebuilt from `.data`. Supply the data frame the models were fit to.
      i `wt_models()` records the data with the models, and stacks the censoring models as well.

# the linearization is refused for censoring weights

    Code
      expr
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` does not support "linearization" standard errors for weights labeled "ate, uncensored".
      i The linearization has no influence functions for a censoring factor. Use `se_method = "mestimation"`.

# an outcome model that dropped an uncensored unit is refused

    Code
      expr
    Condition <propensity_ipw_censoring_record_error>
      Error in `ipw()`:
      ! `outcome_mod` must be fit to the units named in the censoring record of its weights.
      x `outcome_mod` dropped 1 unit the record lists as uncensored, at row 4 of the rows `wt_mod` was fit to.
      i Fit `outcome_mod` to the data `wt_mod` was fit to, with the outcome missing for the censored units, so that the fit drops them, or with the censored units kept at weight 0.
      i Supply the data frame the models were fit to as `.data`.
      i Build the weights from the whole data, so that the record covers every unit the treatment model was fit to.

# an outcome model that kept some censored units and dropped others is refused

    Code
      expr
    Condition <propensity_ipw_censoring_record_error>
      Error in `ipw()`:
      ! `outcome_mod` must be fit to the units named in the censoring record of its weights.
      x `outcome_mod` dropped some censored units and kept 5 others.
      i Fit `outcome_mod` to the data `wt_mod` was fit to, with the outcome missing for the censored units, so that the fit drops them, or with the censored units kept at weight 0.
      i Supply the data frame the models were fit to as `.data`.
      i Build the weights from the whole data, so that the record covers every unit the treatment model was fit to.

# the rows of censored units in .data are checked against the treatment model

    Code
      expr
    Condition <propensity_ipw_data_mismatch_error>
      Error in `ipw()`:
      ! `.data` must hold the rows `wt_mod` was fit to, in the order it was fit to them.
      x For 150 of the 500 units `wt_mod` was fit to, the exposure or the treatment model's predictions rebuilt from `.data` differ from the fit.
      i The treatment model's equations and the counterfactual means are taken over every unit, censored units included, though the outcome model is fit to the uncensored units alone.
      i Supply the data frame the models were fit to.

# a trimmed censoring score is refused by name

    Code
      expr
    Condition <propensity_ipw_censoring_record_error>
      Error in `ipw()`:
      ! The censoring factor must be known for every uncensored unit.
      x The censoring weights were built from a trimmed censoring score, which left 66 uncensored units without a weight.
      i Units a trim sets aside are dropped from the population the weights describe, which a censoring factor treated as known cannot account for. Build the censoring weights from the untrimmed score, or truncate it with `ps_trunc()` instead.

