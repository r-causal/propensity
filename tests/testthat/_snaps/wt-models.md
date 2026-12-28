# wt_models() refuses a missing or non-data-frame .data

    Code
      expr
    Condition <propensity_wt_models_data_error>
      Error in `wt_models()`:
      ! `wt_models()` requires `.data`, the data frame the models were fit to.
      x `.data` is missing.
      i `.data` is what places each censoring model's risk set among the units.

---

    Code
      expr
    Condition <propensity_wt_models_data_error>
      Error in `wt_models()`:
      ! `wt_models()` requires `.data`, the data frame the models were fit to.
      x `.data` is <matrix>.
      i `.data` is what places each censoring model's risk set among the units.

# wt_models() refuses a treatment model of the wrong class

    Code
      expr
    Condition <propensity_wt_models_model_error>
      Error in `wt_models()`:
      ! `treatment` must be a treatment model `wt_models()` can read weights from.
      x `treatment` is <glm> fit with `poisson(link = "log")`.
      i Supported models: a binomial `glm()` or `lme4::glmer()` for a binary treatment, a `nnet::multinom()` for a categorical one, and an `lm()`, a gaussian `glm()`, a gaussian `mgcv::gam()`, or a `MASS::rlm()` for a continuous one.

---

    Code
      expr
    Condition <propensity_wt_models_model_error>
      Error in `wt_models()`:
      ! `treatment` must be a treatment model `wt_models()` can read weights from.
      x `treatment` is <data.frame>.
      i Supported models: a binomial `glm()` or `lme4::glmer()` for a binary treatment, a `nnet::multinom()` for a categorical one, and an `lm()`, a gaussian `glm()`, a gaussian `mgcv::gam()`, or a `MASS::rlm()` for a continuous one.

# wt_models() refuses a censoring model of the wrong class or family

    Code
      expr
    Condition <propensity_wt_models_model_error>
      Error in `wt_models()`:
      ! Each censoring model must be a binomial `glm()` or `lme4::glmer()` with a logit, probit, or cloglog link.
      x The censoring model for interval "1" is <lm>.

---

    Code
      expr
    Condition <propensity_wt_models_model_error>
      Error in `wt_models()`:
      ! Each censoring model must be a binomial `glm()` or `lme4::glmer()` with a logit, probit, or cloglog link.
      x The censoring model for interval "1" is <glm> fit with `poisson(link = "log")`.

---

    Code
      expr
    Condition <propensity_wt_models_model_error>
      Error in `wt_models()`:
      ! Each censoring model must be a binomial `glm()` or `lme4::glmer()` with a logit, probit, or cloglog link.
      x The censoring model for interval "second" is <glm> fit with `binomial(link = "cauchit")`.

# wt_models() refuses two intervals under one label

    Code
      expr
    Condition <propensity_wt_models_model_error>
      Error in `wt_models()`:
      ! Each censoring model must have a label of its own.
      x "a" labels more than one of them.

# wt_models() refuses a treatment model fit to other rows

    Code
      expr
    Condition <propensity_wt_models_rows_error>
      Error in `wt_models()`:
      ! `.data` must hold the rows `treatment` was fit to.
      x `treatment` was fit to 250 rows, and 300 rows of `.data` are complete over the columns it reads.
      i Supply the data frame the treatment model was fit to.

# wt_models() refuses a censoring model fit to every unit

    Code
      expr
    Condition <propensity_wt_models_rows_error>
      Error in `wt_models()`:
      ! Each censoring model must be fit to the units at risk in its interval.
      x The censoring model for interval "2" was fit to 300 rows, and 249 units are at risk at its start.
      i It was fit to every unit the treatment model was fit to, including those censored in an earlier interval.
      i Fit it to the units not censored before the interval. A model of c2 fit to `.data`, with c2 missing for those units, drops them.

# wt_models() refuses a censoring model fit to its risk set in another order

    Code
      expr
    Condition <propensity_wt_models_rows_error>
      Error in `wt_models()`:
      ! Each censoring model must be fit to the units at risk in its interval, in the order `.data` holds them.
      x For the censoring model for interval "2", 248 of 249 units at risk in `.data` do not match the row the model was fit to.
      i The model was fit to other units, or to the same units in another order. Fit it to the rows of `.data` at risk in the interval.

# wt_models() refuses indicators that are not monotone

    Code
      expr
    Condition <propensity_wt_models_risk_set_error>
      Error in `wt_models()`:
      ! Each censoring indicator must be missing for units censored in an earlier interval.
      x c2 has a value for 2 units censored before interval "2", at rows 15 and 22.
      i Censoring is read as permanent: a unit censored in one interval is not at risk in any later one. Set its later indicators to `NA`.

# wt_models() refuses an indicator missing for a unit at risk

    Code
      expr
    Condition <propensity_wt_models_risk_set_error>
      Error in `wt_models()`:
      ! Each censoring indicator must be known for every unit at risk in its interval.
      x c2 is missing for 1 unit at risk in interval "2", at row 1.
      i A unit is at risk in an interval when the treatment model was fit to it and it was not censored in an earlier interval.

# wt_models() refuses an indicator that is not a column or not 0/1

    Code
      expr
    Condition <propensity_wt_models_indicator_error>
      Error in `wt_models()`:
      ! Each censoring model's response must be a column of `.data`.
      x The response of the censoring model for interval "1" is `I(c1 == 1)`.
      i Store the censoring indicator of each interval as a column of `.data`, and fit the model to that column.

---

    Code
      expr
    Condition <propensity_wt_models_indicator_error>
      Error in `wt_models()`:
      ! Each censoring indicator must be coded 0 and 1, as a logical, or as a two-level factor.
      x c1_three, the response of the censoring model for interval "1", is <factor> in another coding.
      i Code a unit censored in the interval as 1 and a unit that remained uncensored as 0.

# wt_models() refuses models not fit with the sampling weights

    Code
      expr
    Condition <propensity_sampling_weights_model_error>
      Error in `wt_models()`:
      ! Every model in `wt_models()` must be fit with `.sampling_weights` as its case weights.
      x The treatment model was fit without case weights.
      i Refit it with `weights` set to the sampling weights.

---

    Code
      expr
    Condition <propensity_sampling_weights_model_error>
      Error in `wt_models()`:
      ! Every model in `wt_models()` must be fit with `.sampling_weights` as its case weights.
      x The censoring model for interval "3" was fit with case weights that are not proportional to `.sampling_weights` over its rows.
      i Refit it with `weights` set to the sampling weights.

# wt_models() refuses invalid sampling weights

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_models()`:
      ! `.sampling_weights` must not be negative.
      x 1 value is negative, at row 3.

---

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_models()`:
      ! `.sampling_weights` must not be missing.
      x 1 value is missing, at row 5.

---

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_models()`:
      ! `.sampling_weights` must be finite.
      x 1 value is infinite, at row 8.

---

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_models()`:
      ! `.sampling_weights` must hold one value per row of `.data`.
      x It has 3 values, and `.data` has 300 rows.

---

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_models()`:
      ! `.sampling_weights` must not all be zero.
      x Every row the treatment model was fit to has a sampling weight of zero, so the weights would describe no population.

---

    Code
      expr
    Condition <propensity_sampling_weights_error>
      Error in `wt_models()`:
      ! `.sampling_weights` must be a numeric vector or a numeric column of `.data`.
      x It is <character>.

# a continuous treatment is weighted by wt_ate() alone

    Code
      expr
    Condition <propensity_wt_models_estimand_error>
      Error in `wt_att()`:
      ! `wt_att()` does not support a continuous treatment.
      i `wt_ate()` is the weight function for a continuous treatment.

# the weight methods refuse .exposure and .sampling_weights

    Code
      expr
    Condition <propensity_wt_models_args_error>
      Error in `wt_ate()`:
      ! `wt_ate()` reads `.exposure` from the <wt_models> record, so it cannot be supplied here.
      i The treatment is the response of the treatment model.

---

    Code
      expr
    Condition <propensity_wt_models_args_error>
      Error in `wt_att()`:
      ! `wt_att()` reads `.sampling_weights` from the <wt_models> record, so it cannot be supplied here.
      i Supply sampling weights to `wt_models()`.

# wt_models() prints its models, risk sets, and counts

    Code
      print(mods)
    Output
      <wt_models>
      Treatment: binary, <glm> a ~ x + z
      Censoring: 3 intervals
        baseline: <glm> c1 ~ x + a; 299 at risk, 51 censored
        month 6: <glm> c2 ~ l2 + a; 248 at risk, 39 censored
        month 12: <glm> c3 ~ l3 + z; 209 at risk, 35 censored
      Units: 299 of 300 rows of `.data`; 174 uncensored through follow-up
      Sampling weights: yes

---

    Code
      print(wt_models(wm_ps(), .data = wm_data))
    Output
      <wt_models>
      Treatment: binary, <glm> a ~ x + z
      Censoring: none
      Units: 300
      Sampling weights: none

---

    Code
      print(wt_models(lm(dose ~ x, data = wm_data), wm_cens()[[1]], .data = wm_data))
    Output
      <wt_models>
      Treatment: continuous, <lm> dose ~ x
      Censoring: 1 interval
        1: <glm> c1 ~ x + a; 300 at risk, 51 censored
      Units: 300; 249 uncensored through follow-up
      Sampling weights: none

