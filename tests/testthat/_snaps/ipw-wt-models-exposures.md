# a dose-response outcome model of a record with censoring models is read as conditional

    Code
      expr
    Condition <propensity_ipw_effects_error>
      Error in `ipw()`:
      ! `ipw()` reports only the conditional reading because the exposure enters `outcome_mod` through more than one term, such as a spline or polynomial.
      x `effects = "marginal"` is not available for this model.
      i With a nonlinear dose-response, no single coefficient is the effect of the exposure, so there is no marginal effect to report.
      i Use the marginaleffects package to marginalize over the dose: `avg_slopes()` for slopes, `avg_comparisons()` for contrasts, and `avg_predictions()` for causal dose-response functions. See <https://marginaleffects.com/chapters/interactions.html>.
      i Use `effects = "conditional"` or omit `effects`.

# a dose-response outcome model of a record with no censoring models is read as conditional

    Code
      expr
    Condition <propensity_ipw_effects_error>
      Error in `ipw()`:
      ! `ipw()` reports only the conditional reading because the exposure enters `outcome_mod` through more than one term, such as a spline or polynomial.
      x `effects = "marginal"` is not available for this model.
      i With a nonlinear dose-response, no single coefficient is the effect of the exposure, so there is no marginal effect to report.
      i Use the marginaleffects package to marginalize over the dose: `avg_slopes()` for slopes, `avg_comparisons()` for contrasts, and `avg_predictions()` for causal dose-response functions. See <https://marginaleffects.com/chapters/interactions.html>.
      i Use `effects = "conditional"` or omit `effects`.

# the standard errors other than M-estimation are refused on the known route

    Code
      expr
    Condition <propensity_method_error>
      Error in `ipw()`:
      ! `ipw()` does not support "linearization" standard errors for categorical exposures.
      i Use `se_method = "mestimation"` for a categorical exposure.

---

    Code
      expr
    Condition <propensity_method_error>
      Error in `ipw()`:
      ! `ipw()` does not support "robust" standard errors for categorical exposures.
      i Use `se_method = "mestimation"` for a categorical exposure.

---

    Code
      expr
    Condition <propensity_method_error>
      Error in `ipw()`:
      ! `ipw()` does not support "linearization" standard errors for continuous exposures.
      i Use `se_method = "mestimation"` for a continuous exposure.

---

    Code
      expr
    Condition <propensity_method_error>
      Error in `ipw()`:
      ! `ipw()` does not support "robust" standard errors for continuous exposures.
      i Use `se_method = "mestimation"` for a continuous exposure.

# .focal_level is refused for a record of a binary or continuous treatment

    Code
      expr
    Condition <propensity_focal_level_error>
      Error in `ipw()`:
      ! `.focal_level` applies only to a <wt_models> record of a categorical treatment.
      x The record holds a model of a continuous treatment.
      i A continuous treatment has no focal level. Leave `.focal_level` out.

---

    Code
      expr
    Condition <propensity_focal_level_error>
      Error in `ipw()`:
      ! `.focal_level` applies only to a <wt_models> record of a categorical treatment.
      x The record holds a model of a binary treatment.
      i The focal level of a binary treatment is read from the weights the outcome model was fit with. Build them with `.focal_level`, such as `wt_att(mods, .focal_level = 1)`, and leave it out here.

# a covariate the outcome model reads, missing for a unit, is refused for a continuous treatment

    Code
      expr
    Condition <propensity_ipw_censoring_rows_error>
      Error in `ipw()`:
      ! Every covariate `outcome_mod` reads must be known for every unit in the data of `wt_mod`.
      x "v" is missing for 1 unit.
      i The stacked system is built over every unit, censored units included, so the covariates the outcome model reads are needed for each of them.

# weights with a censoring factor are refused for a joint treatment

    Code
      expr
    Condition <propensity_ipw_censoring_exposure_error>
      Error in `ipw()`:
      ! `ipw()` does not yet support weights labeled "ate, uncensored" for a joint exposure.
      i Weights with a censoring factor are read for a binary, a categorical, or a continuous exposure.

