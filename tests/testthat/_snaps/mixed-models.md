# a glmer of another family is refused before its exposure is read

    Code
      expr
    Condition <propensity_model_family_error>
      Error in `wt_ate()`:
      ! Weights from a mixed-effects propensity score model need a model of the probability of a binary exposure.
      x `.propensity` is <glmerMod> fit with `poisson()`, whose fitted values are conditional means rather than probabilities.
      i Fit the propensity score model with `lme4::glmer()` and `family = binomial()`, or pass fitted probabilities to `.propensity` directly.

---

    Code
      expr
    Condition <propensity_model_family_error>
      Error in `wt_ate()`:
      ! Weights from a mixed-effects propensity score model need a model of the probability of a binary exposure.
      x `.propensity` is <glmerMod> fit with `poisson()`, whose fitted values are conditional means rather than probabilities.
      i Fit the propensity score model with `lme4::glmer()` and `family = binomial()`, or pass fitted probabilities to `.propensity` directly.

# ipw() refuses a random-effects propensity score model

    Code
      expr
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` does not support a propensity score model fit with lme4.
      x `wt_mod` is <glmerMod>.
      i Fit the same model with `mgcv::gam()`, which `ipw()` supports: `mgcv::gam(z ~ x + s(cl, bs = "re"), family = binomial(), method = "ML")`.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# ps_refit() refuses a random-effects model

    Code
      expr
    Condition <propensity_method_error>
      Error in `ps_refit()`:
      ! `ps_refit()` does not refit a random-effects propensity score model.
      x `model` is <glmerMod>, a fit from lme4.
      i Refit with a `stats::glm()` propensity score model, which can carry a fixed effect for each cluster.

