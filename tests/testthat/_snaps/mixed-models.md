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
      ! `ipw()` has no standard error for a random-effects propensity score model.
      x `wt_mod` is <glmerMod>, whose predicted random effects are not the root of an estimating equation the stacked system can write.
      i Fit the propensity score model with `stats::glm()`, with a fixed effect for each cluster or with the cluster means of the covariates (a Mundlak model), and pass the clusters to `.cluster`.
      i Or keep this model and bootstrap the whole fit by cluster: resample the clusters, refit the propensity score model, rebuild the weights, and refit the outcome model on each resample.

