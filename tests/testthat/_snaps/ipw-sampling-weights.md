# a categorical stratum whose units at a level all have sampling weight zero is refused

    Code
      expr
    Condition <propensity_ipw_by_levels_error>
      Error in `ipw()`:
      ! `.by` must name a modifier whose subgroups each hold every exposure level.
      x "g = high" holds no unit of positive sampling weight with "zm" set to "b".
      i An effect within a subgroup contrasts the exposure levels inside it, so a subgroup missing one of them has no contrast to report there.
      i Use a coarser modifier, one whose subgroups each hold every exposure level. Refitting either model does not help: the data hold no comparison there.

# a stratum whose units all have sampling weight zero is refused

    Code
      expr
    Condition <propensity_ipw_by_levels_error>
      Error in `ipw()`:
      ! `.by` must name a modifier whose subgroups each hold every exposure level.
      x "g = high" holds no unit of positive sampling weight with "z" set to "1".
      i An effect within a subgroup contrasts the exposure levels inside it, so a subgroup missing one of them has no contrast to report there.
      i Use a coarser modifier, one whose subgroups each hold every exposure level. Refitting either model does not help: the data hold no comparison there.

# a .data whose rows the sampling weights do not cover is refused

    Code
      expr
    Condition <propensity_ipw_rows_mismatch_error>
      Error in `ipw()`:
      ! `outcome_mod` must be fit to every row `wt_mod` was fit to for "mestimation" standard errors.
      x `wt_mod` was fit to 500 observations and `outcome_mod` to 495.
      i A missing outcome is the usual cause: the outcome model drops the row, and the propensity score model, which does not read the outcome, keeps it. Solving the propensity score equations again over the rows with an outcome would estimate another model than the one the weights came from.
      i Refit `wt_mod` on the rows `outcome_mod` uses.

# an na.omit fit whose case weights cannot follow `.data` is refused

    Code
      expr
    Condition <propensity_ipw_rows_mismatch_error>
      Error in `ipw()`:
      ! `outcome_mod` must be fit to every row `wt_mod` was fit to for "mestimation" standard errors.
      x `wt_mod` was fit to 498 observations and `outcome_mod` to 495.
      i A missing outcome is the usual cause: the outcome model drops the row, and the propensity score model, which does not read the outcome, keeps it. Solving the propensity score equations again over the rows with an outcome would estimate another model than the one the weights came from.
      i Refit `wt_mod` on the rows `outcome_mod` uses.

# outcome weights built without the sampling weights are diagnosed

    Code
      expr
    Condition <propensity_ipw_weights_mismatch_error>
      Error in `ipw()`:
      ! The "ate" weights recomputed from `wt_mod` differ from the weights supplied to `outcome_mod` (compared at relative tolerance 1e-6).
      i The estimand or the focal level the weights were built for may differ from the ones `ipw()` resolved.
      i `wt_mod` was fit with case weights, which `ipw()` reads as sampling weights, but the weights supplied to `outcome_mod` are the balancing weights without them. Pass the same sampling weights to the weight function through `.sampling_weights`, which multiplies them in. To describe the unweighted sample instead, keep these weights and use `se_method = "linearization"`, which carries the case weights into its correction for the estimated propensity scores.
      i A non-default `.focal_level` or `.reference_level` in the weights is one cause: `ipw()` treats the second sorted level of a binary exposure as focal.
      i Weights trimmed, truncated, or normalized after `wt_mod` was fit differ from the ones rebuilt here, which come from that model alone.
      i `.data` values that differ from the data the models were fit to move the recomputed weights on their own and leave the supplied weights exactly right.
      i Refit `outcome_mod` with weights from this propensity score model and estimand if the weights are the cause.

# stabilized outcome weights built without the sampling weights are diagnosed

    Code
      expr
    Condition <propensity_ipw_weights_mismatch_error>
      Error in `ipw()`:
      ! The "ate" weights recomputed from `wt_mod` differ from the weights supplied to `outcome_mod` (compared at relative tolerance 1e-6).
      i The estimand or the focal level the weights were built for may differ from the ones `ipw()` resolved.
      i `wt_mod` was fit with case weights, which `ipw()` reads as sampling weights, but the weights supplied to `outcome_mod` are the balancing weights without them. Pass the same sampling weights to the weight function through `.sampling_weights`, which multiplies them in. To describe the unweighted sample instead, keep these weights and use `se_method = "linearization"`, which carries the case weights into its correction for the estimated propensity scores.
      i A non-default `.focal_level` or `.reference_level` in the weights is one cause: `ipw()` treats the second sorted level of a binary exposure as focal.
      i Weights trimmed, truncated, or normalized after `wt_mod` was fit differ from the ones rebuilt here, which come from that model alone.
      i `.data` values that differ from the data the models were fit to move the recomputed weights on their own and leave the supplied weights exactly right.
      i Refit `outcome_mod` with weights from this propensity score model and estimand if the weights are the cause.

# sampling-weighted outcome weights on an unweighted model are diagnosed

    Code
      expr
    Condition <propensity_ipw_weights_mismatch_error>
      Error in `ipw()`:
      ! The "ate" weights recomputed from `wt_mod` differ from the weights supplied to `outcome_mod` (compared at relative tolerance 1e-6).
      i The estimand or the focal level the weights were built for may differ from the ones `ipw()` resolved.
      i The weights supplied to `outcome_mod` carry sampling weights, but `wt_mod` was fit without case weights, and `ipw()` reads the sampling weights off the propensity score model. Fit the propensity score model with the sampling weights as case weights, as in `glm(..., weights = s)`, and build the weights from that fit.
      i A non-default `.focal_level` or `.reference_level` in the weights is one cause: `ipw()` treats the second sorted level of a binary exposure as focal.
      i Weights trimmed, truncated, or normalized after `wt_mod` was fit differ from the ones rebuilt here, which come from that model alone.
      i `.data` values that differ from the data the models were fit to move the recomputed weights on their own and leave the supplied weights exactly right.
      i Refit `outcome_mod` with weights from this propensity score model and estimand if the weights are the cause.

# sampling weights proportional to the model's case weights are diagnosed

    Code
      expr
    Condition <propensity_ipw_weights_mismatch_error>
      Error in `ipw()`:
      ! The "ate" weights recomputed from `wt_mod` differ from the weights supplied to `outcome_mod` (compared at relative tolerance 1e-6).
      i The estimand or the focal level the weights were built for may differ from the ones `ipw()` resolved.
      i The weights supplied to `outcome_mod` are a constant multiple of the ones rebuilt here. Sampling weights proportional to the case weights of `wt_mod` are one cause: `ipw()` reads the case weights themselves as the sampling weights, so pass the same vector to the model and to `.sampling_weights`.
      i A non-default `.focal_level` or `.reference_level` in the weights is one cause: `ipw()` treats the second sorted level of a binary exposure as focal.
      i Weights trimmed, truncated, or normalized after `wt_mod` was fit differ from the ones rebuilt here, which come from that model alone.
      i `.data` values that differ from the data the models were fit to move the recomputed weights on their own and leave the supplied weights exactly right.
      i Refit `outcome_mod` with weights from this propensity score model and estimand if the weights are the cause.

# a numerator model fit with other case weights is refused

    Code
      expr
    Condition <propensity_ipw_ps_weights_error>
      Error in `ipw()`:
      ! A numerator model must be fit with the case weights of the propensity score model.
      x `stabilize` was fit with case weights that differ from those of `wt_mod`.
      i `ipw()` reads the case weights of `wt_mod` as sampling weights and multiplies every estimating function by them, the numerator model's score among them.
      i Refit `stabilize` with `weights` set to the sampling weights `wt_mod` was fit with, and rebuild the weights from it.

# an unweighted numerator model of a weighted fit is refused

    Code
      expr
    Condition <propensity_ipw_ps_weights_error>
      Error in `ipw()`:
      ! A numerator model must be fit with the case weights of the propensity score model.
      x `stabilize` was fit without case weights.
      i `ipw()` reads the case weights of `wt_mod` as sampling weights and multiplies every estimating function by them, the numerator model's score among them.
      i Refit `stabilize` with `weights` set to the sampling weights `wt_mod` was fit with, and rebuild the weights from it.

# a categorical numerator model fit with other case weights is refused

    Code
      expr
    Condition <propensity_ipw_ps_weights_error>
      Error in `ipw()`:
      ! A numerator model must be fit with the case weights of the propensity score model.
      x `stabilize` was fit with case weights that differ from those of `wt_mod`.
      i `ipw()` reads the case weights of `wt_mod` as sampling weights and multiplies every estimating function by them, the numerator model's score among them.
      i Refit `stabilize` with `weights` set to the sampling weights `wt_mod` was fit with, and rebuild the weights from it.

# a propensity score model stalled by survey-scale weights is reported as such

    Code
      expr
    Condition <propensity_ipw_convergence_error>
      Error in `ipw()`:
      ! `wt_mod` must be a propensity score model that converged.
      x The deviance of `wt_mod` exceeds its null deviance, so `glm()` stopped at coefficients that fit the exposure worse than an intercept alone. A fit at a maximum of the likelihood never does, even one that reports `converged = TRUE`.
      i `wt_mod` was fit with case weights of mean 90000, and weights that large can make the iterations of `glm()` diverge.
      i Divide the sampling weights by their mean, refit `wt_mod` with the rescaled weights, and pass the same rescaled vector to `.sampling_weights`. No estimate or standard error changes.

# a diverged fit that reports convergence is reported as divergence

    Code
      expr
    Condition <propensity_ipw_convergence_error>
      Error in `ipw()`:
      ! `wt_mod` must be a propensity score model that converged.
      x The deviance of `wt_mod` exceeds its null deviance, so `glm()` stopped at coefficients that fit the exposure worse than an intercept alone. A fit at a maximum of the likelihood never does, even one that reports `converged = TRUE`.
      i `wt_mod` was fit with case weights of mean 1000, and weights that large can make the iterations of `glm()` diverge.
      i Divide the sampling weights by their mean, refit `wt_mod` with the rescaled weights, and pass the same rescaled vector to `.sampling_weights`. No estimate or standard error changes.

# a binomial outcome model that diverged is reported as divergence

    Code
      expr
    Condition <propensity_ipw_convergence_error>
      Error in `ipw()`:
      ! `outcome_mod` must be an outcome model that converged.
      x The deviance of `outcome_mod` exceeds its null deviance, so `glm()` stopped at coefficients that fit the outcome worse than an intercept alone. A fit at a maximum of the likelihood never does, even one that reports `converged = TRUE`.
      i `outcome_mod` was fit with weights of mean 223, and weights that large can make the iterations of `glm()` diverge.
      i Divide the sampling weights by their mean, refit `wt_mod` with the rescaled weights, pass the same rescaled vector to `.sampling_weights`, and refit `outcome_mod` with the weights that result. No estimate or standard error changes.

---

    Code
      expr
    Condition <propensity_ipw_convergence_error>
      Error:
      ! `outcome_mod` must be an outcome model that converged.
      x The deviance of `outcome_mod` exceeds its null deviance, so `glm()` stopped at coefficients that fit the outcome worse than an intercept alone. A fit at a maximum of the likelihood never does, even one that reports `converged = TRUE`.
      i Refit `outcome_mod` until it converges, for example from starting values supplied through `start`.

# linearization and robust errors refuse sampling-weighted outcome weights

    Code
      expr
    Condition <propensity_ipw_ps_weights_error>
      Error in `ipw()`:
      ! `ipw()` does not support "linearization" standard errors for outcome weights that carry sampling weights.
      x The weights `outcome_mod` was fit with were built with `.sampling_weights`.
      i The linearization and the robust diagnostic have no influence functions for sampling weights.
      i Use `se_method = "mestimation"`, which reads the case weights `wt_mod` was fit with as sampling weights and carries them into every estimating function.
      i To describe the unweighted sample instead, fit `outcome_mod` with the weights built from `wt_mod` without `.sampling_weights`.

# the refusal of sampled outcome weights asks for case weights on an unweighted model

    Code
      expr
    Condition <propensity_ipw_ps_weights_error>
      Error in `ipw()`:
      ! `ipw()` does not support "linearization" standard errors for outcome weights that carry sampling weights.
      x The weights `outcome_mod` was fit with were built with `.sampling_weights`.
      i The linearization and the robust diagnostic have no influence functions for sampling weights.
      i `wt_mod` was fit without case weights, and `se_method = "mestimation"` reads the sampling weights off it. Refit `wt_mod` with the sampling weights as case weights, as in `glm(..., weights = s)`, and use M-estimation.
      i To describe the unweighted sample instead, fit `outcome_mod` with the weights built from `wt_mod` without `.sampling_weights`.

# linearization and robust errors refuse plain outcome weights that multiply in the case weights

    Code
      expr
    Condition <propensity_ipw_ps_weights_error>
      Error in `ipw()`:
      ! `ipw()` does not support "robust" standard errors for outcome weights that carry sampling weights.
      x The weights `outcome_mod` was fit with are the balancing weights times the case weights of `wt_mod`, which makes those case weights sampling weights.
      i The linearization and the robust diagnostic have no influence functions for sampling weights.
      i Use `se_method = "mestimation"`, which reads the case weights `wt_mod` was fit with as sampling weights and carries them into every estimating function.
      i To describe the unweighted sample instead, fit `outcome_mod` with the weights built from `wt_mod` without `.sampling_weights`.

# a robust dose fit with inverse-variance weights is refused

    Code
      expr
    Condition <propensity_ipw_ps_weights_error>
      Error in `ipw()`:
      ! `ipw()` reads the case weights of a <rlm/lm> propensity score model as sampling weights only from a fit made with `wt.method = "case"`.
      x `wt_mod` was fit with case weights under `wt.method = "inv.var"`, which reads them as inverse variances, so its coefficients are not the root of the weighted score stacked for it.
      i Refit `wt_mod` with `wt.method = "case"` and rebuild the weights from that fit.

# a dose numerator model fit with other case weights is refused

    Code
      expr
    Condition <propensity_ipw_ps_weights_error>
      Error in `ipw()`:
      ! A numerator model must be fit with the case weights of the propensity score model.
      x `stabilize` was fit without case weights.
      i `ipw()` reads the case weights of `wt_mod` as sampling weights and multiplies every estimating function by them, the numerator model's score among them.
      i Refit `stabilize` with `weights` set to the sampling weights `wt_mod` was fit with, and rebuild the weights from it.

# a numerator model fit to other rows is reported as that

    Code
      expr
    Condition <propensity_ipw_numerator_error>
      Error:
      ! The model supplied to `stabilize` must be fit to the observations the other models were fit to.
      x It was fit to data of 495 rows and `wt_mod` to data of 500.
      i Refit the numerator model on the data the other models were fit to, and rebuild the weights from it.

# dose weights built without the sampling weights are diagnosed

    Code
      expr
    Condition <propensity_ipw_weights_mismatch_error>
      Error in `ipw()`:
      ! The "ate" weights recomputed from `wt_mod` differ from the weights supplied to `outcome_mod` (compared at relative tolerance 1e-6).
      i The estimand the weights were built for may differ from the one `ipw()` resolved.
      i `wt_mod` was fit with case weights, which `ipw()` reads as sampling weights, but the weights supplied to `outcome_mod` are the balancing weights without them. Pass the same sampling weights to the weight function through `.sampling_weights`, which multiplies them in.
      i `ipw()` rebuilt these weights as a "normal" density with a "marginal" numerator.
      i Weights built with an observation-level `.sigma`, such as `influence(model)$sigma`, are one cause: `ipw()` models the conditional density with a single spread, the one its family estimates, which is what `wt_ate()` uses when no `.sigma` is given.
      i Weights trimmed, truncated, or normalized after `wt_mod` was fit differ from the ones rebuilt here, which come from that model alone.
      i `.data` values that differ from the data the models were fit to move the recomputed weights on their own and leave the supplied weights exactly right.
      i Refit `outcome_mod` with weights from this propensity score model and estimand if the weights are the cause.

# sampling-weighted dose weights on an unweighted model are diagnosed

    Code
      expr
    Condition <propensity_ipw_weights_mismatch_error>
      Error in `ipw()`:
      ! The "ate" weights recomputed from `wt_mod` differ from the weights supplied to `outcome_mod` (compared at relative tolerance 1e-6).
      i The estimand the weights were built for may differ from the one `ipw()` resolved.
      i The weights supplied to `outcome_mod` carry sampling weights, but `wt_mod` was fit without case weights, and `ipw()` reads the sampling weights off the propensity score model. Fit the propensity score model with the sampling weights as case weights, as in `lm(..., weights = s)`, and build the weights from that fit.
      i `ipw()` rebuilt these weights as a "normal" density with a "marginal" numerator.
      i Weights built with an observation-level `.sigma`, such as `influence(model)$sigma`, are one cause: `ipw()` models the conditional density with a single spread, the one its family estimates, which is what `wt_ate()` uses when no `.sigma` is given.
      i Weights trimmed, truncated, or normalized after `wt_mod` was fit differ from the ones rebuilt here, which come from that model alone.
      i `.data` values that differ from the data the models were fit to move the recomputed weights on their own and leave the supplied weights exactly right.
      i Refit `outcome_mod` with weights from this propensity score model and estimand if the weights are the cause.

