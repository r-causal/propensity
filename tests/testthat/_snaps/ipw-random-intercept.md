# a criterion the stacked system has no rows for is refused

    Code
      ipw(ps_mod, outcome_mod)
    Condition <propensity_ipw_re_method_error>
      Error in `ipw()`:
      ! `ipw()` does not support the criterion `wt_mod` was fit with for this model.
      x `wt_mod` was fit with `method = "P-REML"`.
      i Refit `wt_mod` with `method = "REML"`.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# a criterion scaled by gamma is refused

    Code
      ipw(ps_mod, outcome_mod)
    Condition <propensity_ipw_re_method_error>
      Error in `ipw()`:
      ! `ipw()` does not support the criterion `wt_mod` was fit with for this model.
      x `wt_mod` was fit with `gamma = 1.4`, and `ipw()` supports the criterion only at its default.
      i Refit `wt_mod` with the default, `gamma = 1`.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

---

    Code
      ipw(unresolved, unresolved_outcome)
    Condition <propensity_ipw_re_method_error>
      Error in `ipw()`:
      ! `ipw()` does not support the criterion `wt_mod` was fit with for this model.
      x `wt_mod` was fit with `gamma = gval`, whose value `ipw()` cannot read from the fit, and `ipw()` supports the criterion only at its default.
      i Refit `wt_mod` without `gamma`, or with its value written in the call, such as `gamma = 1`.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# a default fit with more than a random intercept is refused

    Code
      ipw(slope, slope_outcome)
    Condition <propensity_ipw_re_method_error>
      Error in `ipw()`:
      ! `ipw()` does not support the criterion `wt_mod` was fit with for this model.
      x `wt_mod` was fit with `method = "GCV.Cp"` and has a random slope beside the random intercept.
      i Refit `wt_mod` with `method = "REML"`. `mgcv::gam()` uses `"GCV.Cp"` unless told otherwise.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

---

    Code
      ipw(smooth, smooth_outcome)
    Condition <propensity_ipw_re_method_error>
      Error in `ipw()`:
      ! `ipw()` does not support the criterion `wt_mod` was fit with for this model.
      x `wt_mod` was fit with `method = "GCV.Cp"` and has other smooth terms beside the random intercept.
      i Refit `wt_mod` with `method = "REML"`. `mgcv::gam()` uses `"GCV.Cp"` unless told otherwise.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

---

    Code
      ipw(factor_smooth, factor_smooth_outcome)
    Condition <propensity_ipw_re_method_error>
      Error in `ipw()`:
      ! `ipw()` does not support the criterion `wt_mod` was fit with for this model.
      x `wt_mod` was fit with `method = "GCV.Cp"` and has a factor-smooth term.
      i Refit `wt_mod` with `method = "REML"`. `mgcv::gam()` uses `"GCV.Cp"` unless told otherwise.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# a link other than the canonical one is refused

    Code
      ipw(log_link, log_outcome)
    Condition <propensity_ipw_re_link_error>
      Error in `ipw()`:
      ! `ipw()` supports a random effect in a propensity score model with the "identity" link.
      x `wt_mod` was fit with the "log" link.
      i Refit `wt_mod` with `family = gaussian(link = "identity")`.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

---

    Code
      ipw(probit, probit_outcome)
    Condition <propensity_ipw_re_link_error>
      Error in `ipw()`:
      ! `ipw()` supports a random effect in a propensity score model with the "logit" link.
      x `wt_mod` was fit with the "probit" link.
      i Refit `wt_mod` with `family = binomial(link = "logit")`.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# a family without a likelihood or a 0/1 response is refused

    Code
      ipw(quasi, quasi_outcome)
    Condition <propensity_ipw_re_family_error>
      Error in `ipw()`:
      ! `ipw()` supports a random effect in a "gaussian" model of a continuous exposure and a "binomial" model of a binary exposure.
      x `wt_mod` was fit with the "quasibinomial" family.
      i Refit `wt_mod` with `family = binomial()`. The "quasibinomial" family has no likelihood from which to estimate the variance of the random effect.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

---

    Code
      ipw(proportion, quasi_outcome)
    Condition <propensity_ipw_re_family_error>
      Error in `ipw()`:
      ! `ipw()` supports a random effect in a "gaussian" model of a continuous exposure and a "binomial" model of a binary exposure.
      x The response of `wt_mod` is not a 0/1 exposure.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# a binomial bam() with a random effect is refused

    Code
      ipw(ps_mod, outcome_mod)
    Condition <propensity_ipw_re_class_error>
      Error in `ipw()`:
      ! `ipw()` supports a random effect in a binomial propensity score model fit with `mgcv::gam()`.
      x `wt_mod` was fit with `mgcv::bam()`, which chooses the variance of the random effect by a different criterion.
      i Refit `wt_mod` with `mgcv::gam()` and `method = "REML"`.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# crossed random effects are refused

    Code
      ipw(ps_mod, outcome_mod)
    Condition <propensity_ipw_re_crossed_error>
      Error in `ipw()`:
      ! `ipw()` needs the random effects of a propensity score model to split the data into independent clusters.
      x `wt_mod` has random effects for `g` and `h`, and neither is nested in the other.
      i Units that share a level of either factor are dependent, so the data cannot be divided into independent clusters. Nested factors, such as wards within hospitals, are supported.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# a penalty that links clusters is refused

    Code
      ipw(ps_mod, outcome_mod)
    Condition <propensity_ipw_re_linked_error>
      Error in `ipw()`:
      ! `ipw()` needs the cluster effects of a propensity score model to be independent across clusters.
      x The term `s(g)` of `wt_mod` ties the effects of neighboring clusters together.
      i The standard error would have to allow for dependence between clusters, which `ipw()` does not do.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# a random effect on a factor built in the formula is refused

    Code
      ipw(ps_mod, outcome_mod)
    Condition <propensity_ipw_re_term_error>
      Error in `ipw()`:
      ! `ipw()` reads the random effects of a propensity score model from the columns of its data.
      x The term `s(factor(id))` of `wt_mod` is written on an expression rather than a column, and its columns could not be evaluated.
      i Add the variable to the data as a column, such as `data$id <- factor(data$id)`, and refit `wt_mod` with that column in the term.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# an unpenalized random-effect smooth in a logistic model is refused

    Code
      ipw(ps_mod, outcome_mod)
    Condition <propensity_ipw_re_fixed_error>
      Error in `ipw()`:
      ! `ipw()` does not support a logistic propensity score model with an unpenalized smooth for each cluster.
      x The term `s(g)` of `wt_mod` was fit with `fx = TRUE`.
      i Drop `fx = TRUE`, fit the fixed effects with `glm(z ~ ... + factor(g), family = binomial())`, or fit the within-cluster model with `within_logit()`.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# the linearization is refused for a model with a random effect

    Code
      ipw(ps_mod, outcome_mod, se_method = "linearization")
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `se_method = "linearization"` is not available for a propensity score model with a random effect.
      i Use `se_method = "mestimation"`.

# a .cluster that splits a group is an error

    Code
      ipw(ps_mod, outcome_mod, .data = dat, .cluster = ward)
    Condition <propensity_ipw_re_cluster_error>
      Error in `ipw()`:
      ! `.cluster` must keep each group of `g` in one cluster.
      x 20 groups of `g` have units in more than one cluster.
      i Units in the same group are dependent under `wt_mod`. Omit `.cluster` to cluster on `g`, or name clusters that contain whole groups.

# analyzing fewer rows than the model was fit to is refused

    Code
      ipw(ps_mod, subset_outcome, .data = dat[keep, ])
    Condition <propensity_ipw_re_rows_error>
      Error in `ipw()`:
      ! `ipw()` needs every row `wt_mod` was fit to when the model has a random effect.
      x `wt_mod` was fit to 240 rows, and 200 of them are analyzed.
      i The predicted effect of a cluster depends on all of its units. Fit `wt_mod` to the rows you analyze.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# a numerator model with a random effect is refused

    Code
      ipw(ps_mod, outcome_mod)
    Condition <propensity_ipw_re_numerator_error>
      Error in `ipw()`:
      ! `ipw()` does not support a random effect in the numerator model of `stabilize`.
      x The numerator model has the term `s(g)`.
      i Use a numerator model without random effects.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# a joint model component with a random effect is refused

    Code
      ipw(models, outcome_mod)
    Condition <propensity_ipw_re_joint_error>
      Error in `ipw()`:
      ! `ipw()` does not support a random effect in a model of `joint_wt_models()`.
      x Model 2 has the term `s(g)`.
      i Fit that model without random effects.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# an lme4 propensity score model is refused with its gam equivalent

    Code
      ipw(glmer_mod, outcome_mod)
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` does not support a propensity score model fit with lme4.
      x `wt_mod` is <glmerMod>.
      i Fit the same model with `mgcv::gam()`, which `ipw()` supports: `mgcv::gam(z ~ x + s(g, bs = "re"), family = binomial(), method = "ML")`.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

---

    Code
      ipw(lmer_mod, outcome_mod)
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` does not support a propensity score model fit with lme4.
      x `wt_mod` is <lmerMod>.
      i Fit the same model with `mgcv::gam()`, which `ipw()` supports: `mgcv::gam(dose ~ x + s(g, bs = "re"), method = "REML")`.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

---

    Code
      ipw(crossed_mod, outcome_mod)
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` does not support a propensity score model fit with lme4.
      x `wt_mod` is <lmerMod>.
      i `ipw()` supports a `mgcv::gam()` fit with a random intercept, such as `mgcv::gam(a ~ x + s(g, bs = "re"), family = binomial(), method = "ML")` for a binary exposure or `mgcv::gam(a ~ x + s(g, bs = "re"), method = "REML")` for a continuous one.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

---

    Code
      ipw(poisson_mod, outcome_mod)
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` does not support a propensity score model fit with lme4.
      x `wt_mod` is <glmerMod>.
      i `ipw()` supports a `mgcv::gam()` fit with a random intercept, such as `mgcv::gam(a ~ x + s(g, bs = "re"), family = binomial(), method = "ML")` for a binary exposure or `mgcv::gam(a ~ x + s(g, bs = "re"), method = "REML")` for a continuous one.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# without .cluster the stack clusters on the grouping factor

    Code
      invisible(re_ipw(ps_mod, outcome_mod))
    Message
      Clustering on `g`, the grouping factor of the random intercept in `wt_mod`.
      i `ipw()` computed the standard errors with the 20 groups of `g` as independent clusters. Pass `.cluster` to cluster on a coarser grouping.

# a column the fit kept and the stack would drop is refused

    Code
      ipw(ps_mod, outcome_mod)
    Condition <propensity_ipw_rank_error>
      Error in `ipw()`:
      ! `wt_mod` must have a coefficient of zero for every column of its design that is a linear combination of the others.
      x "x3" is a linear combination of the other columns to within the tolerance of `qr()`, but has a coefficient in the fit.
      i `ipw()` leaves a column out only when its coefficient in the fit is zero, and it cannot compute standard errors with a column this close to a combination of the others.
      i Refit `wt_mod` without the redundant column, or combine it with the column it nearly duplicates.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

---

    Code
      ipw(two, two_outcome)
    Condition <propensity_ipw_rank_error>
      Error in `ipw()`:
      ! `wt_mod` must have a coefficient of zero for every column of its design that is a linear combination of the others.
      x "x3" and "x4" are linear combinations of the other columns to within the tolerance of `qr()`, but have coefficients in the fit.
      i `ipw()` leaves a column out only when its coefficient in the fit is zero, and it cannot compute standard errors with a column this close to a combination of the others.
      i Refit `wt_mod` without the redundant columns, or combine them with the columns they nearly duplicate.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# a shared design close to a dependent one is refused

    Code
      ipw(ps_mod, outcome_mod)
    Condition <propensity_ipw_rank_error>
      Error in `ipw()`:
      ! The columns of `wt_mod` outside its random intercept are too close to a combination of one another for `ipw()` to compute standard errors.
      x Scaled to unit length, their cross-product has a reciprocal condition number of 2.1e-12. `ipw()` needs at least 1e-08.
      i A covariate whose values are far from zero and close together, such as a calendar year, is close to a multiple of the intercept, and its raw powers are close to combinations of one another. Center the covariate before using it or taking its powers, or use `poly()`.
      i A column that nearly duplicates another, or a combination of others, is refused for the same reason. Refit `wt_mod` without it.

---

    Code
      ipw(wave, wave_outcome)
    Condition <propensity_ipw_rank_error>
      Error in `ipw()`:
      ! The columns of `wt_mod` outside its random intercept are too close to a combination of one another for `ipw()` to compute standard errors.
      x Scaled to unit length, their cross-product has a reciprocal condition number of 6.4e-09. `ipw()` needs at least 1e-08.
      i A covariate whose values are far from zero and close together, such as a calendar year, is close to a multiple of the intercept, and its raw powers are close to combinations of one another. Center the covariate before using it or taking its powers, or use `poly()`.
      i A column that nearly duplicates another, or a combination of others, is refused for the same reason. Refit `wt_mod` without it.

# a random intercept on one group is refused

    Code
      ipw(ps_mod, outcome_mod)
    Condition <propensity_ipw_re_groups_error>
      Error in `ipw()`:
      ! `ipw()` needs at least two groups of `g` in `wt_mod`.
      x Every unit `wt_mod` was fit to is in the same group of `g`.
      i The groups of a random intercept are the independent clusters of the standard errors, and with a single cluster there is no variation between clusters to estimate a variance from. Fit `wt_mod` without the random intercept.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# a variance at the boundary with small groups is held

    Code
      invisible(ipw(ps_mod, outcome_mod))
    Condition
      Warning in `ipw()`:
      The variance of the random intercept in `wt_mod` is estimated at or near zero.
      i The standard errors are computed as if it were known.
      i The predicted intercepts are close to zero, so the weights are close to those of the same model without the random intercept.

# a fit away from the optimum of its criterion is refused

    Code
      ipw(displaced, outcome_mod)
    Condition <propensity_ipw_re_score_error>
      Error in `ipw()`:
      ! `wt_mod` is not at the optimum of the criterion it was fit with.
      x Solving for the optimum would move a fitted value by 0.21 residual standard deviations. `ipw()` accepts up to 0.01.
      i The fit may have stopped early. Refit `wt_mod` with a tighter tolerance, such as `control = mgcv::gam.control(newton = list(conv.tol = 1e-10))`, and check that it converged.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# the predicted intercepts of large groups nearly all treated are found

    Code
      ipw_re_binary_modes(stats, beta, tau2, iterations = 3)
    Condition <propensity_ipw_re_mode_error>
      Error:
      ! `ipw()` could not compute the predicted intercepts of `wt_mod`.
      x The search for the intercept of group "1" of `g` did not converge in 3 iterations.
      i This should not happen for a model that has converged. Please report it with an example.

# a value that is not finite in the search for the predicted intercepts is an error

    Code
      ipw_re_binary_modes(fit$stats, fit$beta, huge)
    Condition <propensity_ipw_re_mode_error>
      Error:
      ! `ipw()` could not compute the predicted intercepts of `wt_mod`.
      x The search for the intercept of group "1" of `g` reached a value that is not finite after 1 iteration.
      i This should not happen for a model that has converged. Please report it with an example.

# binomial fits with too few groups or dependent columns are refused

    Code
      ipw(one_mod, one_outcome)
    Condition <propensity_ipw_re_groups_error>
      Error in `ipw()`:
      ! `ipw()` needs at least two groups of `g` in `wt_mod`.
      x Every unit `wt_mod` was fit to is in the same group of `g`.
      i The groups of a random intercept are the independent clusters of the standard errors, and with a single cluster there is no variation between clusters to estimate a variance from. Fit `wt_mod` without the random intercept.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# a binomial fit away from the optimum of its criterion is refused

    Code
      ipw(displaced, outcome_mod)
    Condition <propensity_ipw_re_score_error>
      Error in `ipw()`:
      ! `wt_mod` is not at the optimum of the criterion it was fit with.
      x Solving for the optimum would move a fitted value by 0.28 on the logit scale. `ipw()` accepts up to 0.01.
      i The fit may have stopped early. Refit `wt_mod` with a tighter tolerance, such as `control = mgcv::gam.control(newton = list(conv.tol = 1e-10))`, and check that it converged.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample whole clusters, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# a shared design close to a dependent one beside a smooth is refused

    Code
      ipw(ps_mod, outcome_mod)
    Condition <propensity_ipw_rank_error>
      Error in `ipw()`:
      ! The columns of `wt_mod` outside its random intercept are too close to a combination of one another for `ipw()` to compute standard errors.
      x Scaled to unit length, their cross-product with the penalty of the other smooths added has a reciprocal condition number of 2.1e-12. `ipw()` needs at least 1e-08.
      i A covariate whose values are far from zero and close together, such as a calendar year, is close to a multiple of the intercept, and its raw powers are close to combinations of one another. Center the covariate before using it or taking its powers, or use `poly()`.
      i A column that nearly duplicates another, or a combination of others, is refused for the same reason. Refit `wt_mod` without it.

# a smooth with a very large smoothing parameter beside the random intercept is refused

    Code
      ipw(ps_mod, outcome_mod)
    Condition <propensity_ipw_rank_error>
      Error in `ipw()`:
      ! The columns of `wt_mod` outside its random intercept are too close to a combination of one another for `ipw()` to compute standard errors.
      x Scaled to unit length, their cross-product with the penalty of the other smooths added has a reciprocal condition number of 6.8e-10. `ipw()` needs at least 1e-08.
      i The likely cause is a smooth estimated as nearly a straight line. It has a very large smoothing parameter, and the cross-product is then mostly its penalty. With a smaller smoothing parameter the columns are far enough from a combination of one another.
      i Refit `wt_mod` with that term written as a linear term, or with `bs = "cs"` for it, for which the conditioning is bounded however large the smoothing parameter is.

# ipw() warns about shrunk intercepts beside a smooth

    Code
      invisible(ipw(ps_mod, outcome_mod))
    Condition
      Warning in `ipw()`:
      The intercepts of `wt_mod` for the groups of `g` are shrunk toward their average, so confounding by `g` is only partly removed.
      i On average 54% of a group's departure from the average is kept, so 46% or more of such confounding remains, however many groups there are.
      i To remove it, fit the within-cluster model: `mgcv::gam(dose ~ x + s(x2) + factor(g))` with `.cluster = g`.
      i This is expected unless groups are large. If `g` is not a confounder, the bias that remains is small. See `?propensity::ipw.glm()` for how to silence this warning.

---

    Code
      invisible(ipw(binary, binary_outcome))
    Condition
      Warning in `ipw()`:
      The intercepts of `wt_mod` for the groups of `g` are shrunk toward their average, so confounding by `g` is only partly removed.
      i On average 47% of a group's departure from the average is kept, so 53% or more of such confounding remains, however many groups there are.
      i To remove it, fit the within-cluster model: `within_logit(z ~ x, cluster = g)`.
      i `within_logit()` takes parametric terms only, so the smooth terms of `wt_mod` are left out of it. Write them as parametric terms, such as polynomials, to keep them.
      i This is expected unless groups are large. If `g` is not a confounder, the bias that remains is small. See `?propensity::ipw.glm()` for how to silence this warning.

# ipw() warns once about a dose model with shrunk intercepts

    Code
      invisible(ipw(ps_mod, outcome_mod))
    Condition
      Warning in `ipw()`:
      The intercepts of `wt_mod` for the groups of `g` are shrunk toward their average, so confounding by `g` is only partly removed.
      i On average 57% of a group's departure from the average is kept, so 43% or more of such confounding remains, however many groups there are.
      i To remove it, fit the within-cluster model: `lm(dose ~ x + factor(g))` with `.cluster = g`.
      i This is expected unless groups are large. If `g` is not a confounder, the bias that remains is small. See `?propensity::ipw.glm()` for how to silence this warning.

# ipw() warns once about a binomial model with shrunk intercepts

    Code
      invisible(ipw(ps_mod, outcome_mod))
    Condition
      Warning in `ipw()`:
      The intercepts of `wt_mod` for the groups of `g` are shrunk toward their average, so confounding by `g` is only partly removed.
      i On average 33% of a group's departure from the average is kept, so 67% or more of such confounding remains, however many groups there are.
      i To remove it, fit the within-cluster model: `within_logit(z ~ x, cluster = g)`.
      i This is expected unless groups are large. If `g` is not a confounder, the bias that remains is small. See `?propensity::ipw.glm()` for how to silence this warning.

# the suggested within-cluster model leaves out terms constant within groups

    Code
      invisible(ipw(ps_mod, outcome_mod))
    Condition
      Warning in `ipw()`:
      The intercepts of `wt_mod` for the groups of `g` are shrunk toward their average, so confounding by `g` is only partly removed.
      i On average 36% of a group's departure from the average is kept, so 64% or more of such confounding remains, however many groups there are.
      i To remove it, fit the within-cluster model: `within_logit(z ~ x, cluster = g)`.
      i `size` has the same value for every unit of a group, so the within-cluster model holds it fixed and leaves it out.
      i This is expected unless groups are large. If `g` is not a confounder, the bias that remains is small. See `?propensity::ipw.glm()` for how to silence this warning.

