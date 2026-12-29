# ipw works for binary outcome with a confounder, using logistic ps, logistic outcome

    Code
      res
    Output
      Inverse Probability Weight Estimator
      Estimand: ATE 
      Effects: marginal (population-averaged) 
      
      Weight Estimator:
        Call: glm(formula = z ~ x1 + x2, family = binomial(), data = dat) 
      
      Outcome Model:
        Call: glm(formula = y ~ z, family = quasibinomial(), data = dat, weights = wts) 
      
      Marginal estimates:
                     estimate  std.err      z ci.lower ci.upper conf.level   p.value    
      mean 0         0.266013 0.061830 4.3023 0.144829  0.38720       0.95 1.690e-05 ***
      mean 1         0.465895 0.070677 6.5919 0.327371  0.60442       0.95 4.342e-11 ***
      rd 1 vs 0      0.199882 0.092425 2.1626 0.018732  0.38103       0.95   0.03057 *  
      log(rr) 1 vs 0 0.560414 0.273519 2.0489 0.024326  1.09650       0.95   0.04047 *  
      log(or) 1 vs 0 0.878313 0.418661 2.0979 0.057753  1.69887       0.95   0.03591 *  
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# ipw works for continuous outcome with a confounder, using logistic ps, linear outcome

    Code
      res
    Output
      Inverse Probability Weight Estimator
      Estimand: ATE 
      Effects: marginal (population-averaged) 
      
      Weight Estimator:
        Call: glm(formula = z ~ x1 + x2, family = binomial(), data = dat) 
      
      Outcome Model:
        Call: lm(formula = y ~ z, data = dat, weights = wts) 
      
      Marginal estimates:
                  estimate std.err      z ci.lower ci.upper conf.level   p.value    
      mean 0       4.64537 0.17330 26.805   4.3057   4.9850       0.95 < 2.2e-16 ***
      mean 1       6.89793 0.16808 41.040   6.5685   7.2274       0.95 < 2.2e-16 ***
      diff 1 vs 0  2.25255 0.17524 12.854   1.9091   2.5960       0.95 < 2.2e-16 ***
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# wt_mod must be glm, outcome_mod must be glm or lm

    Code
      expr
    Condition <propensity_method_error>
      Error in `ipw()`:
      ! `ipw()` does not know how to handle `wt_mod` of class <not_a_model>.
      i `wt_mod` can be a fitted propensity score model: a <glm> for a binary exposure, an <lm> or gaussian <glm> for a continuous exposure, or a <multinom> for a categorical exposure.
      i It can also be a `wt_models()` record of a treatment model with or without censoring models, or a `joint_wt_models()` container of two treatment models for a joint intervention.

---

    Code
      expr
    Condition <propensity_class_error>
      Error:
      ! `"a"` must be of class "character" and length 2.
      x It has length 1.

---

    Code
      expr
    Condition <propensity_class_error>
      Error:
      ! `"a"` must be one of class "numeric" and "character" and length 2.
      x It has length 1.

---

    Code
      expr
    Condition <propensity_class_error>
      Error in `ipw()`:
      ! `outcome_mod` must be one of class "glm" and "lm".
      x It has class "list".

---

    Code
      expr
    Condition <propensity_columns_exist_error>
      Error in `ipw()`:
      ! The data frame `.data` is missing the "z" and "y" columns.

# ipw handles various errors correctly

    Code
      expr
    Condition <propensity_ipw_estimand_error>
      Error in `ipw()`:
      ! Can't determine the estimand from weights.
      i Please specify `estimand`.

# Estimand mismatch triggers an error if outcome weights differ from user-specified

    Code
      expr
    Condition <propensity_ipw_estimand_error>
      Error in `ipw()`:
      ! Estimand in weights different from `estimand`: "ate" vs. "att"

# ipw errors on a length mismatch and a transformed exposure formula

    Code
      expr
    Condition <propensity_ipw_rows_mismatch_error>
      Error in `ipw()`:
      ! `outcome_mod` must be fit to every row `wt_mod` was fit to for "mestimation" standard errors.
      x `wt_mod` was fit to 400 observations and `outcome_mod` to 100.
      i A missing outcome is the usual cause: the outcome model drops the row, and the propensity score model, which does not read the outcome, keeps it. Solving the propensity score equations again over the rows with an outcome would estimate another model than the one the weights came from.
      i `se_method = "linearization"`, with `.data` holding every row `wt_mod` was fit to, reads the propensity score model over its own rows.
      i Refit `wt_mod` on the rows `outcome_mod` uses.

---

    Code
      expr
    Condition <propensity_ipw_exposure_error>
      Error in `ipw()`:
      ! `outcome_mod` must read the exposure from a column `ipw()` can set to counterfactual values.
      x `outcome_mod` reads "z" through the term `I(z^2)`.
      x Without `.data` the designs come from `outcome_mod`'s own model frame, which holds `I(z^2)` at the values it was fit on, so the counterfactual value `ipw()` sets never reaches it and the term contributes its fitted values to every level's design.
      i Supply `.data`, which recomputes `I(z^2)` at each value `ipw()` sets, or refit `outcome_mod` on the plain "z" column.

# the cannot-determine-estimand error is attributed to ipw()

    Code
      ipw(ps_mod, outcome_mod, .data = dat)
    Condition
      Error in `ipw()`:
      ! Can't determine the estimand from weights.
      i Please specify `estimand`.

# the unknown-estimand report names the weights as the source

    Code
      ipw(fx$ps_mod, fx$outcome_banana, .data = fx$dat)
    Condition
      Error in `ipw()`:
      ! The weights supplied to `outcome_mod` record an estimand `ipw()` does not know.
      x Their estimand is "banana".
      i Valid estimands: "ate", "att", "atu", "atm", "ato", and "entropy".
      i Rebuild the weights with a weight function such as `wt_ate()`, or record one of those estimands in `psw()`.

