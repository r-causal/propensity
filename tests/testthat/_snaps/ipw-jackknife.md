# the delete-one variance holds fixed a slope estimated from one cluster alone

    Code
      invisible(jk_ipw(fits))
    Message
      The coefficients x, x:factor(g)2, x:factor(g)3, x:factor(g)4, x:factor(g)5, x:factor(g)6, x:factor(g)7, and x:factor(g)8 of `wt_mod` are estimated from cluster "1" of `g` alone.
      The coefficient x:factor(g)2 of `wt_mod` is estimated from cluster "2" of `g` alone.
      The coefficient x:factor(g)3 of `wt_mod` is estimated from cluster "3" of `g` alone.
      The coefficient x:factor(g)4 of `wt_mod` is estimated from cluster "4" of `g` alone.
      The coefficient x:factor(g)5 of `wt_mod` is estimated from cluster "5" of `g` alone.
      The coefficient x:factor(g)6 of `wt_mod` is estimated from cluster "6" of `g` alone.
      The coefficient x:factor(g)7 of `wt_mod` is estimated from cluster "7" of `g` alone.
      The coefficient x:factor(g)8 of `wt_mod` is estimated from cluster "8" of `g` alone.
      i With each of those clusters left out they have no estimate, so they were held fixed in the standard errors of the other estimates.

# robust standard errors for a dose refuse a curve and a random intercept

    Code
      expr
    Condition <propensity_method_error>
      Error in `ipw()`:
      ! `ipw()` does not support "robust" standard errors when `outcome_mod` has more than one exposure coefficient.
      x Such a fit has only the conditional reading, and `se_method = "robust"` reports only the marginal one.
      i Use `se_method = "mestimation"`.

---

    Code
      expr
    Condition <propensity_method_error>
      Error in `ipw()`:
      ! `ipw()` does not support "robust" standard errors when `outcome_mod` has more than one exposure coefficient.
      x Such a fit has only the conditional reading, and `se_method = "robust"` reports only the marginal one.
      i Use `se_method = "mestimation"`.

---

    Code
      expr
    Condition <propensity_method_error>
      Error in `ipw()`:
      ! `ipw()` does not support "robust" standard errors for a continuous exposure modeled with a random intercept.
      i Use `se_method = "mestimation"`.

# the derivatives are taken block by block above the memory limit

    Code
      with_mocked_bindings(invisible(jk_ipw(fits, effects = "conditional")),
      ipw_jackknife_limit = function() 500)
    Message
      Computing the standard errors in 4 blocks of clusters.
      i The derivatives for all 20 clusters at once would need 13 kB of memory, so they are taken block by block, which takes longer.
    Condition
      Warning in `ipw()`:
      `ipw()` cannot compute a standard error for lev.
      x It is estimated from cluster "7" of `g` alone, and a cluster-robust standard error cannot be estimated from one cluster.
      i The estimate is reported with a missing standard error and interval. The other estimates are not affected.

# the robust form takes its derivatives block by block above the memory limit

    Code
      with_mocked_bindings(invisible(jk_ipw(fits, clustered = FALSE, se_method = "robust")),
      ipw_jackknife_limit = function() 100)
    Message
      Computing the standard errors in 34 blocks of units.
      i The derivatives for all 200 units at once would need 25.6 kB of memory, so they are taken block by block, which takes longer.

# a level held by one cluster is held fixed with a message

    Code
      invisible(jk_ipw(fits))
    Message
      The coefficient lev of `outcome_mod` is estimated from cluster "7" of `g` alone.
      i With that cluster left out it has no estimate, so it was held fixed in the standard errors of the other estimates.

# a level held by one cluster in a reported row has a missing standard error

    Code
      invisible(jk_ipw(fits, effects = "conditional"))
    Condition
      Warning in `ipw()`:
      `ipw()` cannot compute a standard error for lev.
      x It is estimated from cluster "7" of `g` alone, and a cluster-robust standard error cannot be estimated from one cluster.
      i The estimate is reported with a missing standard error and interval. The other estimates are not affected.

# a level held by one cluster in both models raises both conditions when reported

    Code
      invisible(jk_ipw(fits, effects = "conditional"))
    Message
      The coefficient lev of `wt_mod` is estimated from cluster "7" of `g` alone.
      i With that cluster left out it has no estimate, so it was held fixed in the standard errors of the other estimates.
    Condition
      Warning in `ipw()`:
      `ipw()` cannot compute a standard error for lev.
      x It is estimated from cluster "7" of `g` alone, and a cluster-robust standard error cannot be estimated from one cluster.
      i The estimate is reported with a missing standard error and interval. The other estimates are not affected.

# a cluster with nearly all of the data leaves every standard error missing

    Code
      invisible(fit())
    Message
      The coefficients (Intercept), x, and sigma2_d of `wt_mod` are estimated from cluster "big" of `g` alone.
      The parameters mu_a and sigma2_a of the marginal distribution of the exposure are estimated from cluster "big" of `g` alone.
      The coefficients (Intercept) and x of `outcome_mod` are estimated from cluster "big" of `g` alone.
      i With that cluster left out they have no estimate, so they were held fixed in the standard errors of the other estimates.
    Condition
      Warning in `ipw()`:
      `ipw()` cannot compute a standard error for a.
      x It is estimated from cluster "big" of `g` alone, and a cluster-robust standard error cannot be estimated from one cluster.
      i The estimate is reported with a missing standard error and interval. The other estimates are not affected.

# a level held by one unit is held fixed with a message on both methods

    Code
      invisible(jk_ipw(fits, clustered = FALSE))
    Message
      The coefficient lev of `outcome_mod` is estimated from one observation (row 65) alone.
      i With that observation left out it has no estimate, so it was held fixed in the standard errors of the other estimates.

---

    Code
      invisible(jk_ipw(fits, clustered = FALSE, se_method = "robust"))
    Message
      The coefficient lev of `outcome_mod` is estimated from one observation (row 65) alone.
      i With that observation left out it has no estimate, so it was held fixed in the standard errors of the other estimates.

# sum-to-zero contrasts flag the intercept and every contrast of the factor

    Code
      invisible(jk_ipw(summed))
    Message
      The coefficients (Intercept), f31, and f32 of `outcome_mod` are estimated from cluster "7" of `g` alone.
      i With that cluster left out they have no estimate, so they were held fixed in the standard errors of the other estimates.

---

    Code
      invisible(jk_ipw(summed, effects = "conditional"))
    Condition
      Warning in `ipw()`:
      `ipw()` cannot compute a standard error for (Intercept), f31, and f32.
      x They are estimated from cluster "7" of `g` alone, and a cluster-robust standard error cannot be estimated from one cluster.
      i The estimates are reported with a missing standard error and interval. The other estimates are not affected.

# print() shows a missing standard error as NA

    Code
      print(flagged)
    Output
      Inverse Probability Weight Estimator
      Estimand: ATE 
      Effects: conditional (outcome model) 
      
      Weight Estimator:
        Call: stats::lm(formula = ps_formula, data = dat) 
      
      Outcome Model:
        Call: stats::glm(formula = out_formula, data = dat, weights = w, contrasts = contrasts) 
      
      Conditional estimates (outcome model):
                   Estimate Std. Error t value  Pr(>|t|)    
      (Intercept) -0.015949   0.112185 -0.1422    0.8884    
      a            1.146120   0.067190 17.0579 5.621e-13 ***
      x            0.503679   0.100166  5.0284 7.461e-05 ***
      lev          0.564018         NA      NA        NA    
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
      
      Clustered standard errors: 20 clusters, delete-one-cluster (CR3) variance; intervals and p-values use t(19)

# a ladder whose flags never settle stops with the precision error

    Code
      alternating(jk_ipw(fits))
    Condition
      Error in `ipw()`:
      ! Can't compute standard errors for this fit in double precision.
      x The derivatives of the estimating equations change in their leading digits with the step they are taken over, so the variance built from them is not determined.
      x `ipw()` could not tell which coefficients are estimated from a single cluster, because the answer changed from one step length to the next.
      i A variable whose values sit far from zero beside their spread is the usual cause, such as a covariate near a million that varies by a few units, or an outcome or an offset shifted far from zero.
      i Center or rescale such a covariate, and center such an outcome or offset, before fitting both models, or check for extreme outcome values. The weights are unchanged, and the equations become ones double precision can resolve.

# the constants of the singular-cluster rule hold on both solves

    Code
      cat(report, sep = "\n")
    Output
      balanced solve: 38 runs accepted at step 2
      direct solve: 30 runs accepted at step 2

