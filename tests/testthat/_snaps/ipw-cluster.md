# a cluster vector of the wrong length errors

    Code
      expr
    Condition <propensity_ipw_cluster_length_error>
      Error in `ipw()`:
      ! `.cluster` must have one value per unit the models were fit to.
      x `.cluster` has length 319.
      i The models were fit to 320 units.

# a cluster with missing values errors

    Code
      expr
    Condition <propensity_ipw_cluster_missing_error>
      Error in `ipw()`:
      ! `.cluster` must have no missing values on the units the models were fit to.
      x 2 units have no cluster.
      i Every unit has to belong to a cluster for its contribution to be summed into one. Give a unit that shares a cluster with no other unit a cluster of its own.

# a cluster column that is not there errors

    Code
      expr
    Condition <propensity_ipw_cluster_arg_error>
      Error in `ipw()`:
      ! `.cluster` must name a column or supply one cluster per unit.
      x There is no column "hospital_id" in `.data`.
      i Name a column of `.data`, or supply the cluster of each unit as a vector.

---

    Code
      expr
    Condition <propensity_ipw_cluster_arg_error>
      Error in `ipw()`:
      ! `.cluster` must name a column or supply one cluster per unit.
      x There is no column "cl" in the outcome model's frame, which holds only the columns its formula reads.
      i Supply `.data` holding the column, or supply the cluster of each unit as a vector.

# a single cluster errors

    Code
      expr
    Condition <propensity_ipw_cluster_arg_error>
      Error in `ipw()`:
      ! `.cluster` must name at least two clusters.
      x Every unit the models were fit to belongs to the same cluster.
      i A cluster-robust variance sums each cluster's contributions before squaring them, and the contributions of the whole sample sum to zero, so with a single cluster there is no variation between clusters to estimate a variance from.
      i Omit `.cluster` if the units are independent.

# a wrong-length vector is told a vector as long as .data is accepted

    Code
      expr
    Condition <propensity_ipw_cluster_length_error>
      Error in `ipw()`:
      ! `.cluster` must have one value per unit the models were fit to.
      x `.cluster` has length 319.
      i The models were fit to 315 units.
      i A vector as long as the 320 rows of `.data` is also accepted, the rows the models did not read being dropped from it too.

# a vector both readings take but align differently is refused

    Code
      expr
    Condition <propensity_ipw_cluster_length_error>
      Error in `ipw()`:
      ! `.cluster` must have one value per unit the models were fit to.
      x `.cluster` has length 318, which is both the number of rows the outcome model was given and the number of rows of `.data`, and the two keep different rows.
      i Supply one value per unit, 316 in all, or name a column of `.data`.

---

    Code
      expr
    Condition <propensity_ipw_cluster_length_error>
      Error in `ipw()`:
      ! `.cluster` must have one value per unit the models were fit to.
      x `.cluster` has length 317.
      i The models were fit to 316 units.

# a cluster vector of the wrong length over the propensity model's rows errors

    Code
      expr
    Condition <propensity_ipw_cluster_length_error>
      Error in `ipw()`:
      ! `.cluster` must have one value per unit the models were fit to.
      x `.cluster` has length 319.
      i The models were fit to 318 units.
      i A vector as long as the 320 rows the propensity score model was given is also accepted, the rows it dropped being dropped from it too.

# printing a clustered result names the clusters and the reference

    Code
      print(marginal)
    Output
      Inverse Probability Weight Estimator
      Estimand: ATE 
      Effects: marginal (population-averaged) 
      
      Weight Estimator:
        Call: glm(formula = z ~ x1, family = binomial(), data = dat) 
      
      Outcome Model:
        Call: glm(formula = y ~ z, family = quasibinomial(), data = dat, weights = wts) 
      
      Marginal estimates:
                     estimate  std.err       z ci.lower ci.upper conf.level   p.value
      mean 0         0.410418 0.043813  9.3675  0.32180  0.49904       0.95 1.574e-11
      mean 1         0.680991 0.057177 11.9103  0.56534  0.79664       0.95 1.450e-14
      rd 1 vs 0      0.270573 0.049358  5.4818  0.17074  0.37041       0.95 2.713e-06
      log(rr) 1 vs 0 0.506373 0.092721  5.4613  0.31883  0.69392       0.95 2.897e-06
      log(or) 1 vs 0 1.120568 0.222920  5.0268  0.66967  1.57146       0.95 1.151e-05
                        
      mean 0         ***
      mean 1         ***
      rd 1 vs 0      ***
      log(rr) 1 vs 0 ***
      log(or) 1 vs 0 ***
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
      
      Clustered standard errors: 40 clusters, CR1 correction; intervals and p-values use t(39)

---

    Code
      print(conditional)
    Output
      Inverse Probability Weight Estimator
      Estimand: ATE 
      Effects: conditional (outcome model) 
      
      Weight Estimator:
        Call: glm(formula = z ~ x1, family = binomial(), data = dat) 
      
      Outcome Model:
        Call: glm(formula = y ~ z, family = quasibinomial(), data = dat, weights = wts) 
      
      Conditional estimates (outcome model):
                  Estimate Std. Error t value  Pr(>|t|)    
      (Intercept) -0.36224    0.18106 -2.0006   0.05243 .  
      z            1.12057    0.22292  5.0268 1.151e-05 ***
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
      
      Clustered standard errors: 40 clusters, CR1 correction; intervals and p-values use t(39)

# a refusal that points to a bootstrap says to resample whole clusters

    Code
      expr
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` stacks a <gam/glm/lm> binary propensity score model at the penalized score it reconstructs from the penalty the fit records.
      x The reconstructed penalized score is not zero at the fitted coefficients of `wt_mod`. Solving the stacked equations would change those coefficients.
      i Possible causes include a smoothing floor from `min.sp`, a fixed penalty from `H`, a `t2()` smooth, or an offset. The floor is added to the penalty but omitted from the smoothing parameters the fit reports. Refit `wt_mod` without the argument or term responsible.
      i propensity has no resampling method; bootstrap the whole fit yourself: resample the rows, or whole clusters when the units are clustered, refit the propensity score model, rebuild the weights with `wt_ate()`, and refit the outcome model on each resample.

# the joint refusal that points to a bootstrap says to resample whole clusters

    Code
      expr
    Condition <propensity_ipw_se_method_unavailable_error>
      Error in `ipw()`:
      ! `ipw()` cannot build a sandwich variance for weights built with a "kernel" density.
      x The bandwidth of a kernel estimate is chosen from the residuals of the propensity score model, so the weights are not a differentiable function of that model's parameters.
      i This route builds standard errors from the stacked system alone. Build the dose weights from a model and a density that system can differentiate, or bootstrap the whole joint fit yourself: resample the rows, or whole clusters when the units are clustered, refit both treatment models, rebuild the weights with `wt_joint()`, and refit the outcome model on each resample.

