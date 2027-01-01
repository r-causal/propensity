# weights from a within_logit fit say which units have no weight

    Code
      invisible(wt_ate(fit, exposure_type = "binary"))
    Message
      i Using exposure variable "z" from the propensity score model
      9 units in 4 clusters of `g` have no within-cluster propensity score, because every unit of the cluster has the same exposure.
      i Their weights are missing, so an outcome model weighted by them leaves them out.

# ipw() leaves out the clusters with one exposure level and says so

    Code
      invisible(ipw(fit, outcome, .data = dat, .cluster = g))
    Message
      9 units in 4 clusters of `g` have no within-cluster propensity score, because every unit of the cluster has the same exposure.
      i They are left out. The estimate is for the clusters that have treated and untreated units.

# the result of ipw() on a within_logit fit reports the clusters it used

    Code
      print(result)
    Output
      Inverse Probability Weight Estimator
      Estimand: ATE 
      Effects: marginal (population-averaged) 
      
      Weight Estimator:
        Call: within_logit(formula = formula, cluster = g, data = dat) 
      
      Outcome Model:
        Call: stats::lm(formula = y ~ z, data = dat, weights = w) 
      
      Marginal estimates:
                  estimate std.err      z ci.lower ci.upper conf.level  p.value    
      mean 0       1.18013 0.21088 5.5961  0.74581  1.61445       0.95 8.04e-06 ***
      mean 1       1.28232 0.19462 6.5890  0.88150  1.68315       0.95 6.66e-07 ***
      diff 1 vs 0  0.10219 0.19262 0.5305 -0.29452  0.49891       0.95   0.6004    
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
      
      Clustered standard errors: 26 clusters, CR1 correction; intervals and p-values use t(25)
      Within-cluster propensity score: 26 of 30 clusters of g have treated and untreated units

# the robust diagnostic on a within_logit fit refuses dose_overlap for the exposure

    Code
      expr
    Condition <propensity_ipw_estimand_error>
      Error in `ipw()`:
      ! `ipw()` does not support the "dose_overlap" estimand for "binary" exposures.
      i Supported estimands for "binary" exposures: "ate", "att", "atu", "atm", "ato", and "entropy".

# units alone in their cluster have no weight from a fixed effect per cluster

    Code
      invisible(wt_ate(ps, .exposure = dat$a, stabilize = TRUE))
    Message
      i Treating `.exposure` as continuous
      3 units are fit exactly by the dose model, because they are alone in their level of `factor(g)`.
      i Their weights are missing, so an outcome model weighted by them leaves them out.

# ipw() leaves out the units alone in their cluster and counts them

    Code
      invisible(ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g))
    Message
      3 units have no within-cluster score, because they are alone in their level of `factor(g)`.
      i They are left out. The estimate is for the levels of `factor(g)` with two units or more.

---

    Code
      print(result)
    Output
      Inverse Probability Weight Estimator
      Estimand: ATE 
      Effects: marginal (population-averaged) 
      
      Weight Estimator:
        Call: fit_fn(formula = ps_formula, data = dat) 
      
      Outcome Model:
        Call: stats::lm(formula = out_formula, data = dat, weights = w) 
      
      Marginal estimates:
            estimate  std.err     z ci.lower ci.upper conf.level   p.value    
      slope 0.878059 0.080045 10.97  0.71435   1.0418       0.95 7.766e-12 ***
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
      
      Clustered standard errors: 30 clusters, delete-one-cluster (CR3) variance; intervals and p-values use t(29)
      Within-cluster dose model: 30 of 33 levels of factor(g) have two units or more

# ipw() profiles a fixed effect per cluster beside a unit alone in another factor

    Code
      invisible(ipw(fits$ps, fits$out, .data = fits$dat, .cluster = g))
    Message
      1 unit has no weight, because it is alone in its level of `shift`.
      i It is left out, as the outcome model left it out.

# the joint route refuses a dose model with a unit alone in its level

    Code
      ipw(joint_wt_models(z = ps_z, a = ps_a), out)
    Condition
      Error in `ipw()`:
      ! 1 unit of the dose model `a` has no weight, because it is alone in its level of a factor.
      * `race`: level "other".
      i Joint weights leave such a unit out, while the other treatment model keeps it, and every model has to be fit to the same units.
      i Merge each such level with another, or refit both treatment models without those units.

---

    Code
      ipw(joint_wt_models(z = ps_z, a = ps_two), out)
    Condition
      Error in `ipw()`:
      ! 2 units of the dose model `a` have no weight, because they are alone in their level of a factor.
      * `race`: level "other".
      * `shift`: level "swing".
      i Joint weights leave such a unit out, while the other treatment model keeps it, and every model has to be fit to the same units.
      i Merge each such level with another, or refit both treatment models without those units.

# the rows refusal beside units left out counts the units the dose model was fit to

    Code
      ipw(ps, out)
    Condition
      Error in `ipw()`:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x `wt_mod` was fit to 200 observations, 199 without the unit alone in its level of a factor, and `outcome_mod` to 199.
      x "a" differs between them in 6 of those rows.
      i The two fits must hold the same units in the same order, with the exposure coded the same way. The usual causes are rows sorted differently or a different sample of the same size. Another is a dose transformed in one fit, such as one centered or rescaled.
      i Fit both models to the same data frame, or supply as `.data` the data frame the outcome model was fit to.

---

    Code
      ipw(ps, out, .data = short, .cluster = g)
    Condition
      Error in `ipw()`:
      ! `wt_mod` and `outcome_mod` must be fit to the same rows.
      x `wt_mod` was fit to 153 observations, 150 without the units alone in their level of a factor, and `outcome_mod` to 150.
      x "a" differs between them in 150 of those rows.
      i The two fits must hold the same units in the same order, with the exposure coded the same way. The usual causes are rows sorted differently or a different sample of the same size. Another is a dose transformed in one fit, such as one centered or rescaled.
      i Fit both models to the same data frame, or supply as `.data` the data frame the outcome model was fit to.

# ipw() refuses a numerator model beside units it leaves out

    Code
      ipw(ps, out, .data = dat)
    Condition
      Error in `ipw()`:
      ! 1 unit of `wt_mod` has no weight, because it is alone in its level of a factor, and the weights carry a numerator model.
      * `race`: level "other".
      i The numerator model was fit to every unit, that one included, while the outcome model left it out, and every model has to be fit to the same units.
      i Merge each such level with another, or refit the dose model and the numerator model without those units.

---

    Code
      ipw(ps, out, .data = dat, .cluster = g)
    Condition
      Error in `ipw()`:
      ! 3 units of `wt_mod` have no weight, because they are alone in their level of a factor, and the weights carry a numerator model.
      * `factor(g)`: levels "h31", "h32", and "h33".
      i The numerator model was fit to every unit, those included, while the outcome model left them out, and every model has to be fit to the same units.
      i Merge each such level with another, or refit the dose model and the numerator model without those units.

