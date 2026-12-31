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

# ipw() needs clusters of whole clusters to leave out units alone in theirs

    Code
      ipw(fits$ps, fits$out, .data = fits$dat)
    Condition
      Error in `ipw()`:
      ! 3 units of `wt_mod` have no weight, because they are alone in their level of `factor(g)`.
      x No `.cluster` was given.
      i Units alone in their level are left out of the stacked system only when the term is profiled out of it, which needs clusters that keep each of its levels in one cluster.
      i Name a `.cluster` whose clusters each hold whole levels of `factor(g)`, such as `.cluster = g`.

---

    Code
      ipw(fits$ps, fits$out, .data = fits$dat, .cluster = half)
    Condition
      Error in `ipw()`:
      ! 3 units of `wt_mod` have no weight, because they are alone in their level of `factor(g)`.
      x `.cluster` splits a level of `factor(g)` across clusters.
      i Units alone in their level are left out of the stacked system only when the term is profiled out of it, which needs clusters that keep each of its levels in one cluster.
      i Name a `.cluster` whose clusters each hold whole levels of `factor(g)`, such as `.cluster = g`.

