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

