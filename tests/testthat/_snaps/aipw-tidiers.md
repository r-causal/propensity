# augment() refuses a supplied frame holding the rows in another order

    Code
      augment(res, data = shuffled)
    Condition
      Error in `augment()`:
      ! `data` must hold the observations the fit used, in the order it used them.
      x The outcome y in `data` differs from the one the outcome model was fit to in 400 rows, the first of them row 1.
      i `data` names the data the fit was produced from. Leave it as `NULL` to use the outcome model's own frame.

# an aipw result prints in both readings

    Code
      print(res)
    Output
      Augmented Inverse Probability Weight Estimator
      Estimand: ATO 
      Effects: marginal (population-averaged) 
      
      Weight Estimator:
        Call: glm(formula = z ~ x1 + I(x1^2) + x2 + x3, family = binomial(), 
          data = dat) 
      
      Outcome Model (unweighted):
        Call: glm(formula = yb ~ z + x1 + x2 + x3, family = binomial(), data = dat) 
      
      Marginal estimates:
                     estimate  std.err       z ci.lower ci.upper conf.level   p.value
      mean 0         0.363422 0.034587 10.5075 0.295633  0.43121       0.95 < 2.2e-16
      mean 1         0.537776 0.040479 13.2852 0.458438  0.61711       0.95 < 2.2e-16
      rd 1 vs 0      0.174354 0.052808  3.3016 0.070852  0.27786       0.95 0.0009612
      log(rr) 1 vs 0 0.391878 0.120363  3.2558 0.155971  0.62779       0.95 0.0011307
      log(or) 1 vs 0 0.711936 0.219245  3.2472 0.282224  1.14165       0.95 0.0011654
                        
      mean 0         ***
      mean 1         ***
      rd 1 vs 0      ***
      log(rr) 1 vs 0 ** 
      log(or) 1 vs 0 ** 
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

---

    Code
      print(as_conditional(res))
    Output
      Augmented Inverse Probability Weight Estimator
      Estimand: ATO 
      Effects: conditional (outcome model) 
      
      Weight Estimator:
        Call: glm(formula = z ~ x1 + I(x1^2) + x2 + x3, family = binomial(), 
          data = dat) 
      
      Outcome Model (unweighted):
        Call: glm(formula = yb ~ z + x1 + x2 + x3, family = binomial(), data = dat) 
      
      Conditional estimates (outcome model):
                   Estimate Std. Error z value  Pr(>|z|)    
      (Intercept) -0.449835   0.222654 -2.0203 0.0433494 *  
      z            0.744264   0.225242  3.3043 0.0009522 ***
      x1           0.353425   0.116682  3.0290 0.0024540 ** 
      x2          -0.539472   0.215707 -2.5010 0.0123860 *  
      x3b          0.092455   0.258463  0.3577 0.7205585    
      x3c          0.026641   0.266738  0.0999 0.9204415    
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# an aipw result with an undefined ratio prints its missing rows

    Code
      print(aipw_tidiers_na_fit())
    Output
      Augmented Inverse Probability Weight Estimator
      Estimand: ATE 
      Effects: marginal (population-averaged) 
      
      Weight Estimator:
        Call: glm(formula = z ~ x, family = binomial(), data = dat) 
      
      Outcome Model (unweighted):
        Call: glm(formula = yb ~ z + x, family = binomial(), data = dat) 
      
      Marginal estimates:
                       estimate    std.err       z  ci.lower ci.upper conf.level
      mean 0         -0.0011669  0.0109320 -0.1067 -0.022593 0.020259       0.95
      mean 1          0.1699416  0.0342034  4.9686  0.102904 0.236979       0.95
      rd 1 vs 0       0.1711085  0.0363404  4.7085  0.099883 0.242334       0.95
      log(rr) 1 vs 0         NA         NA      NA        NA       NA       0.95
      log(or) 1 vs 0         NA         NA      NA        NA       NA       0.95
                       p.value    
      mean 0             0.915    
      mean 1         6.745e-07 ***
      rd 1 vs 0      2.496e-06 ***
      log(rr) 1 vs 0        NA    
      log(or) 1 vs 0        NA    
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

