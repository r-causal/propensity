# a focal arm whose outcome never varies is on the boundary in any row order

    Code
      writeLines(message)
    Output
      The "log(or)" effect is undefined for this fit and is reported as missing.
      x The augmented risk at exposure level "1" is 1, on the boundary of (0, 1).
      i A risk of 0 usually means that none of the units the mean is taken over had the event, and a risk of 1 that all of them did.
      i The other effects are reported with their standard errors.

---

    Code
      writeLines(message)
    Output
      The "log(rr)" and "log(or)" effects are undefined for this fit and are reported as missing.
      x The augmented risk at exposure level "0" is 0, on the boundary of (0, 1).
      i A risk of 0 usually means that none of the units the mean is taken over had the event, and a risk of 1 that all of them did.
      i The other effects are reported with their standard errors.

# an arm whose outcome never varies reports its collapsed standard errors as such

    Code
      writeLines(conditionMessage(component))
    Output
      Some coefficients of the fitted models have no reliable standard error.
      x `outcome_mod`: the variance of "(Intercept)" and "z" can't be computed reliably, so their rows and columns of `vcov()`, and their standard errors in the conditional reading, are reported as missing.
      i The standard errors in the estimates table are checked separately: two neighboring step sizes agree on each of them to within about half a percent. That is a check that the steps agree, not a bound on the error.
      i The usual causes are a coefficient driven toward infinity, as the outcome model's is for an exposure group whose outcome never varies, and a covariate or an outcome far from zero compared with its spread.

---

    Code
      writeLines(conditionMessage(component))
    Output
      Some coefficients of the fitted models have no reliable standard error.
      x `outcome_mod`: the standard error of "z" is zero, or so small beside the model's coefficients that the test statistic and the interval built from it carry no information.
      i The standard errors in the estimates table are checked separately: two neighboring step sizes agree on each of them to within about half a percent. That is a check that the steps agree, not a bound on the error.
      i The usual causes are a coefficient driven toward infinity, as the outcome model's is for an exposure group whose outcome never varies, and a covariate or an outcome far from zero compared with its spread.

