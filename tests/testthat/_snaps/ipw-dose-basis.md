# a basis fit announces the reading it reports

    Code
      res <- ipw(fx$ps_mod, fx$outcome_mod, .data = dat)
    Message
      i `ipw()` reports only the conditional reading because the exposure enters `outcome_mod` through more than one design column, as a spline or a polynomial does.
      i With a nonlinear dose-response, no single coefficient is the effect of the exposure, so there is no marginal effect to report.
      i Use the marginaleffects package to marginalize over the dose: `avg_slopes()` for slopes, `avg_comparisons()` for contrasts, and `avg_predictions()` for causal dose-response functions. See <https://marginaleffects.com/chapters/interactions.html>.
      i Set `effects = "conditional"` to silence this message.

# a basis fit refuses the marginal reading

    Code
      expr
    Condition <propensity_ipw_effects_error>
      Error in `ipw()`:
      ! `ipw()` reports only the conditional reading because the exposure enters `outcome_mod` through more than one design column, as a spline or a polynomial does.
      x `effects = "marginal"` is not available for this model.
      i With a nonlinear dose-response, no single coefficient is the effect of the exposure, so there is no marginal effect to report.
      i Use the marginaleffects package to marginalize over the dose: `avg_slopes()` for slopes, `avg_comparisons()` for contrasts, and `avg_predictions()` for causal dose-response functions. See <https://marginaleffects.com/chapters/interactions.html>.
      i Use `effects = "conditional"` or omit `effects`.

# the refusal without .data names the exposure and the remedy

    Code
      expr
    Condition <propensity_columns_exist_error>
      Error in `ipw()`:
      ! "e" not found in `model.frame(outcome_mod)`.
      x The frame holds `poly(e, 2)` instead, which is a term built from it.
      i The outcome model may have transformations in the formula, and a model frame records the term rather than the variables inside it.
      i Please specify `.data`

# a transformed dose prints, tidies, and pools under its coefficient's name

    Code
      print(res)
    Output
      Inverse Probability Weight Estimator
      Estimand: ATE 
      Effects: marginal (population-averaged) 
      
      Weight Estimator:
        Call: lm(formula = stats::reformulate(ps_rhs, response = "e"), data = dat) 
      
      Outcome Model:
        Call: lm(formula = fmla, data = dat, weights = wts) 
      
      Marginal estimates:
                  estimate  std.err      z ci.lower ci.upper conf.level   p.value    
      coef I(e^2) 0.283819 0.047792 5.9386  0.19015  0.37749       0.95 2.874e-09 ***
      ---
      Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

# the mixed-term refusal names the term and the way out

    Code
      expr
    Condition <propensity_ipw_msm_error>
      Error in `ipw()`:
      ! `ipw()` requires a marginal structural model whose exposure terms read the exposure alone.
      x `poly(e, 2):x1` is not a term of "e" alone.
      i A term reading anything else contributes a coefficient that depends on what it reads, so there is no one effect for a row to report.
      i A term reading the exposure alone is admitted however it is written, so a curve such as `e + I(e^2)` reports one row per coefficient.
      i Read the full coefficient vector from the returned fit object for a model whose coefficients `ipw()` cannot report as effects.

