# ipw() warns for a multinomial fit at its defaults with a covariate far from zero

    Code
      out <- ipw(ps, om)
    Condition <propensity_ipw_convergence_warning>
      Warning in `ipw()`:
      The coefficients of `wt_mod` do not solve the estimating equations that model was fit by.
      x `wt_mod`, a <multinom> fit, is about <gap> standard errors from the coefficients that do.
      i `ipw()` solves the propensity score model, the outcome model, and the effects as one system and reports that solution, which is the M-estimator. Its estimates can differ from the coefficients of the weighted outcome model.
      i Refit a <multinom> model with a tighter tolerance and more iterations, for example `nnet::multinom(..., reltol = 1e-12, maxit = 1000)`. If a covariate is far from zero relative to its spread, center and scale it first: `nnet::multinom()` may not reach the solution at any tolerance otherwise.
      i Then rebuild the weights and refit the outcome model.

# ipw() names the component of a joint treatment that stopped short

    Code
      out <- ipw(models, om)
    Condition <propensity_ipw_convergence_warning>
      Warning in `ipw()`:
      The coefficients of `g` do not solve the estimating equations that model was fit by.
      x `g`, a <multinom> fit, is about <gap> standard errors from the coefficients that do.
      i `ipw()` solves the propensity score model, the outcome model, and the effects as one system and reports that solution, which is the M-estimator. Its estimates can differ from the coefficients of the weighted outcome model.
      i Refit a <multinom> model with a tighter tolerance and more iterations, for example `nnet::multinom(..., reltol = 1e-12, maxit = 1000)`. If a covariate is far from zero relative to its spread, center and scale it first: `nnet::multinom()` may not reach the solution at any tolerance otherwise.
      i Then rebuild the weights and refit the outcome model.

# ipw() names every model that stopped short in one warning

    Code
      out <- ipw(ps, om)
    Condition <propensity_ipw_convergence_warning>
      Warning in `ipw()`:
      The coefficients of `wt_mod` and `stabilize` do not solve the estimating equations those models were fit by.
      x `wt_mod`, a <glm> fit, is about <gap> standard errors from the coefficients that do.
      x `stabilize`, a <glm> fit, is about <gap> standard errors from the coefficients that do.
      i `ipw()` solves the propensity score model, the outcome model, and the effects as one system and reports that solution, which is the M-estimator. Its estimates can differ from the coefficients of the weighted outcome model.
      i Refit a <glm> model with a tighter tolerance and more iterations, for example `glm(..., control = glm.control(epsilon = 1e-12, maxit = 100))`.
      i Then rebuild the weights and refit the outcome model.

# ipw() warns when a robust dose model stopped short

    Code
      out <- ipw(ps, om)
    Condition <propensity_ipw_convergence_warning>
      Warning in `ipw()`:
      The coefficients of `wt_mod` do not solve the estimating equations that model was fit by.
      x `wt_mod`, an <rlm> fit, is about <gap> standard errors from the coefficients that do.
      i `ipw()` solves the propensity score model, the outcome model, and the effects as one system and reports that solution, which is the M-estimator. Its estimates can differ from the coefficients of the weighted outcome model.
      i Refit an <rlm> model with a tighter tolerance and more iterations, for example `MASS::rlm(..., acc = 1e-10, maxit = 200)`.
      i Then rebuild the weights and refit the outcome model.

