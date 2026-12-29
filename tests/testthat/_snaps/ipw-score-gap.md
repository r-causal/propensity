# ipw() names a joint component's numerator model that stopped short

    Code
      out <- ipw(models, om)
    Condition <propensity_ipw_convergence_warning>
      Warning in `ipw()`:
      The coefficients of the numerator model of `g` do not solve its own estimating equations.
      x The numerator model of `g`, a <multinom> fit, is about <gap> standard errors from the solution.
      x `ipw()`'s estimates and outcome model coefficients differ from the values computed from `outcome_mod` by up to <move> standard errors.
      i `ipw()` solves the estimating equations of every model and estimate together and reports that solution, the M-estimator. The weights in that solution are not the ones `outcome_mod` was fit with.
      i Refit a <multinom> model with a tighter tolerance and a higher iteration limit, for example `nnet::multinom(..., reltol = 1e-12, maxit = 1000)`. If a covariate is far from zero relative to its spread, center and scale it before refitting, since a tighter tolerance alone may not be enough.
      i Then rebuild the weights and refit the outcome model.

# ipw() warns for a multinomial fit at its defaults with a covariate far from zero

    Code
      out <- ipw(ps, om)
    Condition <propensity_ipw_convergence_warning>
      Warning in `ipw()`:
      The coefficients of `wt_mod` do not solve its own estimating equations.
      x `wt_mod`, a <multinom> fit, is about <gap> standard errors from the solution.
      x `ipw()`'s estimates and outcome model coefficients differ from the values computed from `outcome_mod` by up to <move> standard errors.
      i `ipw()` solves the estimating equations of every model and estimate together and reports that solution, the M-estimator. The weights in that solution are not the ones `outcome_mod` was fit with.
      i Refit a <multinom> model with a tighter tolerance and a higher iteration limit, for example `nnet::multinom(..., reltol = 1e-12, maxit = 1000)`. If a covariate is far from zero relative to its spread, center and scale it before refitting, since a tighter tolerance alone may not be enough.
      i Then rebuild the weights and refit the outcome model.

# ipw() names the component of a joint treatment that stopped short

    Code
      out <- ipw(models, om)
    Condition <propensity_ipw_convergence_warning>
      Warning in `ipw()`:
      The coefficients of `g` do not solve its own estimating equations.
      x `g`, a <multinom> fit, is about <gap> standard errors from the solution.
      x `ipw()`'s estimates and outcome model coefficients differ from the values computed from `outcome_mod` by up to <move> standard errors.
      i `ipw()` solves the estimating equations of every model and estimate together and reports that solution, the M-estimator. The weights in that solution are not the ones `outcome_mod` was fit with.
      i Refit a <multinom> model with a tighter tolerance and a higher iteration limit, for example `nnet::multinom(..., reltol = 1e-12, maxit = 1000)`. If a covariate is far from zero relative to its spread, center and scale it before refitting, since a tighter tolerance alone may not be enough.
      i Then rebuild the weights and refit the outcome model.

# ipw() names every model that stopped short in one warning

    Code
      out <- ipw(ps, om)
    Condition <propensity_ipw_convergence_warning>
      Warning in `ipw()`:
      The coefficients of `wt_mod` and `stabilize` do not solve their own estimating equations.
      x `wt_mod`, a <glm> fit, is about <gap> standard errors from the solution.
      x `stabilize`, a <glm> fit, is about <gap> standard errors from the solution.
      x `ipw()`'s estimates and outcome model coefficients differ from the values computed from `outcome_mod` by up to <move> standard errors.
      i `ipw()` solves the estimating equations of every model and estimate together and reports that solution, the M-estimator. The weights in that solution are not the ones `outcome_mod` was fit with.
      i Refit a <glm> model with a tighter tolerance and a higher iteration limit, for example `glm(..., control = glm.control(epsilon = 1e-12, maxit = 100))`.
      i Then rebuild the weights and refit the outcome model.

# ipw() warns when a robust dose model stopped short

    Code
      out <- ipw(ps, om)
    Condition <propensity_ipw_convergence_warning>
      Warning in `ipw()`:
      The coefficients of `wt_mod` do not solve its own estimating equations.
      x `wt_mod`, an <rlm> fit, is about <gap> standard errors from the solution.
      x `ipw()`'s estimates and outcome model coefficients differ from the values computed from `outcome_mod` by up to <move> standard errors.
      i `ipw()` solves the estimating equations of every model and estimate together and reports that solution, the M-estimator. The weights in that solution are not the ones `outcome_mod` was fit with.
      i Refit an <rlm> model with a tighter tolerance and a higher iteration limit, for example `MASS::rlm(..., acc = 1e-10, maxit = 200)`.
      i Then rebuild the weights and refit the outcome model.

