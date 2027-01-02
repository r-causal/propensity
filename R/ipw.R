#' Inverse Probability Weighted Estimation
#'
#' @description
#' `ipw()` is a bring-your-own-model (BYOM) inverse probability weighted
#' estimator for causal inference. You supply a fitted propensity score model
#' and a fitted weighted outcome model; `ipw()` computes causal effect estimates
#' with standard errors that correctly account for the two-step estimation
#' process.
#'
#' `ipw()` supports binary, categorical, and continuous exposures. For a binary
#' or categorical exposure, a binary outcome returns the risk difference, log
#' risk ratio, and log odds ratio, and a continuous outcome returns the
#' difference in means. A continuous exposure is supplied through an
#' [stats::lm()] or gaussian [stats::glm()] propensity score model with a
#' weighted marginal structural outcome model whose link is identity, logit, or
#' log, and `ipw()` reports the single exposure coefficient of that model. A
#' [MASS::rlm()] fit with one of the psi functions MASS supplies and an
#' [mgcv::gam()] fit of a gaussian family are read as the equations their own
#' coefficients solve. All other subclasses raise an error. For a binary
#' exposure, `ipw()` also supports a binomial [mgcv::gam()] propensity score
#' model and uses its penalized score.
#'
#' @param wt_mod The weighting object: a fitted propensity score model that
#'   produced the weights, typically a logistic regression of class
#'   [stats::glm()] with the exposure as the left-hand side of the formula.
#'   `ipw()` is an S3 generic that dispatches on this object. The left-hand side
#'   must be the exposure column itself, for every exposure type: a matrix
#'   response such as `cbind(successes, failures)` and a transformed response
#'   such as `log(a)` or `factor(z)` both error, because `ipw()` reads the
#'   exposure's name from that expression. Compute a transformed exposure into
#'   its own column and fit `wt_mod` on that column.
#' @param outcome_mod A fitted weighted outcome model of class [stats::glm()]
#'   or [stats::lm()], with the outcome as the dependent variable and
#'   propensity score weights supplied via the `weights` argument. The weights
#'   should be created with a propensity weight function such as [wt_ate()].
#'   Supported outcome models are an [stats::lm()], a gaussian
#'   [stats::glm()] with an identity link, and a binomial or quasibinomial
#'   [stats::glm()] with a logit, probit, cloglog, log, or identity link; any
#'   other family (such as poisson or Gamma), an unsupported link (such as
#'   cauchit), or a non-identity gaussian link errors. A factor or logical
#'   outcome response is
#'   converted to `0`/`1` following glm's coding (the first factor level is the
#'   failure, every other level is the success).
#' @param .data A data frame containing the exposure, outcome, and covariates.
#'   When the weights were stabilized on a fitted numerator model, it must also
#'   contain the columns that model reads, since its design is rebuilt from
#'   `.data` alongside the others.
#'   If `NULL` (the default), `ipw()` extracts data from the model objects.
#'   Supply `.data` explicitly if the outcome model formula contains
#'   transformations that prevent extraction of the exposure variable from
#'   [stats::model.frame()], or if the propensity score model cannot reconstruct
#'   its design (for example, fit with `model = FALSE` with the fitting data no
#'   longer available); `ipw()` then rebuilds the propensity design from `.data`.
#'   `.data` must be the data the models were fit to. It must have one row per
#'   observation the models were fit to, and each column must carry the type its
#'   model was fit on: a column fit as a factor may also be supplied as character
#'   or as an ordered factor, since every design rebuilt from `.data` is rebuilt
#'   under the levels the fit recorded, but a factor supplied as numeric, or a
#'   numeric supplied as a factor or a logical, errors. A row count or a column
#'   type that disagrees with the fitted models errors rather than rebuilding a
#'   design the models were not fit to.
#'
#'   The levels a categorical column declares are its fit's to decide, so a
#'   column re-leveled after fitting is rebuilt in the fitted order, and one that
#'   declares a level no observation carries rebuilds the fitted design, since
#'   the fits drop unused levels themselves. A value the fit never saw has no
#'   coefficient to multiply and errors. The exposure column and the outcome
#'   model's response are read rather than rebuilt, and both are rejected when
#'   the order they declare contradicts the fit: `ipw()` treats the second level
#'   of a binary exposure as the exposed group, and codes a factor response as an
#'   indicator for its non-first levels, so either one re-leveled the other way
#'   describes the opposite contrast.
#'
#'   Supplying `.data` also decides how a term that transforms the exposure is
#'   handled. The counterfactual designs are built by setting the exposure column
#'   to each level in turn and rebuilding the outcome design from `.data`, so a
#'   term such as `as.numeric(a == "c")`, `I(z^2)`, or `factor(z)` is
#'   re-evaluated at the level being set rather than held at its observed value,
#'   and such a model is g-computation on the model as specified. Without
#'   `.data` there is nothing to re-evaluate: the designs come from the outcome
#'   model's own model frame, which holds each such term at the values it was fit
#'   on. A term that has to derive the exposure's levels from the values it sees,
#'   such as `factor(a)`, is therefore rejected on that route, with `.data` named
#'   as the remedy.
#'
#'   The models and `.data` are read together unit by unit, so they have to
#'   describe the same units in the same order. Without `.data`, the variables
#'   the propensity score model and the outcome model both hold, the exposure
#'   among them, are compared row by row, and two fits that disagree, such as an
#'   outcome model fit to the rows sorted or shuffled, error with class
#'   `propensity_ipw_rows_mismatch_error`. With `.data`, its outcome and the
#'   outcome model's predictions rebuilt from it are compared with the fit row
#'   by row, and a `.data` in another order errors with class
#'   `propensity_ipw_data_mismatch_error`. Numbers are compared to a relative
#'   tolerance of `1e-10`, read against no less than a hundredth of the
#'   column's largest magnitude, and predictions against the size of the terms
#'   they sum, so a round trip through text does not count as a difference,
#'   nor do columns such as `poly()` or `splines::ns()` computed again from the
#'   round-tripped values. A covariate coded one way in one fit and another way
#'   in the other is the same covariate when the two codings are a strictly
#'   monotone function of each other, such as a centered or rescaled number,
#'   or, where its values repeat, pair one to one, such as a relabeled factor.
#'   The exposure is held to more, since each counterfactual design sets it to
#'   one of its levels and every route has to read that level as the same arm:
#'   the outcome model's exposure has to hold the same values, the same levels
#'   under other labels in the same order, or, for a factor, character, or
#'   logical exposure, the 0 and 1 that indicate its second level. For a
#'   binary exposure, one coded 1 and 2, or -1 and 1, against 0 and 1 is
#'   refused, with or without `.data`, and so is a factor whose levels are in
#'   another order in each fit, unless `.data` supplies the exposure as the
#'   propensity score model codes it, when the levels are read by their
#'   labels. These codings are the ones M-estimation reads; the joint route's
#'   rule is given under **Joint exposures**. An outcome model that holds the
#'   propensity score model's labels on other arms, such as factors on `"a"`
#'   and `"b"` with the arms swapped, is refused on every route. For each
#'   exposure level, the counterfactual designs write the value the outcome
#'   model holds on that level's rows, so the contrasts in force when `ipw()`
#'   is called do not change the result.
#'   The linearization and the robust diagnostic predict from the outcome model
#'   at the propensity score model's exposure values, so they require the same
#'   exposure type and the same levels in both fits, and refuse any other
#'   coding with class `propensity_ipw_exposure_error`.
#'
#'   When the outcome model dropped rows the propensity score model kept, as a
#'   missing outcome does, the propensity score model's equations were solved
#'   over rows the analysis has no outcome for. `se_method = "linearization"`
#'   then reads those equations over every row the model was fit to and the
#'   mean equations over the rows with an outcome, which is the stacked
#'   sandwich of the two fits as they were made; `.data` has to hold every row
#'   the propensity score model was fit to, or the call errors with class
#'   `propensity_ipw_data_error`. `se_method = "mestimation"` refuses such a
#'   pair with class `propensity_ipw_rows_mismatch_error`, since solving the
#'   propensity score equations again over the rows with an outcome would
#'   estimate another model than the one the weights came from; use
#'   linearization for a binary exposure under unstabilized `ate`, `att`,
#'   `ato`, or `atm` weights, or refit the propensity score model on the rows
#'   the outcome model uses. It refuses a propensity score model fit to fewer
#'   rows than the outcome model the same way, as weights predicted for rows
#'   that model never read leave, and both refusals are made with or without
#'   `.data`. Linearization refuses that second pair as well, with the same
#'   class, since it would read the propensity score equations over rows the
#'   model never read and report standard errors that are too small.
#'   Linearization and the robust diagnostic need `.data` to say which rows the
#'   outcome model kept; the robust diagnostic then reads the outcome model's
#'   rows alone.
#' @param .by A single unquoted variable naming a modifier to report effects
#'   within, or `NULL` (the default) to report the effect for the sample as a
#'   whole and nothing else. The variable is looked up in `.data` when you
#'   supply one and in the outcome model's own model frame otherwise, and it
#'   must be a factor or a character vector with no missing values. The result
#'   then reports the effects it reports without `.by`, keyed by the group
#'   `"overall"`, followed by one set within each level of the modifier and one
#'   set contrasting each level against the first, and the `estimates` frame
#'   gains a `group` column naming the subgroup each row belongs to. See
#'   **Effect modification** for what those rows estimate and what they require.
#' @param .cluster The cluster each observation belongs to, for cluster-robust
#'   standard errors, or `NULL` (the default) to treat the observations as
#'   independent. Supply a column, unquoted, as a string, or as a string held
#'   in a variable, or supply a vector with one value per observation. A column
#'   is looked up where `.by` looks up its modifier: in `.data` when you supply
#'   one, and in the outcome model's model frame otherwise, so a cluster
#'   variable that neither model uses needs `.data` or the vector form.
#'
#'   A vector may have one value per observation the models were fit to, one
#'   per row of the data the outcome model was given, or one per row of
#'   `.data`. In the last two cases, the values for rows the models did not
#'   use, such as rows dropped for missing values, are dropped. Under
#'   `se_method = "linearization"` with `.data` supplied, where the propensity
#'   score model used rows the outcome model dropped, the observations are
#'   every row the propensity score model was fit to, so a vector must match
#'   that model's rows, the rows it was given, or the rows of `.data`, rather
#'   than the outcome model's.
#'
#'   The cluster must have no missing values on the observations the models
#'   were fit to and must identify at least two clusters. Every standard error
#'   method supports it and applies the CR1 small-sample correction, except for
#'   a continuous exposure, whose clustered standard errors are
#'   delete-one-cluster standard errors; see **Continuous propensity score
#'   models**.
#'   Intervals and p-values, for marginal and conditional estimates alike, use
#'   the t distribution with one fewer degree of freedom than there are
#'   clusters; see **Clustered data**.
#'
#'   A propensity score model with a fixed effect for a cluster in which every
#'   unit has the same exposure is refused whether or not `.cluster` is
#'   supplied; see **Clustered data**.
#' @param estimand A character string specifying the causal estimand: one of
#'   `"ate"`, `"att"`, `"atu"`, `"atm"`, `"ato"`, `"entropy"`, or
#'   `"dose_overlap"`. The available estimands depend on the exposure type: a
#'   binary or categorical exposure supports the first six, while a continuous
#'   exposure supports `"ate"`, `"ato"`, and `"dose_overlap"`. For a
#'   categorical exposure, `"att"` and `"atu"` require a focal level (see
#'   `.focal_level`). See the **Estimands** section for the full support matrix.
#'   If `NULL`, the estimand is inferred from the weights in `outcome_mod`, which
#'   requires weights created with a propensity weight function such as
#'   [wt_ate()].
#' @param ps_link `r lifecycle::badge("deprecated")` A character string
#'   specifying the link function used in the propensity score model: `"logit"`,
#'   `"probit"`, or `"cloglog"`. The link is always read from `wt_mod`, so
#'   `ps_link` can only restate what the fitted model already supplies and can
#'   simply be dropped. Supplying it warns.
#'
#'   The argument applies only to a binomial [stats::glm()] propensity score
#'   model on the binary path. A multinomial or continuous propensity score
#'   model has no link for `ps_link` to override, so a non-`NULL` value errors
#'   on both of those paths; leave it `NULL` there. `ps_link` cannot name a link
#'   other than the one `wt_mod` was fit with: `se_method = "linearization"`
#'   and `se_method = "robust"` error, and `se_method = "mestimation"` reports
#'   the resulting weights as inconsistent with the propensity score model.
#' @param conf_level Confidence level for intervals. Default is `0.95`.
#' @param se_method Method for standard error estimation. `"mestimation"` (the
#'   default) stacks the propensity score, outcome, and estimand estimating
#'   equations and returns the empirical sandwich variance. `"linearization"`
#'   uses the influence-function linearization of Kostouraki et al. (2024).
#'   Both account for the uncertainty of estimating the propensity scores.
#'
#'   `"robust"` does not, and is a diagnostic rather than an inference. It is
#'   the linearization route with the correction for having estimated the
#'   propensity score dropped, so it reports the sandwich the weighted outcome
#'   model computes for itself: the delta-method reading of
#'   `sandwich::vcovHC(outcome_mod, type = "HC0")`, exactly. For a continuous
#'   exposure it is the delete-one form of that sandwich: \eqn{(n - 1) / n}
#'   times HC3 without clusters, and the delete-one-cluster form with them.
#'   Ignoring that the
#'   weights were estimated can move the standard error in either direction: for
#'   the `ate` with a correctly specified propensity score model fit by maximum
#'   likelihood it is conservative, while for the `att`, `ato`, and `atm` it can
#'   be too small or too large. This is offered for reading beside one of the
#'   other two rather than in place of it. A result fit this
#'   way says so when printed and marks the tables it coerces to; see
#'   **Standard errors as a diagnostic** below.
#'
#'   Which exposure types support which: `"mestimation"` supports every one of
#'   them; `"linearization"` supports a binary exposure alone; `"robust"`
#'   supports a binary exposure and a continuous one. For a continuous
#'   exposure it is available with `"ate"` and `"ato"` weights and not with
#'   `"dose_overlap"` weights, whose fit has only the conditional reading;
#'   those error with class `propensity_ipw_se_method_unavailable_error`. A
#'   categorical exposure supports sandwich standard errors for every fit it
#'   accepts. The same holds for a binary exposure, except when `ipw()` cannot
#'   reconstruct the penalized score of a binomial [mgcv::gam()] fit; see
#'   **Additive propensity score models for a binary exposure** below. For a
#'   continuous exposure, `ipw()` computes no sandwich standard error for
#'   weights built with a `"kernel"` density, or for a [MASS::rlm()] or
#'   [mgcv::gam()] fit whose score it cannot write into the stacked equations,
#'   and rejects them. See **Continuous propensity score models** below.
#'
#'   For a binary exposure, `"linearization"` and `"robust"` support only an
#'   outcome model of the exposure alone, fit with an intercept; a
#'   covariate-adjusted outcome model requires `"mestimation"`. For a continuous
#'   exposure with `"ate"` or `"ato"` weights, `"robust"` accepts the outcome
#'   models `"mestimation"` accepts, except those with more than one exposure
#'   coefficient. For a binary or categorical exposure, every
#'   method requires an outcome model that can represent a baseline, so a
#'   numeric no-intercept coding such as `y ~ z - 1` errors on any of them. The
#'   standard errors of the conditional reading described under `effects`
#'   require `"mestimation"` as well: the linearization and robust routes store
#'   the outcome model unwrapped, so [stats::vcov()], [stats::confint()], and
#'   [`tidy()`][tidy.ipw()] refuse `effects = "conditional"` there with a
#'   classed error rather than reporting the covariance the outcome model
#'   computed for itself.
#' @param effects The presentation mode the result records, either `"marginal"`
#'   (the default) or `"conditional"`. The marginal reading reports the
#'   population-averaged causal contrasts; the conditional reading reports the
#'   outcome model's coefficient surface. Both surfaces are computed whichever
#'   mode is named, so the argument settles which one the result presents and
#'   nothing else. [causalgenerics::as_marginal()] and
#'   [causalgenerics::as_conditional()] move a result between the two readings
#'   afterwards, and the accessors take an `effects` argument of their own for a
#'   single call.
#'
#'   Two kinds of fit have a single reading rather than two. A continuous
#'   exposure entering `outcome_mod` through more than one design column, such
#'   as a `poly()` or spline dose response, has no coefficient that is the
#'   effect of the exposure, because a curve has a different slope at every
#'   dose. A fit with `"dose_overlap"` weights has none either, even with a
#'   single dose coefficient, because the population those weights target
#'   changes with the dose. `ipw()` records the conditional reading for such a
#'   fit and, unless `effects` is named, reports it once in a message. It
#'   refuses `effects = "marginal"` itself with an error of class
#'   `propensity_ipw_effects_error`, and the result declares the conditional
#'   reading as the only one it supports, so the accessors refuse it from the
#'   result class with an error of class
#'   `causalgenerics_unsupported_reading_marginal`. See **Effect measures**
#'   below.
#'
#'   The covariance the conditional reading reports is the outcome block of the
#'   jointly estimated sandwich, which every route that stacks estimating
#'   equations attaches to the outcome model it stores:
#'   `se_method = "mestimation"` for a binary exposure, the categorical and
#'   joint routes, which run on M-estimation alone, and the continuous route
#'   under that method. A linearization or robust fit stacks no system and
#'   records no covariance of either kind, so [stats::vcov()] and
#'   [stats::confint()] error on its conditional reading, and printing it writes
#'   the coefficients under a note saying the standard errors are not reported
#'   rather than beside the ones the outcome model computed for itself.
#' @param ... These dots are for future extensions and must be empty. They
#'   separate the two models from the remaining arguments, which must therefore
#'   be supplied by name. Anything left in them, such as a `.data` argument
#'   given by position or a misspelled argument name, errors.
#'
#' @details
#' # Workflow
#'
#' `ipw()` is designed around a three-step workflow:
#'
#' 1. Fit a propensity score model (e.g., logistic regression of exposure on
#'    confounders).
#' 2. Calculate propensity score weights for your estimand (e.g., [wt_ate()])
#'    and fit a weighted outcome model.
#' 3. Pass both models to `ipw()` to obtain causal effect estimates with
#'    correct standard errors.
#'
#' You are responsible for specifying and fitting both models. `ipw()` handles
#' the variance estimation.
#'
#' # Estimands
#'
#' The available estimands depend on the exposure type:
#'
#' | Estimand    | Binary | Categorical             | Continuous |
#' |-------------|:------:|:-----------------------:|:----------:|
#' | `"ate"`     | yes    | yes                     | yes        |
#' | `"att"`     | yes    | yes (needs focal level) | no         |
#' | `"atu"`     | yes    | yes (needs focal level) | no         |
#' | `"atm"`     | yes    | yes                     | no         |
#' | `"ato"`     | yes    | yes                     | yes        |
#' | `"entropy"` | yes    | yes                     | no         |
#' | `"dose_overlap"` | no | no                   | yes        |
#'
#' A continuous exposure supports `"ate"`, `"ato"`, and `"dose_overlap"`; any
#' other request errors. Overlap weights for a dose are those [wt_ato()]
#' builds, which trim a share `alpha` of the doses from each end and record the
#' dose range that leaves; `ipw()` reads the range from that record, so weights
#' without it are refused (see **Continuous propensity score models**).
#' Dose-overlap weights are those [wt_dose_overlap()] builds, whose target
#' population changes with the dose (see **Effect measures**). For a
#' categorical exposure, `"att"` and `"atu"` require a focal level, supplied
#' through `.focal_level` or taken from the weights (see the `multinom` method).
#'
#' A binary exposure takes no focal level: `ipw()` always treats the second
#' sorted exposure level as the exposed group, which is the second level of a
#' factor, `TRUE` for a logical, and the larger of two numeric values. Because
#' `"att"` and `"atu"` weights are mirror images of each other, weights built
#' with [wt_att()] or [wt_atu()] on the other level carry values that are
#' correct for the reversed roles, and `ipw()` rejects them rather than
#' correcting them as though the roles matched. To target the other level,
#' relevel the exposure so that it sorts second and refit both models.
#'
#' The estimand a weighted outcome model was fit for is not necessarily the one a
#' tool that averages its per-row predictions reports, so see **Standardizing
#' model predictions** in [ps_tilt()] before taking such an average of a model fit
#' for anything other than `"ate"`.
#'
#' # Effect measures
#'
#' A binary or categorical exposure reports the counterfactual mean at each
#' exposure level before the contrasts built from those means. Those rows carry
#' the effect label `"mean"` and lead the table, one per level in level order
#' with the reference level first. Each is the outcome model's prediction with
#' every unit set to that level, averaged over the sample under the estimand's
#' tilt, so a binomial outcome reports the marginal risk under each level and a
#' continuous one reports the marginal mean. Reading a risk difference beside
#' the two risks it is a difference of is what those rows are for: a difference
#' of 0.05 is a different finding at risks of 0.02 and 0.07 than at 0.50 and
#' 0.55.
#'
#' For a binary exposure, the reported measures depend on the outcome model. A
#' binary outcome ([stats::glm()] with `family = binomial()`) returns three
#' measures:
#' - `rd`: Risk difference (marginal risk in exposed minus unexposed)
#' - `log(rr)`: Log risk ratio
#' - `log(or)`: Log odds ratio
#'
#' A continuous outcome ([stats::lm()] or [stats::glm()] with
#' `family = gaussian()`) returns only the difference in means (`diff`).
#'
#' For a categorical exposure, the same measures are reported for each
#' non-reference level against the reference (first) factor level, so a K-level
#' exposure produces one block of measures per non-reference level.
#'
#' The estimates table of either exposure carries a `contrast` column naming
#' what each row is about: the level a mean row belongs to, and the pair of
#' levels a contrast row compares, written `"1 vs 0"` or `"b vs a"` in the
#' levels the models were fit on. A binary exposure names its one pair the same
#' way a categorical one names each of its several, so the two tables are read
#' alike.
#'
#' For a continuous exposure, `ipw()` reports the exposure coefficients of the
#' weighted marginal structural outcome model. With `"ate"` or `"ato"` weights,
#' how a row is named depends on the column its coefficient multiplies:
#'
#' - An exposure that enters through one column that is a straight line in the
#'   dose gives one row and no `contrast` column. The column can be the dose
#'   itself, as in `y ~ A`, or the dose shifted or scaled, as in
#'   `y ~ I(A - 5)`, `y ~ I(A / 10)`, or `y ~ scale(A)`. At an identity link its
#'   `effect` is `slope`, because the coefficient is the slope of the dose
#'   response everywhere. It is a slope per unit of that column: for `I(A / 10)`
#'   it is the change in the mean outcome for ten units of `A`, and for
#'   `scale(A)` it is the change for one standard deviation of `A`. With a joint
#'   exposure, a dose that is shifted or scaled in the formula is labeled
#'   `coef`, and only the dose itself can be labeled `slope`; see
#'   **Joint exposures** below.
#' - Any other exposure term gives one row per coefficient, with the coefficient
#'   named in the `contrast` column. That holds for a dose-response curve in
#'   several columns, such as `y ~ A + I(A^2)`, and for a single column that
#'   is not a straight line, such as `y ~ I(A^2)` or `y ~ log(A)`. At an
#'   identity link the `effect` is `coef`. A curve has a different slope at
#'   every dose, so no one of its coefficients is that slope, and the dose
#'   response can be built from `coef()` and `vcov()`.
#'
#' At a logit link the `effect` is `log(or)` and at a log link it is `log(rr)`,
#' whatever the column is, since a coefficient there is a log odds ratio or a
#' log risk ratio per unit of the column it multiplies. With `"dose_overlap"`
#' weights, described below, every exposure coefficient is labeled `coef` and
#' named in the `contrast` column, even a single coefficient of the dose itself.
#'
#' Overlap weights for a dose, built with [wt_ato()], are reported in the same
#' way. In the population they weight to, the dose is independent of the
#' covariates, the covariates are tilted toward the units every dose in the
#' range is plausible for, and the dose has its marginal distribution cut to
#' the range. The coefficients are those of the marginal structural model fit
#' to that population's dose response over the range, so at the identity link
#' the coefficient of the dose itself in `y ~ A` is the change in the mean
#' outcome per unit of dose, in the overlap population, for doses in the range.
#' A prediction from the outcome model at a dose outside the range is an
#' extrapolation. The result's `overlap` element records the trimming share
#' `alpha`, the dose range, the number of analyzed units outside the range
#' (`n_outside`), the number inside it (`n_inside`), and the effective sample
#' size of the units inside it, \eqn{(\sum w)^2 / \sum w^2} (`ess`). `print()`
#' gives the range, `alpha`, and the effective sample size out of the number of
#' units inside the range in a line under the estimand, and
#' [`glance()`][glance.ipw()] adds the columns `alpha`, `dose_lower`,
#' `dose_upper`, and `ess`.
#'
#' Dose-overlap weights, built with [wt_dose_overlap()], are reported
#' differently. The population these weights target is different at every dose:
#' among the units at dose \eqn{a}, the covariates are weighted to a
#' distribution that depends on \eqn{a}. The weighted mean outcome at each dose
#' is the mean in that dose's own population, and the marginal structural model
#' is fit to the curve those means trace. A difference between two doses on that
#' curve, or its slope, mixes the effect of the dose with the change in
#' population between the two doses, so no coefficient of it is the effect of a
#' unit of dose in one population. The covariates are also still associated with
#' the dose in the weighted sample, so a weighted correlation or a balance table
#' for these weights will report imbalance; it is there by design and is not a
#' fault.
#'
#' Dose-overlap weights adjust for the covariates only in part. The population
#' at each dose is between the study population and the units who received that
#' dose, so the curve is usually between the curve fit with [wt_ato()] weights
#' and the unweighted curve: about halfway when the covariates predict little of
#' the dose, and closer to the unweighted curve when they predict more. A gap
#' between the two weighted curves is expected when the covariates that predict
#' the dose also predict the outcome, so it is not by itself a sign of poor
#' overlap.
#'
#' Even where the outcome depends on the dose linearly, the weighted means at
#' the doses need not lie on a line, so consider a spline or a polynomial of the
#' dose, with `se_method = "mestimation"`. In `result$estimates`, every exposure
#' coefficient is reported under the `effect` label `coef`, at every link and
#' however many there are, with the `contrast` column naming the coefficient;
#' none is labeled `slope`, `log(or)`, or `log(rr)`, since each of those claims
#' an effect in one population.
#'
#' Such a fit has the conditional reading only, as a dose-basis fit does, and
#' that holds for a single dose coefficient as much as for a curve. The
#' conditional table [`tidy()`][tidy.ipw()] returns is the outcome model's
#' coefficient table: each coefficient is named in its `term` column, and it
#' has no `effect` or `contrast` column. The result declares that one reading, so
#' the marginal reading is refused wherever it is asked for, and
#' `effects = "marginal"` errors with class `propensity_ipw_effects_error`. The
#' reading is announced once when `effects` is not named. The result's `overlap`
#' element records the number of analyzed units (`n`) and their effective sample
#' size (`ess`). `print()` adds two lines under the estimand, one saying that
#' the target population changes with the dose and one giving the effective
#' sample size out of the number of units, and [`glance()`][glance.ipw()] adds
#' the column `ess`.
#'
#' Every term of the marginal structural model that reads the exposure must read
#' the exposure and nothing else. The requirement is on what a term reads rather
#' than on how it is written, so `A + I(A^2)` and `A + sin(A)` are admitted and
#' `A * x1` is not: a term reading a covariate as well contributes a coefficient
#' that depends on that covariate, and no row could name the effect it stands
#' for. Read the whole coefficient vector from the returned `fit` object for a
#' model this surface cannot report.
#'
#' A basis matrix reads the exposure alone, so `poly(A, 2)`,
#' `splines::ns(A, 3)`, and `splines::bs(A, 3)` are admitted on the same
#' footing. One such term contributes one coefficient per basis column and each
#' of them is a row, reported under `coef` at an identity link like any other
#' multi-coefficient surface. The `contrast` column names the coefficient rather
#' than the term, a distinction a basis makes and `A + I(A^2)` does not: the
#' single term `poly(A, 2)` reports the contrasts `poly(A, 2)1` and
#' `poly(A, 2)2`. A basis reading a covariate is a covariate term and
#' contributes no row, and one reading both, such as `poly(A, 2):x1`, is refused
#' with every other mixed term.
#'
#' A marginal structural model built on a basis of the exposure requires
#' `.data`. A model frame records the term rather than the variables inside
#' it, so the frame of such a fit carries the basis matrix and no column
#' holding the exposure, which is where `ipw()` reads the exposure from when
#' `.data` is absent. Omitting it errors, and the message names the exposure
#' and directs to `.data`. Supplying it does not refit the basis: the outcome
#' design is read from the fit, and a design rebuilt from `.data` is rebuilt
#' through the fitted terms object, whose `predvars` attribute records the
#' basis that term was fit with.
#'
#' Use [`as.data.frame()`][causalgenerics::new_ipw()] with
#' `exponentiate = TRUE` to obtain risk ratios and odds ratios on their natural
#' scale.
#'
#' # Effect modification
#'
#' `.by` names a modifier and asks for the effect within each of its levels
#' alongside the effect for the sample as a whole. The reported rows come in
#' four blocks, in this order:
#'
#' - the overall rows, unchanged from the fit without `.by`, the counterfactual
#'   means and then the contrasts, under the group label `"overall"`;
#' - the counterfactual mean at each exposure level within each level of the
#'   modifier, under a `"var = value"` label such as `"sex = female"`;
#' - one block of contrasts per level of the modifier, under the same labels;
#' - one block of contrasts per non-reference level against the reference level,
#'   which is the modifier's first level, under a
#'   `"var = value vs var = value"` label.
#'
#' The last block reports no means of its own. Its rows compare the effects in
#' two strata, and a difference of two effects belongs to neither stratum's
#' population, so there is no level whose mean it would be.
#'
#' A stratum's effect is g-computation restricted to that stratum: the outcome
#' model predicts each unit's outcome at each exposure level, and the
#' predictions are averaged over the units of the stratum, weighted by the
#' estimand's tilt. What a stratum row estimates is therefore the effect in that
#' stratum's own covariate distribution, and the last block is a difference of
#' two such effects. Those two populations differ whenever the covariates are
#' distributed differently across the strata, so a difference between strata is
#' a difference between two conditional effects and not, on its own, evidence
#' that the modifier changes the effect. It is the estimand's population that
#' the tilt fixes, and the modifier's stratum that the indicator fixes, and the
#' row reports the effect where those two meet: an `att` fit reports the effect
#' among the exposed units of a stratum, not among all of its units. For a
#' categorical exposure the tilt an `att` fit standardizes over is the focal
#' level's own propensity score, so a stratum row there reports the effect
#' among the units of that stratum who look like the ones assigned the focal
#' level.
#'
#' A categorical exposure already reports one contrast per non-reference level,
#' and `.by` crosses those contrasts with the strata: every block holds each
#' contrast on each reported measure, so a K-level exposure with S strata
#' reports the whole-sample block and then S + (S - 1) blocks of (K - 1)
#' contrasts, beside S blocks of K means. A row is named by three things, the
#' measure, the contrast, and the subgroup, and the `estimates` frame carries
#' `contrast` and `group` in that order after `effect`. Within a contrast block
#' the ordering is the one an ungrouped fit already uses, contrast-major and
#' measure-minor, so a contrast's measures sit together; the blocks themselves
#' run group-major.
#'
#' The stratum rows and the stratum contrasts report the risk difference and the
#' log risk ratio for a binary outcome, and the difference in means for a
#' continuous one. They report no odds ratio. An odds ratio is noncollapsible:
#' each stratum's marginal odds ratio depends on how the other risk factors for
#' the outcome are distributed within it, so two strata whose conditional odds
#' ratios are the same can report different marginal ones. The risk difference
#' and the risk ratio are collapsible, so a difference between strata on either
#' scale is not produced by that mechanism. The overall rows keep all three
#' measures.
#'
#' Three requirements apply. The modifier must be a factor or a character vector
#' with no missing values: a missing value names no subgroup, and a continuous
#' variable names no fixed set of them, so cut it into groups first. A level no
#' unit carries is dropped rather than refused, since the fits drop it too and
#' an empty stratum has no mean to standardize. Every one of the modifier's
#' remaining levels must hold every exposure level, since a stratum in which
#' nobody took one of them identifies no contrast against it and the outcome
#' model would extrapolate one from the strata that do; the remedy is a coarser
#' modifier rather than a refit. Finally, `.by` requires
#' `se_method = "mestimation"` and a binary or categorical exposure: the stratum
#' means and their contrasts are parameters of the stacked estimating equations,
#' which is what puts them in the same sandwich as everything else, and a
#' continuous exposure reports its marginal structural model's own coefficient
#' rather than a set of standardized means to modify. Each of those errors.
#'
#' An outcome model with no term reading the exposure and the modifier together
#' warns rather than errors. The stratum effects are g-computation on the model
#' as specified, so such a model forces the same effect on every stratum up to
#' the covariate distribution each one has, and the modification it reports is a
#' property of the model rather than of the data. The fit still returns.
#'
#' The weights may be stabilized on the modifier. A stabilized weight divides by
#' the propensity score and multiplies by a numerator, and the numerator may
#' condition on any variable the outcome model the effects are computed from
#' already reads, without changing what is estimated, provided that model is
#' correctly specified in the exposure and those variables; a misspecified model
#' reports coefficients that depend on the weights, numerator included. The
#' modifier is such a variable by construction, so a numerator conditioning on
#' it leaves the estimator consistent for the same stratum effects. The part of
#' the exposure's variation the modifier explains cancels between the numerator
#' and the propensity score, so the weights themselves are typically less
#' variable than under the default numerator. Whether the estimates are more
#' precise depends on the outcome model: in a model saturated in the exposure
#' and the modifier, such as `y ~ a * v`, any numerator that depends on those
#' two alone is constant within each cell and divides out, so the estimates and
#' their standard errors are the ones the unstabilized weights give.
#'
#' The converse is the constraint, and it is the reason this is a statement
#' about the model rather than a free choice. A numerator conditioning on a
#' variable the outcome model does not read changes the estimand rather than the
#' precision, because the pseudo-population it builds is one in which that
#' variable still predicts the exposure, and confounding by it remains (Robins
#' et al. 2000; Cole and Hernán 2008; Hernán and Robins 2020, Chapter 12).
#' Condition the numerator on the modifier and on nothing the model does not
#' hold. The same rule governs an
#' exposure-by-modifier interaction reported without `.by`, since what matters
#' is what the reported model reads and not which argument asked for the rows.
#'
#' Build the numerator with [wt_ate()]'s `stabilization_score`, evaluated at the
#' exposure each unit actually took; see **Stabilization** in [wt_ate()] for the
#' recipe. The sandwich treats a supplied score as a known constant, so the
#' standard errors do not account for the numerator model having been fitted.
#' The default stabilizer is estimated in the stacked system instead, which is
#' one parameter wider as a result. There is a third way: pass the fitted
#' numerator model to `stabilize` itself, a [stats::glm()] of a binary exposure
#' or an [nnet::multinom()] of a categorical one, and its own equations join the
#' stack, which is what a supplied score has none of. That accounting has
#' something to say only where the reported model is not saturated in the
#' variables the numerator reads; a numerator on a modifier the reported model
#' interacts with fully divides out of every cell, so the estimates and the
#' standard errors are the ones the unstabilized weights give.
#'
#' A stabilized fit reporting effects within the strata of a modifier, and
#' carrying the default numerator, warns with class
#' `propensity_ipw_by_stabilizer_warning` and returns: the default numerator
#' conditions on nothing, which is consistent for the same stratum effects but
#' tightens the weights by nothing the modifier explains. A numerator model the
#' caller supplied is read
#' the same way, since a fitted model carries the terms it read: one that never
#' reads the modifier warns with the same class, naming the terms it was built
#' on, and one that reads the modifier, on its own or through a transformation
#' of it, is silent. A `stabilization_score` says nothing either way, being a
#' vector of numbers that does not carry what it conditions on.
#'
#' Every reported row is a parameter of one stacked system solved on one sample,
#' so the covariance couples them: [stats::vcov()] reports nonzero entries
#' between the overall rows, the stratum rows, and the stratum contrasts, and
#' the standard error of a stratum contrast accounts for the two strata having
#' been estimated together, through the propensity score model and the outcome
#' model they share. Fitting the models separately within each stratum is a
#' different analysis: each stratum's models are fit to its units alone, so the
#' estimates generally differ from these, and a comparison between strata then
#' needs the covariance of the separate estimates, which for fits sharing no
#' units and no parameters is zero.
#'
#' # Joint exposures
#'
#' [causalgenerics::joint_exposure()] crosses two discrete treatments into one
#' categorical exposure and records the crossing on the vector. The result is a
#' factor, so `ipw()` fits it exactly as it fits any exposure over the same
#' cells. What the declaration changes is what gets reported: instead of each
#' cell against the reference cell, the result is written in the two treatments.
#'
#' - One row per cell, under the effect label `"mean"`, carrying the
#'   counterfactual risk (or mean) had everyone been set to that cell. The cell
#'   is named in the `contrast` column and the group is `"overall"`.
#' - The simple effects: each treatment's effect within a fixed level of the
#'   other, with the `contrast` naming the treatment and the level it is set to
#'   (`"a: 1 vs 0"`) and the `group` naming the level the other treatment is
#'   held at (`"e = 1"`). These include the comparisons that are not against the
#'   reference cell, which the vs-reference reporting cannot express at all.
#' - The interaction: the difference between two of the first treatment's simple
#'   effects, keyed by the two levels of the second being compared
#'   (`"e = 1 vs e = 0"`). On the risk difference scale this is the additive
#'   interaction, and on the log risk ratio scale the multiplicative one, which
#'   is the log of the ratio of the two risk ratios.
#'
#' A 2-by-2 crossing therefore reports fourteen rows for a binary outcome and
#' nine for a continuous one. The interaction is reported once, under the first
#' treatment's framing, rather than twice: interaction is symmetric in the two
#' treatments, so the difference between the first treatment's two simple
#' effects is the difference between the second treatment's two, and reporting
#' both would be one quantity under two labels.
#'
#' No odds ratio is reported on this surface. The simple effects and the
#' interaction are reported on the risk difference and log risk ratio scales,
#' which are collapsible; the cell risks are reported, and any marginal odds
#' ratio between two cells is a function of them.
#'
#' Every row is a parameter of the same stacked system, so the covariance
#' couples them: the interaction covaries with each simple effect it is built
#' from, and with each cell mean underneath those. The cell means are the
#' marginal-mean block the categorical path already estimates, and the simple
#' effects and interaction rows are contrasts over that block, so an interaction
#' equals the corresponding double difference of the cell means exactly rather
#' than to within a solver residual.
#'
#' Two restrictions apply. A declared crossing is reported for the `"ate"`
#' estimand alone: every cell mean on this surface standardizes to one
#' population, and a focal estimand standardizes each of them to a population
#' the simple effects and the interaction are not defined over, so weights built
#' for anything else error. And `.by` cannot be combined with a declared
#' crossing: effect modification of a joint intervention is a three-way
#' question, the interaction between two treatments within the levels of a
#' third variable, which this surface neither answers nor sensibly projects.
#' Either restriction is escaped the same way, by dropping the declaration with
#' `factor(x)` and reporting each cell against the reference cell.
#'
#' ## Two treatment models instead of a declared crossing
#'
#' A joint intervention can also be weighted through the sequential
#' factorization it really has, \eqn{f(A | L) f(E | A, L)}: one treatment model
#' per treatment, recorded with [joint_wt_models()], and the product of their
#' weights, built with [wt_joint()]. Pass the container as `wt_mod` and an
#' outcome model that reads both treatments as separate columns. The outcome
#' model may code each treatment in any way that gives each of its levels one
#' value of its own on that level's rows, such as `1 - a` or a factor on other
#' labels, and is refused with class `propensity_ipw_rows_mismatch_error`
#' otherwise, or when it holds a treatment model's labels on other levels.
#'
#' The reported surface is the one above, row for row and label for label: the
#' same cell means, simple effects, and interaction, under the same
#' `effect`, `contrast`, and `group` values. The two routes estimate the same
#' estimand through different models of the same propensity score, so they agree
#' as estimators rather than to the last bit, and they coincide when the two
#' parameterizations are saturated in the same covariates.
#'
#' Either treatment may have more than two levels, fit with [nnet::multinom()]
#' and weighted with categorical [wt_ate()] weights. Such a component is stacked
#' under the multinomial score its own fit solves, which reads no order into the
#' pair, so a categorical treatment sits in either position. The surface grows
#' with the crossing rather than changing shape: a 2-by-3 crossing reports
#' twenty-four rows for a binary outcome and fifteen for a continuous one, being
#' the six cell means, each treatment's simple effects within each level of the
#' other, and the first treatment's interaction against each non-reference level
#' of the second. A categorical component needs no stabilization, and a caller
#' who asks for it anyway is answered: the marginal proportions of its levels,
#' a `stabilization_score`, and a fitted [nnet::multinom()] numerator each get
#' the block described under **Stabilizing numerators, one per component**. A
#' categorical treatment may also be paired with a dose, whose vocabulary names
#' one level contrast per non-reference level; see the dose section below.
#'
#' A [nnet::multinom()] fit to two levels is a logistic regression solved by a
#' different optimizer, and it is stacked as one. [joint_wt_models()] records
#' such a component as `"categorical"`, after the model's class, but the block
#' written for it is the binomial score, the weight factor is the binary one
#' [wt_ate()] already builds from such a fit, and the pair reports the same
#' fourteen-row two-by-two surface a pair of binomial [stats::glm()] fits
#' reports.
#'
#' Prefer the two-model route when the two treatments call for different
#' adjustment sets, or when the dependence of the second treatment on the first
#' is what you want to model directly, since each treatment then gets its own
#' model and its own covariates. Prefer the declared crossing when one model over
#' the cells is the natural specification. The factorization itself is validated
#' when the container is built rather than here: [joint_wt_models()] refuses a
#' second model that does not condition on the first treatment, and a pair that
#' condition on each other.
#'
#' Both treatment models are stacked alongside the outcome model, so the weights
#' entering the outcome score are rebuilt from both propensity score blocks on
#' every evaluation and the reported standard errors account for having
#' estimated both. The same two restrictions apply: the `"ate"` estimand only,
#' and no `.by`. Standard errors come from M-estimation alone.
#'
#' ## A joint intervention with a dose
#'
#' The second treatment may be a dose rather than a second discrete treatment,
#' recorded with any of the classes the single-treatment route reads a
#' conditional density from, and weighted with a stabilized density ratio, which
#' [wt_joint()] requires of a continuous component. A dose has no cells, so
#' there is no crossing to report counterfactual risks over: the surface is the
#' marginal structural model's own coefficients, which for an identity-link
#' model are exactly the weighted fit's coefficients.
#'
#' The first treatment may be binary or categorical. What the position settles
#' is the dose: it is the second factor of the factorization, the treatment
#' whose model conditions on the other, and nothing here carries the density of
#' a first factor that is one, so a dose in the first slot and a pair of doses
#' are both refused by type with an error of class
#' `propensity_ipw_exposure_error`.
#'
#' Which of two surfaces a fit reports is decided by the marginal structural
#' model alone. A model written in bare treatment terms and fit with an
#' intercept reports the vocabulary surface below, whose rows name the treatment
#' each one varies and where it is evaluated. Every other treatment-reading
#' model reports the coefficient surface, whose rows are named after the
#' coefficients they report.
#'
#' ### The vocabulary surface
#'
#' For `y ~ a * e` with `a` binary and `e` a dose, three coefficients carry
#' causal content and each is a row:
#'
#' - the binary treatment's effect at a dose of zero, with the `contrast`
#'   naming the treatment and its levels (`"a: 1 vs 0"`) and the `group`
#'   naming where it is evaluated (`"e = 0"`);
#' - the dose's slope at the binary treatment's reference level
#'   (`"e: per unit"`, `"a = 0"`);
#' - the interaction, the change in the binary treatment's effect per unit of
#'   the dose, keyed by the one-unit step of the other treatment
#'   (`"a: 1 vs 0"`, `"e + 1 vs e"`).
#'
#' The `effect` column names the scale, keeping the vocabulary each treatment
#' type already uses: a level contrast is a `diff` and a per-unit change in the
#' dose is a `slope` under an identity link, and both are `log(or)` under a
#' logit link and `log(rr)` under a log link. An additive model, `y ~ a + e`,
#' forces one effect for the binary treatment at every dose and one slope at
#' either of its levels, so it reports two rows under the group `"overall"` and
#' no interaction.
#'
#' A categorical first treatment reports those same three readings with the
#' level contrasts run out over the levels it has: one contrast row per
#' non-reference level at a dose of zero, one slope row at the reference level,
#' and one interaction row per non-reference level. For `y ~ z * e` with `z`
#' taking `"lo"`, `"mid"`, and `"hi"`, that is five rows, in the outcome
#' design's column order:
#'
#' - `"z: mid vs lo"` at `"e = 0"` and `"z: hi vs lo"` at `"e = 0"`;
#' - `"e: per unit"` at `"z = lo"`;
#' - `"z: mid vs lo"` and `"z: hi vs lo"`, each at `"e + 1 vs e"`.
#'
#' A binary treatment is the one non-reference level of that rule rather than a
#' case of its own, so the three rows above are this surface at two levels. An
#' additive model reports the level contrasts and the slope under the group
#' `"overall"` and no interaction, K rows for K levels. Every row is one
#' coefficient of the weighted fit, so the surface grows by a row per level
#' rather than by a table of contrasts, and per-arm dose slopes, which are not
#' coefficients of this model, are built downstream from `coef()` and `vcov()`.
#' No guard here reads how thin an arm is: a level the dose model rarely sees
#' has its conditional density read far from any data, and the product weight
#' carries that as a heavy tail. Check the weights' effective sample size and
#' their spread within each level, as for any joint weight, before reading the
#' rows.
#'
#' Those three readings hold of a model that is linear in each treatment and
#' carries an intercept, and of no other, which is why such a model reports this
#' surface and no other model does. A model fit without one, written `- 1` or
#' `+ 0`, reports the coefficient surface: dropping the intercept expands a
#' factor treatment to an indicator for every level rather than for the
#' non-reference levels alone, and where the columns survive it, as a 0/1
#' numeric treatment's do, the forced zero moves what the coefficients mean
#' instead, so no row of this vocabulary would be true of the fit either way.
#'
#' The columns are read as well as the formula: a factor treatment under a
#' coding other than treatment contrasts leaves the terms bare while rescaling
#' or recentering the column, so its coefficients are no longer the effects
#' these rows name, and such a fit is refused rather than reported in this
#' vocabulary. Refit the outcome model with the treatment as an unordered factor
#' under treatment contrasts. A treatment with two levels also has a numeric
#' coding whose bare term contributes that column, 0 for the reference level and
#' 1 for the other; a treatment with more than two levels has none, so there it
#' is the unordered factor alone. The refusal belongs to this surface rather
#' than to the fit. A model the vocabulary has no reading for reports the
#' coefficient surface instead, and a model written without an intercept is one
#' such, so an ordered factor there contributes an `a.L:e` row named after the
#' column it multiplies, claiming nothing about a coding.
#'
#' An interaction of the treatment with the dose written where the dose has no
#' term of its own, as `y ~ a + a:e`, is refused here too, as is a crossing
#' carrying no treatment term either, `y ~ a:e`. R codes a factor in such an
#' interaction with one indicator per level rather than with the contrasts it
#' carries, so the design gains a reference-level column no row names and each
#' column after it holds the level before it. Write the crossing as `y ~ a * e`,
#' which gives the dose a term of its own and reports on this vocabulary.
#'
#' The dose column is read the same way, against the dose the treatment models
#' were fit to. A dose transformed in the outcome model's own formula, as
#' `I(e / 10)` or `scale(e)`, leaves that column alone and is no longer a bare
#' term, so the fit reports the coefficient surface. At an identity link its
#' coefficient is then labeled `coef`, though a fit with a single treatment and
#' `"ate"` or `"ato"` weights labels it `slope`. A dose rescaled or recentered
#' in the data after the treatment models were fit is refused on this surface
#' instead: the models have to agree on what the variable is, and the weights
#' the outcome model carries were built for the dose those models hold. Working
#' on a rescaled dose is supported either by rescaling it before every model is
#' fit or by writing the transformation into the outcome formula.
#' Neither refusal reaches the coefficient surface, which reports whatever
#' columns the model holds and names each row after its own column: a bare-term
#' model on a rescaled dose fit without an intercept, `y ~ a * e - 1`, reports
#' the coefficients and standard errors that reparameterization leaves.
#'
#' ### The coefficient surface
#'
#' A marginal structural model carrying a transformed or a basis treatment term,
#' such as `y ~ a * sin(e)`, `y ~ a + e + I(e^2) + a:e`, or
#' `y ~ a * splines::ns(e, 3)`, reports one row per treatment-reading
#' coefficient. The `contrast` column carries the coefficient name exactly as
#' the fit writes it, and there is no `group` column at all: the surface makes
#' no claim about where a row is evaluated, because for a curve there is no one
#' place. Build an interpretable dose response downstream from `coef()` and
#' `vcov()`, whose covariance between the rows is what that takes. Marginalizing
#' the curve over the observed doses is a separate estimand that this package
#' does not compute, here as on the single-treatment route: use the
#' \pkg{marginaleffects} package on the result, `avg_slopes()` for slopes,
#' `avg_comparisons()` for contrasts, and `avg_predictions()` for causal
#' dose-response functions.
#'
#' Unlike the single-treatment route, this one announces nothing and refuses
#' nothing for such a fit. There the surface a basis exposure leaves is the only
#' reading the result has, so the reading is declared; here both readings are
#' computed whatever the marginal structural model is, and `effects` is answered
#' either way.
#'
#' The `effect` label follows the outcome link, `coef` at an identity link and
#' the same `log(or)` and `log(rr)` as everywhere else. `coef` is a word of its
#' own rather than `diff` or `slope`, both of which carry an evaluated-at claim
#' on the vocabulary surface.
#'
#' ### Covariates and mixed terms
#'
#' A covariate entering on its own is admitted on either surface and contributes
#' no row, however many columns it expands to: it adjusts the marginal
#' structural model and the surface has nothing to say about its coefficient. A
#' term reading a treatment and a covariate together is refused on both, since
#' its coefficient is a change in an effect per unit of that covariate and no
#' row could name the effect it stands for. Nothing here is standardized over
#' the covariates, which is what the declared crossing does instead.
#'
#' Unlike the single-treatment route, this one needs no `.data` for a basis
#' marginal structural model. Without one, each treatment and each treatment
#' design is read off the model that owns it, so the outcome model frame is
#' never asked for a column it does not hold.
#'
#' A `.data` the caller does supply is the frame every design here is rebuilt
#' from, on the terms the single-treatment routes rebuild theirs: both treatment
#' columns, both treatment designs, each component's numerator design, and the
#' counterfactual designs are built over the rows every model read and under the
#' coding each fit recorded. A column one of those fits reads that is missing
#' from `.data` errors with class `propensity_columns_exist_error`, and one
#' supplied as another type errors with class `propensity_ipw_data_error`,
#' naming the fits that recorded it, a treatment model by the treatment it fits.
#' A set of fits made under `na.action = na.exclude` is reconciled with the
#' frame they were given by restricting `.data` to the rows they analyzed. A
#' treatment model fit to rows the outcome model dropped, as a missing outcome
#' leaves, errors with class `propensity_ipw_rows_mismatch_error`: solving its
#' equations again over the rows with an outcome would estimate another model
#' than the one the weights came from, so refit it on the rows the outcome
#' model uses.
#'
#' The dose model contributes its coefficients and the conditional scale its
#' conditional density is read at, all as parameters of the same stacked system.
#' Each component's stabilizing numerator is estimated in a block of its own;
#' see **Stabilizing numerators, one per component**.
#'
#' ### Stabilizing numerators, one per component
#'
#' Either component may be stabilized, and each component's numerator is
#' estimated in its own block of the stacked system, so the standard errors
#' account for that numerator having been fitted rather than reading it as a
#' constant. What the block holds follows what the component's weights record.
#' A binary component stabilized by the default numerator contributes the one
#' marginal proportion that numerator is, a categorical one the \eqn{k - 1} free
#' proportions its levels leave, and a dose stabilized by the default numerator
#' the exposure's two marginal moments. A component stabilized on a fitted model
#' passed to [wt_ate()]'s `stabilize` contributes that model instead: one
#' parameter per coefficient for a binary component, one run of them per
#' non-reference level for a categorical one, and for a dose one per coefficient
#' plus one for the scale its density is read at. A dose stabilized with
#' `numerator = "integrated"` is built from the dose block and the data alone and
#' contributes nothing, and an unstabilized discrete component contributes
#' nothing either.
#'
#' Those parameters are named `stab_<component>_<parameter>`, where
#' `<component>` is the name the component was recorded under in
#' [joint_wt_models()]: a joint system carries two components, and a name
#' saying only which role a parameter plays would not say whose. A categorical
#' component composes that prefix with the multinomial layout its own block
#' takes, `<level>:<term>` for a fitted numerator and the level alone for a
#' marginal one, so a treatment `z` with levels `lo`, `mid`, and `hi` reports
#' `stab_z_mid` and `stab_z_hi` for the marginal proportions and
#' `stab_z_mid:(Intercept)`, `stab_z_mid:v`, `stab_z_hi:(Intercept)`, and
#' `stab_z_hi:v` for a numerator of `v`.
#'
#' A numerator model is read through the guards its own single-treatment route
#' reads it through. A binary component's is read as an unpenalized binomial
#' fit at a logit, probit, or cloglog link; a categorical component's as an
#' [nnet::multinom()] fit that declares the treatment's levels in the order the
#' component's own model declares them; and a dose's goes through the registry
#' under **Continuous propensity score models**. A multinomial numerator fit
#' under another level order, a model of a response other than the treatment it
#' stabilizes, or one fit to a different set of observations errors with class
#' `propensity_ipw_numerator_error`; one fit with case weights errors with class
#' `propensity_ipw_ps_weights_error`. Every
#' numerator design here is one of the designs a `.data` the caller supplies
#' rebuilds, on the terms the single-treatment routes rebuild theirs, so a
#' numerator that keeps no model frame and whose fitting call can no longer be
#' evaluated errors with class `propensity_ipw_data_error` without one, and is
#' rebuilt from `.data` with one.
#'
#' Both components' numerators arrive in the same argument, one `stabilize` per
#' component, so every refusal about one names the component it was built for
#' beside that argument, `stabilize` for `z`. `wt_mod` here is the container the
#' two treatment models arrived in rather than a model anyone could refit, so a
#' refusal reading a numerator against its treatment model names that component
#' too.
#'
#' What a numerator may condition on is a statement about the reported model
#' rather than a free choice, and it is the same statement here as for a single
#' treatment. A numerator may condition on any variable the marginal structural
#' model already reads, such as a modifier `V`: when that model is correctly
#' specified in the treatments and `V`, \eqn{P(Z | V)} for a discrete treatment
#' and \eqn{f(A | V)} for a dose leave the estimator consistent for the same
#' effects and typically only tighten the weights. A numerator conditioning on a
#' variable the reported model does not read changes what is estimated rather
#' than the precision, because the pseudo-population it builds is one in which
#' that variable still predicts the treatment, and the estimates are then read
#' with `V` or not at all. Estimating the numerator changes nothing only where
#' the reported model is correctly specified in the treatments and the variables
#' the numerator reads, as a model saturated in them is: its estimating
#' equations then have mean zero whatever the numerator, so the numerator's
#' estimation adds nothing to the asymptotic variance. Where the model is
#' misspecified in them, the accounting a stacked numerator adds carries the
#' numerator's sampling error into the standard errors.
#'
#' ### The dose model and the ratio its weights are
#'
#' The dose model goes through the registry described under **Continuous
#' propensity score models**, so the classes and links this route stacks are the
#' ones the single-treatment route stacks: an [stats::lm()], a gaussian
#' [stats::glm()] fit with an identity or a log link, a [MASS::rlm()] fit with
#' one of the psi functions MASS supplies, and an [mgcv::gam()] of a gaussian
#' family read at its own penalized score. A gaussian dose model fit with
#' another link errors with class `propensity_ipw_link_error`, and a robust or
#' an additive fit whose score the system cannot write raises the same
#' conditions it raises for a single dose. The limitations of the additive route
#' are the ones listed under **Continuous propensity score models**, and they
#' apply here unchanged.
#'
#' Every score this route stacks is the unweighted one, so a component model fit
#' with prior case weights is not at the root of the block written for it and
#' errors with class `propensity_ipw_ps_weights_error`, naming the component
#' rather than the container the two models arrived in. Refit that component
#' without `weights`.
#'
#' The dose component's weights may be any ratio [wt_ate()] builds: a
#' heavier-tailed `.density`, `numerator = "integrated"`, or a single `.sigma`
#' the caller fixed. [wt_joint()] records each component's ratio on the product,
#' and the stacked system rebuilds the dose factor from that record, so what is
#' differentiated is the weight the outcome model was fit with. An integrated
#' numerator is built from the dose block and the data alone, so it adds no
#' stabilization parameters; it is the conditional density averaged over the
#' units the dose model was fit to and read at points spanning their dose, so it
#' is rebuilt over those rows the way a single dose's is, and a dose model that
#' keeps no model frame and whose fitting call can no longer be evaluated errors
#' with class `propensity_ipw_data_error` under it, `.data` or no `.data`. A
#' fixed scalar `.sigma` is a known constant, so the dose block is its
#' coefficients alone and none of that number's uncertainty is
#' carried. A scale supplied for each observation has no counterpart in the
#' system and errors with class `propensity_ipw_sigma_error`.
#'
#' A component built with a `stabilization_score` is rebuilt from the score
#' itself. [wt_joint()] records each component's score on the product, and the
#' sandwich treats it as a known constant here exactly as it does for a single
#' treatment, so it adds no stabilization parameters and none of its
#' uncertainty is carried. A product built by a version of this package that
#' recorded no score, one assembled by hand, or one subset after it was built,
#' which drops a score held per observation, says a component was stabilized
#' without saying what by: the system stands that component's own marginal
#' numerator in, and the weight-consistency check reports the difference,
#' naming the components whose numerator was stood in for. Rebuild such weights
#' with [wt_joint()] to have the score read back. A record left whole over
#' fewer rows is refused instead: a model frame that drops incomplete rows
#' re-attaches the record as it was, leaving a component's score at the length
#' the product was built at, and a score that describes other observations than
#' the ones being weighted errors with class
#' `propensity_ipw_stabilization_score_error`.
#'
#' Dose weights built with a `"kernel"` density are refused with class
#' `propensity_ipw_se_method_unavailable_error`. A kernel estimate is binned on
#' a grid whose range depends on the residuals and interpolated linearly, so it
#' is not a smooth function of the parameters the sandwich differentiates. The
#' package has no second method to fall back on, so the refusal points at
#' building the dose weights from a density the stacked system can write, or at
#' bootstrapping the whole fit by hand.
#'
#' # Variance estimation
#'
#' By default (`se_method = "mestimation"`), standard errors are computed by
#' M-estimation. The propensity score model, the weighted outcome model, the
#' marginal means, and the effect contrasts are stacked as a single system of
#' estimating equations, and the empirical sandwich variance of that joint
#' system is used. The stacked marginal means are standardized to the estimand's
#' tilted target population, so a non-`ate` estimand with a covariate-adjusted
#' outcome model reports the contrast for that target population rather than the
#' full-sample average. Stacking the models accounts for the uncertainty
#' introduced by estimating the propensity scores, avoiding the underestimated
#' standard errors that arise from treating estimated weights as fixed. See
#' Stefanski and Boos (2002) for the M-estimation framework.
#'
#' M-estimation standard errors are available for all exposure types: binary
#' (from a binomial [stats::glm()] or [mgcv::gam()] propensity score model; see
#' **Additive propensity score models for a binary exposure** below),
#' categorical (from a
#' [nnet::multinom()] model), and continuous (from an [stats::lm()], a gaussian
#' [stats::glm()], a [MASS::rlm()], or an [mgcv::gam()] model; see **Continuous
#' propensity score models** below). The `atm` weight
#' `pmin(e, 1 - e)` is not differentiable at a propensity score of `0.5`; deli's
#' central finite difference straddles the kink there and averages the one-sided
#' slopes. Its effect on the variance is negligible unless many observations sit
#' at exactly `0.5`.
#'
#' Data far from zero beside its spread, such as an outcome measured in large
#' units or a covariate near a million that varies by a few units, puts the
#' stacked equations on very different scales, and M-estimation solves them on
#' a balanced scale so that its standard errors are in the units of the data. Where
#' double precision still cannot resolve the derivatives the sandwich is built
#' from, it refuses with class `propensity_ipw_precision_error` rather than
#' report standard errors wrong in their leading digits. Centering or rescaling
#' such a covariate, and centering such an outcome or offset, before fitting
#' both models leaves the weights unchanged and resolves the equations.
#'
#' M-estimation standard errors for a categorical exposure allocate memory
#' roughly linearly in the number of observations, on the order of 70 to 90
#' kilobytes per observation for a single fit, so a sample of 10,000
#' observations allocates on the order of hundreds of megabytes. The cost comes
#' from the stacked estimating-equation machinery rather than any single term,
#' and for very large samples you can expect long, garbage-collection-heavy
#' fits. This is expected behavior.
#'
#' ## Additive propensity score models for a binary exposure
#'
#' A binary exposure's propensity score model may be an [mgcv::gam()] fit of a
#' binomial family, and [wt_ate()] and the other weight functions read it
#' directly. Such a fit is a binomial regression on a smooth basis, fit by
#' penalized likelihood, so `ipw()` stacks it as that: its design is the basis
#' the fit was built on rather than the columns its formula names, and its
#' coefficients are the root of the binomial score of that basis less the
#' gradient of the penalty, the penalty matrix the fit's smoothing parameters
#' define times the coefficients. This is the additive route a gaussian
#' [mgcv::gam()] takes for a continuous exposure, described under **Continuous
#' propensity score models**, with the binomial score in place of least
#' squares. `ipw()` handles [mgcv::bam()] fits the same way.
#'
#' For a binary exposure, additive models support the same estimands, outcome
#' models, stabilizers, and links as [stats::glm()] models. For logit, probit,
#' and complementary log-log links, `ipw()` uses the penalized score for that
#' link. With any other link, `se_method = "mestimation"` and
#' `se_method = "linearization"` raise `propensity_ipw_link_error`, as they do
#' for a [stats::glm()].
#'
#' `ipw()` treats the smoothing parameters as fixed at their fitted values. The
#' standard errors account for uncertainty in the coefficients conditional on
#' those values. They exclude uncertainty from selecting the smoothing
#' parameters.
#'
#' One simulation isolated the effect of selecting the smoothing parameters. It
#' used 800 units, two smooth terms, and the ATE. A bootstrap that selected the
#' smoothing parameters in each replicate gave standard errors about one percent
#' larger than a bootstrap that held them fixed at their fitted values. The
#' ratio was 1.009, with a simulation standard error of 0.004.
#'
#' In the other simulated designs, bootstrap standard errors from refitting the
#' propensity score model were 0.93 to 1.10 times the stacked standard error.
#' These comparisons include other sources of variation and do not isolate the
#' effect of selecting the smoothing parameters. That effect may be larger with
#' smaller samples or more smooth terms.
#'
#' In four designs, the stacked standard error was 2 to 10 percent below the
#' Monte Carlo standard deviation of the estimates, and Wald coverage ranged
#' from 0.91 to 0.94. In a fifth design with extreme weights (a median maximum
#' weight of 44), the stacked standard error was far below the Monte Carlo
#' standard deviation, and Wald coverage was 0.81. The bootstrap that refit the
#' model also underestimated the standard error.
#'
#' The propensity score block reports an empirical sandwich covariance of the
#' penalized fit at the fixed smoothing parameters. It is comparable to the
#' frequentist covariance `vcov(fit, freq = TRUE)`, though not equal to it, and
#' the two agree more closely as the sample grows. It is not the Bayesian
#' covariance mgcv reports by default.
#'
#' The same restrictions apply as for the gaussian additive route.
#' `se_method = "mestimation"` and `se_method = "linearization"` raise
#' `propensity_ipw_se_method_unavailable_error` in either of two cases.
#'
#' * `ipw()` cannot reconstruct the penalty from the fitted model because a
#'   parametric term has a penalty, such as one specified with `paraPen`.
#' * The fitted coefficients do not solve the reconstructed penalized score.
#'   Possible causes include a smoothing floor from `min.sp`, a fixed penalty
#'   from `H`, an offset, or an [mgcv::t2()] smooth in an [mgcv::gam()] fit.
#'   mgcv adds the floor to the penalty but omits it from the smoothing
#'   parameters it records. An [mgcv::bam()] fit with an [mgcv::t2()] smooth
#'   solves its penalized score and is supported.
#'
#' To check the penalized score, `ipw()` divides each element of the score by
#' the total case weight, the weighted root mean square of the corresponding
#' design column, and the weighted root mean square of the residuals across all
#' observations. The largest absolute scaled element must be below `1e-6`.
#'
#' Rescaling the weights or a covariate does not affect the check. Nor does a
#' design column with few nonzero entries, such as an indicator for a rare
#' factor level. That does not let every such fit through: at its default
#' `epsilon`, a binomial [mgcv::bam()] whose rare level is held by one or a few
#' unexposed units can stop short of the root of its score. In the logit fits
#' checked, the gap has been seen between about `1e-6` and `1e-5` from about
#' 850 units on, and those fits were rejected. Such a fit can need a smaller
#' `epsilon` in `control`, such as `1e-8`, or smaller still for larger samples:
#' in the fits checked, the gap at `1e-8` grew with the sample size and was
#' only about 2.4 times below the tolerance at 20000 units. Shifting a
#' covariate can affect the check. When its mean is large relative to its
#' spread, the mean determines the scale, as it does for the intercept.
#'
#' For a binomial [mgcv::bam()] with a probit or complementary log-log link,
#' `se_method = "linearization"` uses a tolerance of `sqrt(1e-7)`, about
#' `3e-4`. Linearization evaluates the score at the fitted coefficients without
#' estimating them again. [mgcv::bam()] stops iterating on the relative change
#' in the deviance, and with its default `epsilon` of `1e-7` such fits have
#' been seen to stop with a largest scaled element of the score as large as
#' `5e-5` at sample sizes of 500 and more. Logit fits usually converge well
#' within `1e-6` and keep that tolerance. M-estimation keeps `1e-6` for every
#' link, because solving the score again would move the coefficients off the
#' fit. The wider margin can let through a probit or complementary log-log
#' [mgcv::bam()] holding a small offset or a small `min.sp` floor, which
#' [mgcv::bam()] honors under `method = "REML"`, `"GCV.Cp"`, and `"ML"` and
#' ignores under its default `"fREML"`. The linearization reads the
#' probabilities such a fit reports, offset included, so a small offset that
#' passes changes nothing; a small floor that passed moved the standard error
#' by up to about 0.4 percent in the fits checked. An [mgcv::bam()] rejected
#' for its convergence alone is supported once refit with a smaller `epsilon`
#' in `control`.
#'
#' The separation checks are those for a [stats::glm()] fit. Every method
#' raises `propensity_ipw_separation_error` for a separated fit whose fitted
#' probabilities reach 0 or 1. `se_method = "linearization"` also raises it for
#' a quasi-separated fit with a singular information matrix.
#'
#' If the information matrix is singular for reasons other than the units near 0
#' or 1, linearization raises `propensity_ipw_precision_error` instead. This can
#' occur when a smoothing parameter is fixed far above the value the data
#' support or the basis dimension `k` of a smooth is far larger than the data
#' support. See **Model requirements**.
#'
#' The additive part of an [mgcv::gamm()] fit has only the `gam` class. Every
#' method raises `propensity_method_error` for it. Refit the model with
#' [mgcv::gam()] or [mgcv::bam()].
#'
#' `se_method = "mestimation"` rejects a binomial [mgcv::gam()] passed as the
#' numerator model of stabilized weights, with class
#' `propensity_ipw_se_method_unavailable_error`, because the numerator block is
#' stacked at the unpenalized score of a [stats::glm()]; fit the numerator with
#' [stats::glm()]. `se_method = "linearization"` rejects weights stabilized on
#' any fitted numerator model, and `se_method = "robust"` supports them.
#'
#' `se_method = "mestimation"` uses the unweighted score. As for a weighted
#' [stats::glm()], it raises `propensity_ipw_ps_weights_error` for a model fit
#' with prior case weights, including constant weights other than 1.
#'
#' `se_method = "linearization"` uses the weighted penalized score: the sum of
#' each unit's binomial score multiplied by its case weight, less the gradient
#' of the penalty, which belongs to the fit and is not weighted. The penalized
#' information matrix is the case-weighted information matrix plus the penalty
#' matrix.
#'
#' The penalty does not scale with the case weights, so linearization keeps
#' their scale, including constant weights other than 1. For a [stats::glm()]
#' fit, constant weights cancel. See **Model requirements** for the case weight
#' checks. For an additive fit, these checks use the penalized score at the
#' fitted coefficients and put weights read from `.data` back on the scale of
#' the fit's own.
#'
#' Linearization uses the penalized information matrix, so its propensity score
#' correction is the influence function of the penalized fit.
#'
#' `se_method = "robust"` treats the weights as known constants and requires no
#' derivatives of the propensity score model's score or link. It therefore
#' supports fits with a `paraPen` penalty, a `min.sp` floor, a fixed `H`
#' penalty, an [mgcv::t2()] smooth, or an offset, a link the other methods
#' reject, fits made with case weights, and weights stabilized with a binomial
#' [mgcv::gam()] numerator model. It does not support a separated fit or the
#' additive part of an [mgcv::gamm()] fit, which it rejects as the other
#' methods do.
#'
#' Every method rejects a propensity score modified with [ps_trim()],
#' [ps_trunc()], or [ps_refit()], whatever model it came from. For an additive
#' model, refitting would also select the smoothing parameters again on the
#' retained rows.
#'
#' ## Stabilizing numerators for a discrete exposure
#'
#' A numerator estimated by a model the caller passed to [wt_ate()]'s
#' `stabilize` is estimated here as well, whichever type the exposure is. A
#' binary exposure's numerator model contributes one parameter per coefficient,
#' named `stab_<term>`, and a categorical exposure's contributes one per
#' coefficient of its [nnet::multinom()] fit, named `stab_<level>:<term>`, so
#' that the level a coefficient belongs to is read off the name. The multinomial
#' numerator's own score is stacked alongside the propensity score model's,
#' written as the same multinomial estimating equation, so the standard errors
#' account for the numerator having been fitted rather than reading it as a
#' constant. The default stabilizer contributes what it estimates instead: the
#' single marginal proportion `stab_pi` for a binary exposure, and the K - 1
#' free marginal proportions `stab_<level>` for a categorical one. A
#' `stabilization_score` contributes nothing at all, being a number the caller
#' fixed. What a dose's numerator contributes is described under **Continuous
#' propensity score models**.
#'
#' Reading an estimated numerator as known is not the conservative choice that
#' reading an estimated propensity score as known is for the `ate` (Lunceford
#' and Davidian 2004). That result concerns the denominator of the weights and
#' does not carry over to the numerator. What the numerator's estimation
#' contributes depends on the reported model. Where that model is correctly
#' specified in the exposure and the variables the numerator reads, as any
#' model saturated in them is, its estimating equations have mean zero whatever
#' the numerator, so estimating the numerator adds nothing to the asymptotic
#' variance and the standard errors agree with the ones a known numerator
#' gives. Where it is not, the coefficients the model reports depend on the
#' numerator, the numerator's sampling error passes into them, and a standard
#' error that reads the numerator as known can be too small. Stacking the
#' numerator's score, as Shu et al. (2021) do for the numerator and the
#' denominator of stabilized weights, accounts for it in either case.
#'
#' A numerator model's design is one of the designs `ipw()` rebuilds when
#' `.data` is supplied: it is rebuilt over the rows every model read and under
#' the coding the fit recorded, so a column only the numerator reads is asked of
#' `.data` and is held to the type the fit recorded for it. A `.data` missing
#' such a column errors with class `propensity_columns_exist_error`, and one
#' supplying it as another type with class `propensity_ipw_data_error`. Without
#' `.data` the design is read off the fit itself, and a fit that keeps no model
#' frame rebuilds one by re-evaluating its fitting call. A [stats::glm()] fit
#' with `model = FALSE` is such a fit, so one made inside a function whose frame
#' is gone errors with class `propensity_ipw_data_error`, and the remedy is to
#' supply `.data`.
#'
#' A multinomial numerator model is held to the propensity score model's levels
#' in the propensity score model's own order. Everything its block contributes
#' is positional: the coefficients are stacked level-major, and the softmax the
#' numerator is rebuilt from reads the first level as the reference the others
#' are contrasted with, so a fit made under another order is a different
#' parameterization rather than a permutation of this one. Such a fit is refused
#' with an error of class `propensity_ipw_numerator_error`, which is also what a
#' model of a response other than the exposure, or one fit to a different number
#' of observations, errors with. One fit with case weights errors with class
#' `propensity_ipw_ps_weights_error`, for the reason a weighted propensity score
#' model does. [nnet::multinom()] keeps no model frame, so the design its
#' coefficients were fit over is recovered by re-evaluating the fitting call; a
#' fit whose call can no longer be evaluated, such as one made inside a function
#' whose frame is gone, errors with class `propensity_ipw_data_error`, and the
#' remedy is to supply `.data`, which the numerator's design is rebuilt from.
#'
#' A categorical exposure reports M-estimation standard errors alone, so a
#' multinomial numerator model meets neither of the other two methods. The
#' linearization's refusal of a fitted numerator model, below, and the robust
#' diagnostic's reading of every weight as a known constant are both matters for
#' a binary exposure.
#'
#' ## Continuous propensity score models
#'
#' A continuous exposure's weights are built from the generalized propensity
#' score, the conditional density of the exposure centered on the conditional
#' mean the propensity score model fits, so the stacked system carries that
#' model's own score. Four classes supply one: an [stats::lm()],
#' a gaussian [stats::glm()] fit with an identity or a log link, a
#' [MASS::rlm()] fit with one of the psi functions MASS supplies, and a
#' gaussian [mgcv::gam()] fit with one of the same two links. A model fit with a
#' family that is neither gaussian nor binomial is neither a dose model nor a
#' binary propensity score model, and errors with class
#' `propensity_model_family_error` naming the family it has. A gaussian model
#' fit with any other link is refused by name, because the coefficients its
#' iteration stops at are not a tight enough root to seed the stacked solve
#' from; refit it with one of the two links or as an [stats::lm()]. Any other
#' class errors, since solving
#' it here would report a propensity score model that was never fit. Each class
#' is read as the class it is rather than by what it inherits from, so a
#' subclass of a supported fit errors as well.
#'
#' A [MASS::rlm()] is stacked as the psi score its coefficients are the root of,
#' clipped where the fit itself clipped. Each of the three psi functions MASS
#' supplies has a loss of its own in the stacked system: [MASS::psi.huber()],
#' [MASS::psi.bisquare()], and [MASS::psi.hampel()]. `rlm()` clips the residual
#' divided by its scale estimate at the psi's own constants, and the stacked
#' score clips the raw residual, so each constant is multiplied by the scale the
#' fit settled on. Those constants are read off the psi the fit carries, which
#' is where `rlm()` records a caller's choice of them, so a retuned psi is
#' stacked at the values it was retuned to. That scale enters the location score
#' as a known constant. It solves an equation of its own that the stacked system
#' does not write, so none of its sampling variability is propagated, and the
#' standard errors are those of a psi score read at a scale treated as fixed.
#' The scale of the conditional density is a separate quantity, and comes from
#' the estimator its family asks for, there as for every other class.
#'
#' [MASS::psi.bisquare()] and [MASS::psi.hampel()] redescend, and that is worth
#' knowing about the standard errors they get. A redescending psi's estimating
#' equation has more than one root, so there is no single set of coefficients it
#' identifies and the solve reports whichever root it is seeded at. The seed
#' here is the fit's own coefficients, so what comes back is the root the user
#' has, and the sandwich is the covariance of that root read locally. It carries
#' no claim about the other roots, and it does not describe the sampling
#' behavior of a procedure that might have converged to one of them instead. Use
#' a bootstrap of the whole fit if that behavior is what you need.
#'
#' Weights built with `.sigma = fit$s`, the robust scale, are read as the fixed
#' scale they are, but that combination is usually a poor choice: the robust
#' scale resists the very residuals the density is meant to cover, so on
#' contaminated data the conditional density is far narrower than the residuals
#' are, and the weights can collapse onto an effective sample size of about
#' one. Leave `.sigma` unset unless you have a reason to hold the scale at a
#' particular value.
#'
#' Three robust fits are refused. One fit with a psi function of the caller's
#' own has no loss here to write its score as, and one fit with
#' `method = "MM"` reaches its coefficients through a high-breakdown start that
#' decides which root of a redescending psi the fit finishes at and supplies the
#' scale it clips at, neither of which is an equation this system writes. A
#' sandwich read locally at those coefficients would therefore not describe how
#' an MM fit behaves across samples. Both error with class
#' `propensity_ipw_robust_psi_error`. One whose iteration stopped short of
#' its own tolerance is the root of nothing, and errors with class
#' `propensity_ipw_convergence_error`. The first points to a refit with one of
#' the three psi functions or to a bootstrap of the whole fit written by hand,
#' the second to the default `method = "M"`, and the last to a larger `maxit` or
#' a looser `acc`, which is what a fit needs to reach its own tolerance.
#'
#' An [mgcv::gam()] is stacked as the penalized least squares it is, with its
#' smoothing parameters held at the values the fit reports. Its design is the
#' smooth basis it was built on rather than the columns its formula names, and
#' its coefficients are the root of the least-squares score of that basis less
#' the gradient of the penalty, the penalty matrix those smoothing parameters
#' define times the coefficients. An [mgcv::bam()] is the same
#' fit computed for larger data and is read the same way. The additive part of
#' an [mgcv::gamm()] fit is not: it carries the `gam` class alone, without the
#' `glm` and `lm` classes `ipw()` reads a model through, and errors with class
#' `propensity_method_error`. Refit it with [mgcv::gam()] or [mgcv::bam()]. A
#' penalty attached to a parametric term, such as one from `paraPen`, belongs to
#' no smooth term and is not one this route can place, so such a fit errors with
#' class `propensity_ipw_se_method_unavailable_error`. The same error occurs
#' when the fitted coefficients do not solve the penalized score rebuilt from
#' the fit's record.
#'
#' One possible cause is a smoothing floor from `min.sp`. mgcv adds the floor
#' to the penalty but omits it from the smoothing parameters the fitted object
#' reports, so nothing in the fit records the penalty it was made under. Refit
#' the model without `min.sp`. [mgcv::bam()] ignores `min.sp` under its
#' default `method = "fREML"` and honors it under `"REML"`, `"GCV.Cp"`, and
#' `"ML"`.
#'
#' Other possible causes include a fixed penalty from `H`, an offset, or an
#' [mgcv::t2()] smooth in an [mgcv::gam()] fit. An [mgcv::bam()] fit with an
#' [mgcv::t2()] smooth solves its penalized score.
#'
#' A binomial [mgcv::gam()] of a binary exposure is stacked the same way at its
#' penalized binomial score; see **Additive propensity score models for a
#' binary exposure** above.
#'
#' Four limitations come with the additive route, and each is a property of the
#' method rather than of a particular fit.
#'
#' 1. The variance conditions on the smoothing parameters rather than estimating
#'    them, so none of the uncertainty of having chosen them is carried. A
#'    simulation put that at roughly three percent of the standard error at
#'    `n = 500`, roughly seven percent at `n = 200`, and less at larger
#'    samples. A fit handed its
#'    smoothing parameters and a fit that chose them report the same standard
#'    error here, which is the same limitation stated as an equality.
#' 2. What the propensity score block reports is the frequentist variance of a
#'    penalized fit rather than the Bayesian covariance mgcv reports by default,
#'    so `vcov()` on the stacked fit reads like `vcov(fit, freq = TRUE)` and
#'    will not match `vcov(fit)`.
#' 3. The envelope is the one every other continuous fit has: a gaussian family,
#'    an identity or a log link, and no prior weights. A fit outside it is
#'    refused where every other model of the wrong family, link, or weighting
#'    is.
#' 4. Coverage degrades as the weights grow heavier tails, and the interval is
#'    optimistic once the effective sample size falls much below 60 percent of
#'    the observations. That holds whatever the dose model is: the same
#'    simulation found it for a correctly specified [stats::glm()] on the same
#'    data.
#'
#' Every density [wt_ate()] builds weights from is stacked as it was built: the
#' normal, Laplace, and Student t families, and a density you wrote yourself,
#' under either the marginal or the integrated numerator. `ipw()` reads the
#' family, the numerator, and the scale off the record the weights carry and
#' rebuilds the same weights at each value of the parameter vector, so the
#' weights it differentiates are the weights the outcome model was fit with. A
#' marginal numerator contributes the exposure's two marginal moments to the
#' parameter vector; an integrated one is built from the propensity score block
#' and the data alone and contributes none. That numerator is the conditional
#' density averaged over the units the propensity score model was fit to, read
#' at points spanning their exposure, so it is rebuilt over those rows even
#' where `.data` leaves the rest of the system standing on fewer of them.
#' Rebuilding it needs the design those rows enter through, which `.data` cannot
#' stand in for: a propensity score model that keeps no model frame, made inside
#' a function whose frame is gone, errors with class `propensity_ipw_data_error`
#' under `numerator = "integrated"`, and the remedy is to refit it where its
#' data is available. Weights carrying no such record, including any written
#' with [psw()] by hand, are read as weights built from the normal density, as
#' the package built them before the record existed.
#'
#' A numerator estimated by a model the caller passed to [wt_ate()]'s
#' `stabilize` contributes that model: one parameter per coefficient, named
#' with a `stab_` prefix so the terms it shares with the propensity score model
#' stay apart from it, and one for the scale its density is read at,
#' `sigma2_n`. That parameter holds a squared scale rather than a variance,
#' which are the same number only for a family whose scale is its standard
#' deviation. Its score, and the equation that scale is the root of, which is
#' the residual moment or the family's own score depending on what the density
#' asks for, are stacked alongside the propensity score model's, so the
#' standard errors account for the numerator having been fitted, which is what
#' separates this from a `stabilization_score`: a score the caller computed is
#' carried as a known constant and contributes no parameter at all. The
#' numerator model is read through the registry above, so a class, family, or
#' link whose score this system cannot write is refused there in the terms that
#' registry refuses a propensity score model in, naming `stabilize`. A model of
#' a response other than the exposure, or one fit to a different set of
#' observations, errors with class `propensity_ipw_numerator_error`. One fit
#' with case weights errors with class `propensity_ipw_ps_weights_error`, for
#' the reason a weighted propensity score model does: the block written for it
#' is its unweighted score, and its coefficients are not at the root of that.
#'
#' A dose numerator model's design is one of the designs `ipw()` rebuilds when
#' `.data` is supplied, on the terms a discrete exposure's is: it is rebuilt
#' over the rows every model read and under the coding the fit recorded, so a
#' column only the numerator reads is asked of `.data` and is held to the type
#' the fit recorded for it. A `.data` missing such a column errors with class
#' `propensity_columns_exist_error`, and one supplying it as another type with
#' class `propensity_ipw_data_error`. Without `.data` the design is read off the
#' fit itself, and a fit that keeps no model frame rebuilds one by re-evaluating
#' its fitting call. A [stats::lm()] or [stats::glm()] fit with `model = FALSE`
#' is such a fit, so one made inside a function whose frame is gone errors with
#' class `propensity_ipw_data_error`, and the remedy is to supply `.data`.
#'
#' One choice is refused for the standard error rather than for the model. A
#' `"kernel"` density is binned on a grid whose range depends on the residuals
#' of the propensity score model and interpolated linearly, and by default its
#' bandwidth is chosen from those residuals too, so it is not a smooth function
#' of the parameters the sandwich differentiates, even at a fixed numeric
#' bandwidth. Weights built from it therefore have no closed-form standard
#' error and raise an error of class
#' `propensity_ipw_se_method_unavailable_error`. The package offers no
#' resampling method of its own, so the remedy the refusal names is a bootstrap
#' of the whole pipeline written by hand: resample the rows, or whole clusters
#' when the units are clustered, refit the propensity score model, rebuild the
#' weights with [wt_ate()], and refit the outcome model on each resample, then
#' read the spread of the coefficient across the resamples. Doing it that way
#' rather than inside `ipw()` keeps what each replicate re-estimates, such as a
#' kernel bandwidth, under the writer's control. It is also how to carry a
#' smoothing choice that the additive route conditions on: a bootstrap that
#' refits the [mgcv::gam()] each time re-chooses the smoothing parameters along
#' with everything else.
#'
#' The standard errors of a continuous exposure are delete-one standard errors,
#' for a propensity score model of any of the four classes above. Each cluster
#' named in `.cluster`, or each unit without clusters, is left out in turn, the
#' stacked system takes one Newton step to its estimates without it, and the
#' variance is \eqn{(G - 1) / G} times the sum of the squared changes over the
#' G clusters (the CR3, or jackknife, variance). Confidence intervals and
#' p-values use the t distribution with \eqn{G - 1} degrees of freedom with
#' clusters and the standard normal without. A coefficient that rests mostly on
#' one cluster, or on one unit without clusters, gets a large standard error,
#' and that is intended: the estimate would move by that much without it. A
#' coefficient that rests on one cluster or unit entirely, or on all but about
#' 0.03% of its weight, has no estimate once that cluster is left out. If it is
#' a reported estimate, it is reported with a missing standard error and
#' interval, and a warning of class
#' `propensity_ipw_jackknife_unidentified_warning` names it and the cluster. If
#' it is any other coefficient of either model, it is held fixed in the
#' standard errors of the others, and a message of class
#' `propensity_ipw_jackknife_singular_message` says so. With sum-to-zero or
#' other contrasts that mix the levels of a factor, a level held by one cluster
#' leaves the intercept and every contrast of that factor without a standard
#' error. When one cluster holds nearly all of the data, every estimate depends
#' on that cluster and `ipw()` reports every standard error as missing; a
#' cluster-robust standard error needs the data to be spread over several
#' clusters. Without clusters the standard errors take one small solve for each
#' unit, on the order of a minute for a million units.
#'
#' Overlap weights for a dose, built with [wt_ato()], are rebuilt from the
#' record they carry: the trimming share `alpha`, the dose range, and the
#' constant that scales the largest tilt to one are read from it rather than
#' recomputed, so analyzing fewer rows than the weights were built on rebuilds
#' the same weights for those rows. Weights for the `"ato"` estimand of a dose
#' with no such record, such as any written with [psw()] by hand or numeric
#' weights passed with `estimand = "ato"`, error with class
#' `propensity_ipw_estimand_error`, because the trimming share is part of the
#' estimand and cannot be recovered from the weights. Weights built with the
#' marginal or the integrated numerator are rebuilt. An integrated numerator is
#' built from the propensity score block and the data alone, as for `"ate"`,
#' and adds no parameter. Its average runs over the units the propensity score
#' model was fit to, and a delete-one step does not remove the deleted
#' cluster's units from it; in simulations that left the standard error of the
#' slope within about 10% of the one refitting gives.
#'
#' The two limits of the dose range are estimated quantiles of the dose, and
#' when `alpha` is above zero the stacked system carries them as two
#' parameters, `q_lo` and `q_hi`, reported as parameters of the dose range of
#' the weights. The equation a sample quantile solves is a step function, which
#' a finite difference cannot differentiate, so each limit's row is its
#' first-order form. For unit \eqn{i}, with \eqn{\hat q} the recorded limit,
#' \eqn{\hat p} the share of the analyzed doses at or below it, and
#' \eqn{\hat f} the density of the dose there, the row is
#' \deqn{\hat p - 1\{A_i \le \hat q\} - \hat f (q - \hat q),}
#' which sums to zero over the analyzed units at \eqn{q = \hat q}. Deleting
#' cluster \eqn{j}, of \eqn{n_j} of the \eqn{n} units, moves the limit by
#' \eqn{-\sum_{i \in j} (\hat p - 1\{A_i \le \hat q\}) / ((n - n_j) \hat f)},
#' the first-order change in the sample quantile when those units are removed.
#' The density is a difference quotient of sample quantiles
#' of the dose over the propensity score model's rows, at the Hall and Sheather
#' bandwidth, computed once and held fixed. It reads no model, because the
#' working density of the dose can be far from the true one in the tails,
#' which is where the limits are. An `alpha` so small that the interval of
#' probabilities the quotient is read over is narrower than double precision
#' can represent errors with class `propensity_tilt_alpha_error`; use
#' `alpha = 0` instead. The limits enter the weights through the bounds of the
#' tilt's integral, which move smoothly with them, and the integral is computed
#' by one rule for every unit and every step, the one chosen at the fitted
#' values.
#'
#' Which units are in the range is fixed at the recorded range and does not
#' move with the limits, since a unit crossing a limit is a jump the delete-one
#' steps cannot differentiate. That leaves out the change in the outcome
#' model's equations as a limit moves, which is zero when two things hold: the
#' marginal structural model is right at the two doses that bound the range,
#' and the propensity score model is right. When either fails, the coefficients
#' depend on where the range ends, and the standard errors leave that
#' dependence out.
#'
#' With `.cluster`, every analyzed unit enters the estimates of the limits,
#' whatever its weight, as it enters the propensity score model's estimates.
#' The \eqn{G} clusters include any whose doses all lie outside the dose range.
#' Units in such a cluster have weight 0 in the outcome model, but leaving the
#' cluster out can change both the propensity score model's estimates and the
#' limits.
#' If every dose below the lower limit is in one cluster, the change in that
#' limit when the cluster is left out is the first-order change in the sample
#' quantile given above, and the limit is not flagged as resting on that one
#' cluster.
#'
#' A limit is held fixed when the two sample quantiles the difference quotient
#' is taken between, one on each side of the limit, are the same dose. That
#' happens when doses are rounded or heaped and one value fills the whole
#' interval of probabilities around the limit. The quotient is then infinite,
#' and the limit is held at its recorded value, with a standard error of 0,
#' and a message of class `propensity_ipw_dose_range_held_message` says so. Its
#' sampling variation is then left out of the standard errors of the other
#' parameters. A limit that is merely a value several units share is not held
#' when the two quantiles differ, so with rounded doses one limit can be held
#' and the other not. Holding a limit is also an approximation: deleting a
#' whole cluster can still move the sample quantile off the shared value.
#'
#' Each evaluation of the stacked equations computes the tilt's integral for
#' every unit, so a fit with [wt_ato()] weights takes noticeably longer than the
#' same fit with `"ate"` weights, more so for a large sample.
#'
#' What is known about the interval with [wt_ato()] weights comes from
#' simulations of the slope of a linear marginal structural model, in samples of
#' 1,000 units and 4,000 units with normal doses. When the propensity score
#' model explained between about a fifth, the least tried, and about a third of
#' the dose's variance, a 95% interval covered the slope about 95% of the time.
#' When it explained between half and about three quarters, the most tried,
#' coverage was 92% to 94%. The standard error tends to be too small, and more
#' so as overlap gets worse. In the typical data set it was 6% to 10% below the
#' actual spread of the estimates when the propensity score model explained
#' between about a fifth and about a third of the dose's variance, 16% below at
#' a half, and 25% to 40% below at about two thirds or
#' more; in a few data sets it was far too large. A larger sample with the same
#' overlap did not fix this. The standard errors were less accurate where the
#' weight was concentrated in fewer units, so check the effective sample size in
#' the printed result against the number of units beside it. The simulations do
#' not support a cutoff for that figure. Overlap weights have a finite variance,
#' but that is not enough for a valid interval when few units carry the weight.
#' `se_method = "robust"` gave coverage within about a point and a half of the
#' default and is not a remedy. Coverage was not measured for the pointwise
#' intervals of a spline or polynomial curve, nor for overlap so poor that only
#' a handful of units carry the weight.
#'
#' Dose-overlap weights, built with [wt_dose_overlap()], are rebuilt from the
#' density record they carry. They read the conditional and marginal densities
#' at each unit's own dose and nothing else, so the stacked system has the
#' layout of an `"ate"` fit with no parameter added. Weights for the
#' `"dose_overlap"` estimand with no density record, such as any written with
#' [psw()] by hand or numeric weights passed with `estimand = "dose_overlap"`,
#' error with class `propensity_ipw_estimand_error`. Weights built with the
#' marginal or the integrated numerator are rebuilt. In the same kind of
#' simulation, a 95% interval for the slope of a linear marginal structural
#' model fit with these weights covered about 95% of the time at every degree of
#' overlap tried. That is coverage of the average estimate over the simulated
#' data sets rather than of a known slope, because the slope these weights
#' target has no closed form there. The weights are at most 1, and their
#' effective sample size was about 830 of 1,000 units when the propensity score
#' model explained about three quarters of the dose's variance.
#'
#' ## Standard errors by linearization
#'
#' Setting `se_method = "linearization"` instead uses the influence-function
#' linearization of Kostouraki et al. (2024). For a binomial [mgcv::gam()]
#' fit, linearization uses the penalized information matrix of the fit.
#'
#' Linearization supports binary exposures and the `ate`, `att`, `ato`, and
#' `atm` estimands. Use `se_method = "mestimation"` for a categorical or
#' continuous exposure or for the `atu` or `entropy` estimand.
#'
#' The influence functions assume a logit, probit, or complementary log-log
#' link for the propensity score model. As with M-estimation, any other link
#' raises `propensity_ipw_link_error`. The outcome model formula must contain
#' only the exposure. Point estimates come from g-computation on the fitted
#' outcome model, while the influence
#' functions are those of the Hajek weighted-mean estimator; the two agree only
#' for an exposure-only outcome model. A covariate-adjusted outcome model (any
#' term beyond the exposure, including covariates, interactions, or transformed
#' terms) errors on the linearization path and requires
#' `se_method = "mestimation"`, which stacks adjusted outcome models correctly.
#' The conditional reading is restricted the same way: linearization stacks no
#' system, so the outcome model it stores carries no block of one, and the
#' standard errors that reading reports are refused with a classed error rather
#' than replaced by the covariance the outcome model computed for itself, which
#' treats the estimated weights as fixed.
#'
#' Weights stabilized on a fitted numerator model are refused here as well, with
#' an error of class `propensity_ipw_se_method_unavailable_error`. The influence
#' functions read the stabilizer as a known constant, which is exact for the
#' default stabilizer and for a `stabilization_score` the caller fixed and is
#' not exact for a model fit to the same data, so the method is refused rather
#' than a standard error reported for a numerator nobody fit.
#' `se_method = "mestimation"` estimates the numerator model alongside
#' everything else. `se_method = "robust"` reads every weight as a known
#' constant by design, that being what the diagnostic is, so it is not refused.
#'
#' The linearization outcome model must also carry an intercept, which is a
#' stricter requirement than the M-estimation path imposes. Under a numeric
#' coding such as `y ~ z - 1` the linear predictor under no exposure is fixed at
#' the link's zero point rather than estimated, so the g-computation marginal
#' means no longer match the Hajek means the influence functions describe. The
#' rejection is broader than that mechanism: a saturated factor coding such as
#' `y ~ 0 + zf` does estimate both cell means, and the M-estimation path accepts
#' it, but the linearization influence functions are derived for the intercept
#' parameterization, so every no-intercept outcome model errors here. See
#' **Model requirements** for the baseline contract both methods impose.
#'
#' ## Standard errors as a diagnostic
#'
#' Setting `se_method = "robust"` reports the sandwich the weighted outcome
#' model computes for itself, with the weights entering as known constants. It
#' is the linearization route with the correction for having estimated the
#' propensity score dropped, so the point estimates are the linearization ones
#' and only the standard errors move. What it reports for the two counterfactual
#' means and the contrasts built from them is the delta-method reading of
#' `sandwich::vcovHC(outcome_mod, type = "HC0")`, exactly: the influence
#' variance is read as a plain mean of squares rather than as a sample variance,
#' so what comes back is the HC0 sandwich itself rather than a finite-sample
#' rescaling of it.
#'
#' This is offered as a diagnostic and not as an inference. It ignores that the
#' weights were estimated, and the correction it drops can push the variance
#' either way. For the `ate` with a correctly specified propensity score model
#' fit by maximum likelihood, estimating the score reduces the asymptotic
#' variance, so the fixed-weight standard errors are conservative (Lunceford and
#' Davidian 2004; Williamson et al. 2014). For the `att`, `ato`, and `atm`,
#' whose weights carry the propensity score in their numerator as well, there is
#' no such ordering, and the fixed-weight standard errors can be smaller or
#' larger than the ones that account for the estimation (Reifeis and Hudgens
#' 2022). Use `"mestimation"` or `"linearization"` to report a standard error.
#' Reach for the diagnostic to see what the propensity correction is worth on a
#' given fit, by reading it beside one of them.
#'
#' A result fit this way carries the class `"ipw_diagnostic_se"` ahead of
#' `"ipw"`, and printing it writes one line naming the method, so the numbers
#' are not read as accounting for the propensity score model. `as.data.frame()`
#' and [`tidy()`][tidy.ipw()] carry the same mark as an `ipw_se_diagnostic`
#' attribute on the table. For a binary exposure every requirement of the
#' linearization route applies here: the `ate`, `att`, `ato`, and `atm`
#' estimands, an outcome model of the exposure alone fit with an intercept, no
#' `.by`, and no conditional reading. The categorical and joint treatment routes
#' refuse it as they refuse linearization. For a continuous exposure see
#' `se_method` above.
#'
#' The printed mark does not survive [pool_ipw()]: a pooled object is a summary
#' of results rather than a result, and what says its standard errors are the
#' diagnostic ones is the method it records, `se_method = "robust"`.
#'
#' ## Clustered data
#'
#' Observations nested in clusters, such as patients in hospitals, are often
#' correlated within a cluster, and a variance that treats every observation as
#' independent can then be too small. Naming the clusters in `.cluster` sums
#' each observation's contribution within its cluster before the contributions
#' are squared, which is the cluster-robust sandwich with an independence
#' working correlation. The estimating equations are the ones solved without
#' `.cluster`, so the point estimates are unchanged; the standard errors and,
#' as described below, the reference distribution are what change. Under
#' `se_method = "mestimation"` the stacked estimating functions are summed
#' within clusters, which covers every exposure type, `.by`, and joint
#' treatments. Under `"linearization"` and `"robust"` the influence functions
#' are summed instead, and the robust diagnostic then applies the delta method
#' to `sandwich::vcovCL(outcome_mod, type = "HC1")` computed on the same
#' clusters. A result estimated with `.cluster` records the number of clusters
#' as `n_clusters`, which [`glance()`][glance.ipw()] reports.
#'
#' Every clustered variance takes the CR1 small-sample correction, except that
#' of a continuous exposure, which is the delete-one-cluster variance described
#' under **Continuous propensity score models**. With G
#' clusters, n observations, and p parameters, the sandwich is multiplied by
#' \eqn{G / (G - 1) \times (n - 1) / (n - p)}, the variance correction used by
#' `sandwich::vcovCL(type = "HC1")` and by the `regress` command in Stata with
#' clustered standard errors. Confidence intervals and p-values use the
#' t distribution with \eqn{G - 1} degrees of freedom rather than the standard
#' normal. That holds for the marginal estimates and for the conditional
#' estimates, the outcome model's coefficients. The `z`
#' column still holds the estimate divided by its standard error. What p counts
#' depends on the method:
#'
#' - Under M-estimation, p counts every parameter of the stacked system: the
#'   propensity score model's coefficients, the outcome model's, the
#'   counterfactual means, and the effects. This is the correction deli applies
#'   to estimating functions summed with [deli::aggregate_efuncs()].
#' - Under `"robust"`, p counts the outcome model's coefficients, so the
#'   covariance of those coefficients is the one `vcovCL()` reports.
#' - Under `"linearization"`, p counts the outcome model's coefficients and the
#'   propensity score model's, and the correction is applied to the sample
#'   covariance of the influence functions. Here n is the number of rows the
#'   influence functions span, which is every row the propensity score model
#'   was fit to when the propensity score equations cover rows the outcome
#'   model dropped.
#'
#' With one observation per cluster the correction is \eqn{n / (n - p)}, the
#' HC1 rescaling of the variance computed without `.cluster`. The correction is
#' defined whenever there are at least two clusters and more observations than
#' parameters, so a propensity score model with a fixed effect per cluster is
#' supported, including one with more coefficients than there are clusters.
#' The degrees of freedom are \eqn{G - 1} for such a model too: each fixed
#' effect belongs to one cluster, and the CR1 correction already accounts for
#' the number of parameters, so [ipw()] does not subtract that count from the
#' number of clusters.
#'
#' A fixed effect for a cluster in which every unit is treated, or none is, is
#' refused with an error of class `propensity_ipw_single_exposure_cluster_error`
#' that names the first five such clusters and counts the rest. So is a
#' multinomial model with a fixed effect for a cluster that lacks one of the
#' exposure levels. In either case, the model has no finite maximum likelihood
#' estimate. For a binary exposure, [stats::glm()] can converge without a
#' warning even when the fitted propensity scores of the cluster's units are
#' nearly 0 or 1. For a multinomial exposure, the fitted probability of each
#' missing exposure level is nearly 0. The weights of those units pass every
#' check on the scores, and under the ATE they are near 1 rather than extreme,
#' but those units have no counterpart under the other exposure within their
#' cluster, so they can bias the estimate. The ATM, ATO, and binary entropy
#' weights of those units are near 0 instead, but the model is refused under
#' every estimand, since it has no finite maximum likelihood estimate. The
#' check reads every main-effect factor, character, and logical term of the
#' model over the rows it was fit to, so a level of any such term
#' is refused in the same way. It applies whether or not `.cluster` is
#' supplied, because the problem is in the model rather than in the standard
#' errors, and the error calls the levels clusters when the term groups the
#' units as `.cluster` does. To keep a fixed effect per cluster, fit the model
#' to the other clusters and report the estimate as describing them, or merge
#' each such cluster with another in the model. A Mundlak model uses the cluster
#' means of the covariates in place of the fixed effects and avoids this
#' problem. When a factor level lacks an exposure level, the weight functions
#' issue a warning of class `propensity_wt_single_exposure_cluster_warning` and
#' still return the weights.
#'
#' A parameter whose influence sums to zero within every cluster is supported
#' too, and its clustered variance is 0. One example is the coefficient on a
#' unit covariate beside its own cluster mean when every unit in a cluster
#' shares the treatment. When the propensity score model is fit without
#' weights and its estimates are finite and unique, that coefficient is 0 and
#' leaves the weights as they would be without it, so the covariate is
#' redundant, and such a treatment is modeled with cluster-level covariates
#' alone.
#'
#' M-estimation checks that the standard errors it reports, those of the
#' outcome model's coefficients, the counterfactual means, and the effects, are
#' resolved in double precision, and does not check the other parameters of a
#' clustered stack. If the variance of one of those other parameters is zero up
#' to rounding, judged against the size of the terms it is computed from, it is
#' stored as 0, with no covariance with any other parameter, in the covariance
#' that `vcov()` reports for `wt_mod` and for the fit. If it is negative by more
#' than rounding, it is not a variance, and its row and column are stored as
#' `NA`.
#'
#' The correction and the t reference make the intervals wider than the
#' uncorrected sandwich and the standard normal would, but cluster-robust
#' inference still relies on having enough clusters. With few clusters, the
#' standard errors can still be too small and the intervals too narrow,
#' especially when the clusters differ in size; 30 to 50 clusters is a common
#' rough guideline. A clustered result reports \eqn{G - 1} from
#' [stats::df.residual()], which [pool_ipw()] and `mice::pool()` use as the
#' complete-data degrees of freedom, and [`tidy()`][tidy.ipw()] and
#' [stats::confint()] use the same t distribution for an interval at another
#' level, in either reading; see
#' [`df.residual()`][df.residual.ipw_clustered()]. The same distribution
#' applies when you model a continuous exposure with a basis such as `poly()`
#' and obtain only conditional estimates. Specifying `.cluster` does not change
#' the supplied weights, propensity score model, or outcome model.
#'
#' A random-effects propensity score model, a `glmerMod` from [lme4::glmer()]
#' or an `lmerMod` from [lme4::lmer()], is refused with an error of class
#' `propensity_ipw_se_method_unavailable_error`. The weight functions accept a
#' binomial [lme4::glmer()] fit, but the stacked estimating equations have no
#' equation for the random effects it predicts, so no standard error from
#' `ipw()` would account for them. A random-effects fit from another package
#' whose class extends neither `glm` nor `lm` has no method of its own and
#' reaches the default method's error, of class `propensity_method_error`. One
#' whose class does extend them reaches that method instead. For example, an
#' [mgcv::gam()] propensity score model of a binary exposure with a
#' random-effect smooth, such as `s(cluster, bs = "re")`, reaches the `glm`
#' method, which refuses every [mgcv::gam()] model of a binary exposure with an
#' error of class `propensity_ipw_se_method_unavailable_error`, because its
#' coefficients solve a penalized score rather than the unpenalized one the
#' stacked system uses. For a standard error from `ipw()`, fit a
#' [stats::glm()] propensity score model with a fixed effect for each cluster,
#' or with the cluster means of the covariates added to the formula (a Mundlak
#' model), and pass the clusters to `.cluster`. To keep the random-effects
#' model, bootstrap the whole analysis by resampling clusters.
#'
#' # Multiple imputation
#'
#' With missing data, fit the whole analysis once per imputed dataset and pool
#' the results. Everything the analysis needs is rebuilt inside a single
#' expression, so each imputation gets its own propensity model, its own weights,
#' and its own outcome model:
#'
#' ```r
#' imp <- mice::mice(dat, m = 20, print = FALSE)
#' fits <- with(imp, {
#'   ps <- glm(z ~ x1 + x2, family = binomial())
#'   w <- wt_ate(ps)
#'   om <- glm(y ~ z, family = quasibinomial(), weights = w)
#'   ipw(ps, om)
#' })
#' pool_ipw(fits)
#' ```
#'
#' [pool_ipw()] is the recommended verb. It reads the results themselves rather
#' than a tidied table of them, so the effect labels survive, a categorical
#' result keeps the contrast each row reports, a `.by` or joint result keeps the
#' subgroup each row belongs to, and the complete-data degrees of freedom fall
#' back to the outcome models whenever a result records none of its own. That
#' fallback is written for the condition rather than for one route: a fit under
#' `se_method = "linearization"` or `se_method = "robust"` records none, and so
#' does a result another package built on the same class from estimating
#' equations that report no residual degrees of freedom. It also takes the
#' smallest degrees of freedom across the pooled results, which is the
#' conservative choice when they differ.
#' [`tidy()`][tidy.ipw_pooled()] and [`glance()`][glance.ipw_pooled()] report
#' what it returns.
#'
#' `mice::pool()` also works, for every exposure type, and is the right choice
#' when a result has to travel through the same pipeline as other analyses. Four
#' things are worth knowing about that route. It reaches the result through
#' [`tidy()`][tidy.ipw()] and combines the rows that share their `term`,
#' `contrast`, and `component`, the broom names it reads, so a categorical
#' result pools grouped by `term` and `contrast` together, a grouping mice has
#' supported since 3.15.0. A `.by` result and a joint result report the same
#' `term` and `contrast` in several rows, which only their `group` column tells
#' apart, and mice does not read `group`. [`tidy()`][tidy.ipw()] repeats that
#' label in a `component` column, a key mice has read since 3.8.0, so each
#' subgroup, and each level the other treatment is held at, pools on its own
#' rather than being averaged with the others. `mice::pool()` groups correctly
#' but its `summary()` prints only `term`, so a categorical or grouped pooled
#' table shows each effect measure repeated with no contrast or subgroup label
#' beside it, and the labels have to be read off `pooled$pooled` instead, where
#' the subgroup is named `component`. That table is sorted by `term`, then
#' `contrast`, then `component`, each in the order its values first appear,
#' rather than kept in the order the result reports its rows, so a grouped table
#' lists every subgroup's mean of one level before the next level's. A result
#' that records no complete-data degrees of freedom of its own, such as a fit
#' under `se_method = "linearization"` or `se_method = "robust"` without
#' `.cluster`, leaves the pooled degrees of freedom missing unless `dfcom` is
#' passed explicitly, as in
#' `mice::pool(fits, dfcom = df.residual(fits$analyses[[1]]$outcome_mod))`.
#' Every result of that kind has to be told, where [pool_ipw()] reads the
#' outcome models for all of them unasked. That remedy is what the package's
#' requirement of mice 3.18.0 or later is for: mice 3.17.0 introduced a
#' regression in the `dfcom` argument of `pool()`, and 3.18.0 is the version
#' that repairs it. And the `exponentiate` argument of `summary()` on a pooled
#' `mipo` is not the one these methods take: a `mipo` records no scale for the
#' rows it holds, so it exponentiates every one of them, returning a risk
#' difference as its exponential and still labeling the row `rd`.
#' [`tidy()`][tidy.ipw_pooled()] and the pooled result's own frame exponentiate
#' the rows reported on the log scale alone and relabel those.
#'
#' To pool the conditional reading, record it inside the same expression with
#' [as_conditional()], and the pooled result reports the outcome models'
#' coefficients rather than the causal contrasts.
#'
#' Recording the reading beforehand is one route to it rather than the only one.
#' [pool_ipw()] pools both readings of the results it is given, storing the one
#' they record and keeping the other beside it, so [as_marginal()] and
#' [as_conditional()] move a pooled result between them after the pooling and
#' report a table the pooling already built rather than pooling a second time.
#' [`tidy()`][tidy.ipw_pooled()], [stats::coef()], [stats::vcov()],
#' [stats::confint()], and the pooled result's own frame each take an `effects`
#' argument naming a reading for the one call, which leaves the pooled result as
#' it is. `mice::pool()` offers neither: it reaches a result through
#' [`tidy()`][tidy.ipw()] and returns a `mipo` holding the one table it asked
#' for, so on that route the reading still has to be recorded before the pooling.
#'
#' A reading the pooling could not compute is refused rather than reported under
#' the other one's name. The conditional reading needs the covariance the joint
#' estimation of the weights and the outcome implies, and a fit under
#' `se_method = "linearization"` or `se_method = "robust"` stacks no such
#' system and records no such block, so a set of those fits pools the marginal
#' reading alone. The pooled result
#' records why the other reading is missing, and asking for it, whether by
#' flipping the result or by naming it for one call, errors with that recorded
#' explanation under the classes
#' `causalgenerics_pool_missing_surface_conditional` and
#' `causalgenerics_pool_missing_surface`.
#'
#' The analysis belongs inside `with()` rather than outside it because the
#' propensity score model has to be estimated once per imputation. Weights built
#' from propensity scores averaged across imputations are identical in every
#' imputation, which leaves no between-imputation variance for the weights to
#' contribute and no per-imputation estimation for the corrected standard errors
#' to account for; both components of the variance are lost. Fitting within each
#' imputation keeps the uncertainty of having estimated the weights inside each
#' result, and the pooling adds the uncertainty the imputation itself
#' contributed. Leyrat et al. (2019) compare the approaches and recommend this
#' one.
#'
#' # Model requirements
#'
#' `ipw()` cannot yet account for propensity scores that were trimmed
#' ([ps_trim()]), truncated ([ps_trunc()]), or calibrated ([ps_calibrate()])
#' before weighting. The stacked estimating equations rebuild the weights from
#' the propensity score model on every evaluation, so a weight that is no longer
#' a deterministic function of that model breaks the sandwich variance. Supplying
#' weights built from a modified score errors on either standard error method;
#' refit the weights from the unmodified propensity score model.
#' Density-trimmed weights for a continuous exposure (`ps_trim()` with
#' `method = "density"` or `method = "resid"`) carry the trim record and are
#' refused as trimmed weights.
#'
#' Weights bounded with [wt_trunc()] are refused as well, with their own error,
#' for a different reason. A bound on the weights is not a smooth function of the
#' propensity score model's parameters, so the stacked sandwich would report an
#' interval for the truncated estimand without saying so. The four methods also
#' differ in kind. A fixed bound (`"wt"`, or `"adaptive"`, which depends only on
#' the sample size) is known before the weights are seen, while a percentile
#' bound (`"pctl"`, or `"count"`, which bounds at an observed weight) is estimated
#' from the weights it modifies and would need an estimating equation of its own.
#' `ipw()` supports neither. To report an interval, rebuild the weights without
#' [wt_trunc()] and report the M-estimation interval, or fit the outcome model
#' with the truncated weights and report a fixed-weight sandwich, stating that
#' it conditions on the bound and ignores the estimation of the propensity
#' score model, or bootstrap the whole analysis, truncation included.
#'
#' An outcome model fit without weights also errors on either method. The
#' outcome model must not carry an offset term on either method, since neither
#' the stacked outcome score nor the linearization influence functions thread an
#' offset; supplying one errors.
#'
#' For a binary or categorical exposure, the outcome model formula must contain
#' the exposure. The counterfactual designs are built by setting the exposure to
#' each level in turn, so a model fit on covariates alone gives one identical
#' design per level; it errors on either standard error method.
#'
#' For those two exposure types, the outcome model must also be able to represent
#' a baseline at every level, for example through an intercept or through a
#' saturated factor coding of the exposure. A numeric no-intercept coding such as
#' `y ~ z - 1` errors on both standard error methods, for different reasons. On
#' the M-estimation path the counterfactual design at the zero-coded level is
#' identically zero, so the marginal mean there is fixed by the outcome link
#' (`0.5` under a logit or probit link, `0` for a linear model) rather than
#' estimated from the data. On the linearization and robust paths the intercept
#' is required outright, because without it the g-computation means stop
#' matching the Hajek means the influence functions describe. A saturated factor
#' coding such as `y ~ 0 + zf` is a reparameterization whose designs are the
#' level indicators, so the M-estimation path accepts it and reproduces the
#' with-intercept fit; the linearization and robust paths still require the
#' intercept. A no-intercept model that keeps a covariate, such as
#' `y ~ z + x1 - 1`, still estimates the marginal mean from that covariate and
#' runs on the M-estimation path. A continuous exposure
#' has no counterfactual designs, since `ipw()` reports the marginal structural
#' model's own exposure coefficient, and is unaffected.
#'
#' Three further requirements apply to the weights and the propensity score
#' model. The outcome model weights must match the values implied by the
#' propensity score model; a mismatch errors, on both standard error methods.
#'
#' For a continuous exposure that requirement bears on the scale of the
#' conditional density. `ipw()` stacks a single conditional scale alongside the
#' propensity score coefficients, by the moment the pooled root mean square is
#' the root of or, for a density built with `sigma_method = "mle"`, by the score
#' of the family it names, so the weights it rebuilds are the ones [wt_ate()]
#' produces when no `.sigma` is given. A single `.sigma` is taken instead as a
#' known constant: the weights are rebuilt at the number that was supplied, and
#' the stacked system carries none of that number's uncertainty, which is what
#' fixing a scale says. Weights built with an observation-level `.sigma`, such
#' as `influence(model)$sigma`, are a different function of the data with no
#' counterpart in the stacked system, and are refused before anything is solved,
#' with an error of class `propensity_ipw_sigma_error`. Rebuild the weights with
#' the pooled default or with one number to use `ipw()`.
#'
#' It bears on a `stabilization_score` in the same way. A score written per
#' observation is one value per unit. Subsetting or reordering the weights with
#' `[` carries it along, but a slice that cannot place it, such as
#' `vctrs::vec_slice()` or `dplyr::arrange()`, drops it, and a model frame that
#' drops incomplete rows leaves it at the length the weights were built at. Either way
#' the record still names a score as the numerator and the score in hand no
#' longer describes the observations being weighted, so `ipw()` refuses before
#' anything is solved, with an error of class
#' `propensity_ipw_stabilization_score_error`. Rebuild the weights on the rows
#' being analyzed, or stabilize on a single `stabilization_score`, which scales
#' every weight and survives any restriction.
#'
#' Weights stabilized on a fitted numerator model carry a further requirement,
#' on `outcome_mod` rather than on the weights. A numerator fit on a covariate
#' divides every weight by a quantity that varies with it, so the
#' pseudo-population the weights build is one in which that covariate still
#' predicts the exposure. Confounding by it remains there, and what the weighted
#' fit identifies is the effect within its levels rather than the marginal one,
#' which only a marginal structural model carrying it reports (Robins et al.
#' 2000; Cole and Hernán 2008). `ipw()` compares the two: the variables on the
#' right-hand side of the numerator model's formula against the variables
#' `outcome_mod`'s formula reads anywhere, and any the second does not read are
#' reported once for the call, in a warning of class
#' `propensity_ipw_stabilizer_coverage_warning` naming each of them. The
#' comparison is of variables rather than of terms, so a model reading
#' `factor(v)`, `poly(v, 2)`, or `splines::ns(v, 3)` reads `v`; a marginal
#' structural model conditional on a transformation of a covariate is
#' conditional on the covariate. The joint route asks the same question of each
#' component's numerator and reports the answers together. The estimates are the
#' ones the fit gives either way, so this is a warning and not a refusal: add
#' the variables to `outcome_mod`, or refit the model given to `stabilize`
#' without them. The default stabilizer, an intercept-only numerator model, and
#' a `stabilization_score` all condition on nothing this can name and say
#' nothing.
#'
#' The propensity score model must not separate the exposure. A model whose
#' covariates predict the exposure without error has no finite maximum likelihood
#' estimate, and the propensity scores its coefficients imply reach exactly zero
#' or one, leaving the corresponding weights undefined. For a binary exposure,
#' whose propensity score model is a binomial `glm()`, both standard error
#' methods reject such a fit at the same threshold: the fitted linear predictors,
#' put through the link's inverse, saturate for at least one observation. A
#' fitted model's `predict()` cannot show this on its own, because the inverse
#' link `glm` uses is bounded away from zero and one, so a separated fit
#' otherwise yields finite weights and a standard error that looks ordinary.
#' Short of saturation, `se_method = "linearization"` also rejects a
#' quasi-separated fit with `propensity_ipw_separation_error`: one whose fitted
#' probabilities come so close to 0 or 1 that the information matrix of the
#' propensity score model, which its influence functions invert, is singular in
#' double precision. A covariate pattern holding units of one exposure level
#' only can produce such a fit. For a penalized fit, the penalty may keep the
#' coefficients finite while the fitted probabilities still reach the boundary
#' in double precision. A singular information matrix is not always
#' separation: a column in large units, such as an income in dollars, or one far
#' from zero beside its spread, such as a calendar year or a date counted in
#' days, can make it singular with nothing separated, even in a fit with fitted
#' probabilities at the floor [stats::glm()] puts on them. Linearization tells
#' the two apart in two steps, and tests rescaling first. It forms the
#' information matrix of the same fit with every column that varies divided by
#' its largest absolute value, and first centered when the model has an
#' intercept, which is the same model in other coefficients, with the same
#' fitted probabilities. If that matrix has a reciprocal condition number of at
#' least `1000` times the machine epsilon, rescaling resolves the singularity,
#' and the fit errors with class `propensity_ipw_precision_error`, the class
#' M-estimation raises for a fit it cannot resolve. Otherwise, linearization
#' rebuilds that matrix with each unit whose share of the information is below
#' `1e-4` of the largest share given that largest share instead. The fit is
#' separated if at least one unit was given it and the rebuilt matrix has a
#' reciprocal condition number that is at least the machine epsilon and at least
#' `1000` times the standardized matrix's; if not, it errors with
#' `propensity_ipw_precision_error`, as it does when a smoothing parameter is
#' fixed far above the value the data support or the basis dimension `k` of a
#' smooth is far larger than the data support. In the fits checked, the
#' standardized matrix of fits singular for the scales of their columns alone
#' had a reciprocal condition number of at least about `4e5` times the machine
#' epsilon, and most of them one of at least about `2e7` times it, while that of
#' separated fits with well scaled columns was at most about `4` times it. Raw
#' powers of a calendar year are the exception: centered and scaled one by one,
#' they stay nearly linearly dependent, and a raw cubic in a year spanning a
#' decade had a standardized matrix with a reciprocal condition number of about
#' `70` times the machine epsilon. Such a fit is reported for its precision
#' unless the units near 0 or 1 are what make it singular. A separated fit
#' beside a badly scaled column can fall on either side. One whose fitted
#' probabilities stop near `1e-7`, as a [stats::glm()] beside a date counted in
#' days can at its default control, is reported for its columns, and once they
#' are rescaled it reads as any other fit. Most of those whose fitted
#' probabilities reached `1e-10` or below were reported as separated. Centering
#' or rescaling such a covariate is a common remedy, and for an unpenalized
#' parametric term it leaves the fitted probabilities and the weights unchanged.
#' M-estimation counts saturation alone. For a categorical exposure, which runs
#' on the M-estimation path alone, the threshold is narrower: only a probability
#' of exactly zero at the level a unit was actually assigned is rejected, since
#' that alone leaves the unit's own weight undefined, and a softmax column for a
#' level the unit was not assigned may reach zero without the fit being refused.
#' A continuous exposure has no saturating inverse link and is not checked.
#'
#' The weight functions apply a stricter rule to the propensity scores they are
#' handed: a categorical matrix holding an exact 0 or 1 anywhere is refused,
#' whichever level the cell belongs to. A separated [nnet::multinom()] fit is
#' therefore stopped where its weights are built rather than here. [ps_trunc()]
#' repairs such a matrix, its categorical matrix method reading the closed
#' interval so that a cell at an endpoint is bounded rather than refused, while
#' [ps_trim()] holds the open interval as the weight functions do. Weights built
#' from a trimmed or truncated score are their own refusal here, as are weights
#' bounded with [wt_trunc()], since [ipw()] cannot yet account for a modified
#' propensity score or a truncated weight, so a separated fit is repaired for the
#' weight functions rather than for this one. See **Propensity scores at 0 and
#' 1** in [wt_ate()] for the remedy.
#'
#' For `se_method = "mestimation"` the propensity score model must also be fit
#' without case weights, since the stacked propensity score equations are
#' unweighted and a weighted fit would not sit at their root. The linearization
#' route accepts a fit with case weights: it corrects for the uncertainty of
#' estimating the propensity scores through the influence functions rather than
#' a stacked score, and that correction carries each unit's case weight into the
#' propensity score model's score and information. The correction reads the
#' information at its expected value, which for the logit link is the
#' derivative of the score, so for a logit model the standard errors are those
#' of the stacked sandwich of the weighted fit, up to the factor
#' \eqn{\sqrt{n / (n - 1)}} by which the linearization route rescales every
#' variance. For any other link they use the expected information in place of
#' the observed. With `.data`, the case weights are read from its rows the way
#' the fit read them from its own data, so a frame whose rows are sorted or
#' shuffled is read correctly, and every column the fit's `weights` reads must
#' be in `.data`; a `subset` the fit was made under is not applied again, since
#' `.data` already holds the rows it kept. The weights read are then checked
#' against the fit's: they must be its values up to a constant multiple, and at
#' the fitted coefficients the weighted score over the rows of `.data`, less the
#' penalty for an additive fit, must vanish as the fit's did, which it does only
#' when each weight sits with the unit it was given to. Weights that cannot be
#' read that way, because a column is missing or because the fit read them from
#' outside its data, and weights that fail either check, such as a column that
#' shares a name with the weights the fit read or one changed after the fit, are
#' refused with an error of class `propensity_ipw_ps_weights_error`. Without
#' `.data` the fit's own weights are read in the order of its own rows, and an
#' outcome model fit to other rows is refused before they are read, with an
#' error of class `propensity_length_error` when the row counts differ and
#' `propensity_ipw_weights_mismatch_error` when the same number of rows is in
#' another order. For a [stats::glm()] fit, multiplying all case weights by
#' the same constant scales the score and the information matrix equally. The
#' constant cancels from the correction, so the linearization route ignores
#' constant case weights.
#'
#' For an [mgcv::gam()] fit, the penalty does not scale with the case weights.
#' The linearization route puts weights read from `.data` back on the scale
#' used to fit the model and keeps constant case weights other than 1.
#'
#' The robust diagnostic drops the correction, and with it any use of the case
#' weights, which is what makes it a diagnostic.
#'
#' @references
#' Stefanski LA, Boos DD. The calculus of M-estimation. *The American
#' Statistician*. 2002;56(1):29--38. \doi{10.1198/000313002753631330}
#'
#' Kostouraki A, Hajage D, Rachet B, et al. On variance estimation of the
#' inverse probability-of-treatment weighting estimator: A tutorial for
#' different types of propensity score weights. *Statistics in Medicine*.
#' 2024;43(13):2672--2694. \doi{10.1002/sim.10078}
#'
#' Lunceford JK, Davidian M. Stratification and weighting via the propensity
#' score in estimation of causal treatment effects: a comparative study.
#' *Statistics in Medicine*. 2004;23(19):2937--2960. \doi{10.1002/sim.1903}
#'
#' Williamson EJ, Forbes A, White IR. Variance reduction in randomised trials by
#' inverse probability weighting using the propensity score. *Statistics in
#' Medicine*. 2014;33(5):721--737. \doi{10.1002/sim.5991}
#'
#' Reifeis SA, Hudgens MG. On variance of the treatment effect in the treated
#' when estimated by inverse probability weighting. *American Journal of
#' Epidemiology*. 2022;191(6):1092--1097. \doi{10.1093/aje/kwac014}
#'
#' Shu D, Young JG, Toh S, Wang R. Variance estimation in inverse probability
#' weighted Cox models. *Biometrics*. 2021;77(3):1101--1117.
#' \doi{10.1111/biom.13332}
#'
#' Robins JM, Hernán MA, Brumback B. Marginal structural models and causal
#' inference in epidemiology. *Epidemiology*. 2000;11(5):550--560.
#' \doi{10.1097/00001648-200009000-00011}
#'
#' Cole SR, Hernán MA. Constructing inverse probability weights for marginal
#' structural models. *American Journal of Epidemiology*.
#' 2008;168(6):656--664. \doi{10.1093/aje/kwn164}
#'
#' Hernán MA, Robins JM. *Causal Inference: What If*. Boca Raton: Chapman &
#' Hall/CRC; 2020.
#'
#' Leyrat C, Seaman SR, White IR, et al. Propensity score analysis with partially
#' observed covariates: How should multiple imputation be used? *Statistical
#' Methods in Medical Research*. 2019;28(1):3--19.
#' \doi{10.1177/0962280217713032}
#'
#' @return Methods of `ipw()` return an S3 object of class `ipw`. That result
#'   class is shared across packages and its components, its `print()` method,
#'   and its `as.data.frame()` method are documented at
#'   [causalgenerics::new_ipw()]. propensity's methods fill every component;
#'   three of them take propensity-specific values:
#' \describe{
#'   \item{`estimand`}{One of `"ate"`, `"att"`, `"atu"`, `"atm"`, `"ato"`,
#'     `"entropy"`, or `"dose_overlap"`.}
#'   \item{`se_method`}{One of `"mestimation"`, `"linearization"`, or
#'     `"robust"`.}
#'   \item{`fit`}{The fitted M-estimator object when `se_method` is
#'     `"mestimation"`. Calling [stats::vcov()] or
#'     [generics::tidy()] on this object exposes the full stacked system of
#'     estimating equations, including the propensity score, outcome, and
#'     estimand parameters. It is `NULL` under `"linearization"` and
#'     `"robust"`, neither of which solves a system.}
#' }
#'
#'   A result estimated with `.cluster` carries one further component and one
#'   further class:
#' \describe{
#'   \item{`n_clusters`}{The number of clusters in the cluster-robust variance,
#'     as an integer. Absent from a result estimated without `.cluster`.}
#'   \item{class `ipw_clustered`}{Placed ahead of `ipw`, so that
#'     [stats::df.residual()] reports the number of clusters less one,
#'     [stats::confint()], `as.data.frame()`, and [`tidy()`][tidy.ipw()] use
#'     the same t distribution for every interval and p-value, marginal or
#'     conditional, and `print()` reports the number of clusters; see
#'     [`df.residual()`][df.residual.ipw_clustered()].}
#' }
#'
#'   The result answers the standard model accessors, which causalgenerics
#'   registers for the shared class: [stats::coef()] and [stats::confint()] for
#'   the reported effects, [stats::vcov()] for their covariance,
#'   [stats::nobs()] and [stats::df.residual()] for the counts describing the
#'   fit, and [stats::weights()] for the [psw()] vector the outcome model was
#'   fit with. Coefficients are named for the effect measure and the contrast
#'   together, the contrast being the level a counterfactual mean belongs to or
#'   the pair of levels an effect measure compares, and for the subgroup as well
#'   where `.by` reports one row per subgroup. Which surface [stats::coef()],
#'   [stats::vcov()], and [stats::confint()] report follows the presentation
#'   mode the result records, described under `effects` above.
#'
#'   Under `se_method = "mestimation"` the stored `wt_mod` and `outcome_mod` are
#'   the models supplied, carrying their block of the joint sandwich. Calling
#'   [stats::vcov()] on either reports a covariance that accounts for the whole
#'   system having been estimated from the same data, rather than the one the
#'   model's own fitting routine reports. The models supplied are left as they
#'   were fit. Linearization solves no such system, so its component models are
#'   stored unchanged.
#'
#' @examples
#' # Simulate data with a confounder, binary exposure, and binary outcome
#' set.seed(123)
#' n <- 200
#' x1 <- rnorm(n)
#' z <- rbinom(n, 1, plogis(0.5 * x1))
#' y <- rbinom(n, 1, plogis(-0.5 + 0.8 * z + 0.3 * x1))
#' dat <- data.frame(x1, z, y)
#'
#' # Step 1: Fit a propensity score model
#' ps_mod <- glm(z ~ x1, data = dat, family = binomial())
#'
#' # Step 2: Calculate ATE weights and fit a weighted outcome model
#' wts <- wt_ate(ps_mod)
#' outcome_mod <- glm(y ~ z, data = dat, family = quasibinomial(), weights = wts)
#'
#' # Step 3: Estimate causal effects with correct standard errors
#' result <- ipw(ps_mod, outcome_mod)
#' result
#'
#' # Exponentiate log-RR and log-OR to get RR and OR
#' as.data.frame(result, exponentiate = TRUE)
#'
#' # Continuous outcome example
#' y_cont <- 2 + 0.8 * z + 0.3 * x1 + rnorm(n)
#' dat$y_cont <- y_cont
#' outcome_cont <- lm(y_cont ~ z, data = dat, weights = wts)
#' ipw(ps_mod, outcome_cont)
#'
#' # Effect modification: the effect within each level of a factor, and the
#' # difference between them. The outcome model carries the exposure-by-modifier
#' # term that lets the effect differ across the strata.
#' dat$grp <- factor(rep(c("a", "b"), length.out = n))
#' ps_grp <- glm(z ~ x1 + grp, data = dat, family = binomial())
#' wts_grp <- wt_ate(ps_grp)
#' outcome_grp <- glm(
#'   y ~ z * grp + x1,
#'   data = dat,
#'   family = quasibinomial(),
#'   weights = wts_grp
#' )
#' ipw(ps_grp, outcome_grp, .by = grp)
#'
#' # The same fit with the weights stabilized on the modifier. The numerator is
#' # the probability of the exposure each unit took given `grp`, which is the
#' # shape the default stabilizer has and conditions only on a variable the
#' # outcome model reads, so it tightens the weights without moving the estimand.
#' num_grp <- glm(z ~ grp, data = dat, family = binomial())
#' p_grp <- fitted(num_grp)
#' wts_stab <- wt_ate(
#'   ps_grp,
#'   stabilize = TRUE,
#'   stabilization_score = ifelse(dat$z == 1, p_grp, 1 - p_grp)
#' )
#' sd(wts_grp)
#' sd(wts_stab)
#' outcome_stab <- glm(
#'   y ~ z * grp + x1,
#'   data = dat,
#'   family = quasibinomial(),
#'   weights = wts_stab
#' )
#' ipw(ps_grp, outcome_stab, .by = grp)
#'
#' # Continuous exposure: an lm propensity model of the dose on covariates,
#' # weights, which are stabilized by default for a continuous exposure, and a
#' # weighted marginal structural outcome model
#' a <- 0.5 + 0.8 * x1 + rnorm(n)
#' y_dose <- 1 + 0.6 * a + 0.3 * x1 + rnorm(n)
#' dat$a <- a
#' dat$y_dose <- y_dose
#' ps_cont <- lm(a ~ x1, data = dat)
#' wts_cont <- wt_ate(ps_cont)
#' msm <- lm(y_dose ~ a, data = dat, weights = wts_cont)
#' ipw(ps_cont, msm)
#'
#' # A dose-response curve written as a basis matrix reports one row per basis
#' # coefficient. The model frame of such a fit holds the basis rather than the
#' # dose, so `.data` supplies the exposure.
#' msm_curve <- lm(y_dose ~ poly(a, 2), data = dat, weights = wts_cont)
#' ipw(ps_cont, msm_curve, .data = dat)
#'
#' @examplesIf requireNamespace("nnet", quietly = TRUE)
#' # Categorical exposure: a multinomial propensity model and per-level contrasts
#' set.seed(2)
#' n <- 300
#' x1 <- rnorm(n)
#' a <- factor(sample(c("a", "b", "c"), n, replace = TRUE))
#' y <- rbinom(n, 1, plogis(-0.5 + 0.4 * (a == "b") + 0.8 * (a == "c") + 0.3 * x1))
#' dat_cat <- data.frame(x1, a, y)
#'
#' ps_cat <- nnet::multinom(a ~ x1, data = dat_cat, trace = FALSE)
#' ps_mat <- predict(ps_cat, type = "probs")
#' wts_cat <- wt_ate(ps_mat, dat_cat$a, exposure_type = "categorical")
#' outcome_cat <- glm(y ~ a, data = dat_cat, family = quasibinomial(), weights = wts_cat)
#' ipw(ps_cat, outcome_cat)
#'
#' @seealso
#' [wt_ate()], [wt_att()], [wt_atu()], [wt_atm()], [wt_ato()], [wt_entropy()]
#'   for calculating propensity score weights.
#'
#' [ps_trim()], [ps_trunc()] for handling extreme propensity scores before
#'   weighting.
#'
#' @name ipw-methods
#' @exportS3Method causalgenerics::ipw glm
#' @importFrom causalgenerics new_ipw new_ipw_model
#' @importFrom stats cov dnorm family formula model.frame model.matrix
#' @importFrom stats model.weights predict qnorm var
ipw.glm <- function(
  wt_mod,
  outcome_mod,
  ...,
  .data = NULL,
  .by = NULL,
  .cluster = NULL,
  estimand = NULL,
  ps_link = NULL,
  conf_level = 0.95,
  se_method = c("mestimation", "linearization", "robust"),
  effects = c("marginal", "conditional")
) {
  rlang::check_dots_empty()
  .by <- rlang::enquo(.by)
  .cluster <- rlang::enquo(.cluster)
  se_method <- rlang::arg_match(se_method)

  # Whether the caller named a reading, read before `arg_match()` resolves the
  # default and loses the distinction. The continuous route needs it: a fit
  # whose exposure enters the outcome model through several columns records the
  # conditional reading either way, and what changes is whether that is a
  # default being explained or a reading the caller asked for.
  #
  # A whole set of readings is one of them no more than a missing argument is.
  # It is what a wrapper carrying this argument's default forwards, and a caller
  # of that wrapper who named nothing has named nothing here either.
  effects_named <- !missing(effects) && length(effects) == 1L
  effects <- rlang::arg_match(effects)
  assert_class(wt_mod, "glm")
  assert_class(outcome_mod, c("glm", "lm"))
  check_ipw_ps_response(wt_mod)

  # The two things about a `.by` request that can be settled before the modifier
  # is read, in the order a request fails in: the standard error method, then
  # the exposure type. The exposure refusal sits inside the continuous branch
  # below, so a request naming both is refused for the method it cannot use
  # rather than for the exposure it cannot use either.
  check_ipw_by_method(.by, se_method)

  # A gaussian-family propensity model indicates a continuous exposure. Route it
  # to the shared continuous path, which an lm propensity model also uses; the two
  # share fitted values and so produce identical estimates and standard errors.
  if (identical(wt_mod$family$family, "gaussian")) {
    check_ipw_by_exposure(.by)

    return(ipw_continuous_estimate(
      wt_mod,
      outcome_mod,
      .data = .data,
      .cluster = .cluster,
      estimand = estimand,
      ps_link = ps_link,
      conf_level = conf_level,
      se_method = se_method,
      effects = if (effects_named) effects
    ))
  }

  # Everything below reads `wt_mod` as a binary propensity score model, which
  # is what a binomial family makes it. A third family is neither that nor the
  # dose model the branch above takes, and reading it as the second of the two
  # would refuse it for the links a binary propensity score is written for: a
  # set the fit could not be refit into, and a remedy for a model the caller
  # did not fit. So the family is read here, ahead of the link.
  check_ipw_model_family(wt_mod)

  # An additive fit's coefficients are the root of the penalized logistic
  # score, so the two methods that read the propensity score model's score, the
  # stacked system and the linearization, read it with the penalty its
  # smoothing parameters define. A fit whose penalty cannot be rebuilt is
  # refused here for both. The robust diagnostic reads the weights as known
  # constants and never the score, so it skips this reading. It still refuses
  # a separated fit, through the saturation guard below, and it never sees the
  # additive part of a `gamm()` fit, which carries the `gam` class without
  # `glm` and is refused by the default method.
  #
  # A factor level at which every unit has one exposure separates an additive
  # fit as it does a `glm`, and the reading below would refuse the fit for the
  # saturated probabilities or the score gap that follow from it. The refusal
  # of that level names the cause, so an additive fit meets it first. The
  # clusters are read here from the frame the fit or `.data` gives, so that the
  # levels can still be called clusters; where they cannot be read yet, the
  # refusal calls them levels.
  #
  # A fit with a random effect is read for the shape of its random effects
  # under every method, since the units of a group are dependent whatever the
  # standard errors are computed from: a shape that does not divide the data
  # into independent clusters is refused here for all three. The linearization
  # has no influence function for the profiled stack such a fit needs, so it is
  # refused for every fit with one.
  re_terms <- ipw_cluster_terms(wt_mod)
  if (!is.null(re_terms) && identical(se_method, "linearization")) {
    abort(
      c(
        "{.code se_method = \"linearization\"} is not available for a \\
        propensity score model with a random effect.",
        i = "Use {.code se_method = \"mestimation\"}."
      ),
      error_class = c(
        "propensity_ipw_se_method_unavailable_error",
        "propensity_method_error"
      )
    )
  }

  if (inherits(wt_mod, "gam") && !identical(se_method, "robust")) {
    check_ipw_single_exposure_levels(
      wt_mod,
      single_exposure_early_cluster(.cluster, wt_mod, .data),
      estimand = tryCatch(
        check_estimand(extract_weights(outcome_mod), estimand),
        error = function(e) NULL
      ),
      data = .data
    )
  }
  ps_gam <- if (!identical(se_method, "robust")) {
    ipw_binary_gam_model(
      wt_mod,
      read_at_fit = identical(se_method, "linearization"),
      terms = re_terms
    )
  }

  # Both standard error methods accept only the link `wt_mod` was fit with, so
  # the one value `ps_link` can carry without changing the result is the value
  # the default already resolves to. That leaves the argument as pure
  # redundancy. The warning comes after the continuous route above, so a
  # propensity model with no link to override is rejected outright rather than
  # deprecated and then rejected.
  if (!is.null(ps_link)) {
    lifecycle::deprecate_warn(
      "0.2.0",
      "ipw(ps_link)",
      details = "The link is always read from `wt_mod`, so `ps_link` can be \\
      dropped."
    )
  }

  # Guards first, on the weights that fit the outcome model. These carry the
  # psw attributes, so a modified propensity score is detected here before any
  # length reconciliation or estimand parsing that would otherwise fail
  # obliquely. Both standard error methods share these guards.
  wts <- extract_weights(outcome_mod)
  check_ipw_weights(wts)
  check_ipw_binary_focal(wts, wt_mod, .data = .data, estimand = estimand)
  check_ipw_linearization_numerator(wts, se_method)

  # After the refusal above, so that the one path a fitted numerator cannot be
  # estimated on is refused rather than warned about and then refused.
  check_ipw_stabilizer_coverage(wts, outcome_mod)

  if (identical(se_method, "mestimation")) {
    spec <- ipw_spec_binary(
      wt_mod,
      outcome_mod,
      .data = .data,
      estimand = estimand,
      ps_link = ps_link,
      .by = .by,
      .cluster = .cluster,
      ps_gam = ps_gam
    )
    check_ipw_single_exposure_levels(
      wt_mod,
      spec$cluster,
      estimand = spec$estimand,
      data = .data
    )
    fit <- ipw_mestimation(spec, conf_level = conf_level)

    # The derivative of the joint mode of a random intercept is a parameter of
    # the stack that describes no part of the model, so it is left out of the
    # propensity score model's covariance. The record of the random intercept
    # reads the whole covariance.
    re_fns <- spec$ps$re
    ps_vcov <- fit$ps_vcov
    fit$ps_vcov <- ipw_re_drop_helpers(ps_vcov, re_fns)

    components <- ipw_component_models(wt_mod, outcome_mod, fit)
    result <- new_ipw(
      estimand = spec$estimand,
      wt_mod = components$wt_mod,
      outcome_mod = components$outcome_mod,
      estimates = fit$estimates,
      se_method = "mestimation",
      fit = fit$fit,
      effects = effects
    )

    # A random intercept's variance is a parameter of the stack, so the result
    # reports it beside the estimates.
    if (!is.null(re_fns)) {
      result$random_intercept <- ipw_re_record(
        ps_gam$re,
        re_fns,
        fit$ps_theta,
        ps_vcov
      )
      check_ipw_re_shrinkage(
        result$random_intercept,
        wt_mod,
        route = "binary",
        local = ps_gam$re$local_labels
      )
    }
    return(ipw_record_clusters(result, spec$cluster))
  }

  exposure_name <- fmla_extract_left_chr(wt_mod)

  # Guards on the model structure run before the data is reconstructed, so a
  # model this path cannot support is rejected on its own terms rather than
  # through whatever the reconstruction happens to fail on first.
  check_ipw_offset(outcome_mod)
  check_ipw_outcome_response(outcome_mod)
  check_ipw_linearization_outcome(outcome_mod, exposure_name, se_method)
  check_ipw_outcome_family(outcome_mod)

  # Shared with the mestimation specs, so a propensity model that has lost the
  # data behind its fitting call raises the same guided error here and rebuilds
  # its design from `.data` the same way. The shared helper also reconciles a
  # `.data` whose row count disagrees with the fits, which this path needs
  # because everything below is sized to `.data` while the weights come from the
  # outcome model, and an unreconciled mismatch recycles the two against each
  # other and shrinks the standard errors with nothing signaled.
  #
  # A numerator model the weights were stabilized on is read below as well, so
  # the columns it reads join the ones `.data` has to supply and the rows it
  # dropped join the ones the restriction removes.
  num_mod <- numerator_model(wts)
  #
  # When the outcome model dropped rows the propensity score model kept, the
  # linearization reads the propensity score equations over every row that
  # model was fit to, which `.data` has to hold. The robust diagnostic reads
  # none of them.
  extracted <- ipw_extract_ps_design(
    wt_mod,
    outcome_mod,
    .data = .data,
    exposure_name = exposure_name,
    exposure_type = "binary",
    check_exposure_levels = TRUE,
    ps_X = ps_gam$design,
    numerator_mod = num_mod,
    outcome_rows = if (identical(se_method, "linearization")) {
      "stack"
    } else {
      "ignore"
    }
  )
  exposure <- extracted$exposure
  outcome <- extracted$outcome
  weight_matrix <- extracted$ps_X
  check_ipw_exposure_coding(
    outcome_mod,
    exposure,
    exposure_name,
    se_method,
    data_supplied = !is.null(.data)
  )

  # Every model is read from here on over the rows the exposure, the outcome,
  # and the weights above describe. A supplied `.data` is the frame the
  # extraction restricted to the rows the fits used: a fit under
  # `na.action = na.exclude` is given the full frame, and predicting from that
  # would give one value per row of it, read against vectors that are shorter.
  # Without `.data` every model is read off its own fit, over the rows it kept.
  model_data <- if (!is.null(.data)) extracted$mm_data

  # The clusters are read off the same frame, which is the one `.by` would be
  # read off on the M-estimation path, so a column is aligned to the units the
  # influence values below describe. Where the linearization reads the
  # propensity score equations over rows the outcome model dropped, the
  # influence values describe every row the propensity score model was fit to,
  # and the clusters are read over those rows instead, with a vector aligned to
  # the frame that model was given or to `.data`.
  cluster <- if (is.null(extracted$ps_rows)) {
    ipw_resolve_cluster(
      .cluster,
      extracted$mm_data,
      outcome_mod,
      from_data = !is.null(.data),
      data_rows = extracted$data_rows
    )
  } else {
    ipw_resolve_cluster(
      .cluster,
      extracted$ps_rows$data,
      wt_mod,
      from_data = TRUE,
      data_rows = extracted$ps_rows$data_rows,
      model_name = "the propensity score model"
    )
  }

  # The robust diagnostic reads the weights as known, but the units of a group
  # of a random effect are as dependent under it as under the stacked system,
  # so a `.cluster` that splits a group is refused here too, and without a
  # `.cluster` the groups are the clusters.
  cluster <- ipw_re_cluster(
    cluster,
    re_terms,
    data = extracted$mm_data,
    n = length(exposure)
  )

  # A factor level at which every unit has the same exposure gives scores that
  # pass every guard below. The clusters are known by now, so the refusal can
  # name the levels as clusters when the term groups the units as they do. The
  # estimand is resolved further down, with its own refusals, so it is read
  # here only to say what it does to those units, and left out when it cannot
  # be resolved.
  check_ipw_single_exposure_levels(
    wt_mod,
    cluster,
    estimand = tryCatch(check_estimand(wts, estimand), error = function(e) {
      NULL
    }),
    data = model_data
  )

  # Convert a factor or logical response to its 0/1 coding so the influence
  # values compute Y - mu on numeric values rather than factor level codes.
  # Covers both extraction routes above.
  outcome <- ipw_outcome_numeric(outcome)

  # `predict.lm` applies the fit's own contrasts to `newdata`, so the scores are
  # right either way, but it re-levels against `xlevels` first and warns that
  # doing so dropped a contrasts attribute the column happened to carry. That
  # attribute is redundant to the one predict is about to apply, so clear it.
  #
  # The linear predictors are taken and the scores derived from them, rather than
  # both being predicted, because the saturation guard below needs the same
  # linear predictors and predicting twice invites the two to be computed from
  # different data. This is what `predict(type = "response")` does: it puts the
  # linear predictors through the family's own inverse link, and the two forms
  # agree to the bit.
  #
  # An additive fit is read on its own terms. `predict.gam()` reads a `NULL`
  # `newdata` as a frame missing every variable, and with no `newdata` it pads
  # the rows an `na.exclude` fit dropped, so a fit read off itself gives the
  # linear predictors it keeps, which are the ones over the rows it used. Given
  # `.data`, it returns a one-dimensional array, which is flattened to the
  # vector every reader below expects.
  eta <- if (inherits(wt_mod, "gam")) {
    as.vector(
      if (is.null(model_data)) {
        wt_mod$linear.predictors
      } else {
        predict(wt_mod, newdata = model_data)
      }
    )
  } else {
    predict(
      wt_mod,
      newdata = drop_contrasts_attrs(model_data, names(wt_mod$contrasts))
    )
  }
  ps <- wt_mod$family$linkinv(eta)

  # The score factor, the weight derivatives, and the correction matrix are all
  # derived from `ps_link` and none of them consults the fitted model, so naming
  # a link other than the one `wt_mod` was fit with scales the estimation
  # correction by the wrong derivative. Only the standard errors move: the
  # estimates come from the outcome model and its weights and are untouched, and
  # the weight-consistency preflight cannot see it either, because the weights do
  # not depend on the link. That leaves nothing to notice, so reject it here.
  if (is.null(ps_link)) {
    ps_link <- wt_mod$family$link
  } else if (!identical(ps_link, wt_mod$family$link)) {
    fitted_link <- wt_mod$family$link
    abort(
      c(
        "{.arg ps_link} must match the link {.arg wt_mod} was fit with for \\
        {.val {se_method}} standard errors.",
        x = "{.arg ps_link} is {.val {ps_link}}; {.arg wt_mod} was fit with a \\
        {.val {fitted_link}} link.",
        i = "Omit {.arg ps_link} to use the model's own link, or refit \\
        {.arg wt_mod} with the link you intend."
      ),
      error_class = "propensity_ipw_link_error"
    )
  }

  # The influence functions are derived for the three links the M-estimation
  # path stacks, so a fit through any other is refused with the condition that
  # path raises, before anything reads the link. The robust diagnostic reads
  # the weights as known constants and never differentiates through the link,
  # so it reads such a fit.
  if (identical(se_method, "linearization")) {
    check_ipw_binary_ps_link(
      ps_link,
      settable = FALSE,
      call = rlang::current_env()
    )
  }

  # Runs before the weight-consistency preflight and before the estimand is
  # resolved, so a fit with no overlap at all is diagnosed as what it is rather
  # than as whatever the weights or the estimand happen to trip over first. The
  # estimand restriction below is the one worth naming: an estimand this path
  # has no influence functions for is refused with a pointer to the M-estimation
  # path, which on a separated fit would only meet the same separation there.
  check_ipw_ps_saturation(eta, link = wt_mod$family$link)

  if (!identical(length(exposure), length(outcome))) {
    abort(
      c(
        "{.arg exposure} and {.arg outcome} must be the same length.",
        x = "{.arg exposure} is length {length(exposure)}",
        x = "{.arg outcome} is length {length(outcome)}"
      ),
      error_class = "propensity_length_error"
    )
  }

  estimand <- check_estimand(wts, estimand)

  # The linearization influence functions are derived only for ate, att, ato, and
  # atm; atu and entropy require the mestimation path. Reject them here with the
  # documented classed error rather than letting the request reach derive_weights,
  # whose internal arg_match raises a bare, misleading error.
  #
  # The robust diagnostic uses none of those derivatives, but it is the same
  # route with the propensity correction dropped and it reports the same means,
  # so it accepts the estimands this route accepts and no others. That leaves
  # one set of requirements to learn rather than two.
  #
  # An estimand no method takes for a binary exposure is refused as that first,
  # since the advice below would send the caller to a method that refuses it.
  check_ipw_exposure_estimand("binary", estimand)
  if (!estimand %in% c("ate", "att", "ato", "atm")) {
    abort(
      c(
        "{.fun ipw} does not support {.val {se_method}} standard errors for \\
        the {.val {estimand}} estimand.",
        i = "Use {.code se_method = \"mestimation\"} for the {.val {estimand}} \\
        estimand."
      ),
      error_class = "propensity_method_error"
    )
  }

  # Recode the exposure to 0/1 for the influence functions, in parity with the
  # M-estimation recode. The marginal means below keep the original exposure so
  # they set the counterfactual levels the outcome model expects; the influence
  # values need the numeric indicator (wts * Z, exposure == 1, Z - ps).
  exposure_binary <- ipw_recode_binary_exposure(exposure)

  # The propensity scores above and the weights that fit the outcome model are
  # taken from two different places and nothing so far requires them to describe
  # the same analysis. Recompute the weights the scores imply and reject a
  # disagreement, the same check and the same message the M-estimation path
  # applies. It matters here because a mismatch moves only the standard errors:
  # the estimates come from the outcome model and its weights, so the output
  # looks untouched beside a variance that is quietly wrong.
  #
  # The stabilizer mirrors the M-estimation init seed exactly: a per-observation
  # score is used when the weights carry one, and otherwise a stabilized weight
  # is rebuilt from the group-constant default both paths share,
  # `ipw_default_stab_seed()`. That equivalence is what lets weights whose score
  # was dropped in a length-changing operation be caught here rather than
  # silently rebuilt from the wrong stabilizer.
  stab_score <- stabilization_score(wts)

  # A numerator model is read over the rows it kept, and without `.data` those
  # are its own rather than the ones the other models kept. A fit that kept
  # other rows is refused the way the M-estimation route refuses it, rather
  # than read against scores of another length.
  num_prob <- if (!is.null(num_mod)) {
    ipw_numerator_fitted(num_mod, model_data)
  }
  if (!is.null(num_prob)) {
    check_ipw_numerator_rows(length(num_prob), length(exposure))
  }

  recomputed_wts <- ipw_weight_fn("binary", estimand)(
    ps,
    exposure_binary,
    list(
      # A numerator model reports one probability per unit rather than one per
      # arm, so the rebuild reads it at the model's own fitted values. The
      # linearization refuses such weights above; the robust diagnostic reaches
      # here with them, and rebuilding them from the marginal seed would report
      # a disagreement about weights that agree.
      stab_prob = if (!is.null(num_prob)) {
        num_prob
      } else if (is_stabilized(wts) && is.null(stab_score)) {
        ipw_default_stab_seed(exposure_binary)
      },
      score = stab_score
    )
  )
  ipw_compare_weights(recomputed_wts, wts, "binary", estimand)
  ipw_run_rows_check(extracted$rows_check)

  marginal_means <- estimate_marginal_means(
    outcome_mod = outcome_mod,
    wts = wts,
    exposure = exposure,
    exposure_name = exposure_name,
    .data = model_data
  )

  uncorrected_lin_vars <- linearize_variables_for_wts(
    exposure_binary,
    outcome,
    wts,
    marginal_means
  )

  # The robust diagnostic stops here. Its influence functions are those of the
  # Hajek means with the weights entering as known constants, which is what
  # `linearize_variables_for_wts()` returns; the correction below is the whole
  # of what accounts for having estimated the propensity score, and dropping it
  # is what makes the reported variance the outcome model's own sandwich.
  n_lin <- length(outcome)
  lin_vars <- if (identical(se_method, "robust")) {
    uncorrected_lin_vars
  } else {
    # The rows the propensity score equations are read over. They are the rows
    # of the analysis unless the outcome model dropped some the propensity score
    # model kept, in which case they are every row that model was fit to and
    # the analysis rows are the ones among them with an outcome. A unit with no
    # outcome contributes to the propensity score equations and to nothing
    # else, which is the stacked system the fits describe: its weight and its
    # outcome enter as zero, so the mean equations and the derivatives of the
    # weights pass over it.
    ps_rows <- extracted$ps_rows
    stabilizer <- effective_stabilizer(wts, exposure_binary, estimand)
    if (is.null(ps_rows)) {
      ps_side <- list(
        data = model_data,
        exposure = exposure_binary,
        ps = ps,
        X = weight_matrix
      )
      observed <- rep(TRUE, length(outcome))
    } else {
      # An additive fit predicts a one-dimensional array, flattened here to the
      # vector the readers below multiply against the design.
      ps_full <- wt_mod$family$linkinv(as.vector(predict(
        wt_mod,
        newdata = drop_contrasts_attrs(ps_rows$data, names(wt_mod$contrasts))
      )))
      ps_side <- list(
        data = ps_rows$data,
        exposure = as.double(
          ps_rows$exposure == sort(unique(exposure))[[2]]
        ),
        ps = ps_full,
        X = ps_rows$X
      )
      observed <- ps_rows$observed
    }
    n_lin <- length(observed)
    on_ps_rows <- function(x) {
      if (length(x) == 1L) {
        return(rep(x, n_lin) * observed)
      }
      out <- double(n_lin)
      out[observed] <- x
      out
    }

    linearize_variables_for_ps(
      exposure = ps_side$exposure,
      outcome = on_ps_rows(outcome),
      wts = on_ps_rows(as.double(wts)),
      ps = ps_side$ps,
      estimand = estimand,
      weight_matrix = ps_side$X,
      marginal_means = marginal_means,
      uncorrected_lin_vars = linearize_variables_for_wts(
        ps_side$exposure,
        on_ps_rows(outcome),
        on_ps_rows(as.double(wts)),
        marginal_means
      ),
      ps_link = ps_link,
      prior_weights = ipw_linearization_prior_weights(
        wt_mod,
        ps_side,
        ps_link,
        penalty = ps_gam$penalty,
        ps_coefs = stats::coef(wt_mod),
        call = rlang::current_env()
      ),
      stabilizer = on_ps_rows(stabilizer),
      penalty = ps_gam$penalty,
      ps_coefs = stats::coef(wt_mod),
      call = rlang::current_env()
    )
  }

  # The parameters the CR1 correction for the clusters counts: the outcome
  # model's coefficients, which makes the robust diagnostic
  # `sandwich::vcovCL(type = "HC1")`, and on the linearization route the
  # propensity score model's as well, whose estimation that route accounts for.
  # The units it counts are the rows the influence values span, every row the
  # propensity score model read where the linearization reads its equations
  # over rows the outcome model dropped.
  n_params <- length(stats::coef(outcome_mod))
  if (!identical(se_method, "robust")) {
    n_params <- n_params + ncol(weight_matrix)
  }

  estimates <- calculate_estimates(
    lin_vars = lin_vars,
    marginal_means = marginal_means,
    n = n_lin,
    linear_regression = is_linear_regression(outcome_mod),
    conf_level = conf_level,
    exposure_levels = marginal_means$levels,
    se_method = se_method,
    cluster = ipw_cluster_influence(cluster, n_lin, n_params)
  )

  # The same collapse the M-estimation path reports, from the seam this path
  # finishes its estimates at. A degenerate fit is a property of the data and
  # the models rather than of how the variance was computed, and this path
  # produces the same shape: an outcome constant within each exposure arm
  # returns its contrast with an interval of no width.
  warn_ipw_degenerate_se(estimates)

  result <- new_ipw(
    estimand = estimand,
    wt_mod = wt_mod,
    outcome_mod = outcome_mod,
    estimates = estimates,
    se_method = se_method,
    fit = NULL,
    effects = effects
  )

  # The shrinkage of a random intercept is a property of the weights, so the
  # robust diagnostic warns about it as the stacked system does. It has no
  # boundary rule and so no boundary warning, and reads the share at the fit.
  share <- ipw_re_binary_fit_share(wt_mod, re_terms)
  if (!is.null(share)) {
    check_ipw_re_shrinkage(
      list(share = share, group = re_terms$group_name, held = NA_character_),
      wt_mod,
      route = "binary",
      local = ipw_re_local_labels(wt_mod, re_terms)
    )
  }

  ipw_mark_diagnostic_se(ipw_record_clusters(result, cluster))
}

# Shared continuous-exposure route for ipw.lm and the gaussian-family branch of
# ipw.glm. An lm and a gaussian glm propensity model share fitted values, so both
# reach the same M-estimation fit. Standard errors come only from M-estimation
# for a continuous exposure; the linearization path is not available.
#
# `effects` is `NULL` when the caller named no reading, which the methods above
# read off `missing()` before `arg_match()` resolves the default. The two are
# the same request for every fit but one: an exposure entering the outcome
# model through several columns records the conditional reading whichever way
# it was asked for, and only the unnamed request is announced.
ipw_continuous_estimate <- function(
  wt_mod,
  outcome_mod,
  .data = NULL,
  .cluster = NULL,
  estimand = NULL,
  ps_link = NULL,
  conf_level = 0.95,
  se_method = "mestimation",
  effects = NULL,
  call = rlang::caller_env()
) {
  # Before the class guard below, which reports a matrix-response fit as the
  # `mlm` its class vector says it is and sends the user to refit with the
  # `lm()` they already used. The response guard names the response instead.
  check_ipw_ps_response(wt_mod, call = call)

  # Weights built from a dose model with a fixed effect leave the units alone
  # in their level of it without a weight, so the outcome model weighted by
  # them has left those units out, or was fit to the data without them, and
  # the analysis is read over the others. The fit is restricted to them, and
  # so are `.data` and `.cluster`. Units alone in their level that the
  # outcome model kept, as weights built from the fitted values keep them,
  # stay in the fit. The model the user fit is the one the result keeps.
  dose <- ipw_within_dose_units(wt_mod, outcome_mod, .data, .cluster)
  wt_used <- dose$fit
  .data <- dose$data
  .cluster <- dose$cluster

  # An outcome model read as leaving out the units alone, or paired with the
  # units of the dose model by a count other than the rows the dose model was
  # given, is paired in order with those units, so the two fits have to hold
  # the same units, whether or not `.data` is supplied.
  if (!is.null(dose$outcome_rows)) {
    check_model_rows(
      wt_used,
      outcome_mod,
      error_class = "propensity_ipw_rows_mismatch_error",
      exposure_type = "continuous",
      call = call
    )
  }

  # The stacked system carries the propensity score model's own score, so the
  # registry decides what can be here: a class whose coefficients are not the
  # root of any equation it writes, such as a robust fit descending a
  # redescending loss or an additive fit holding a penalty this path cannot
  # place, would drift silently to the root of the one it does write, and the
  # estimates would describe a propensity score model the user never fit. The
  # refusal runs before every other guard here so that a
  # recognized model with no sandwich is reported as the method it lacks rather
  # than as the class it is.
  #
  # The entry the refusal is read from is the one the spec is built with, so
  # the model is read through the registry once for the call. What that saves
  # is more than a lookup for an additive fit, whose entry evaluates the smooth
  # basis its score is checked at and carries it.
  ps_model <- ipw_continuous_model(wt_used, call = call)
  check_ipw_continuous_model(ps_model, call = call)

  check_ipw_ps_link_absent(ps_link, "continuous", call = call)

  if (!se_method %in% c("mestimation", "robust")) {
    abort(
      c(
        "{.fun ipw} does not support {.val {se_method}} standard errors for \\
        continuous exposures.",
        i = "Use {.code se_method = \"mestimation\"} for a continuous exposure."
      ),
      error_class = "propensity_method_error",
      call = call
    )
  }

  # Guard the weights that fit the outcome model before building the spec, so a
  # modified propensity score is detected before any estimand parsing.
  wts <- extract_weights(outcome_mod)
  check_ipw_weights(wts, call = call)
  check_ipw_within_dose_numerator(dose, wts, se_method, call = call)
  check_ipw_stabilizer_coverage(wts, outcome_mod, call = call)

  spec <- ipw_spec_continuous(
    wt_used,
    outcome_mod,
    .data = .data,
    .cluster = .cluster,
    estimand = estimand,
    ps_model = ps_model,
    alone = dose$n_dropped > 0L,
    call = call
  )
  within <- ipw_within_dose_record(spec, dose)

  # The readings the result declares and the one it records, settled before
  # anything is solved so that a request for a reading the fit does not have is
  # refused rather than answered after the work of building it.
  #
  # Dose-overlap weights are read before the dose basis, so that a fit with
  # them gets their own reason whatever its outcome model is: the dose basis's
  # reason, that the model has several exposure coefficients, is false of
  # `y ~ a`.
  dose_basis <- ipw_is_dose_basis(spec)
  dose_overlap <- identical(spec$estimand, "dose_overlap")
  if (identical(se_method, "robust")) {
    check_ipw_continuous_robust(
      dose_basis,
      ps_model,
      estimand = spec$estimand,
      call = call
    )
  }
  readings <- c("marginal", "conditional")
  if (dose_overlap) {
    check_ipw_dose_overlap_effects(effects, call = call)
    if (is.null(effects)) {
      ipw_dose_overlap_announce()
    }
    effects <- "conditional"
    readings <- "conditional"
  } else if (dose_basis) {
    check_ipw_dose_basis_effects(effects, call = call)
    if (is.null(effects)) {
      ipw_dose_basis_announce()
    }
    effects <- "conditional"
    readings <- "conditional"
  } else if (is.null(effects)) {
    effects <- "marginal"
  }

  if (identical(se_method, "robust")) {
    result <- ipw_continuous_robust(
      spec,
      wt_mod,
      outcome_mod,
      conf_level = conf_level,
      effects = effects,
      call = call
    )
    result$within_cluster <- within
    return(ipw_record_overlap(result, spec))
  }

  inform_ipw_dose_range_held(spec$tilt)
  fit <- ipw_mestimation(spec, conf_level = conf_level, call = call)

  # The coefficients the delete-one-cluster variance found estimated from one
  # cluster alone. The reading the result records decides which of them are
  # reported rows.
  layout <- fit$layout
  reported <- if (identical(effects, "conditional")) {
    layout$idx$out
  } else {
    layout$idx$out[spec$coefficients$col]
  }
  models <- rep(NA_character_, length(layout$init))
  models[layout$idx$ps] <- "wt_mod"
  models[layout$idx$out] <- "outcome_mod"
  # The parameters of neither model stabilize the weights, and the message
  # names what they describe.
  roles <- rep(NA_character_, length(layout$init))
  if (identical(spec$numerator, "marginal")) {
    roles[layout$idx$stab] <- "the marginal distribution of the exposure"
  } else if (identical(spec$numerator, "model")) {
    roles[layout$idx$stab] <- "the numerator model of the weights"
  }
  roles[layout$idx$tilt] <- "the dose range of the weights"
  ipw_jackknife_conditions(
    fit$jackknife$singular,
    labels = names(layout$init),
    models = models,
    reported = reported,
    roles = roles,
    cluster = spec$cluster,
    rows = ipw_jackknife_rows(spec, length(fit$jackknife$modulus)),
    call = call
  )

  # The helpers of a random intercept describe no part of the model, so they
  # are left out of the propensity score model's covariance, and the record of
  # the random intercept reads the whole covariance.
  ps_vcov <- fit$ps_vcov
  fit$ps_vcov <- ipw_re_drop_helpers(ps_vcov, spec$ps$re)

  # A coefficient the stack read again after a column was left out keeps the
  # name of the fit's coefficient but means something else, so its variance
  # is not that coefficient's. It is reported as missing, as the variance of a
  # coefficient held fixed is.
  reread <- intersect(spec$ps$reread, rownames(fit$ps_vcov))
  if (length(reread)) {
    fit$ps_vcov[reread, ] <- NA_real_
    fit$ps_vcov[, reread] <- NA_real_
  }
  components <- ipw_component_models(wt_mod, outcome_mod, fit)

  # A dose-basis fit, and a fit with dose-overlap weights, declares the one
  # reading it has, so the result class refuses the other wherever it is asked
  # for and this package adds no methods of its own to carry that refusal.
  result <- new_ipw(
    estimand = spec$estimand,
    wt_mod = components$wt_mod,
    outcome_mod = components$outcome_mod,
    estimates = fit$estimates,
    se_method = "mestimation",
    fit = fit$fit,
    effects = effects,
    readings = readings
  )

  # A random intercept's variance is a parameter of the stack, so the result
  # reports it beside the estimates.
  if (identical(ps_model$kind, "gam_re")) {
    result$random_intercept <- ipw_re_record(
      ps_model$re,
      spec$ps$re,
      fit$ps_theta,
      ps_vcov
    )
    check_ipw_re_shrinkage(
      result$random_intercept,
      wt_mod,
      route = "continuous",
      local = ps_model$re$local_labels,
      call = call
    )
  }
  result$within_cluster <- within

  ipw_record_overlap(
    ipw_record_clusters(
      ipw_record_cr3(result, spec$cluster, fit$jackknife),
      spec$cluster
    ),
    spec
  )
}

# Say once, before the solve, that a limit of the dose range of overlap
# weights is held at its recorded value. A limit that many units share does
# not move when a cluster is deleted, which is also what the empirical quantile
# of a distribution with an atom does, so its row holds it fixed and its
# sampling variation is left out of every standard error.
inform_ipw_dose_range_held <- function(tilt) {
  held <- tilt$held
  if (!any(held) || be_quiet()) {
    return(invisible(FALSE))
  }

  text <- if (all(held)) {
    "The lower and upper limits of the dose range are values many units \\
    share, so they are held fixed in the standard errors."
  } else if (held[1]) {
    "The lower limit of the dose range is a value many units share, so it is \\
    held fixed in the standard errors."
  } else {
    "The upper limit of the dose range is a value many units share, so it is \\
    held fixed in the standard errors."
  }

  inform(text, message_class = "propensity_ipw_dose_range_held_message")
  invisible(TRUE)
}

# Record on a result fit with overlap weights for a dose the population its
# coefficients describe: the share `alpha` the weights trimmed from each end,
# the dose range, the number of analyzed units outside it, and the number
# inside it with their effective sample size, `sum(w)^2 / sum(w^2)`. The
# interval is too narrow when few units carry the weight, so `print()` and
# `glance()` report the figure beside the estimates.
#
# Dose-overlap weights have no range, so their record is the number of
# analyzed units and the effective sample size over all of them. Other results
# are returned as they are.
ipw_record_overlap <- function(result, spec) {
  if (identical(spec$estimand, "dose_overlap")) {
    weights <- spec$outcome$weights
    result$overlap <- list(
      n = length(weights),
      ess = sum(weights)^2 / sum(weights^2)
    )
    class(result) <- c("ipw_overlap", class(result))
    return(result)
  }

  tilt <- spec$tilt
  if (is.null(tilt)) {
    return(result)
  }

  weights <- spec$outcome$weights[tilt$inside]
  result$overlap <- list(
    alpha = tilt$alpha,
    dose_range = tilt$dose_range,
    n_outside = sum(!tilt$inside),
    n_inside = sum(tilt$inside),
    ess = sum(weights)^2 / sum(weights^2)
  )
  class(result) <- c("ipw_overlap", class(result))
  result
}

#' Print a result fit with overlap weights for a dose
#'
#' Overlap weights for a continuous exposure describe the units inside a dose
#' range, weighted toward those whose covariates are compatible with every dose
#' in it. Printing a result fit with them writes what [print()][base::print]
#' writes for any [ipw()] result, with one line under the estimand that names
#' the dose range, the share `alpha` of the doses trimmed from each end, and
#' the effective sample size of the units in the range. The standard error
#' tends to be too small when few units carry the weight, so check that figure
#' against the number of units beside it. See **Continuous propensity score
#' models** in [ipw()].
#'
#' A result fit with dose-overlap weights from [wt_dose_overlap()] prints two
#' lines under the estimand instead: one saying that the target population
#' changes with the dose, so differences between doses are not effects of the
#' dose alone, and one giving the effective sample size out of the number of
#' units. See **Effect measures** in [ipw()].
#'
#' @param x An `ipw` result fit with weights from [wt_ato()] or
#'   [wt_dose_overlap()] for a continuous exposure.
#' @param ... Passed to the next method.
#'
#' @return `x`, invisibly.
#'
#' @examples
#' set.seed(3)
#' n <- 400
#' x <- rnorm(n)
#' a <- 0.5 * x + rnorm(n)
#' y <- 1 + 0.6 * a + x + rnorm(n)
#' dat <- data.frame(x, a, y)
#'
#' dose_mod <- lm(a ~ x, data = dat)
#' dat$wts <- wt_ato(dose_mod, alpha = 0.01)
#' outcome_mod <- lm(y ~ a, data = dat, weights = wts)
#'
#' print(ipw(dose_mod, outcome_mod))
#'
#' @seealso [ipw()] for the estimator, and [wt_ato()] for the weights.
#'
#' @export
print.ipw_overlap <- function(x, ...) {
  inner <- x
  class(inner) <- setdiff(class(x), "ipw_overlap")
  printed <- utils::capture.output(print(inner, ...))

  at <- match(TRUE, startsWith(printed, "Estimand:"))
  line <- if (identical(x$estimand, "dose_overlap")) {
    ipw_dose_overlap_lines(x$overlap)
  } else {
    ipw_overlap_line(x$overlap)
  }
  if (is.na(at)) {
    printed <- c(line, printed)
  } else {
    printed <- append(printed, line, after = at)
  }
  cat(printed, sep = "\n")

  invisible(x)
}

# The line `print()` adds for a result fit with overlap weights for a dose.
ipw_overlap_line <- function(overlap) {
  where <- if (all(is.finite(overlap$dose_range))) {
    range <- signif(overlap$dose_range, 3)
    paste0("doses from ", range[1], " to ", range[2])
  } else {
    "every dose"
  }
  units <- if (all(is.finite(overlap$dose_range))) {
    " units in the range"
  } else {
    " units"
  }

  paste0(
    "Overlap population, ",
    where,
    " (alpha = ",
    overlap$alpha,
    "); effective sample size ",
    format(round(overlap$ess), big.mark = ","),
    " of ",
    format(overlap$n_inside, big.mark = ","),
    units
  )
}

# The lines `print()` adds for a result fit with dose-overlap weights.
ipw_dose_overlap_lines <- function(overlap) {
  c(
    paste(
      "Dose-overlap curve: the target population changes with the dose, so",
      "differences between doses are not effects of the dose alone."
    ),
    paste0(
      "Effective sample size ",
      format(round(overlap$ess), big.mark = ","),
      " of ",
      format(overlap$n, big.mark = ","),
      " units"
    )
  )
}

# Refuse `se_method = "robust"` for a continuous exposure where it has no
# reading or no released route. It reports the marginal reading alone, from the
# weighted outcome model, and a fit with dose-overlap weights or a dose-basis
# outcome model has only the conditional one. The estimand is checked first,
# so the error for dose-overlap weights gives that reason whatever the outcome
# model is, and it carries the classes every refusal of an unavailable method
# carries. A random-intercept dose model is refused as well.
check_ipw_continuous_robust <- function(
  dose_basis,
  ps_model,
  estimand = NULL,
  call = rlang::caller_env()
) {
  if (identical(estimand, "dose_overlap")) {
    abort(
      c(
        "{.fun ipw} does not support {.val robust} standard errors for \\
        {.val dose_overlap} weights.",
        x = "A fit with these weights has only the conditional reading, and \\
        {.code se_method = \"robust\"} reports only the marginal one.",
        i = "Use {.code se_method = \"mestimation\"}."
      ),
      error_class = c(
        "propensity_ipw_se_method_unavailable_error",
        "propensity_method_error"
      ),
      call = call
    )
  }

  if (dose_basis) {
    abort(
      c(
        "{.fun ipw} does not support {.val robust} standard errors when \\
        {.arg outcome_mod} has more than one exposure coefficient.",
        x = "Such a fit has only the conditional reading, and \\
        {.code se_method = \"robust\"} reports only the marginal one.",
        i = "Use {.code se_method = \"mestimation\"}."
      ),
      error_class = "propensity_method_error",
      call = call
    )
  }

  if (identical(ps_model$kind, "gam_re")) {
    abort(
      c(
        "{.fun ipw} does not support {.val robust} standard errors for a \\
        continuous exposure modeled with a random intercept.",
        i = "Use {.code se_method = \"mestimation\"}."
      ),
      error_class = "propensity_method_error",
      call = call
    )
  }

  invisible(TRUE)
}

# `se_method = "robust"` for a continuous exposure: the marginal reading's row
# with the delete-one-cluster variance of the weighted outcome model, its
# weights held as known (see `ipw_robust_jackknife()`). The conditional reading
# has no standard errors here, as for a binary exposure, so the outcome model is
# stored unwrapped and a flagged coefficient that is not the exposure's is held
# fixed with a message.
ipw_continuous_robust <- function(
  spec,
  wt_mod,
  outcome_mod,
  conf_level,
  effects,
  call = rlang::caller_env()
) {
  ipw_check_spec(spec, call = call)

  record <- new.env(parent = emptyenv())
  record$noun <- if (is.null(spec$cluster)) "unit" else "cluster"
  n <- nrow(stats::model.matrix(outcome_mod))
  id <- spec$cluster$id
  if (!is.null(id) && length(id) != n) {
    abort(
      "The clusters do not match the rows of the outcome model.",
      error_class = "propensity_internal_error",
      .internal = TRUE,
      call = call
    )
  }
  jackknife <- ipw_robust_jackknife(outcome_mod, id, record)
  if (is.null(jackknife)) {
    abort_ipw_no_variance(spec, call = call)
  }

  col <- spec$coefficients$col
  labels <- names(stats::coef(outcome_mod))
  ipw_jackknife_conditions(
    jackknife$singular,
    labels = labels,
    models = rep("outcome_mod", length(labels)),
    reported = col,
    cluster = spec$cluster,
    rows = rownames(stats::model.matrix(outcome_mod)),
    call = call
  )

  variance <- jackknife$variance
  estimates <- ipw_estimates_frame(
    effect = spec$coefficients$effect,
    contrast = spec$coefficients$contrast,
    group = spec$coefficients$group,
    estimate = unname(stats::coef(outcome_mod)[col]),
    std.err = unname(sqrt(diag(variance))[col]),
    conf_level = conf_level,
    df = ipw_cluster_reference_df(spec$cluster)
  )
  attr(estimates, "ipw_vcov") <- ipw_vcov_block(
    variance,
    col,
    ipw_effect_labels(estimates)
  )
  warn_ipw_degenerate_se(estimates, call = call)

  result <- new_ipw(
    estimand = spec$estimand,
    wt_mod = wt_mod,
    outcome_mod = outcome_mod,
    estimates = estimates,
    se_method = "robust",
    fit = NULL,
    effects = effects
  )
  result <- ipw_record_cr3(result, spec$cluster, jackknife)
  ipw_mark_diagnostic_se(ipw_record_clusters(result, spec$cluster))
}

# The names of the units of a continuous exposure's stack where there are no
# clusters, read from whichever design has one row per unit of it, so that a
# message can name the row of the data a unit is. `NULL` where neither has.
ipw_jackknife_rows <- function(spec, n_units) {
  for (X in list(spec$outcome$X, spec$ps$X)) {
    if (!is.null(X) && identical(nrow(X), n_units)) {
      return(rownames(X))
    }
  }
  NULL
}

# Record that a clustered result of a continuous exposure carries the
# delete-one-cluster (CR3) variance rather than the CR1 sandwich, so that what
# it prints names the variance it has. `jackknife` is what the rule found when
# that variance was computed, and `NULL` where it was not: a direct solve that
# left the equations unsolved, or one whose summed derivative could not be
# inverted, carries the sandwich of that solve.
ipw_record_cr3 <- function(result, cluster, jackknife) {
  if (!is.null(cluster) && !is.null(jackknife)) {
    result$cluster_correction <- "CR3"
  }
  result
}

# The exposure a fitted propensity score model implies is read off its family:
# a gaussian one models a dose, and a binomial one models the probability of a
# binary exposure. A model of a third family is neither, so what it needs said
# is the family it has and the family each exposure type is written for, rather
# than the links whichever of the two routes it happened to reach is written
# for.
check_ipw_model_family <- function(wt_mod, call = rlang::caller_env()) {
  family <- wt_mod[["family"]]
  if (is_binomial_family(family)) {
    return(invisible(TRUE))
  }

  described <- if (is.list(family) && family_is_named(family)) {
    "{.arg wt_mod} was fit with {.code {model_family_label(family)}}."
  } else {
    "{.arg wt_mod} names no family {.fun ipw} can read an exposure from."
  }

  abort(
    c(
      "{.fun ipw} reads the exposure {.arg wt_mod} models off its family, and \\
      supports a binomial family for a binary exposure and a gaussian family \\
      for a continuous exposure.",
      x = described,
      i = "Refit {.arg wt_mod} with {.fun stats::binomial} for a binary \\
      exposure, or with {.fun stats::lm} or \\
      {.code stats::glm(family = gaussian())} for a continuous exposure."
    ),
    error_class = "propensity_model_family_error",
    call = call
  )
}

# The binary numerator block reads a numerator model as an unpenalized
# logistic fit, on the single-treatment route and on the joint route that
# shares it. An additive fit's coefficients are the root of the penalized score
# instead, so a block written without the penalty would describe a numerator
# that was not fit, and the refusal belongs to the model rather than to a
# method. What is refused is the standard error and not the weights:
# `wt_ate()` reads the same fit and builds them from its fitted probabilities.
#
# The binary propensity score model itself is stacked at its penalized score
# by `ipw_binary_gam_model()`, so this guard is for the numerator alone.
check_ipw_binary_gam <- function(
  wt_mod,
  arg = "stabilize",
  what = "a binary numerator model",
  component = NULL,
  call = rlang::caller_env()
) {
  if (!inherits(wt_mod, "gam")) {
    return(invisible(TRUE))
  }

  label <- ipw_model_arg_label(arg, component)

  abort(
    c(
      "{.fun ipw} stacks {what} at the unpenalized \\
      score of a {.fun stats::glm}.",
      x = paste0(
        label,
        " has class {.cls {class(wt_mod)}}, whose coefficients are the root \\
        of a penalized score instead, so every standard error here would \\
        describe a model that was not fit."
      ),
      i = paste0(
        "Refit ",
        label,
        " as a {.fun stats::glm}, writing the shape each smooth term carries \\
        out as columns of the formula."
      ),
      i = ipw_continuous_resample_hint()
    ),
    error_class = c(
      "propensity_ipw_se_method_unavailable_error",
      "propensity_method_error"
    ),
    call = call
  )
}

# Whether the numerator the weights were stabilized on conditions on anything
# the reported model does not read.
#
# A numerator fit on V divides every weight by a quantity that varies with V, so
# the pseudo-population it builds is one in which V still predicts the exposure.
# Confounding by V remains there, and what the weighted fit identifies is the
# effect within levels of V rather than the marginal one (Robins et al. 2000;
# Cole and Hernán 2008). Only a marginal structural model carrying V reports
# what those weights were built for, so a reported model that omits V is told
# about V.
#
# The two sides are compared as variables rather than as terms. A model reading
# `factor(v)`, `poly(v, 2)`, or `splines::ns(v, 3)` is conditional on V whatever
# shape the term takes, and `all.vars()` reaches past the call to the names
# inside it, so only a variable that is truly absent is reported.
#
# It is a warning rather than a refusal, for the reason the `.by` report is one:
# the fit is a real weighted estimator of something, the numbers are the
# caller's to keep, and what changed is which estimand they belong to.
check_ipw_stabilizer_coverage <- function(
  wts,
  outcome_mod,
  call = rlang::caller_env()
) {
  models <- ipw_stabilizer_models(wts)

  if (!length(models)) {
    return(invisible(TRUE))
  }

  # One report per call rather than one per model: the joint route carries a
  # numerator for each component, and a reader told about one of them would add
  # it, refit, and be told about the other.
  variables <- unique(unlist(
    lapply(models, numerator_model_variables),
    use.names = FALSE
  ))
  uncovered <- setdiff(variables, ipw_outcome_model_variables(outcome_mod))

  if (!length(uncovered)) {
    return(invisible(TRUE))
  }

  warn(
    c(
      "The weights {.arg outcome_mod} was fit with are stabilized on a \\
      numerator that conditions on {.val {uncovered}}, which \\
      {.arg outcome_mod} does not read.",
      i = "Dividing the weights by a quantity that varies with \\
      {.val {uncovered}} leaves {.val {uncovered}} predicting the exposure in \\
      the weighted sample, so the fit reports the effect within levels of \\
      {.val {uncovered}} rather than the marginal one.",
      i = "Add {.val {uncovered}} to {.arg outcome_mod}, or refit the model \\
      given to {.arg stabilize} without {.val {uncovered}}; see \\
      {.strong Stabilization} in {.fun wt_ate}."
    ),
    warning_class = "propensity_ipw_stabilizer_coverage_warning",
    call = call
  )

  invisible(FALSE)
}

# The fitted numerator models the weights record, in the order the record holds
# them. A single exposure's weights hold at most one, in whichever of the two
# homes the accessor spans; a product's hold one per component, and both homes
# are read for each. Weights stabilized on the default numerator, on a score the
# caller supplied, or on nothing at all record no model and yield none.
ipw_stabilizer_models <- function(wts) {
  meta <- joint_wt_meta(wts)

  models <- if (is.null(meta)) {
    list(numerator_model(wts))
  } else {
    joint_wt_numerator_models(meta)
  }

  models[!vapply(models, is.null, logical(1))]
}

# The variables the reported model reads, anywhere in its formula. Read off the
# terms so that a model written with a dot is asked about the variables the dot
# stood for, and read whole rather than off the right-hand side: the response is
# among them harmlessly, since a numerator is a model of the exposure and never
# of the outcome.
ipw_outcome_model_variables <- function(outcome_mod) {
  model_terms <- tryCatch(stats::terms(outcome_mod), error = function(e) NULL)

  if (is.null(model_terms)) {
    return(all.vars(stats::formula(outcome_mod)))
  }

  all.vars(model_terms)
}

# The probability a fitted numerator model reports for each unit, over the rows
# the propensity scores are read over. With `.data` that is the restricted frame
# the model is predicted on. Without it, the fit's own fitted values over the
# rows it kept: `fitted()` pads those to the length of the data the fit was given
# under `na.action = na.exclude`, which is the length the weights were built at
# but not the length of the rows any model here is read over.
ipw_numerator_fitted <- function(num_mod, .data = NULL) {
  if (is.null(.data)) {
    return(as.numeric(num_mod$fitted.values))
  }

  as.numeric(stats::predict(
    num_mod,
    newdata = drop_contrasts_attrs(.data, names(num_mod$contrasts)),
    type = "response"
  ))
}

# Weights stabilized on a fitted numerator model, refused for the linearization.
#
# The influence functions this path composes treat the stabilizer as a factor
# that does not depend on any estimated parameter: `effective_stabilizer()`
# multiplies the unstabilized weight derivatives by it and nothing
# differentiates it. That is exact for the default stabilizer, which is one
# constant per exposure arm and cancels from each arm's Hajek ratio, and exact
# for a `stabilization_score` the caller fixed, which is a constant by
# construction. A numerator model is neither: its coefficients were fit to the
# same data, they move with it, and the terms carrying that estimation into the
# variance are not written here. Reading it as fixed would report a standard
# error for a numerator nobody knew, so the method is refused rather than the
# weights, which are exactly what they claim to be.
#
# `se_method = "robust"` treats the weights as fixed throughout, that being what
# the diagnostic is, so it is not refused: it reports the outcome model's own
# sandwich, which is what it reports for every other stabilizer too.
check_ipw_linearization_numerator <- function(
  wts,
  se_method,
  call = rlang::caller_env()
) {
  if (!identical(se_method, "linearization")) {
    return(invisible(TRUE))
  }

  if (is.null(numerator_model(wts))) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun ipw} does not support {.val linearization} standard errors for \\
      weights stabilized on a fitted numerator model.",
      x = "The influence functions here read the stabilizer as a known \\
      constant, and a numerator model's coefficients were estimated from the \\
      same data, so the reported standard error would describe a numerator \\
      nobody fit.",
      i = "Use {.code se_method = \"mestimation\"}, which estimates the \\
      numerator model alongside everything else and carries its uncertainty \\
      into the sandwich."
    ),
    error_class = c(
      "propensity_ipw_se_method_unavailable_error",
      "propensity_method_error"
    ),
    call = call
  )
}

# The prior case weights a fitted treatment model was made under, or `NULL` for
# a fit that records none. Where a class keeps them differs: an `lm` and an
# `rlm` hold them in `weights`, and a `glm` and a `gam` in `prior.weights`,
# where the `weights` element is the iteration's own working weights instead. A
# guard reading one field would pass half the classes this package stacks
# through unchecked.
ipw_model_prior_weights <- function(fit) {
  if (inherits(fit, "glm")) {
    return(fit$prior.weights)
  }

  fit$weights
}

# Guard the weights that fit the outcome model. ipw() cannot yet account for
# propensity scores that were trimmed, truncated, or calibrated before
# weighting, or for weights truncated with wt_trunc(), so detect them here and
# tell the user which weights to rebuild or which variance to report instead.
# An outcome model fit without weights cannot yield an IPW estimate at all.
check_ipw_weights <- function(wts, call = rlang::caller_env()) {
  if (is.null(wts)) {
    abort(
      c(
        "{.arg outcome_mod} must be fit with propensity score weights.",
        x = "No {.arg weights} were found in {.arg outcome_mod}.",
        i = "Fit {.arg outcome_mod} with weights from a propensity weight \\
        function such as {.fun wt_ate}."
      ),
      error_class = "propensity_ipw_weights_missing_error",
      call = call
    )
  }

  if (is_ps_trimmed(wts)) {
    abort(
      c(
        "{.arg outcome_mod} was fit with trimmed propensity score weights.",
        x = "{.fun ipw} cannot yet account for trimmed propensity scores.",
        i = "Refit the weights from the unmodified propensity score model; \\
        support for modified weights is planned."
      ),
      error_class = "propensity_ipw_trimmed_error",
      call = call
    )
  }

  if (is_ps_truncated(wts)) {
    abort(
      c(
        "{.arg outcome_mod} was fit with truncated propensity score weights.",
        x = "{.fun ipw} cannot yet account for truncated propensity scores.",
        i = "Refit the weights from the unmodified propensity score model; \\
        support for modified weights is planned."
      ),
      error_class = "propensity_ipw_truncated_error",
      call = call
    )
  }

  if (is_ps_calibrated(wts)) {
    abort(
      c(
        "{.arg outcome_mod} was fit with calibrated propensity score weights.",
        x = "{.fun ipw} cannot yet account for calibrated propensity scores.",
        i = "Refit the weights from the unmodified propensity score model; \\
        support for modified weights is planned."
      ),
      error_class = "propensity_ipw_calibrated_error",
      call = call
    )
  }

  # A bound on the weights is not a smooth function of the propensity score
  # model's parameters, and a percentile bound is itself estimated from the
  # weights it modifies, so no stacked sandwich accounts for either.
  if (is_wt_truncated(wts)) {
    abort(
      c(
        "{.arg outcome_mod} was fit with weights truncated on the weight \\
        scale with {.fun wt_trunc}.",
        x = "{.fun ipw} cannot yet account for truncated propensity score \\
        weights: a hard \\
        bound is not a smooth function of the propensity score model's \\
        parameters, so the stacked sandwich would report an interval for the \\
        truncated estimand without saying so.",
        i = "Rebuild the weights without {.fun wt_trunc} and report the \\
        M-estimation interval, or bootstrap the whole analysis with the \\
        truncation repeated in each resample.",
        i = "A fixed-weight sandwich of {.arg outcome_mod} fit with the \\
        truncated weights conditions on the bound and ignores the estimation \\
        of the propensity score model, so state both if you report one."
      ),
      error_class = "propensity_ipw_wt_truncated_error",
      call = call
    )
  }

  invisible(wts)
}

# Reject a propensity fit whose scores have saturated, at the same threshold the
# M-estimation path applies. Nothing on the linearization path breaks on such a
# fit, which is exactly the problem: `predict(type = "response")` goes through
# the family's inverse link, a clamped C routine that never returns an exact 0 or
# 1, so a model with no finite maximum likelihood estimate hands back interior
# scores, finite weights, and a confident standard error beside an estimate that
# no data support. Recomputing the fitted linear predictors through the link's
# true inverse is what makes it visible, and it is the same quantity the
# M-estimation guard counts, so the two paths refuse the same fits.
#
# `eta` is the fitted linear predictors the analysis itself runs on, so the guard
# covers the model-frame and the `.data` routes alike and cannot measure a
# different fit than the one being analyzed. `link` is the link `wt_mod` was fit
# with rather than the caller's `ps_link`, because saturation is a property of
# the fit and not of an argument.
#
# A fit with a link outside `ipw_inv_links`, cauchit for instance, has no
# unclamped inverse to recompute through, so the guard steps aside rather than
# aborting: it must never be the thing that stops an analysis it cannot measure.
# An `NA` score is missing rather than saturated and is likewise not this guard's
# business; leaving it in the count would put an `NA` into the comparison below
# and stop the call with base R's report about a missing value instead. No route
# through `ipw()` produces one today: a `.data` carrying a missing covariate is
# refused before the scores are predicted, and the model-frame route predicts
# over the design the fit kept, which has the incomplete rows already dropped.
# The exclusion is held against a change to either.
check_ipw_ps_saturation <- function(
  eta,
  link,
  call = rlang::caller_env()
) {
  inv_link <- ipw_inv_links[[link]]
  if (is.null(inv_link)) {
    return(invisible(TRUE))
  }

  ps <- inv_link(as.vector(eta))
  n_saturated <- sum(ps == 0 | ps == 1, na.rm = TRUE)

  if (n_saturated > 0) {
    abort_ipw_ps_separation(
      n_saturated,
      lead = "Putting the fitted linear predictors through the link's inverse",
      call = call
    )
  }

  invisible(TRUE)
}

# Reject att or atu weights built with a focal level other than the one the
# binary path treats as focal. That path has no focal level of its own: it codes
# the second sorted exposure level as 1, and both the estimand derivatives and
# the weight recomputation assume that coding. att and atu weights are mirror
# images of each other, so weights targeting the other level carry values that
# are correct for the roles reversed and would be corrected as though they were
# not, silently reporting a different estimand than the one requested.
#
# Only weights that record a focal level can be checked, and only against an
# exposure whose own values contain it: a level this exposure never takes says
# nothing about this analysis, since equivalent codings of the same exposure
# carry different labels. Those fall to the weight-consistency preflight.
check_ipw_binary_focal <- function(
  wts,
  wt_mod,
  .data = NULL,
  estimand = NULL,
  call = rlang::caller_env()
) {
  focal <- attr(wts, "focal_category")
  if (is.null(focal)) {
    return(invisible(TRUE))
  }

  # Only att and atu weights ever record a focal level, so the weights' own
  # estimand answers this whenever it is present.
  wt_estimand <- if (is_causal_wt(wts)) estimand(wts) else estimand
  if (!isTRUE(wt_estimand %in% c("att", "atu"))) {
    return(invisible(TRUE))
  }

  exposure_name <- fmla_extract_left_chr(wt_mod)
  exposure <- if (!is.null(.data) && exposure_name %in% names(.data)) {
    .data[[exposure_name]]
  } else {
    # A propensity model that has lost the data behind its fitting call raises
    # its own guided error further down; say nothing here.
    tryCatch(fmla_extract_left_vctr(wt_mod), error = function(e) NULL)
  }
  if (is.null(exposure)) {
    return(invisible(TRUE))
  }

  # The same ordering ipw_recode_binary_exposure() uses, so the coded-1 value is
  # exactly the level this path treats as focal. Levels are compared as
  # characters: a focal level of 1 recorded against a 0/1 numeric exposure is a
  # match, not a mismatch.
  exposure_values <- as.character(sort(unique(exposure)))
  if (length(exposure_values) != 2) {
    return(invisible(TRUE))
  }
  focal <- as.character(focal)
  coded_focal <- exposure_values[[2]]

  if (
    length(focal) != 1 ||
      !focal %in% exposure_values ||
      identical(focal, coded_focal)
  ) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "The weights that fit {.arg outcome_mod} target a different exposure \\
      level than {.fun ipw} does.",
      x = "The weights record {.val {focal}} as the focal level, but \\
      {.fun ipw} treats {.val {coded_focal}} as focal: it takes the second \\
      sorted level of a binary exposure as the exposed group.",
      i = "Relevel {.arg {exposure_name}} so that {.val {focal}} sorts \\
      second, then refit both {.arg wt_mod} and {.arg outcome_mod}."
    ),
    error_class = "propensity_focal_level_error",
    call = call
  )
}

# Reject a non-NULL `ps_link` for a propensity model whose link it cannot name.
# `ps_link` restates the link of a binomial glm on the binary path, and takes
# only that model's links; a multinomial propensity model has no link at all and
# a continuous one is read through a link of its own that this argument cannot
# name, so accepting it there would silently ignore it. `model_kind` names the
# model in the message and is the only thing that differs between the two
# callers.
check_ipw_ps_link_absent <- function(
  ps_link,
  model_kind,
  call = rlang::caller_env()
) {
  if (!is.null(ps_link)) {
    abort(
      c(
        "{.fun ipw} does not accept {.arg ps_link} for a {model_kind} \\
        propensity score model.",
        x = "{.arg ps_link} names the link of a binomial glm, which a \\
        {model_kind} propensity score model is not.",
        i = "Omit {.arg ps_link}; it applies only to a binomial glm propensity \\
        score model."
      ),
      error_class = "propensity_ipw_link_error",
      call = call
    )
  }

  invisible(TRUE)
}

# A `multinom` fit to two levels is a binary propensity score model written with
# a multinomial fitter: it reports one probability, the shape a binomial glm
# reports, and the weight functions read such a fit on the binary path. The
# categorical stacked system has no multinomial coefficient block to build from
# it, so the estimator refuses the pair of models here, before deli is asked for
# a multinomial score it cannot write and reports the shortfall in terms of its
# own arguments.
check_ipw_multinom_levels <- function(wt_mod, call = rlang::caller_env()) {
  if (!identical(length(wt_mod$lev), 2L)) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun ipw} needs a propensity score model of three or more exposure \\
      levels for a categorical exposure.",
      x = "{.arg wt_mod} was fit to 2 levels ({.val {wt_mod$lev}}), so it \\
      fits the single probability of a binary exposure.",
      i = "For a binary exposure, fit the propensity score model with \\
      {.fun stats::glm} and {.code family = binomial()}; for a categorical \\
      one, fit a {.fun nnet::multinom} to its three or more levels."
    ),
    error_class = "propensity_model_family_error",
    call = call
  )
}

# Require the propensity score model's response to be the exposure column
# itself. Everything downstream names the exposure by deparsing that left-hand
# side, so a left-hand side that is not a single symbol yields a vector of names
# and is then indexed as though it were one. Two shapes do this and the guard
# rejects both: a matrix response, `cbind(successes, failures)`, which is not one
# exposure at all, and a transformed or otherwise call-form response, `log(a)` or
# `factor(z)`, which is one column but not one the data holds under that name.
#
# The matrix case is detected two ways: the model frame's response is a matrix,
# and, as a frame-independent fallback for a model fit without a stored frame,
# the left-hand side deparses to more than one element. Which of the two shapes
# a rejected model has is read from the frame where there is one and from the
# left-hand side where there is not, since a model fit with `model = FALSE`
# whose data are gone can still be seen to write `cbind()`. Any other way of
# building a matrix response, a variable that already holds one for instance,
# reads as call-form once the frame is unavailable. The call-form case is what
# remains once neither says matrix.
#
# Shared by the ipw.glm entry, ipw_spec_binary, and the continuous route, whose
# lm and gaussian glm propensity models share fitted values and therefore have to
# reject the same shapes with the same message. Left unguarded, the continuous
# route died on an internal length assertion about `.exposure_name` without
# `.data` and asked for a column named after the transforming function with it.
#
# The error class says what is wrong with the model rather than which model it
# is: `propensity_ipw_response_error` belongs to this guard and to the outcome
# model's counterpart below, and to nothing else. It is deliberately not
# `propensity_ipw_exposure_error`, which is reserved for the guards about what
# the exposure means rather than what shape a response has: an outcome model
# that omits the exposure, one that codes it numerically, one whose factor
# levels are ordered against the propensity model's, the counterfactual design
# guards, and an exposure value the propensity model never saw.
#
# `arg` names the argument the fit arrived as, the way it does in
# `check_multinom_response()`. Every route into this guard takes the propensity
# score model as `wt_mod`, which is the default.
check_ipw_ps_response <- function(
  ps_mod,
  arg = "wt_mod",
  call = rlang::caller_env()
) {
  # A fit made through a matrix interface records no formula and no terms, so
  # there is no left-hand side to read the exposure off. Reading the formula
  # defensively keeps that a refusal of this package's rather than a subscript
  # error raised on a formula that was never written.
  fmla <- tryCatch(stats::formula(ps_mod), error = function(e) NULL)
  if (!rlang::is_formula(fmla) || length(fmla) < 3L) {
    abort(
      c(
        "{.fun ipw} needs a propensity score model fit through the formula \\
        interface.",
        x = "{.arg {arg}} records no formula with a response, so the exposure \\
        cannot be read off it.",
        i = "Refit {.arg {arg}} from a formula whose left-hand side is the \\
        exposure, as in {.code exposure ~ x}, rather than from a design \\
        matrix and a response vector."
      ),
      error_class = "propensity_ipw_response_error",
      call = call
    )
  }

  lhs <- fmla[[2]]
  lhs_not_single <- length(fmla_extract_left_chr(ps_mod)) != 1L
  frame_response_is_matrix <- tryCatch(
    is.matrix(stats::model.response(stats::model.frame(ps_mod))),
    error = function(e) FALSE
  )
  response_is_matrix <- frame_response_is_matrix ||
    (is.call(lhs) && identical(lhs[[1]], quote(cbind)))

  if (!lhs_not_single && !response_is_matrix) {
    return(invisible(TRUE))
  }

  # A matrix response and a call-form response are different mistakes, and the
  # cbind wording sent the writer of `factor(z) ~ x` looking for a matrix they
  # never wrote.
  problem <- if (response_is_matrix) {
    c(
      "{.fun ipw} does not support a matrix response in the propensity score \\
      model.",
      x = "{.arg {arg}} has a matrix response, such as \\
      {.code cbind(successes, failures)}; the exposure must be a \\
      single-column response."
    )
  } else {
    lhs_text <- deparse1(lhs)
    c(
      "{.fun ipw} does not support a transformed response in the propensity \\
      score model.",
      x = "{.arg {arg}} reads the exposure through {.code {lhs_text}}, an \\
      expression rather than a single column."
    )
  }

  abort(
    c(
      problem,
      i = "Fit {.arg {arg}} with the exposure itself as the response, adding \\
      it to the data as its own column first if it has to be computed."
    ),
    error_class = "propensity_ipw_response_error",
    call = call
  )
}

# Reject an outcome model with a matrix response, the counterpart of the guard
# above. A cbind(successes, failures) response leaves the model frame twice as
# long as the exposure, and what the user was told depended on the route:
# without `.data` the length reconciliation reported an outcome twice the length
# of the exposure, and with `.data` the extraction asked for a column named
# "cbind", which cannot exist. Neither named the response, and the second sent
# the user to add a column named after a function.
#
# The prongs are not the ps guard's. There, a left-hand side that is not a bare
# symbol is rejected, which is right for an exposure. Here it would be wrong: a
# transformed single-column response such as `log(y)`, `sqrt(y)`, or `I(y / 10)`
# is an ordinary outcome model that estimates marginal means correctly, and "not
# a single symbol" is true of every one of them. So the frame-independent prong
# is narrowed to a literal `cbind` call, which is a matrix response by
# construction and cannot match a transformation, leaving the general test to
# `is.matrix` on the built frame.
#
# That narrowed prong is redundant on every public route, since each `ipw()`
# method builds the outcome frame to read its weights before any spec is
# constructed. It is kept for callers that reach the spec constructors directly,
# where this guard runs before that frame is ever demanded.
check_ipw_outcome_response <- function(
  outcome_mod,
  call = rlang::caller_env()
) {
  lhs <- fmla_extract_left_chr(outcome_mod)
  lhs_is_cbind <- length(lhs) > 1L && identical(lhs[[1]], "cbind")
  response_is_matrix <- tryCatch(
    is.matrix(stats::model.response(stats::model.frame(outcome_mod))),
    error = function(e) FALSE
  )

  if (lhs_is_cbind || response_is_matrix) {
    abort(
      c(
        "{.fun ipw} does not support a matrix response in the outcome model.",
        x = "{.arg outcome_mod} has a matrix response, such as \\
        {.code cbind(successes, failures)}; the marginal means are estimated \\
        from a single-column response.",
        i = "Refit {.arg outcome_mod} on one row per observation, weighted by \\
        the propensity score weights. Aggregated counts have to be expanded \\
        first, because the outcome model must carry exactly those weights."
      ),
      error_class = "propensity_ipw_response_error",
      call = call
    )
  }

  invisible(TRUE)
}

# Reject an outcome model that carries an offset. Neither standard error path
# accounts for one: the stacked estimating equations rebuild the weighted
# outcome score without threading an offset, and the linearization influence
# functions are derived for the same unoffset weighted fit, so the reported
# results would disagree with the model that was fit. Detect an offset supplied
# through the model formula (the terms offset attribute) or through the `offset`
# argument (the model frame) and direct the user to refit without it. Called
# from every mestimation spec path and from the linearization branch.
check_ipw_offset <- function(outcome_mod, call = rlang::caller_env()) {
  has_offset <- !is.null(attr(stats::terms(outcome_mod), "offset")) ||
    !is.null(stats::model.offset(stats::model.frame(outcome_mod)))

  if (has_offset) {
    abort(
      c(
        "{.arg outcome_mod} was fit with an offset term.",
        x = "{.fun ipw} does not support offset terms in the outcome model; \\
        the stacked estimating equations do not thread an offset.",
        i = "Refit {.arg outcome_mod} without the offset."
      ),
      error_class = "propensity_ipw_offset_error",
      call = call
    )
  }

  invisible(TRUE)
}

# Reject an outcome model that never references the exposure. The counterfactual
# designs are built by setting the exposure in the outcome model's data to each
# level in turn, so a model whose formula omits the exposure yields identical
# designs: every contrast collapses to zero with a degenerate standard error
# rather than failing. Read the model terms rather than the model frame so the
# guard fires on both extraction routes. Supplying `.data` bypasses the
# frame-based check_exposure() entirely, and without `.data` check_exposure()
# would direct the user to supply it, which drops them into that same silent
# degenerate path. A transformed exposure such as `I(z^2)` still names the
# exposure among its variables, so this guard passes it through: with `.data` the
# design is rebuilt from the supplied column and the fit runs, and without it the
# term is unreadable from the model frame and check_exposure() reports that.
check_ipw_outcome_exposure <- function(
  outcome_mod,
  exposure_name,
  call = rlang::caller_env()
) {
  out_terms <- stats::delete.response(stats::terms(outcome_mod))

  if (!exposure_name %in% all.vars(out_terms)) {
    abort(
      c(
        "{.arg outcome_mod} must contain the exposure {.val {exposure_name}}.",
        x = "{.val {exposure_name}} does not appear in the formula of \\
        {.arg outcome_mod}.",
        i = "Refit {.arg outcome_mod} with {.val {exposure_name}} on the \\
        right-hand side of the formula."
      ),
      error_class = "propensity_ipw_exposure_error",
      call = call
    )
  }

  invisible(TRUE)
}

# Reject a categorical outcome model that holds the exposure as a numeric term.
# The counterfactual designs are built by replacing the exposure column with a
# factor of the fitted levels, so `model.matrix` expands it into one dummy per
# non-reference level. A numeric term occupies a single coefficient slot, so the
# design gains columns the coefficient vector does not have, and the marginal
# mean is `X %*% beta` with no names consulted: the multiply is positional, and
# here it is not even conformable.
#
# The two codings mean different things in any case. A numeric term fits one
# slope across the levels and assumes they are equally spaced, which is not the
# model the counterfactual designs represent, so reconciling the two would
# silently answer a different question than the user asked.
#
# Only "numeric" is rejected. `.MFclass` folds integer columns into "numeric",
# so that single value covers both storage types. A character column is left
# alone because the model frame keeps it as character and `model.matrix`
# expands it into the same dummy columns an explicit factor would give, for the
# same estimates. A logical column
# cannot reach here at all: it carries at most two levels, and the weight layer
# rejects a two-level categorical exposure before `ipw()` is ever called.
#
# The guard is silent when the exposure name is absent from `dataClasses`, which
# happens when the formula transforms it, as in `y ~ factor(a) + x1`. The term
# label is the call rather than the name there, and the levels and the coding
# belong to the label, which the counterfactual rebuild reproduces by level
# rather than by position. check_ipw_exposure_rebuild() decides that case: it is
# rebuilt from `.data` and rejected without it.
check_ipw_outcome_exposure_class <- function(
  outcome_mod,
  exposure_name,
  call = rlang::caller_env()
) {
  data_classes <- attr(stats::terms(outcome_mod), "dataClasses")

  if (!exposure_name %in% names(data_classes)) {
    return(invisible(TRUE))
  }

  if (identical(data_classes[[exposure_name]], "numeric")) {
    abort(
      c(
        "{.arg outcome_mod} must hold a categorical exposure as a factor.",
        x = "{.val {exposure_name}} enters {.arg outcome_mod} as a numeric \\
        term, which gives it one coefficient instead of one per level.",
        i = "Refit {.arg outcome_mod} after converting {.val {exposure_name}} \\
        to a factor in the data, rather than wrapping it in the formula."
      ),
      error_class = "propensity_ipw_exposure_error",
      call = call
    )
  }

  invisible(TRUE)
}

# Reject an outcome model whose exposure term cannot be rebuilt at a
# counterfactual value. The marginal means are estimated by setting the exposure
# column to one value at a time and rebuilding the outcome design, so a term that
# reads the exposure through a call has to be re-evaluated at that constant
# column and land on the coding the fit recorded.
#
# What that takes depends on the route, so `rebuilt` says which one is in play.
#
# With `.data` the design is rebuilt from the supplied frame, which evaluates
# every term afresh and re-levels the result against the fit. A term such as
# `factor(z)` has only the one level at a constant column, but the fitted levels
# are recorded under the term's own label and put back, so the design is the
# fitted design and the marginal means are the ones the pre-converted factor
# model gives. What is left to reject there is a term that cannot be evaluated
# at the value being set, or that evaluates to something outside the levels it
# was fit with, neither of which any re-leveling can repair.
#
# Without `.data` the design comes from the outcome model's own model frame,
# which carries its terms attribute. `model.matrix()` then reads the columns
# already in that frame and evaluates nothing, so the counterfactual column
# written beside them is dropped and every level's design is the fitted one:
# each contrast is zero with nothing signaled. Any term whose levels the fit had
# to work out from the values it saw is rejected there, and the remedy is to
# supply `.data`.
#
# The check evaluates rather than reads the spelling, because the spelling does
# not decide it. `cut(z, breaks)` takes its levels from the call and carries all
# of them at a constant column; `factor(z)` does not. A numeric transformation
# such as `I(z^2)` is not considered at all: it has no levels to lose.
#
# Only the first offending term is reported: the fix is a refit or a `.data`,
# after which the guard runs again over the rest.
check_ipw_exposure_rebuild <- function(
  outcome_mod,
  exposure_name,
  exposure,
  data,
  rebuilt,
  call = rlang::caller_env()
) {
  xlevels <- outcome_mod$xlevels
  data_classes <- attr(stats::terms(outcome_mod), "dataClasses")
  candidates <- names(data_classes)[
    data_classes %in% c("factor", "ordered", "character")
  ]
  candidates <- intersect(setdiff(candidates, exposure_name), names(xlevels))
  candidates <- candidates[
    vapply(candidates, ipw_term_reads, logical(1), exposure_name)
  ]

  if (length(candidates) == 0) {
    return(invisible(TRUE))
  }

  values <- sort(unique(exposure))
  columns <- as.list(data)
  columns[[exposure_name]] <- NULL
  # Terms are evaluated where the formula was written, so a call to a function
  # the user defined resolves the same way the fit resolved it.
  enclos <- environment(stats::formula(outcome_mod))
  if (!is.environment(enclos)) {
    enclos <- baseenv()
  }

  for (term in candidates) {
    expr <- str2lang(term)
    fit_levels <- xlevels[[term]]

    for (value in values) {
      probe <- tryCatch(
        eval(
          expr,
          c(
            columns,
            stats::setNames(list(rep(value, length(exposure))), exposure_name)
          ),
          enclos
        ),
        error = function(e) e
      )
      rebuilds <- if (inherits(probe, "error")) {
        FALSE
      } else if (rebuilt) {
        # Carrying some of the fitted levels is enough here, and a constant
        # column carries exactly one: the rebuild re-levels the term's value
        # against the whole set, so the design it is read on is the fitted one.
        all(levels(as.factor(probe)) %in% fit_levels)
      } else {
        identical(levels(as.factor(probe)), fit_levels)
      }

      if (!rebuilds) {
        abort_ipw_exposure_rebuild(
          exposure_name,
          term,
          fit_levels,
          rebuilt = rebuilt,
          call = call
        )
      }
    }
  }

  invisible(TRUE)
}

# Reject a model variable recorded under a call that reads the exposure, on the
# route that cannot recompute it. The check above settles every variable that
# carries levels, by evaluating it and comparing what comes back. One with no
# levels has nothing to compare, and without `.data` it does not need comparing:
# the design comes from the outcome model's own model frame, `model.matrix()`
# reads the column already sitting there, and the counterfactual value is
# written into a column the term never consults again. `y ~ z + x1 + I(z * x1)`
# fit on a numerically coded exposure then contributes its fitted interaction to
# both counterfactual designs, and the marginal means come back as if the
# interaction were not in the model. It is a movement in the estimates rather
# than an error, and only on this route: with `.data` the term is recomputed at
# each value and gives what `y ~ z * x1` gives.
#
# What decides this is the model frame's variables rather than the formula's
# terms. A frame column is what the counterfactual write can reach, and a
# variable that is a bare name is such a column: `model.matrix()` reads it back
# at whatever value the write left there. A variable recorded under a call is
# not, whatever term it goes on to build. `z * x1` and `z:x1` contribute the
# variables `z` and `x1`, both plain columns, and their product is formed at
# design time from the column being set, so both routes agree on them and the
# ordinary way of writing an effect modification is left alone. `I(z * x1):x2`
# contributes the variable `I(z * x1)`, which is frozen in the frame at the
# values it was fit on however deep in an interaction its term sits.
#
# So every variable that parses to a call reading the exposure is rejected,
# whatever the call computes and whatever order the terms built from it carry,
# because nothing on this route recomputes it. The response is skipped: it is
# not a design column, and the outcome values are read once from the fit rather
# than rebuilt at each counterfactual value, so the write never reaches it.
check_ipw_exposure_call_terms <- function(
  outcome_mod,
  exposure_name,
  call = rlang::caller_env()
) {
  mod_terms <- stats::terms(outcome_mod)
  variables <- as.list(attr(mod_terms, "variables"))[-1]
  response <- attr(mod_terms, "response")

  if (isTRUE(response > 0)) {
    variables <- variables[-response]
  }

  for (variable in variables) {
    if (is.name(variable) || !exposure_name %in% all.vars(variable)) {
      next
    }

    abort_ipw_exposure_rebuild(
      exposure_name,
      deparse1(variable),
      fit_levels = NULL,
      rebuilt = FALSE,
      call = call
    )
  }

  invisible(TRUE)
}

# The halves of the rebuild rejection. The diagnosis is the same throughout, a
# term that reads the exposure and cannot be put back the way it was fit, and
# what differs is why the rebuild cannot do it and what fixes it. `fit_levels`
# is NULL for a term the fit recorded no levels for, which only the no-`.data`
# route rejects.
abort_ipw_exposure_rebuild <- function(
  exposure_name,
  term,
  fit_levels,
  rebuilt,
  call = rlang::caller_env()
) {
  route <- if (rebuilt) {
    c(
      x = "{.fun ipw} estimates the marginal means by setting \\
      {.val {exposure_name}} to one value at a time and rebuilding the outcome \\
      design from {.arg .data}, and {.code {term}} does not evaluate to the \\
      levels {.val {fit_levels}} it was fit with once the column is constant.",
      i = "Refit {.arg outcome_mod} on the plain {.val {exposure_name}} \\
      column, converting it to a factor in the data first if you want a factor \\
      coding."
    )
  } else if (!is.null(fit_levels)) {
    c(
      x = "Without {.arg .data} the designs come from {.arg outcome_mod}'s own \\
      model frame, which holds {.code {term}} at the values it was fit on, so \\
      the counterfactual value {.fun ipw} sets is ignored and every level is \\
      given the fitted design.",
      i = "Supply {.arg .data}, which rebuilds {.code {term}} at each value \\
      under the levels {.val {fit_levels}} it was fit with, or refit \\
      {.arg outcome_mod} on the plain {.val {exposure_name}} column."
    )
  } else {
    # The note about `*` and `:` is for a term that mixes the exposure with
    # something else, `I(z * x1)`, which is an interaction written the long way
    # and has a short way that needs no `.data`. Beside a term of the exposure
    # alone, `I(z^2)`, there is no interaction to write either way, and the note
    # left the reader looking for one they had not written.
    covariates <- setdiff(ipw_term_vars(term), exposure_name)

    interaction_hint <- if (length(covariates) > 0) {
      c(
        i = "An interaction written with {.code *} or {.code :} is formed from \\
        the frame's own columns and is rebuilt on either route, so it needs no \\
        {.arg .data}."
      )
    } else {
      NULL
    }

    c(
      x = "Without {.arg .data} the designs come from {.arg outcome_mod}'s own \\
      model frame, which holds {.code {term}} at the values it was fit on, so \\
      the counterfactual value {.fun ipw} sets never reaches it and the term \\
      contributes its fitted values to every level's design.",
      i = "Supply {.arg .data}, which recomputes {.code {term}} at each value \\
      {.fun ipw} sets, or refit {.arg outcome_mod} on the plain \\
      {.val {exposure_name}} column.",
      interaction_hint
    )
  }

  abort(
    c(
      "{.arg outcome_mod} must read the exposure from a column {.fun ipw} can \\
      set to counterfactual values.",
      x = "{.arg outcome_mod} reads {.val {exposure_name}} through the term \\
      {.code {term}}.",
      route
    ),
    error_class = "propensity_ipw_exposure_error",
    call = call
  )
}

# The variables a deparsed model term reads. A term that does not parse reads
# none this can name.
ipw_term_vars <- function(term) {
  parsed <- tryCatch(str2lang(term), error = function(e) NULL)

  if (is.null(parsed)) {
    return(character(0))
  }

  all.vars(parsed)
}

# Whether a `dataClasses` name, which is a deparsed model variable, reads the
# exposure. A name that does not parse is not a term this can judge.
ipw_term_reads <- function(term, exposure_name) {
  exposure_name %in% ipw_term_vars(term)
}

# Require both models to order the exposure's levels the same way. The
# counterfactual designs set the exposure to a factor of the propensity score
# model's levels, so their dummy columns follow that order, while the
# coefficients they multiply follow the outcome model's own coding. `X %*% beta`
# is positional and consults no names, so an outcome model fit on a releveled
# copy of the same exposure pairs each design column with the wrong coefficient
# and returns estimates that are wrong, and can be sign-flipped, with nothing
# signaled. Releveling is not the only way in: a character exposure column is
# factored alphabetically by `model.frame`, which disagrees with any fitted
# order that is not alphabetical.
#
# Read the levels from the fitted `xlevels` and never from `.data`. R drops
# levels that appear in the data but never in the fit, so an exposure declared
# with an extra unobserved level is analyzed correctly and its `xlevels` match;
# a check against the column's own `levels()` would see the extra level and
# reject that correct analysis.
#
# Silent when the outcome model records no levels under the exposure's name, as
# when the formula transforms it, and when the propensity score model carries no
# `lev` to compare against. Both are handled elsewhere.
check_ipw_outcome_exposure_levels <- function(
  outcome_mod,
  exposure_name,
  ps_lev,
  call = rlang::caller_env()
) {
  xlevels <- outcome_mod$xlevels

  if (is.null(ps_lev) || !exposure_name %in% names(xlevels)) {
    return(invisible(TRUE))
  }

  out_lev <- xlevels[[exposure_name]]

  if (!identical(out_lev, ps_lev)) {
    abort(
      c(
        "{.arg outcome_mod} and {.arg wt_mod} must code the exposure on the \\
        same levels in the same level order.",
        x = "{.arg outcome_mod} was fit on {.val {out_lev}}; {.arg wt_mod} was \\
        fit on {.val {ps_lev}}.",
        i = "Refit {.arg outcome_mod} with {.val {exposure_name}} factored in \\
        the propensity score model's order. A character column is factored \\
        alphabetically, so convert it to a factor with that order first."
      ),
      error_class = "propensity_ipw_exposure_error",
      call = call
    )
  }

  invisible(TRUE)
}

# Require the outcome model to read the exposure as the propensity score model
# does, for the routes that predict from it at the propensity score model's
# exposure values: the linearization and the robust diagnostic. Both fits have
# to code it as the same type and, for a factor, on the same levels, which is
# what `predict()` needs to read those values at all; without this it refuses
# in its own terms, naming a variable type or a new level. M-estimation builds
# its designs from the outcome model's own coding instead and reads the codings
# `rows_same_coding()` describes as one exposure.
#
# Silent when the outcome model records no class under the exposure's name, as
# when its formula transforms the exposure, which the outcome-shape check
# reports.
check_ipw_exposure_coding <- function(
  outcome_mod,
  exposure,
  exposure_name,
  se_method,
  data_supplied = FALSE,
  call = rlang::caller_env()
) {
  data_classes <- attr(stats::terms(outcome_mod), "dataClasses")
  if (is.null(data_classes) || !exposure_name %in% names(data_classes)) {
    return(invisible(TRUE))
  }

  outcome_class <- ipw_exposure_class(data_classes[[exposure_name]])
  ps_class <- ipw_exposure_class(stats::.MFclass(exposure))
  outcome_levels <- outcome_mod$xlevels[[exposure_name]]
  ps_levels <- if (is.factor(exposure)) {
    levels(droplevels(exposure))
  } else if (is.character(exposure)) {
    sort(unique(exposure[!is.na(exposure)]))
  }

  same_class <- identical(outcome_class, ps_class)
  same_levels <- is.null(outcome_levels) ||
    is.null(ps_levels) ||
    setequal(outcome_levels, ps_levels)
  if (same_class && same_levels) {
    return(invisible(TRUE))
  }

  # M-estimation is offered where it reads the pair as one exposure, which the
  # row pairing it makes decides, read by label where `.data` was supplied as
  # it is there. Its counterfactual designs write the values that pairing
  # finds, so where it accepts the pair it gets each arm right. Fits of
  # different lengths leave no rows to pair, and a labeled exposure in the
  # propensity score model is then the one it can read.
  fitted_exposure <- tryCatch(
    stats::model.frame(outcome_mod)[[exposure_name]],
    error = function(e) NULL
  )
  mestimation_reads <- if (
    !is.null(fitted_exposure) &&
      identical(NROW(fitted_exposure), NROW(exposure))
  ) {
    rows_exposure_pairing(
      exposure,
      fitted_exposure,
      by_label = data_supplied
    )$accepted
  } else {
    !is.numeric(exposure)
  }

  abort(
    c(
      "{.arg outcome_mod} must code the exposure as {.arg wt_mod} does for \\
      {.val {se_method}} standard errors.",
      x = if (is.null(ps_levels)) {
        "{.arg wt_mod} was fit to {.val {exposure_name}} as a {ps_class} \\
        column."
      } else {
        "{.arg wt_mod} was fit to {.val {exposure_name}} on the levels \\
        {.val {ps_levels}}."
      },
      x = if (is.null(outcome_levels)) {
        "{.arg outcome_mod} was fit to it as a {outcome_class} column."
      } else {
        "{.arg outcome_mod} was fit to it on the levels \\
        {.val {outcome_levels}}."
      },
      i = "This route predicts from {.arg outcome_mod} at the exposure values \\
      {.arg wt_mod} was fit to, so both fits must code the exposure as the \\
      same type and, for a factor, on the same levels.",
      i = if (mestimation_reads) {
        "Refit {.arg outcome_mod} on the exposure as {.arg wt_mod} codes it, \\
        or use {.code se_method = \"mestimation\"}, which reads an exposure \\
        relabeled in the same level order, or coded as the 0 and 1 that \\
        indicate its second level, as the same exposure."
      } else {
        "Refit {.arg outcome_mod} on the exposure as {.arg wt_mod} codes it."
      }
    ),
    error_class = "propensity_ipw_exposure_error",
    call = call
  )
}

# The type a model frame records for a variable, with an ordered factor read as
# the factor `predict()` accepts in its place and a character column as the
# factor the fit made of it.
ipw_exposure_class <- function(class) {
  if (class %in% c("ordered", "character")) "factor" else class
}

# Reject an outcome model whose family or link the estimating equations cannot
# stack. Both standard error paths classify the outcome model as either a
# gaussian identity linear score or a binomial score with the model's link, so
# only three shapes are supported: an lm, a gaussian glm with an identity link,
# and a binomial or quasibinomial glm with a link the outcome score reconstructs
# (the links ipw_inv_link handles). Any other family (poisson, quasipoisson,
# Gamma, inverse gaussian, ...) would otherwise be silently stacked as a binomial
# score, solving to a different root than the fitted model; a non-identity
# gaussian link would be silently treated as identity. Shared by every mestimation
# spec path and the linearization entry.
check_ipw_outcome_family <- function(outcome_mod, call = rlang::caller_env()) {
  # An lm (not a glm) is a gaussian identity linear model.
  if (!inherits(outcome_mod, "glm")) {
    return(invisible(TRUE))
  }

  family <- outcome_mod$family$family
  link <- outcome_mod$family$link
  supported_links <- c("logit", "probit", "cloglog", "log", "identity")

  if (identical(family, "gaussian")) {
    if (!identical(link, "identity")) {
      abort(
        c(
          "{.fun ipw} supports only an identity link for a gaussian outcome \\
          model.",
          x = "{.arg outcome_mod} is a gaussian model with a {.val {link}} link.",
          i = "Refit {.arg outcome_mod} with a gaussian identity link, or use a \\
          binomial or quasibinomial outcome model."
        ),
        error_class = "propensity_ipw_family_error",
        call = call
      )
    }
    return(invisible(TRUE))
  }

  if (family %in% c("binomial", "quasibinomial")) {
    if (!link %in% supported_links) {
      abort(
        c(
          "{.fun ipw} does not support a {.val {link}} link for a \\
          {.val {family}} outcome model.",
          x = "{.arg outcome_mod} was fit with a {.val {link}} link.",
          i = "Refit {.arg outcome_mod} with one of {.val {supported_links}}."
        ),
        error_class = "propensity_ipw_family_error",
        call = call
      )
    }
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun ipw} does not support {.val {family}} outcome models.",
      x = "{.arg outcome_mod} was fit with the {.val {family}} family.",
      i = "Fit {.arg outcome_mod} with a binomial or quasibinomial family for a \\
      binary outcome, or a gaussian identity link (or an {.fun lm}) for a \\
      continuous outcome."
    ),
    error_class = "propensity_ipw_family_error",
    call = call
  )
}

# Validate the marginal structural model's link on the continuous exposure path,
# which the binary and categorical paths do not restrict this way. The check
# fires at spec-construction entry, before any M-estimator solve. The reported
# effect is labeled from the outcome link (identity for a slope, logit for a log
# odds ratio, log for a log risk ratio), so an outcome link outside that set has
# no label.
#
# The propensity score model's own link is the registry's business
# (R/ipw-continuous-models.R): it decides which score the stacked system carries
# rather than whether the fitted mean can be read back at all.
check_ipw_continuous_outcome_link <- function(
  outcome_mod,
  call = rlang::caller_env()
) {
  outcome_link <- if (inherits(outcome_mod, "glm")) {
    outcome_mod$family$link
  } else {
    "identity"
  }
  supported <- c("identity", "logit", "log")
  if (!outcome_link %in% supported) {
    abort(
      c(
        "{.fun ipw} does not support a {.val {outcome_link}} link for the \\
        marginal structural model of a continuous exposure.",
        x = "{.arg outcome_mod} was fit with a {.val {outcome_link}} link.",
        i = "Refit {.arg outcome_mod} with one of {.val {supported}}."
      ),
      error_class = "propensity_ipw_link_error",
      call = call
    )
  }

  invisible(TRUE)
}

# Restrict the linearization path to an outcome model of the exposure alone. Its
# point estimates come from g-computation on the fitted weighted outcome model,
# but the influence functions in linearize_variables_for_wts and correct_for_ps
# are those of the Hajek weighted-mean estimator. The two agree only when the
# outcome model regresses on the exposure by itself; any covariate, interaction,
# or transformed term makes the reported standard error that of a different
# estimator. The exposure-only condition is that the outcome model's term labels
# are exactly the exposure name. Detect an adjusted outcome model here and direct
# the user to the mestimation path, which stacks adjusted outcome models
# correctly. Applies only to the linearization path.
#
# The intercept is load-bearing for the same reason and is checked separately,
# because dropping it leaves the term labels untouched. Under a numeric coding
# such as `y ~ z - 1` the linear predictor at the unexposed level is zero for
# every unit, so the g-computation mean under no exposure is pinned at the link's
# zero point (0.5 under a logit or probit outcome link, 0 for a linear model)
# instead of being estimated. The reported estimates are then no longer the Hajek
# means the influence functions describe, and the standard errors describe an
# estimator that was never fit.
#
# The rejection is broader than that mechanism. A saturated factor coding such as
# `y ~ 0 + zf` does estimate both cell means, and the M-estimation path accepts
# it, but the linearization influence functions are derived for the intercept
# parameterization and this path requires it regardless. The error message is
# therefore worded as the fact of the missing intercept rather than as the
# numeric coding's consequence. The check is on the terms object, so it applies
# to lm and glm outcome models alike.
# `se_method` names the method the caller asked for, since the robust diagnostic
# reaches this guard through the same route and has the same requirement: it is
# the linearization route with the correction for having estimated the weights
# dropped, so it reports the same Hajek means and needs the same outcome model
# to report them from.
check_ipw_linearization_outcome <- function(
  outcome_mod,
  exposure_name,
  se_method = "linearization",
  call = rlang::caller_env()
) {
  outcome_terms <- stats::terms(outcome_mod)
  term_labels <- attr(outcome_terms, "term.labels")

  if (!identical(term_labels, exposure_name)) {
    # Two opposite models reach this guard: one that carries the exposure and
    # more, and one that carries the exposure not at all. `y ~ 1` has no terms
    # whatever, so reporting it as adjusted described a model the user did not
    # fit. A term that reads the exposure without being it, `I(z^2)` say, is
    # adjusted for the purposes of this path, since the influence functions are
    # derived for the bare exposure alone.
    reads_exposure <- vapply(
      term_labels,
      ipw_term_reads,
      logical(1),
      exposure_name = exposure_name
    )

    problem <- if (any(reads_exposure)) {
      "{.arg outcome_mod} is adjusted for terms beyond {.val {exposure_name}}."
    } else {
      "{.arg outcome_mod} does not include the exposure {.val {exposure_name}}."
    }

    abort(
      c(
        "{.fun ipw} supports {.val {se_method}} standard errors only for an \\
        outcome model of the exposure alone.",
        x = problem,
        i = "Use {.code se_method = \"mestimation\"} for a covariate-adjusted \\
        outcome model."
      ),
      error_class = "propensity_method_error",
      call = call
    )
  }

  if (!identical(attr(outcome_terms, "intercept"), 1L)) {
    abort(
      c(
        "{.fun ipw} supports {.val {se_method}} standard errors only for an \\
        outcome model with an intercept.",
        x = "{.arg outcome_mod} was fit without an intercept.",
        i = "This covers every no-intercept coding, including a saturated \\
        factor coding of the exposure, which the M-estimation path accepts.",
        i = "Include an intercept in {.arg outcome_mod}, or use \\
        {.code se_method = \"mestimation\"}."
      ),
      error_class = "propensity_method_error",
      call = call
    )
  }

  invisible(TRUE)
}

#' @description
#' The `default` method refuses a `wt_mod` of any other class with an error of
#' class `propensity_method_error` naming the classes the other methods accept.
#'
#' @name ipw-methods
#' @exportS3Method causalgenerics::ipw default
ipw.default <- function(
  wt_mod,
  outcome_mod,
  ...,
  .data = NULL,
  estimand = NULL,
  ps_link = NULL,
  conf_level = 0.95,
  se_method = c("mestimation", "linearization", "robust"),
  effects = c("marginal", "conditional")
) {
  rlang::check_dots_empty()
  abort(
    c(
      "{.fun ipw} does not know how to handle {.arg wt_mod} of class \\
      {.cls {class(wt_mod)}}.",
      i = "{.arg wt_mod} must be a fitted propensity score model: a \\
      {.cls glm} for a binary exposure, an {.cls lm} or gaussian \\
      {.cls glm} for a continuous exposure, a {.cls multinom} for a \\
      categorical exposure, or a {.cls joint_wt_models} container of two \\
      treatment models for a joint intervention."
    ),
    error_class = "propensity_method_error"
  )
}

# The reported rows of the linearization path, in the order the M-estimation
# path reports them: the counterfactual mean at each exposure level, reference
# level first, then the contrasts built from that pair. `exposure_levels` names
# the two levels, and every row is keyed by the level it belongs to or the pair
# it compares.
#
# The mean rows come from the same influence functions the contrast rows do:
# `l1` and `l0` are the influence functions of `mu1` and `mu0` themselves, so
# each mean's variance is the variance of its own influence function over n,
# which is the calculation the contrasts already apply to differences of the two.
#
# `se_method` decides only how an influence function is read into a variance,
# which the two helpers below settle. Everything else about the calculation is
# shared, the diagnostic being the same influence functions with the propensity
# correction dropped.
calculate_estimates <- function(
  lin_vars,
  marginal_means,
  n,
  linear_regression,
  conf_level,
  exposure_levels,
  se_method = "linearization",
  cluster = NULL
) {
  # A clustered result is referred to t on G - 1 degrees of freedom, and every
  # other one to the standard normal.
  df <- ipw_cluster_reference_df(cluster)
  z_val <- ipw_critical_value(conf_level, df)
  exact <- identical(se_method, "robust")

  mu_est <- c(marginal_means$mu0, marginal_means$mu1)
  mu_inf <- cbind(lin_vars$l0, lin_vars$l1)
  mu_se <- sqrt(apply(
    mu_inf,
    2,
    influence_variance,
    n = n,
    exact = exact,
    cluster = cluster
  ))
  mu_z <- mu_est / mu_se
  mu_contrast <- as.character(exposure_levels)
  contrast_label <- paste(mu_contrast[[2]], "vs", mu_contrast[[1]])

  ### RISK DIFFERENCE (raw scale)
  # --------------------------------
  # Influence = (l1 - l0)
  rd_inf <- lin_vars$l1 - lin_vars$l0
  rd_var <- influence_variance(rd_inf, n, exact, cluster)

  rd_est <- marginal_means$mu1 - marginal_means$mu0
  rd_se <- sqrt(rd_var)

  rd_ci_lower <- rd_est - z_val * rd_se
  rd_ci_upper <- rd_est + z_val * rd_se

  rd_z <- rd_est / rd_se

  # for continuous outcomes, only return difference
  if (linear_regression) {
    estimates <- ipw_linearization_estimates(
      effect = c("mean", "mean", "diff"),
      contrast = c(mu_contrast, contrast_label),
      estimate = c(mu_est, rd_est),
      std.err = c(mu_se, rd_se),
      z = c(mu_z, rd_z),
      ci.lower = c(mu_est - z_val * mu_se, rd_ci_lower),
      ci.upper = c(mu_est + z_val * mu_se, rd_ci_upper),
      conf_level = conf_level,
      df = df
    )

    return(ipw_attach_influence_vcov(
      estimates,
      cbind(mu_inf, rd_inf),
      n,
      exact,
      cluster
    ))
  }

  ### RISK RATIO (log scale)
  # ---------------------------
  # Risk ratio: RR = mu1 / mu0
  # We'll store 'log_rr_est = log(RR)' in the output.

  rr_raw_est <- marginal_means$mu1 / marginal_means$mu0
  log_rr_est <- log(rr_raw_est)

  # Influence function for log(RR) via the delta method:
  #   d log(mu1) - d log(mu0) = l1 / mu1 - l0 / mu0
  log_rr_inf <- lin_vars$l1 /
    marginal_means$mu1 -
    lin_vars$l0 / marginal_means$mu0

  log_rr_var <- influence_variance(log_rr_inf, n, exact, cluster)
  log_rr_se <- sqrt(log_rr_var)

  log_rr_ci_lower <- log_rr_est - z_val * log_rr_se
  log_rr_ci_upper <- log_rr_est + z_val * log_rr_se

  rr_z <- log_rr_est / log_rr_se

  ### ODDS RATIO (log scale)
  # ---------------------------
  # OR = [mu1/(1 - mu1)] / [mu0/(1 - mu0)]

  or_raw_est <- (marginal_means$mu1 / (1 - marginal_means$mu1)) /
    (marginal_means$mu0 / (1 - marginal_means$mu0))
  log_or_est <- log(or_raw_est)

  # Influence function for log(OR) via the delta method:
  #   d logit(mu1) - d logit(mu0)
  #     = l1 / [mu1*(1 - mu1)] - l0 / [mu0*(1 - mu0)]
  log_or_inf <- (lin_vars$l1 /
    (marginal_means$mu1 * (1 - marginal_means$mu1))) -
    (lin_vars$l0 / (marginal_means$mu0 * (1 - marginal_means$mu0)))

  log_or_var <- influence_variance(log_or_inf, n, exact, cluster)
  log_or_se <- sqrt(log_or_var)

  log_or_ci_lower <- log_or_est - z_val * log_or_se
  log_or_ci_upper <- log_or_est + z_val * log_or_se

  or_z <- log_or_est / log_or_se

  estimates <- ipw_linearization_estimates(
    effect = c("mean", "mean", "rd", "log(rr)", "log(or)"),
    contrast = c(mu_contrast, rep(contrast_label, 3)),
    # The mean rows and the risk difference are on the outcome's own scale; the
    # ratio measures are reported as logs of themselves.
    estimate = c(mu_est, rd_est, log_rr_est, log_or_est),
    # Each standard error is on the scale of the estimate beside it.
    std.err = c(mu_se, rd_se, log_rr_se, log_or_se),
    z = c(mu_z, rd_z, rr_z, or_z),
    ci.lower = c(
      mu_est - z_val * mu_se,
      rd_ci_lower,
      log_rr_ci_lower,
      log_or_ci_lower
    ),
    ci.upper = c(
      mu_est + z_val * mu_se,
      rd_ci_upper,
      log_rr_ci_upper,
      log_or_ci_upper
    ),
    conf_level = conf_level,
    df = df
  )

  ipw_attach_influence_vcov(
    estimates,
    cbind(mu_inf, rd_inf, log_rr_inf, log_or_inf),
    n,
    exact,
    cluster
  )
}

# The estimates frame of the linearization path, in the column order the
# M-estimation path builds: the columns that name a row lead, then the numbers.
# The p-value is derived here rather than passed, since it is a function of the
# test statistic alone and deriving it once keeps the two branches from
# disagreeing about which tail it comes from. `df` is the reference the
# intervals were built on: `NULL` for the standard normal, or the degrees of
# freedom of a clustered result's t.
ipw_linearization_estimates <- function(
  effect,
  contrast,
  estimate,
  std.err,
  z,
  ci.lower,
  ci.upper,
  conf_level,
  df = NULL
) {
  data.frame(
    effect = effect,
    contrast = contrast,
    estimate = estimate,
    std.err = std.err,
    z = z,
    ci.lower = ci.lower,
    ci.upper = ci.upper,
    conf.level = conf_level,
    p.value = ipw_p_value(z, df)
  )
}

# The covariance of the reported effects on the linearization path. There is no
# stacked system here, so it comes from the influence functions the standard
# errors themselves come from: each reported row's variance is the variance of
# its influence function over n, and the covariance of two of them is the
# covariance of theirs over the same n. The diagonal therefore reproduces the
# reported standard errors, and the off-diagonal records that the effect
# measures are transformations of the same pair of marginal means, which the
# table reports rows of their own.
#
# The block is labeled the way every surface of the result labels its rows,
# read off the frame it belongs to rather than off the influence matrix, whose
# columns are the influence functions and not the rows they describe.
ipw_attach_influence_vcov <- function(
  estimates,
  influence,
  n,
  exact = FALSE,
  cluster = NULL
) {
  covariance <- influence_covariance(influence, n, exact, cluster)
  labels <- ipw_effect_labels(estimates)
  dimnames(covariance) <- list(labels, labels)
  attr(estimates, "ipw_vcov") <- covariance
  estimates
}

# How an influence function is read into the variance of the estimate it
# belongs to. The linearization route takes the sample variance of the influence
# values over n, the estimator's asymptotic variance read off the sample. The
# robust diagnostic reports the HC0 sandwich of the weighted outcome model
# exactly, whose meat is the plain sum of squares over n. The influence values
# already sum to zero over the sample, so the two readings differ by the factor
# n / (n - 1) and nothing else, and dividing by n is what makes the diagnostic
# the sandwich itself rather than a finite-sample rescaling of it.
#
# `cluster`, where `.cluster` named one, sums the influence values within each
# cluster before they are squared; see `influence_cluster_covariance()`.
influence_variance <- function(x, n, exact, cluster = NULL) {
  if (!is.null(cluster)) {
    return(drop(influence_cluster_covariance(x, n, exact, cluster)))
  }

  if (exact) {
    return(sum(x^2) / n^2)
  }

  var(x) / n
}

# The same two readings for a set of influence functions at once, giving the
# covariance the reported rows are read at.
influence_covariance <- function(influence, n, exact, cluster = NULL) {
  if (!is.null(cluster)) {
    return(influence_cluster_covariance(influence, n, exact, cluster))
  }

  if (exact) {
    return(crossprod(influence) / n^2)
  }

  cov(influence) / n
}

# Mark a result whose standard errors are the diagnostic ones. The class leads
# the vector, so the result is an `ipw` to everything that does not care and the
# few surfaces that do can say so; a result fit by a method that accounts for
# the estimated weights is left exactly as it was built.
ipw_mark_diagnostic_se <- function(result) {
  if (!identical(result$se_method, "robust")) {
    return(result)
  }

  class(result) <- c("ipw_diagnostic_se", class(result))
  result
}

#' Print a result whose standard errors are a diagnostic
#'
#' `se_method = "robust"` reports the sandwich the weighted outcome model
#' computes for itself, which treats the estimated weights as known. Printing
#' such a result writes what [print()][base::print] writes for any [ipw()]
#' result and then one line naming the method, so that the number beside each
#' estimate is not read as one accounting for the propensity score model. See
#' **Standard errors as a diagnostic** in [ipw()] for what the diagnostic does
#' and does not cover.
#'
#' @param x An `ipw` result fit with `se_method = "robust"`.
#' @param ... Passed to the next method.
#'
#' @return `x`, invisibly.
#'
#' @examples
#' set.seed(2)
#' n <- 300
#' x <- rnorm(n)
#' z <- rbinom(n, 1, plogis(0.4 * x))
#' y <- rbinom(n, 1, plogis(-0.3 + 0.7 * z + 0.5 * x))
#' dat <- data.frame(x, z, y)
#'
#' ps_mod <- glm(z ~ x, data = dat, family = binomial())
#' wts <- wt_ate(ps_mod)
#' outcome_mod <- glm(y ~ z, data = dat, family = quasibinomial(), weights = wts)
#'
#' print(ipw(ps_mod, outcome_mod, se_method = "robust"))
#'
#' @seealso [ipw()] for the estimator and the standard error methods.
#'
#' @export
print.ipw_diagnostic_se <- function(x, ...) {
  NextMethod()
  cat("\n")
  cat(paste0(
    "Standard errors: ",
    x$se_method,
    ", a diagnostic that treats the weights as known\n"
  ))

  invisible(x)
}

#' @rdname print.ipw_diagnostic_se
#'
#' @param row.names,optional Passed to the next method.
#'
#' @return `as.data.frame()` returns what it returns for any [ipw()] result,
#'   carrying an `ipw_se_diagnostic` attribute naming the method.
#'
#' @export
as.data.frame.ipw_diagnostic_se <- function(
  x,
  row.names = NULL,
  optional = FALSE,
  ...
) {
  # Forced here rather than passed on as an unevaluated argument: a promise
  # holding `NextMethod()` runs in whatever frame first forces it, and a
  # refusal raised inside it would then name that frame rather than the call
  # the user made.
  frame <- NextMethod()

  mark_ipw_se_diagnostic(frame, x)
}

#' @rdname print.ipw_diagnostic_se
#'
#' @return `tidy()` returns what it returns for any [ipw()] result, carrying an
#'   `ipw_se_diagnostic` attribute naming the method.
#'
#' @exportS3Method generics::tidy ipw_diagnostic_se
tidy.ipw_diagnostic_se <- function(x, ...) {
  # Forced for the reason the coercion above forces it.
  tidied <- NextMethod()

  # The tidier reaches the table through the coercion above, which marks it, but
  # a tidied table is a tibble built from that frame and an attribute is not one
  # of its columns. The mark is therefore reattached here rather than relied on
  # to survive the coercion.
  mark_ipw_se_diagnostic(tidied, x)
}

# The mark a table of a diagnostic result carries: the name of the method,
# rather than a flag, so that a caller reading it learns which diagnostic it
# was. It is an attribute rather than a column, the table being the one every
# other route reports.
mark_ipw_se_diagnostic <- function(table, result) {
  attr(table, "ipw_se_diagnostic") <- result$se_method
  table
}

# The influence functions of the two counterfactual means, read with the weights
# as known constants. Each observation contributes its weighted deviation from
# the marginal mean at its own exposure level, scaled by the sample size over
# the weighted count of that level. Both routes that reach here restrict the
# outcome model to the exposure alone, which is what makes these the influence
# functions of the Hajek weighted means the reported estimates coincide with.
#
# What they account for is the dependence the weights induce among the
# observations, not the fact that the weights were estimated, so the variance
# they give is the usual robust sandwich of the weighted outcome model. That is
# the whole of the diagnostic route, which reports these values as they are, and
# the first half of the linearization route, which adds the propensity score
# correction in correct_for_ps() to reach the variance of the two-step
# estimator.
linearize_variables_for_wts <- function(Z, Y, wts, marginal_means) {
  n <- length(Z)
  wts <- as.double(wts)
  l1 <- n / marginal_means$n1 * (wts * Z * (Y - marginal_means$mu1))
  l0 <- n / marginal_means$n0 * (wts * (1 - Z) * (Y - marginal_means$mu0))

  list(l1 = l1, l0 = l0)
}


# The prior case weights the propensity score model was fit with, one per row
# the propensity score equations are read over. A fit with case weights solves
# the weighted score, so each unit's contribution to that score and to its
# information is its unweighted contribution times its weight, and the
# correction for having estimated the scores has to carry them: left out, the
# correction is the one for a model that was not fit, and on a fit whose weights
# track the exposure the standard errors come out far too small.
#
# Without a penalty, a constant weight scales the score and the information
# alike and cancels, so it changes nothing and is not read at all. An additive
# fit's penalty does not scale with the weights: a fit made with weights c times
# another's solves c times the logistic score less the same penalty, so the
# scale of its weights is part of the equation it solves and is read as the
# fit's own. A constant weight is still placed without being read, since every
# unit carries the same one.
#
# `ps_side` holds the rows the equations are read over: the exposure, the
# scores, and the design there, and the frame they were rebuilt from when the
# caller supplied `.data`. Without `.data` every model is read off its own fit,
# so the fit's own weights are in the order of those rows. With `.data` the
# scores are predicted from its rows, in its order, which need not be the order
# the fit kept them in, so the weights are read from those rows the way the fit
# read them from its own data, and then checked against the fit's. The check
# accepts the fit's values up to a constant multiple, so for an additive fit the
# weights read are put back on the fit's own scale, the one its penalty was
# weighed against.
#
# `penalty` is the penalty an additive fit was made under and `ps_coefs` the
# coefficients it was fit at, for the check that reads the penalized score.
ipw_linearization_prior_weights <- function(
  wt_mod,
  ps_side,
  ps_link,
  penalty = NULL,
  ps_coefs = NULL,
  call = rlang::caller_env()
) {
  n <- length(ps_side$ps)
  fit_weights <- ipw_model_prior_weights(wt_mod)
  if (is.null(fit_weights)) {
    return(rep(1, n))
  }
  fit_weights <- unname(as.double(fit_weights))
  if (all(fit_weights == fit_weights[[1]])) {
    return(rep(if (is.null(penalty)) 1 else fit_weights[[1]], n))
  }

  if (is.null(ps_side$data)) {
    if (!identical(length(fit_weights), as.integer(n))) {
      n_weights <- length(fit_weights)
      abort(
        c(
          "{.fun ipw} can't place the case weights {.arg wt_mod} was fit with.",
          x = "There are {n_weights} case weights for the {n} rows the \\
          propensity score equations are read over.",
          i = "Supply the data frame {.arg wt_mod} was fit to as \\
          {.arg .data}."
        ),
        error_class = "propensity_ipw_ps_weights_error",
        call = call
      )
    }
    return(fit_weights)
  }

  weights <- ipw_read_prior_weights(wt_mod, ps_side$data, call = call)
  check_ipw_read_prior_weights(
    wt_mod,
    weights,
    fit_weights,
    ps_side,
    ps_link,
    penalty = penalty,
    ps_coefs = ps_coefs,
    call = call
  )

  if (is.null(penalty)) {
    return(weights)
  }

  weights * sum(fit_weights) / sum(weights)
}

# The case weights of a fit read over the rows of `data`, by evaluating the
# expression the fit's call gave them as, in `data` and then where the fit
# evaluated it. Each variable the expression reads must be a column of `data`,
# since anything else is found where the fit found it and carries no row of
# `data`. The expression alone is evaluated, not the fit's call, so a `subset`
# the fit was made under is not applied a second time to a `data` that already
# holds the rows it kept.
ipw_read_prior_weights <- function(wt_mod, data, call) {
  weights_expr <- wt_mod$call$weights
  weights_vars <- if (is.null(weights_expr)) NULL else all.vars(weights_expr)
  headline <- "{.fun ipw} can't read the case weights {.arg wt_mod} was fit \\
  with from {.arg .data}."

  if (is.null(weights_expr) || length(weights_vars) == 0) {
    abort(
      c(
        headline,
        x = "The call that fit {.arg wt_mod} names no column its weights are \\
        read from.",
        i = "Refit {.arg wt_mod} with {.code weights =} a bare column name of \\
        its data, or omit {.arg .data}."
      ),
      error_class = "propensity_ipw_ps_weights_error",
      call = call
    )
  }

  missing_vars <- setdiff(weights_vars, names(data))
  if (length(missing_vars) > 0) {
    expr_text <- paste(deparse(weights_expr), collapse = " ")
    # An expression that reaches into another object by name, such as
    # `d$s`, read its weights from that object, and a column named after the
    # object would not be them.
    by_name <- any(c("$", "[[", "@") %in% all.names(weights_expr))
    remedy <- if (by_name) {
      c(
        i = "{.arg wt_mod} read its weights from another object by name. Refit \\
        it with {.code weights =} a bare column name of its data, or omit \\
        {.arg .data}."
      )
    } else {
      c(
        i = "Add {cli::qty(missing_vars)}{?that column/those columns} to \\
        {.arg .data}, or omit {.arg .data}."
      )
    }
    abort(
      c(
        headline,
        x = "{.arg wt_mod} read its weights from {.code {expr_text}}, and \\
        {.arg .data} has no column {.val {missing_vars}}.",
        remedy
      ),
      error_class = "propensity_ipw_ps_weights_error",
      call = call
    )
  }

  weights <- tryCatch(
    eval(weights_expr, data, environment(stats::formula(wt_mod))),
    error = function(e) e
  )
  if (inherits(weights, "error")) {
    cause <- conditionMessage(weights)
    abort(
      c(headline, x = "{cause}"),
      error_class = "propensity_ipw_ps_weights_error",
      call = call
    )
  }

  if (!is.numeric(weights) || !identical(length(weights), nrow(data))) {
    n_rows <- nrow(data)
    abort(
      c(
        headline,
        x = "Evaluated over {.arg .data}, they are not one number for each of \\
        its {n_rows} rows."
      ),
      error_class = "propensity_ipw_ps_weights_error",
      call = call
    )
  }

  unname(as.double(weights))
}

# Whether the case weights read from `.data` are the ones the fit was made with,
# placed on the units the fit gave them to. Two things are read, neither of
# which depends on the order of the rows. The weights have to be the fit's own
# values, up to a constant multiple, which cancels from the correction for a
# glm and which the caller removes for an additive fit, whose penalty does not
# scale with the weights. And at
# the fitted coefficients the weighted score over the rows of `.data` has to
# vanish as the fit's own did, which it does only when each weight sits with the
# unit it was given to: the same values on other units leave a score of the
# order of one over the square root of the number of rows. A column that shares
# a name with the weights the fit read, or one changed after the fit, fails one
# or the other.
#
# An additive fit's score is the weighted one less its penalty, which belongs to
# the fit rather than to any unit, and it is that score which vanishes at the
# fitted coefficients. The weighted score alone sits at the penalty there, far
# enough from zero that weights on other units would pass beside it, so the
# penalty is subtracted, from scores read with the weights put back on the
# fit's own scale. The fit's own score is read at the design its coefficients
# were estimated over, which for an additive fit under `na.exclude` is not what
# `model.matrix()` returns.
check_ipw_read_prior_weights <- function(
  wt_mod,
  weights,
  fit_weights,
  ps_side,
  ps_link,
  penalty = NULL,
  ps_coefs = NULL,
  call
) {
  headline <- "The case weights in {.arg .data} are not the ones {.arg wt_mod} \\
  was fit with."
  remedy <- c(
    i = "A column that shares a name with the weights the fit read, or one \\
    changed after the fit, is the usual cause.",
    i = "Supply the data frame {.arg wt_mod} was fit to as {.arg .data}."
  )

  same_values <- identical(length(weights), length(fit_weights)) &&
    sum(weights) > 0
  if (same_values) {
    read_sorted <- sort(weights) / sum(weights)
    fit_sorted <- sort(fit_weights) / sum(fit_weights)
    same_values <- max(abs(read_sorted - fit_sorted)) <=
      1e-8 * max(abs(fit_sorted))
  }
  if (!same_values) {
    abort(
      c(
        headline,
        x = "Read from {.arg .data}, they take other values than the fit's, \\
        beyond a constant multiple.",
        remedy
      ),
      error_class = "propensity_ipw_ps_weights_error",
      call = call
    )
  }

  score_factor_f <- derive_score_factor(ps_link)
  shift <- if (is.null(penalty)) 0 else as.vector(penalty %*% ps_coefs)
  relative_score <- function(w, X, z, ps) {
    u <- w * (z - ps) * score_factor_f(ps) * X
    max(
      abs(colSums(u) - shift) /
        pmax(colSums(abs(u)) + abs(shift), .Machine$double.xmin)
    )
  }

  read_score <- relative_score(
    weights * sum(fit_weights) / sum(weights),
    ps_side$X,
    ps_side$exposure,
    ps_side$ps
  )
  fit_design <- if (inherits(wt_mod, "gam")) {
    ipw_gam_design(wt_mod)
  } else {
    stats::model.matrix(wt_mod)
  }
  fit_score <- tryCatch(
    relative_score(
      fit_weights,
      fit_design,
      as.double(wt_mod$y),
      as.double(wt_mod$fitted.values)
    ),
    error = function(e) 0
  )

  if (read_score > max(1e-6, 100 * fit_score)) {
    abort(
      c(
        headline,
        x = "They hold the fit's values on other units: at the coefficients of \\
        {.arg wt_mod}, the weighted score over the rows of {.arg .data} is not \\
        zero.",
        remedy
      ),
      error_class = "propensity_ipw_ps_weights_error",
      call = call
    )
  }

  invisible(TRUE)
}

# additionally adds variability for the estimation of the PS
linearize_variables_for_ps <- function(
  exposure,
  outcome,
  wts,
  ps,
  estimand,
  weight_matrix,
  marginal_means,
  uncorrected_lin_vars,
  ps_link,
  prior_weights = rep(1, length(exposure)),
  stabilizer = effective_stabilizer(wts, exposure, estimand),
  penalty = NULL,
  ps_coefs = NULL,
  call = rlang::caller_env()
) {
  n <- length(exposure)
  score_factor_f <- derive_score_factor(ps_link)

  # derive_weights() differentiates the unstabilized weight. A stabilizer
  # multiplies each weight by a factor that does not depend on the propensity
  # coefficients, so the derivative of the weight actually in use is the
  # unstabilized derivative times that same factor, observation by observation.
  weight_derivatives <- derive_weights(
    exposure = exposure,
    ps = ps,
    weight_matrix = weight_matrix,
    ps_link = ps_link,
    estimand = estimand
  ) *
    stabilizer

  correction_mat <- compute_ps_correction_matrix_inv(
    weight_matrix = weight_matrix,
    ps = ps,
    ps_link = ps_link,
    n = n,
    prior_weights = prior_weights,
    penalty = penalty,
    call = call
  )

  # An additive fit's score is the logistic one less its penalty, which is a
  # constant per observation once spread across them. It centers the
  # propensity score influence values, which then sum to zero as the
  # penalized score does.
  penalty_shift <- if (!is.null(penalty)) {
    as.vector(penalty %*% ps_coefs) / n
  }

  l1 <- uncorrected_lin_vars$l1 +
    correct_for_ps(
      exposure = exposure,
      outcome = outcome,
      ps = ps,
      mu = marginal_means$mu1,
      n_group = marginal_means$n1,
      weight_matrix = weight_matrix,
      weight_derivatives = weight_derivatives,
      correction_mat = correction_mat,
      score_factor_f = score_factor_f,
      prior_weights = prior_weights,
      n = n,
      penalty_shift = penalty_shift
    )

  l0 <- uncorrected_lin_vars$l0 +
    correct_for_ps(
      exposure = exposure,
      exposure_actual = 1 - exposure,
      outcome = outcome,
      ps = ps,
      mu = marginal_means$mu0,
      n_group = marginal_means$n0,
      weight_matrix = weight_matrix,
      weight_derivatives = weight_derivatives,
      correction_mat = correction_mat,
      score_factor_f = score_factor_f,
      prior_weights = prior_weights,
      n = n,
      penalty_shift = penalty_shift
    )

  list(l1 = l1, l0 = l0)
}

# The information of the propensity score model, each unit's contribution scaled
# by the case weight it was fit with.
#
# A unit whose fitted probability sits near 0 or 1 contributes next to nothing
# to the information, so a fit with some direction of its coefficients held up
# by such units alone has an information that is singular in double precision.
# That is quasi-complete separation: a covariate pattern that holds units of one
# exposure level only, whose coefficient the iterations push out until they
# stop. Its probabilities come close to the boundary without reaching it, so
# the saturation guard passes the fit, and it would otherwise stop at the solve
# below with base R's report about a computationally singular system. The test
# is the one `solve()` makes, a reciprocal condition number below the machine
# epsilon, so every matrix that solve accepted is still inverted as before and
# it reads the same on whichever side of 0.5 the probabilities sit. A design
# whose columns depend on one another does not reach here: its fit drops a
# coefficient, and that is refused when the coefficients are read.
#
# A singular information is not always separation. Columns far from zero beside
# their spread, such as a calendar year, a date counted in days, or an income in
# dollars, leave the information singular in double precision with nothing
# separated, as do a smoothing parameter fixed many orders of magnitude above
# what the data support and a basis far larger than the data support. A fit
# with such columns can have probabilities at the floor `glm()` puts on them,
# with a few units in the tail of a strong covariate carrying most of the
# information about a spline's tail, and still have a finite maximum
# likelihood estimate. No cut on the probabilities tells the two apart, and
# neither does how far giving those units more of the information lifts it:
# the lift barely depends on the columns' scales, and in such fits it reached
# about 3e6, more than some separated fits are lifted. So the information is
# asked in two steps, and rescaling is tested first.
#
# First, the information is rebuilt for the same fit with its columns
# standardized. Each column that varies among the units the fit was made with is
# centered against the intercept and divided by its largest absolute value, so
# the standardized information is `T' I T`, penalty included, for the matrix `T`
# that maps the standardized design onto the original: the information of the
# same fit in other coefficients, with the same probabilities. If its reciprocal
# condition number is at least 1000 times the machine epsilon, rescaling
# resolves the singularity, and the fit is refused for its columns. The columns
# are divided by their largest absolute value and not by their standard
# deviation because the indicator of a rare level, which is what usually holds a
# separated cell, has a standard deviation far below its size: divided by that,
# its column grows by the square root of the number of units over the number in
# the level, the information with it, and in the fits checked that alone took
# the standardized information of separated fits with well scaled columns as
# high as 1.6e4 times the machine epsilon. The margin of 1000 is the one the
# second step asks a rebuilt information to be lifted by, and it leaves room for
# a rescaling that differs from this one by a factor of up to about 30 in a
# column's size, since the reciprocal condition number moves with its square. In
# the fits checked, those singular for the scales of their columns alone had a
# standardized reciprocal condition number of at least 4.4e5 times the machine
# epsilon, most of them one of at least 2e7 times it, and separated fits with
# well scaled columns one of at most 4.1 times it. Raw powers of a calendar year
# are the exception to the first: centering and scaling each power on its own
# leaves them nearly linearly dependent, and a raw cubic in a year spanning a
# decade had one of about 70 times the machine epsilon. Such a fit goes on to
# the second step, which reads it as imprecise unless the units near the
# boundary are what make it singular. A separated fit beside a badly scaled
# column can sit on either side: those whose probabilities stopped near 1e-7, as
# a glm beside a date counted in days does at its default control, had one of at
# least 1.2e7 times the machine epsilon and read as any other fit once their
# columns are rescaled. The glm fits whose probabilities reached 1e-10 or below
# had one between 19 and 2e4 times it, so most are reported as separated, and
# the gam and bam fits beside a calendar year, whose probabilities stopped
# between 6e-8 and 2e-16, had one between 9e-8 and 8.2 times it, so all are.
#
# Second, if the standardized information is singular or nearly so, the units
# near the boundary are given more of it. Each unit whose information per unit
# of case weight is below 1e-4 of the largest any unit carries is given that
# largest share, and the standardized information is rebuilt. The fit is
# separated if some unit was replaced and the rebuilt information has a
# reciprocal condition number that both clears the machine epsilon and is at
# least 1000 times the standardized one. Otherwise something other than the
# columns' scales and the units near the boundary keeps it singular, such as a
# fixed smoothing parameter or an over-large basis, and the fit is refused for
# its precision. In the fits checked, the separated fits that reached this step
# were lifted by a factor of at least 2.2e6, to at least 5.5 times the machine
# epsilon; of the others, those with units replaced, all with a smoothing
# parameter fixed at 1e15 beside a separated cell, stayed below 0.03 times the
# machine epsilon, except a raw cubic in a calendar year, which had 16 units
# replaced and no fixed smoothing parameter and was rebuilt to 72.5 times it, a
# lift of about 1.0 and so short of the 1000 the lift condition asks; the rest
# had no unit replaced. Only the units the fit was made with count, so a row
# carrying a case weight of zero says nothing either way, and a small case
# weight does not by itself put a unit near the boundary.
compute_ps_correction_matrix_inv <- function(
  weight_matrix,
  ps,
  ps_link,
  n,
  prior_weights = rep(1, length(ps)),
  penalty = NULL,
  call = rlang::caller_env()
) {
  deriv_link_f <- derive_link(ps_link)

  # sum_i w_i x_i x_i^T / n, with w_i the case weight over the variance and
  # squared link derivative of unit i, without forming each x_i x_i^T
  unit_weight <- prior_weights / (ps * (1 - ps) * (deriv_link_f(ps)^2))
  correction_mat <- crossprod(weight_matrix, weight_matrix * unit_weight) / n

  # An additive fit's information is penalized: its score is the logistic one
  # less `S_lambda alpha`, so the derivative of that score picks up the penalty,
  # divided by n as the rest of the matrix is.
  if (!is.null(penalty)) {
    correction_mat <- correction_mat + penalty / n
  }

  if (
    all(is.finite(correction_mat)) &&
      rcond(correction_mat) < .Machine$double.eps
  ) {
    cause <- ps_singular_information_cause(
      weight_matrix = weight_matrix,
      ps = ps,
      ps_link = ps_link,
      n = n,
      prior_weights = prior_weights,
      penalty = penalty
    )
    if (identical(cause$cause, "separation")) {
      abort_ipw_ps_singular_information(call = call)
    }
    abort_ipw_ps_imprecise_information(call = call)
  }

  solve(correction_mat)
}

# Why the information of a propensity score fit is singular: "precision" when
# its columns are what make it singular, "separation" when the units with
# fitted probabilities near 0 or 1 are, by the two steps described above
# `compute_ps_correction_matrix_inv()`. The diagnostics are returned alongside
# the cause. The standardized information is built from the standardized
# design, with the penalty carried over as `T' S T`. That is `T' I T` in exact
# arithmetic, and building it so keeps the centering of a column far from zero
# out of the rounding the original information already carries.
ps_singular_information_cause <- function(
  weight_matrix,
  ps,
  ps_link,
  n,
  prior_weights = rep(1, length(ps)),
  penalty = NULL
) {
  deriv_link_f <- derive_link(ps_link)
  kept <- prior_weights > 0
  unit_info <- 1 / (ps * (1 - ps) * (deriv_link_f(ps)^2))

  transform <- ps_design_standardizer(weight_matrix, prior_weights)
  standardized <- weight_matrix %*% transform
  standardized_penalty <- if (!is.null(penalty)) {
    crossprod(transform, penalty %*% transform)
  }
  information <- function(unit_info) {
    unit_weight <- ifelse(kept, prior_weights * unit_info, 0)
    out <- crossprod(standardized, standardized * unit_weight) / n
    if (!is.null(standardized_penalty)) {
      out <- out + standardized_penalty / n
    }
    out
  }

  standardized_rcond <- rcond(information(unit_info))

  largest <- max(unit_info[kept])
  near_boundary <- kept & unit_info < 1e-4 * largest
  rebuilt_info <- unit_info
  rebuilt_info[near_boundary] <- largest
  rebuilt_rcond <- rcond(information(rebuilt_info))
  lift <- if (standardized_rcond > 0) {
    rebuilt_rcond / standardized_rcond
  } else {
    Inf
  }

  separated <- standardized_rcond < 1e3 * .Machine$double.eps &&
    any(near_boundary) &&
    rebuilt_rcond >= .Machine$double.eps &&
    lift >= 1e3

  list(
    cause = if (separated) "separation" else "precision",
    standardized_rcond = standardized_rcond,
    rebuilt_rcond = rebuilt_rcond,
    lift = lift,
    replaced = sum(near_boundary)
  )
}

# The matrix `T` that takes the coefficients of a design to those of the same
# design with its columns standardized: `X %*% T` has every column that varies
# among the units the fit was made with centered and divided by its largest
# absolute value, so `T' I T` is the information of the same fit in those
# coefficients, with the same fitted probabilities. A column is centered by
# subtracting a multiple of the intercept, so it is centered only when the
# design has one, a column that is constant and not zero; without one, a
# column is divided by its largest absolute value as it is. Constant columns
# are left as they are. The means are weighted by the case weights the fit was
# made with.
ps_design_standardizer <- function(design, prior_weights) {
  kept <- prior_weights > 0
  x <- design[kept, , drop = FALSE]
  w <- prior_weights[kept] / sum(prior_weights[kept])
  p <- ncol(x)
  constant <- vapply(
    seq_len(p),
    function(j) all(x[, j] == x[1, j]),
    logical(1)
  )
  intercept <- match(TRUE, constant & x[1, ] != 0)
  transform <- diag(p)
  for (j in which(!constant)) {
    center <- if (is.na(intercept)) 0 else sum(w * x[, j])
    size <- max(abs(x[, j] - center))
    transform[j, j] <- 1 / size
    if (!is.na(intercept)) {
      transform[intercept, j] <- -center / (size * x[1, intercept])
    }
  }
  transform
}

# The refusal of a propensity score fit whose information is singular because
# of the units whose probabilities sit near the boundary. It is separation
# reached short of saturation, so it carries the class and the remedy of the
# saturation guard's refusal and differs in what it found.
abort_ipw_ps_singular_information <- function(call = rlang::caller_env()) {
  abort(
    c(
      "{.arg wt_mod} must not separate the exposure.",
      x = "The information matrix for {.arg wt_mod} is singular in double \
      precision at the fitted coefficients. The correction for estimating \
      the propensity scores cannot be computed.",
      i = "This is usually quasi-complete separation, which a covariate \
      pattern holding units of one exposure level only can produce: the fit \
      drives their probabilities so close to 0 or 1 that they carry no \
      information about its coefficients. An unpenalized fit then has no \
      finite maximum likelihood estimate, however its iterations ended. A \
      penalty may keep a penalized fit's coefficients finite while its \
      probabilities still reach the boundary in double precision.",
      i = "Check overlap in {.arg wt_mod} rather than the weights. Dropping \
      or combining the covariate that separates, or penalizing the fit, \
      gives a model with finite coefficients."
    ),
    error_class = "propensity_ipw_separation_error",
    call = call
  )
}

# The refusal of a propensity score fit whose information is singular for
# reasons other than the units near the boundary: centering and rescaling its
# columns resolves it, or something other than those units, such as a fixed
# smoothing parameter or an over-large basis, keeps it singular. That is the
# condition M-estimation reports when it cannot resolve a fit, so this carries
# its class and its remedy. M-estimation solves its equations on a balanced
# scale and reads some of these fits, such as a covariate multiplied by a large
# constant, so it is named as well.
abort_ipw_ps_imprecise_information <- function(call = rlang::caller_env()) {
  abort(
    c(
      "Can't compute standard errors for this fit in double precision.",
      x = "The information matrix for {.arg wt_mod} is singular in double \\
      precision at the fitted coefficients, and the units with fitted \\
      probabilities nearest 0 or 1 are not what make it singular: either \\
      centering and rescaling the columns of the model would resolve it, or \\
      giving those units as much information as any other unit would leave \\
      it singular or barely change it. The correction for estimating the \\
      propensity scores cannot be computed.",
      i = "A common cause is a covariate in large units, such as an income in \\
      dollars or a covariate multiplied by a large constant, or one with a \\
      large mean relative to its spread, such as a calendar year or a date \\
      counted in days. Other causes include fixing a smoothing parameter \\
      far above the value the data support and giving a smooth a basis \\
      dimension {.code k} far larger than the data support.",
      i = "Centering or rescaling such a covariate before fitting \\
      {.arg wt_mod} is a common remedy; for an unpenalized parametric term \\
      it leaves the fitted probabilities and the weights unchanged. For a \\
      fixed smoothing parameter, let the fit choose its smoothing \\
      parameters, and for an over-large basis, reduce {.code k}. \\
      {.code se_method = \"mestimation\"}, which solves on a balanced scale, \\
      reads some such fits as they are."
    ),
    error_class = "propensity_ipw_precision_error",
    call = call
  )
}

correct_for_ps <- function(
  exposure,
  exposure_actual = exposure,
  outcome,
  ps,
  mu,
  n_group,
  weight_matrix,
  weight_derivatives,
  correction_mat,
  score_factor_f,
  prior_weights = rep(1, length(ps)),
  n,
  penalty_shift = NULL
) {
  # first, compute partial-derivative sums over subjects (averaged by n)
  partial_derivative_sums <- colSums(
    weight_derivatives * exposure_actual * (outcome - mu)
  ) /
    n

  # then build the transformation matrix for correction. The score of a binomial
  # GLM with link g is x_i (Z_i - p_i) / (p_i (1 - p_i) g'(p_i)); the score factor
  # 1 / (p (1 - p) g'(p)) generalizes the correction to any link. It is exactly 1
  # for the canonical logit, leaving the logit influence values unchanged. A fit
  # with case weights solves the weighted score, so each unit's score carries
  # its weight.
  #
  # An additive fit's score subtracts its penalty from each observation's
  # column, a vector recycled down the columns of the transposed score. The
  # penalty belongs to the fit rather than to any unit, so it is spread evenly
  # and is not scaled by the case weights.
  score <- t(
    prior_weights * (exposure - ps) * score_factor_f(ps) * weight_matrix
  )
  if (!is.null(penalty_shift)) {
    score <- score - penalty_shift
  }
  transformation_mat <- correction_mat %*% score

  # and then apply the partial-derivative sums to that transformation
  correction_contrib <- rbind(partial_derivative_sums) %*% transformation_mat

  # rescale by (n / n_group)
  scaling_factor <- n / n_group
  correction_contrib <- correction_contrib * scaling_factor

  # and reduce to vector and unname
  correction_contrib |>
    drop() |>
    unname()
}

estimate_marginal_means <- function(
  outcome_mod,
  wts,
  exposure,
  exposure_name,
  .data = NULL,
  call = rlang::caller_env()
) {
  # todo: this could be generalized with split() and lapply()
  if (is.null(.data)) {
    .data <- model.frame(outcome_mod)
    check_exposure(.data, exposure_name, call = call)
  }
  # todo: make this more flexible for different values and model specs
  # maybe can optionally accept a function for g-comp
  exposure_values <- sort(unique(exposure))

  if (!isTRUE(length(exposure_values) == 2)) {
    abort(
      c(
        "{.code ipw()} currently only supports binary exposures.",
        x = "There are {length(exposure_values)} unique value{?s} of the \\
        exposure."
      ),
      error_class = "propensity_ipw_exposure_error",
      call = call
    )
  }

  .data_1 <- .data
  .data_0 <- .data
  .data_1[[exposure_name]] <- exposure_values[[2]]
  .data_0[[exposure_name]] <- exposure_values[[1]]

  # Group totals are sums of the underlying numbers, so work from the bare
  # doubles. Masking the weights themselves would build a shorter psw that only
  # ever feeds sum(), and any metadata that cannot follow that subset would be
  # reported against an internal temporary the caller never sees.
  wt_values <- as.double(wts)

  n1 <- sum(wt_values[exposure == exposure_values[[2]]])
  mu1 <- mean(predict(outcome_mod, newdata = .data_1, type = "response"))

  n0 <- sum(wt_values[exposure == exposure_values[[1]]])
  mu0 <- mean(predict(outcome_mod, newdata = .data_0, type = "response"))

  list(
    # exposure = 1
    n1 = n1,
    mu1 = mu1,
    # exposure = 0
    n0 = n0,
    mu0 = mu0,
    # The levels the means are keyed to: `mu0` is the mean at the first and
    # `mu1` the mean at the second. Reporting them beside the means is what
    # lets the estimates be keyed by the pair the means were computed at,
    # rather than by a second sort of the exposure taken on trust to agree.
    levels = exposure_values
  )
}

derive_weights <- function(
  exposure,
  ps,
  weight_matrix,
  ps_link = c("logit", "probit", "cloglog"),
  estimand = c("ate", "att", "ato", "atm")
) {
  estimand <- rlang::arg_match(estimand)
  deriv_link_f <- derive_link(ps_link)

  deriv_vec <- switch(
    estimand,
    "ate" = ate_derivative(exposure, ps, deriv_link_f),
    "att" = att_derivative(exposure, ps, deriv_link_f),
    "ato" = ato_derivative(exposure, ps, deriv_link_f),
    "atm" = atm_derivative(exposure, ps, deriv_link_f)
  )

  weight_matrix * deriv_vec
}

ate_derivative <- function(exposure, ps, deriv_link_f) {
  ifelse(
    exposure == 1,
    -1 / (ps^2 * deriv_link_f(ps)),
    1 / ((1 - ps)^2 * deriv_link_f(ps))
  )
}

att_derivative <- function(exposure, ps, deriv_link_f) {
  ifelse(
    exposure == 1,
    0,
    1 / ((1 - ps)^2 * deriv_link_f(ps))
  )
}

ato_derivative <- function(exposure, ps, deriv_link_f) {
  ifelse(
    exposure == 1,
    -1 / deriv_link_f(ps),
    1 / deriv_link_f(ps)
  )
}

atm_derivative <- function(exposure, ps, deriv_link_f) {
  wv <- ifelse(
    exposure == 1,
    -1 / (ps^2 * deriv_link_f(ps)),
    1 / ((1 - ps)^2 * deriv_link_f(ps))
  )
  # Then set parts to zero
  wv[exposure == 1 & ps < 0.5] <- 0
  wv[exposure == 0 & ps > 0.5] <- 0
  wv
}


derive_link <- function(ps_link = c("logit", "probit", "cloglog")) {
  ps_link <- rlang::arg_match(ps_link)
  switch(
    ps_link,
    logit = function(x) 1 / (x * (1 - x)),
    probit = function(x) 1 / (dnorm(qnorm(x))),
    cloglog = function(x) -1 / ((1 - x) * log(1 - x))
  )
}

# Score factor 1 / (p (1 - p) g'(p)) that scales the residual (Z - p) into the
# binomial GLM score on the linearization ps correction. Returned in closed form
# per link so the logit factor is exactly 1 (not the round-trip
# p (1 - p) / (p (1 - p)) of derive_link), keeping the logit influence values
# bit-for-bit unchanged. Probit and cloglog match 1 / (p (1 - p) g'(p)) with
# g'(p) from derive_link().
derive_score_factor <- function(ps_link = c("logit", "probit", "cloglog")) {
  ps_link <- rlang::arg_match(ps_link)
  switch(
    ps_link,
    logit = function(p) rep(1, length(p)),
    probit = function(p) dnorm(qnorm(p)) / (p * (1 - p)),
    cloglog = function(p) -log(1 - p) / p
  )
}

# The per-observation factor a stabilizer multiplies the weights by, recovered
# from the weights themselves. Two forms reach here. An explicit
# `stabilization_score` is recorded on the weights and used as recorded; a scalar
# recycles. The default stabilizer records no score and instead scales the
# treated weights by the sample exposure mean and the untreated weights by its
# complement, so it is reconstructed from the same recoded exposure through
# `ipw_default_stab_seed()`, the seed `ate_binary()` builds those weights with.
# Treating that sample mean as fixed is exact rather than an approximation: each
# group constant scales that group's weights and that group's weight total
# identically, so it cancels from the Hajek ratio and contributes no influence
# term of its own. Weights carrying neither form take the identity factor, which
# covers every unstabilized analysis.
effective_stabilizer <- function(wts, exposure, estimand) {
  score <- stabilization_score(wts)
  if (!is.null(score)) {
    return(score)
  }

  if (is_stabilized(wts) && identical(estimand, "ate")) {
    p1 <- ipw_default_stab_seed(exposure)
    return(ifelse(exposure == 1, p1, 1 - p1))
  }

  1
}

# Report an outcome model whose fitting data can no longer be reached, the
# counterpart of the guard `ipw_extract_ps_design()` applies to the propensity
# model. The remedy is different and the difference is the point: `.data` rebuilds
# a propensity design, but it cannot stand in for the outcome model's frame,
# because the weights are read from that frame and `.data` carries covariates
# rather than weights. Offering `.data` here would send the user somewhere that
# cannot work, so the message says to refit and says why.
abort_outcome_frame_gone <- function(cause, call = rlang::caller_env()) {
  abort(
    c(
      "Can't reconstruct the data behind {.arg outcome_mod}.",
      x = "{cause}",
      i = "Refit {.arg outcome_mod} where its data is available, or fit it \\
      with {.code model = TRUE} so the model frame is kept.",
      i = "{.arg .data} cannot stand in here: the weights are read from \\
      {.arg outcome_mod}'s own model frame."
    ),
    error_class = "propensity_ipw_data_error",
    call = call
  )
}

# How a refusal about a numerator model names that model and the treatment model
# it is read against. A single-treatment route reads one numerator, so the
# argument it arrived in identifies it on its own and the treatment model is
# `wt_mod`. The joint route reads a numerator per component, each arriving in
# the `stabilize` of that component's own weights, so a refusal naming only the
# argument leaves a caller with two stabilized components unable to tell which
# fit is being refused. There the component is named the way the route's other
# refusals name one, by the name its treatment model was given, `wt_mod` being
# the container the pair arrived in rather than a model a reader could refit.
#
# Both pieces are cli format strings spliced into the messages before those are
# formatted, so a route that names no component raises the message it always
# raised.
ipw_numerator_labels <- function(component = NULL) {
  if (is.null(component)) {
    return(list(numerator = "{.arg stabilize}", model = "{.arg wt_mod}"))
  }

  list(
    numerator = "{.arg stabilize} for {.arg {component}}",
    model = "{.arg {component}}"
  )
}

# The same split for the refusals a numerator model shares with the other models
# this route stacks, which name the model by the argument it arrived in rather
# than by a word of their own. A route reading one model per argument is named
# by the argument alone, and the joint route, which reads a numerator per
# component, names the component beside it, so one guard raised for two
# components says which of them it is about.
ipw_model_arg_label <- function(arg, component = NULL) {
  if (is.null(component)) {
    return("{.arg {arg}}")
  }

  "{.arg {arg}} for {.arg {component}}"
}

# Report a numerator model whose design cannot be recovered from the fit, the
# counterpart of the guard above for the model the weights were stabilized on.
# An `lm`, a `glm`, or an `nnet::multinom()` fit that keeps no model frame
# rebuilds one by re-evaluating its fitting call, which a fit made inside a
# function whose frame is gone cannot do. Every numerator route meets that
# failure and every one of them rebuilds the design from `.data` instead, so the
# report is written once and the remedy is the same one the propensity score
# model's recovery offers. `component` names the component the numerator was
# built for where a route reads one per component.
#
# `evaluates_to` names what the coefficients would give if the numerator were
# read off the fit rather than estimated: probabilities for a discrete exposure,
# and the numerator itself for a dose, whose density is a value rather than a
# probability.
abort_ipw_numerator_frame_gone <- function(
  cause,
  evaluates_to = "probabilities",
  component = NULL,
  call = rlang::caller_env()
) {
  labels <- ipw_numerator_labels(component)

  abort(
    c(
      paste0("Can't reconstruct the data behind ", labels$numerator, "."),
      x = "{cause}",
      i = "The numerator model is estimated alongside everything else, so \\
      {.fun ipw} needs the design its coefficients were fit over rather than \\
      the {evaluates_to} they evaluate to.",
      i = "Supply {.arg .data} with the exposure, outcome, and covariates."
    ),
    error_class = "propensity_ipw_data_error",
    call = call
  )
}

# Report a model whose own rows cannot be read back under an integrated
# numerator. That numerator is the conditional density averaged over the units
# the model was fit to and interpolated from a grid spanning their exposure, so
# rebuilding it needs the design those units enter through rather than the one
# `.data` describes.
#
# `.data` is the remedy every other design here offers and it is not one here,
# which is the reason this report is its own: it carries the rows about to be
# weighted, and averaging over those is the reading the weights are not.
abort_ipw_integrated_frame_gone <- function(
  cause,
  label,
  call = rlang::caller_env()
) {
  abort(
    c(
      "Can't reconstruct the data behind {.arg {label}}.",
      x = "{cause}",
      i = "{.arg numerator} = {.val integrated} averages the conditional \\
      density over the rows the model was fit to, so {.fun ipw} needs the \\
      design those rows enter through.",
      i = "{.arg .data} cannot stand in here: it describes the rows about to \\
      be weighted, which need not be the rows the numerator was read over.",
      i = "Refit {.arg {label}} where its data is available, or fit it with \\
      {.code model = TRUE} so the model frame is kept."
    ),
    error_class = "propensity_ipw_data_error",
    call = call
  )
}

# Every caller supplies the outcome model, so the guard above names it directly.
extract_weights <- function(.mod, call = rlang::caller_env()) {
  mf <- tryCatch(model.frame(.mod), error = function(e) e)

  if (inherits(mf, "error")) {
    abort_outcome_frame_gone(conditionMessage(mf), call = call)
  }

  model.weights(mf)
}

# Convert an outcome response to the 0/1 numeric coding a binomial glm uses. A
# factor maps every non-first level to success (glm treats the first level as
# failure), matching outcome_mod$y; a logical or numeric response doubles
# directly. Applied to the raw outcome vector at each extraction site (a model
# frame response or a .data column) so that a factor or logical response stacks
# and linearizes as its converted value rather than as level codes.
ipw_outcome_numeric <- function(outcome) {
  if (is.factor(outcome)) {
    as.double(outcome != levels(outcome)[[1L]])
  } else {
    as.double(outcome)
  }
}

# Recode a binary exposure to 0/1 for the influence-function computations, taking
# the second sorted value as the exposed group (coded 1): a factor's second
# level, TRUE for a logical, or the larger value for a numeric. Shared by the
# M-estimation spec and the linearization path so the two recode identically. A
# numeric 0/1 exposure is returned unchanged (sort(unique(c(0, 1)))[[2]] is 1).
# An exposure with more than two unique values is returned untouched so the
# downstream two-level check still fires on the original values.
ipw_recode_binary_exposure <- function(exposure) {
  exposure_values <- sort(unique(exposure))
  if (length(exposure_values) == 2) {
    as.double(exposure == exposure_values[[2]])
  } else {
    exposure
  }
}

check_estimand <- function(wts, estimand, call = rlang::caller_env()) {
  # Membership before the comparison below, and for both sources, so that the
  # value this returns is always one `ipw()` has a weight and a tilt for. A value
  # that names no estimand at all was reported by whatever noticed it first, and
  # no report said so: an argument checked against weights that record an
  # estimand came back as a disagreement between two estimands when only one of
  # them exists, and one checked against plain numeric weights was not compared
  # at all and reached the weighted means, where base R reported that `x` and `w`
  # had different lengths. An estimand read off the weights was checked against
  # nothing whatever, since `psw()` records the estimand it is given, so the same
  # base R report came back from a hand-built `psw()`.
  #
  # The value is returned bare, whichever source it came from. Every weight,
  # tilt, and refusal downstream selects on `identical()`, which reads a name or
  # any other attribute as well as the string, so a named `"dose_overlap"`
  # passed the membership here and then matched none of them, and the fit fell
  # through to the ate weights and reported an ate slope under the
  # dose-overlap label.
  check_estimand_known(estimand, from_weights = FALSE, call = call)
  estimand <- bare_estimand(estimand)

  if (is_causal_wt(wts)) {
    estimand_from_weights <- estimand(wts)
  } else {
    estimand_from_weights <- NULL
  }

  check_estimand_known(estimand_from_weights, from_weights = TRUE, call = call)
  estimand_from_weights <- bare_estimand(estimand_from_weights)

  if (!is.null(estimand_from_weights) && !is.null(estimand)) {
    same_estimand <- identical(estimand_from_weights, estimand)
    if (!same_estimand) {
      .estimand <- estimand
      .estimand_from_weights <- estimand_from_weights
      abort(
        "Estimand in weights different from {.arg estimand}: \\
        {.val { .estimand_from_weights}} vs. {.val { .estimand}}",
        error_class = "propensity_ipw_estimand_error",
        call = call
      )
    } else {
      return(estimand)
    }
  }

  if (is.null(estimand_from_weights) && is.null(estimand)) {
    abort(
      c(
        "Can't determine the estimand from weights.",
        i = "Please specify {.arg estimand}."
      ),
      error_class = "propensity_ipw_estimand_error",
      call = call
    )
  }

  if (!is.null(estimand_from_weights)) {
    return(estimand_from_weights)
  } else {
    return(estimand)
  }
}

# A single string without its attributes. Anything else is returned as it
# came, for the membership check to report.
bare_estimand <- function(estimand) {
  if (is.character(estimand) && length(estimand) == 1L) {
    attributes(estimand) <- NULL
  }
  estimand
}

# Membership in the set of estimands `ipw()` knows a weight for, reported
# against the source the value came from. The two sources are different
# mistakes: an `estimand` argument is a typo the caller can correct in place,
# while an estimand recorded in the weights is a property of an object built
# earlier and is corrected where that object is built. `NULL` is not a failure
# here; it means the source is silent and the other one is asked.
check_estimand_known <- function(
  estimand,
  from_weights,
  call = rlang::caller_env()
) {
  if (is.null(estimand)) {
    return(invisible(TRUE))
  }

  # The type before the membership. `%in%` reads its left side through
  # `as.character()`, so a value that is not a string matches the name it prints
  # as and travels on in its own type: `list("ate")` reached the marginal means
  # as a list, where base R reported that `x` and `w` had different lengths, and
  # `factor("att")` reached the tilt, which is a `switch()` and reads a factor as
  # its integer level code, selecting a branch by position and returning some
  # other estimand's weights with only base R's note about the coercion to say
  # so. A value of the wrong type is reported as one, since a list holding
  # "ate" spells an estimand that exists and being told it is not one of them
  # would be false.
  spelled <- is.character(estimand) && length(estimand) == 1L

  if (spelled && estimand %in% ipw_known_estimands) {
    return(invisible(TRUE))
  }

  problem <- if (from_weights) {
    found <- if (spelled) {
      "Their estimand is {.val {estimand}}."
    } else {
      "Their estimand has class {.cls {class(estimand)}} and length \\
      {length(estimand)}; an estimand is a single string."
    }

    c(
      "The weights supplied to {.arg outcome_mod} record an estimand \\
      {.fun ipw} does not know.",
      x = found,
      i = "Valid estimands: {.val {ipw_known_estimands}}.",
      i = "Rebuild the weights with a weight function such as {.fun wt_ate}, \\
      or record one of those estimands in {.fun psw}."
    )
  } else {
    found <- if (spelled) {
      "{.val {estimand}} is not one of them."
    } else {
      "{.arg estimand} has class {.cls {class(estimand)}} and length \\
      {length(estimand)}; an estimand is a single string."
    }

    c(
      "{.arg estimand} must name an estimand {.fun ipw} knows.",
      x = found,
      i = "Valid estimands: {.val {ipw_known_estimands}}."
    )
  }

  abort(
    problem,
    error_class = "propensity_ipw_estimand_error",
    call = call
  )
}

check_exposure <- function(.data, .exposure_name, call = rlang::caller_env()) {
  assert_class(.exposure_name, "character", .length = 1, call = call)

  if (.exposure_name %in% names(.data)) {
    return(invisible(TRUE))
  }

  # A model frame is keyed by the terms a model was fit with rather than by the
  # variables inside them, so a transformed or a basis exposure sits under the
  # term's own name and no column holds the exposure. Naming that column is what
  # separates a model that transforms the exposure, which `.data` fixes, from
  # one that never reads it, which nothing here can.
  #
  # The name is rebound without its dot, since cli reads a substitution opening
  # with one as inline markup rather than as a value.
  exposure <- .exposure_name
  holding <- columns_reading(names(.data), exposure)

  problem <- if (length(holding)) {
    "The frame holds {.code {holding}} instead, which {?is a term/are terms} \\
    built from it."
  } else {
    "No column of the frame is built from it either."
  }

  abort(
    c(
      "{.val {exposure}} not found in {.code model.frame(outcome_mod)}.",
      x = problem,
      i = "The outcome model may have transformations in the formula, and a \\
      model frame records the term rather than the variables inside it.",
      i = "Please specify {.arg .data}"
    ),
    call = call,
    error_class = "propensity_columns_exist_error"
  )
}

# The column names of a frame that are built from a variable. Names are parsed
# rather than matched as text, so a name mentioning the variable inside a longer
# one is not mistaken for a term reading it. A name that does not parse is not a
# term and reads nothing.
columns_reading <- function(column_names, variable) {
  reads <- vapply(
    column_names,
    function(name) {
      parsed <- tryCatch(str2lang(name), error = function(e) NULL)
      !is.null(parsed) && variable %in% all.vars(parsed)
    },
    logical(1)
  )

  column_names[reads]
}

is_linear_regression <- function(outcome_mod) {
  # Check if 'outcome_mod' inherits from 'glm' first
  if (inherits(outcome_mod, "glm")) {
    # 'outcome_mod' is a glm, check if family is 'gaussian'
    if (family(outcome_mod)$family == "gaussian") {
      # It's a glm with Gaussian family => linear regression
      return(TRUE)
    } else {
      # It's a glm but not Gaussian
      return(FALSE)
    }
  }

  # Otherwise, if it inherits from 'lm' (and NOT from 'glm'),
  # this should be a plain linear model
  # since we already confirmed the class of the model
  TRUE
}
