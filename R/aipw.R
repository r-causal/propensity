#' Augmented inverse probability weighted estimation
#'
#' @description
#' `aipw()` is a bring-your-own-model augmented inverse probability weighted
#' estimator. You supply a fitted propensity score model and a fitted outcome
#' model *without weights*; `aipw()` builds the inverse probability weights
#' from the propensity score model, averages the outcome model's residuals with
#' them, and reports the causal effect with standard errors that account for
#' both models having been estimated. It is doubly robust for the `"ate"`,
#' `"att"`, and `"atu"`; see **Double robustness** for what holds for the other
#' estimands.
#'
#' The method here takes a binomial [stats::glm()] propensity score model of a
#' binary exposure and supports the six estimands [ipw()] supports for one: the
#' average treatment effect (`"ate"`), the average treatment effect among the
#' treated (`"att"`) or the untreated (`"atu"`), and the effects in the overlap
#' (`"ato"`), matching (`"atm"`), and entropy (`"entropy"`) populations. For a
#' binary outcome it reports the risk difference, log risk ratio, and log odds
#' ratio, and for a continuous outcome the difference in means, in the same
#' table [ipw()] returns.
#'
#' @details
#' # The estimator
#'
#' The augmented inverse probability weighted estimator (Robins, Rotnitzky, and
#' Zhao, 1994) averages, for each exposure level `a`, the outcome model's
#' prediction under `a` over the estimand's target population, and adds the
#' weighted mean of its residuals among the units observed at `a`:
#'
#' \deqn{\hat\mu_a = \frac{\sum_i h_i \hat m_a(x_i)}{\sum_i h_i} +
#'   \frac{\sum_i w_{a,i} (y_i - \hat m_a(x_i))}{\sum_i w_{a,i}},}
#'
#' where \eqn{e_i} is the fitted propensity score, \eqn{z_i} the exposure,
#' \eqn{\hat m_a} the outcome model's prediction with the exposure set to `a`,
#' \eqn{h_i} the weight that defines the target population, and
#' \eqn{w_{a,i}} the weight of a unit's residual in arm `a`:
#'
#' - `"ate"`: \eqn{h_i = 1}, \eqn{w_{1,i} = z_i / e_i}, and
#'   \eqn{w_{0,i} = (1 - z_i) / (1 - e_i)}.
#' - `"att"`: \eqn{h_i = z_i}, \eqn{w_{1,i} = z_i}, and
#'   \eqn{w_{0,i} = (1 - z_i) e_i / (1 - e_i)}.
#' - `"atu"`: \eqn{h_i = 1 - z_i}, \eqn{w_{1,i} = z_i (1 - e_i) / e_i}, and
#'   \eqn{w_{0,i} = 1 - z_i}.
#' - `"ato"`, `"atm"`, and `"entropy"`: \eqn{h_i = h(e_i)}, with
#'   \eqn{h(e) = e(1 - e)}, \eqn{\min(e, 1 - e)}, and
#'   \eqn{-e \log e - (1 - e) \log(1 - e)} respectively,
#'   \eqn{w_{1,i} = z_i h(e_i) / e_i}, and
#'   \eqn{w_{0,i} = (1 - z_i) h(e_i) / (1 - e_i)}. These are the augmented
#'   balancing-weight estimators of Mao, Li, and Greene (2019).
#'
#' The arm weights are the weights [wt_ate()], [wt_att()], [wt_atu()],
#' [wt_ato()], [wt_atm()], and [wt_entropy()] build, split by exposure level.
#' Each of the two terms is divided by the sum of its own weights rather than by
#' the sample size, so each is a weighted mean (the Hajek form). For the
#' `"ate"`, the augmented estimator Lunceford and Davidian (2004) study divides
#' by the sample size instead; the two can differ in a given sample but agree
#' asymptotically when either model is correctly specified. The means are
#' reported with their contrasts: the risk difference and both log ratios for a
#' binary outcome, and the difference in means for a continuous one.
#' [`augment()`][augment.aipw()] reports \eqn{e_i}, \eqn{h_i}, the arm weight,
#' and both predictions for every unit, from which the means can be rebuilt.
#'
#' The `"att"` and `"atu"` take their sample form: the tilt is the focal arm's
#' indicator, so the predictions are averaged over the observed units of the
#' focal arm, and the focal arm's augmented mean reduces to its observed mean.
#' The focal group of the `"att"` is the second level of the exposure, as in
#' [ipw()], and that of the `"atu"` the first; relevel the exposure and refit
#' both models to target the other group. For the `"att"`, [ipw()] and some
#' other software use the tilt \eqn{h_i = e_i} instead. When the propensity
#' score model is correctly specified, that tilt standardizes to the same
#' population, but it can give a different estimate in a given sample, and it
#' depends on the propensity score model, which the indicator does not.
#'
#' # Double robustness
#'
#' For the `"ate"`, `"att"`, and `"atu"`, an augmented estimate is consistent
#' when either of its two models is correctly specified (Bang and Robins,
#' 2005). For the `"ato"`, `"atm"`, and `"entropy"`, what it is consistent for
#' when only the outcome model is right depends on the fitted propensity score
#' model:
#'
#' | Estimand | Consistent if the propensity score model is right | Consistent if the outcome model is right |
#' |---|---|---|
#' | `"ate"`, `"att"`, `"atu"` | Yes | Yes |
#' | `"ato"`, `"atm"`, `"entropy"` | Yes | Yes, for the population the fitted propensity score model defines |
#'
#' The target population of the `"ato"`, `"atm"`, and `"entropy"` is itself
#' defined by the propensity score, so their robustness is weaker. With a
#' correct propensity score model the estimate is consistent for the estimand.
#' With only the outcome model correct, the residual term converges to zero, and
#' the estimate converges to the effect averaged over the tilt of the fitted
#' propensity scores: a well-defined population, but the one the misspecified
#' model defines rather than the overlap, matching, or entropy population itself
#' (Mao, Li, and Greene, 2019). The `"att"` and `"atu"` escape this because
#' their sample form tilts by the observed exposure, which does not depend on
#' the propensity score model.
#'
#' Kang and Schafer (2007) show that double robustness offers no protection
#' when both models are misspecified, and that an augmented estimate with some
#' extreme weights can then have a larger bias and variance than the outcome
#' model's predictions used alone. Check the overlap of the propensity scores
#' before relying on the augmented estimate.
#'
#' # The outcome model
#'
#' The outcome model must contain the exposure, must be fit without weights,
#' and must be fit to the same rows as the propensity score model. Fit the
#' exposure interacted with every confounder, such as `y ~ z * (x1 + x2)`. That
#' model is equivalent to fitting the outcome separately within each exposure
#' group, the usual recommendation for augmented estimators. It lets the
#' effect, on the scale of the outcome model's linear predictor, vary with the
#' confounders; a model without the interactions can be correctly specified
#' only when the effect on that scale is the same at every value of them.
#'
#' # Comparison with ipw()
#'
#' Both functions take a fitted propensity score model and a fitted outcome
#' model and return the same table of estimates. They differ in how the
#' outcome model enters:
#'
#' | | [ipw()] | `aipw()` |
#' |---|---|---|
#' | Outcome model | Fit with the propensity score weights | Fit without weights |
#' | Weights | Built by the user with [wt_ate()] and its counterparts, and checked against the propensity score model | Built internally from the propensity score model |
#' | Estimate | The weighted outcome model's predictions, standardized over the estimand's target population | The unweighted outcome model's predictions, standardized the same way, plus the weighted mean of its residuals |
#' | Doubly robust for the `"ate"`, `"att"`, and `"atu"` | The `"ate"` only, with an intercept, the exposure, and a canonical link in the outcome model (see **Double robustness** in [ipw()]) | All three, under any supported link |
#' | Robustness for the `"ato"`, `"atm"`, and `"entropy"` | The weaker property in the table above, with a canonical link | The weaker property in the table above |
#' | Exposures | Binary, categorical, and continuous | Binary |
#' | Standard errors | M-estimation, linearization, or the robust diagnostic | M-estimation |
#'
#' # Standard errors
#'
#' The standard errors come from the empirical sandwich variance of the stacked
#' estimating equations, which deli solves together: the score equations of both
#' models and the estimating equations of the augmented means and the contrasts.
#' There is no `se_method` argument; M-estimation is the only method. The
#' propensity score model's score equation uses the link the model was fit with:
#' logit, probit, or cloglog. The tilt and the arm weights are recomputed from
#' the propensity score model's coefficients in every evaluation, so the
#' variance accounts for the estimated target population as well as the
#' estimated weights. The `"atm"` tilt \eqn{\min(e, 1 - e)} is not
#' differentiable at a propensity score of 0.5; as in [ipw()], deli's central
#' finite difference straddles the kink there and averages the one-sided slopes,
#' which matters only when many observations sit at exactly 0.5.
#'
#' The conditional reading reports the outcome model's coefficients with the
#' block of the same variance that belongs to them. The outcome model is fit
#' without weights, so its score equations do not involve the propensity score
#' model's coefficients, and that block is the outcome model's own robust
#' sandwich variance. With a canonical link (the identity link for a gaussian
#' model, the logit link for a binomial or quasibinomial one), it equals the HC0
#' estimator that `sandwich::vcovHC(outcome_mod, type = "HC0")` computes, for
#' every coefficient whose standard error is reported (see below). With
#' another link the two differ: the block's bread is the derivative of the score
#' equations, the observed information, where HC0 uses the expected information.
#' Under every link, the block carries no uncertainty from the propensity score
#' model; the augmented effects of the marginal reading do.
#'
#' A coefficient of either model whose variance cannot be computed reliably is
#' reported with a missing standard error: its row and column of `vcov()` on
#' that model are `NA`, and so are its standard error, test statistic, and
#' interval in the conditional reading. This happens when a covariate is far
#' from zero compared with its spread, such as one near 1e5 that varies by 1,
#' and when the outcome never varies within an exposure group, which drives the
#' outcome model's coefficients for that group toward infinity. A coefficient
#' whose standard error collapses to zero is reported as computed. In both
#' cases `aipw()` warns with class `propensity_aipw_component_se_warning` and
#' names the coefficients. For a fit solved at several step sizes, the standard
#' errors of the augmented effects are checked separately, as in [ipw()]: they
#' are reported when two neighboring step sizes agree on them to within about
#' half a percent, which is a check that the steps agree rather than a bound on
#' the error.
#'
#' # Trimming
#'
#' `aipw()` needs the fitted propensity score model, whose score equation it
#' stacks, and [ps_refit()] returns refitted propensity scores, not a model. To
#' estimate on a trimmed sample, trim the propensity scores with [ps_trim()],
#' keep the rows it retains, and fit both models to those rows, as the examples
#' show. The propensity score model fit to the retained rows gives the scores
#' [ps_refit()] returns. The variance then treats the retained sample as
#' given and does not account for the trimming rule itself.
#'
#' Truncated scores from [ps_trunc()] are refused too, with class
#' `propensity_method_error`, for the same reason: they are scores rather than
#' a model. Truncation also changes the scores without changing the model, so
#' the propensity score equations `aipw()` stacks would no longer describe the
#' weights.
#'
#' # Multiple imputation
#'
#' With missing data, fit both models once per imputed dataset and pool the
#' results with [pool_ipw()], which applies Rubin's rules and returns an
#' `aipw_pooled` result that [`tidy()`][tidy.ipw_pooled()] and
#' [`glance()`][glance.ipw_pooled()] read:
#'
#' ```r
#' imp <- mice::mice(dat, m = 20, print = FALSE)
#' fits <- with(imp, {
#'   ps <- glm(z ~ x1 + x2, family = binomial())
#'   om <- lm(y ~ z * (x1 + x2))
#'   aipw(ps, om)
#' })
#' pool_ipw(fits)
#' ```
#'
#' @param wt_mod A fitted propensity score model of class [stats::glm()] with a
#'   binomial or quasibinomial family and a logit, probit, or cloglog link, with
#'   the exposure as the left-hand side of its formula. `aipw()` dispatches on
#'   this argument.
#' @param outcome_mod A fitted outcome model of class [stats::glm()] or
#'   [stats::lm()], fit without weights, whose formula contains the exposure.
#'   Supported outcome models are an [stats::lm()], a gaussian [stats::glm()]
#'   with an identity link, and a binomial or quasibinomial [stats::glm()] with
#'   a logit, probit, cloglog, log, or identity link.
#' @param ... These dots are for future extensions and must be empty.
#' @param .data A data frame containing the exposure, outcome, and covariates,
#'   as in [ipw()]. If `NULL` (the default), the data are read from the model
#'   objects. Supply `.data` when the outcome model transforms the exposure, or
#'   when the propensity score model can no longer reconstruct its design.
#'   `.data` cannot replace the outcome model's own model frame, which `aipw()`
#'   reads to check that model's response and offset, so an outcome model fit
#'   with `model = FALSE` needs its original data to remain available.
#' @param estimand The causal estimand: `"ate"` (the default), `"att"`,
#'   `"atu"`, `"atm"`, `"ato"`, or `"entropy"`. See Details.
#' @param conf_level Confidence level for intervals. Default is `0.95`.
#' @param effects The presentation mode of the result, as in [ipw()]:
#'   `"marginal"` (the default) reports the augmented effect estimates, and
#'   `"conditional"` the outcome model's coefficients with their covariance from
#'   the stacked equations, which is the outcome model's own robust sandwich
#'   covariance and carries no propensity score uncertainty (see **Standard
#'   errors**).
#'
#' @return An object of class `c("aipw", "ipw")` built by
#'   [causalgenerics::new_aipw()]. It carries the fields of an [ipw()] result,
#'   with `estimates` holding the counterfactual mean at each exposure level
#'   followed by the contrasts. The accessors that work on an [ipw()] result,
#'   such as `coef()`, `vcov()`, `confint()`, `tidy()`, and `glance()`, work on
#'   it too, and [pool_ipw()] pools a list of `aipw()` results into an
#'   `aipw_pooled` result. [`augment()`][augment.aipw()] reports the propensity
#'   score, the tilt, the arm weight, and the outcome model's predictions under
#'   each exposure level for every unit.
#'
#' @section Errors:
#' An outcome model fit with weights other than 1 errors with class
#' `propensity_aipw_weighted_outcome_error`; use [ipw()] for an outcome model
#' weighted by the propensity score weights. Models fit to different rows, such
#' as different samples or the same rows in a different order, error with class
#' `propensity_aipw_rows_mismatch_error`. The usual cause is a missing outcome:
#' the outcome model drops that row, and the propensity score model keeps it.
#' Models that read a variable they share as two types, such as a number in one
#' and a factor in the other, error with the same class. A covariate that one
#' fit recodes one to one, for example by centering or relabeling it, is read
#' as the same covariate, as in [ipw()]. A propensity score
#' model fit with an offset errors with class `propensity_ipw_offset_error`. An
#' outcome model whose data can no longer be reached errors with class
#' `propensity_ipw_data_error`. A `.data` whose rows are not the ones the models
#' were fit to errors with class `propensity_aipw_data_mismatch_error`. An
#' `estimand` that names none of the supported estimands errors with class
#' `propensity_aipw_estimand_error`, and a `conf_level` that is not a single
#' number strictly between 0 and 1 with class
#' `propensity_aipw_conf_level_error`.
#'
#' @section Undefined ratios:
#' An augmented risk adds a weighted mean of the outcome model's residuals to
#' its mean prediction, and the sum is not bounded to (0, 1). A risk at or below
#' 0 leaves both the log risk ratio and the log odds ratio built from it
#' undefined, and a risk at or above 1 leaves the log odds ratio undefined. A
#' risk within `4 * n * .Machine$double.eps` of 0 or 1, for `n` observations,
#' counts as on that bound, since rounding error alone can account for a
#' distance that small. The undefined rows are then reported with a missing
#' estimate and standard error, the means and the risk difference are reported
#' as usual, and a warning of class `propensity_aipw_contrast_warning` says
#' which ratios are missing and why.
#'
#' @examples
#' set.seed(1)
#' n <- 200
#' x1 <- rnorm(n)
#' x2 <- rbinom(n, 1, 0.4)
#' z <- rbinom(n, 1, plogis(0.5 * x1 - 0.3 * x2))
#' y <- 1 + 2 * z + x1 + 0.5 * x2 + 0.5 * z * x1 + rnorm(n)
#' dat <- data.frame(x1, x2, z, y)
#'
#' ps_mod <- glm(z ~ x1 + x2, family = binomial(), data = dat)
#'
#' # The outcome model is fit without weights, with the exposure interacted
#' # with every confounder.
#' outcome_mod <- lm(y ~ z * (x1 + x2), data = dat)
#'
#' aipw(ps_mod, outcome_mod)
#'
#' # The average treatment effect among the treated, and in the overlap
#' # population.
#' aipw(ps_mod, outcome_mod, estimand = "att")
#' aipw(ps_mod, outcome_mod, estimand = "ato")
#'
#' # A binary outcome reports the risk difference and both log ratios.
#' dat$yb <- rbinom(n, 1, plogis(-0.5 + 0.8 * z + 0.4 * x1))
#' aipw(ps_mod, glm(yb ~ z * (x1 + x2), family = binomial(), data = dat))
#'
#' # Trimming: refit both models to the rows the trimmed scores keep.
#' trimmed <- ps_trim(fitted(ps_mod), lower = 0.2, upper = 0.8)
#' kept <- dat[!is_unit_trimmed(trimmed), ]
#' aipw(
#'   glm(z ~ x1 + x2, family = binomial(), data = kept),
#'   lm(y ~ z * (x1 + x2), data = kept)
#' )
#'
#' @references
#' Robins JM, Rotnitzky A, Zhao LP. Estimation of regression coefficients when
#' some regressors are not always observed. *Journal of the American
#' Statistical Association*. 1994;89(427):846--866.
#' \doi{10.1080/01621459.1994.10476818}
#'
#' Lunceford JK, Davidian M. Stratification and weighting via the propensity
#' score in estimation of causal treatment effects: a comparative study.
#' *Statistics in Medicine*. 2004;23(19):2937--2960. \doi{10.1002/sim.1903}
#'
#' Bang H, Robins JM. Doubly robust estimation in missing data and causal
#' inference models. *Biometrics*. 2005;61(4):962--973.
#' \doi{10.1111/j.1541-0420.2005.00377.x}
#'
#' Kang JDY, Schafer JL. Demystifying double robustness: a comparison of
#' alternative strategies for estimating a population mean from incomplete
#' data. *Statistical Science*. 2007;22(4):523--539. \doi{10.1214/07-STS227}
#'
#' Mao H, Li L, Greene T. Propensity score weighting analysis and treatment
#' effect discovery. *Statistical Methods in Medical Research*.
#' 2019;28(8):2439--2454. \doi{10.1177/0962280218781171}
#'
#' @seealso [ipw()] for the weighted-regression estimator,
#'   [`augment()`][augment.aipw()] for the per-unit terms of the estimate,
#'   [pool_ipw()] for pooling across imputations, and [ps_trim()] and
#'   [ps_refit()] for trimming the sample first.
#'
#' @name aipw-methods
#' @exportS3Method causalgenerics::aipw glm
#' @importFrom causalgenerics new_aipw
aipw.glm <- function(
  wt_mod,
  outcome_mod,
  ...,
  .data = NULL,
  estimand = "ate",
  conf_level = 0.95,
  effects = c("marginal", "conditional")
) {
  rlang::check_dots_empty()
  effects <- rlang::arg_match(effects)
  check_aipw_conf_level(conf_level)
  assert_class(outcome_mod, c("glm", "lm"))

  # The models are refused for what they are before the estimand is read, so a
  # model no estimand could be estimated from is reported as that.
  check_aipw_ps_family(wt_mod)
  check_aipw_additive(wt_mod, "wt_mod")
  check_aipw_additive(outcome_mod, "outcome_mod")
  estimand <- check_aipw_estimand(estimand)

  # The two refusals that set this estimator apart from `ipw()`, ahead of any
  # reading of the data: both concern how the models were fit, and the design
  # extraction below would otherwise meet a row mismatch as some other failure.
  # A matrix response is refused first, since the rows of such a fit are not
  # the units the row check counts.
  check_aipw_ps_offset(wt_mod)
  check_aipw_outcome_frame(outcome_mod)
  check_ipw_outcome_response(outcome_mod, fn = "aipw")
  check_aipw_unweighted_outcome(outcome_mod)
  check_aipw_rows(wt_mod, outcome_mod)

  spec <- aipw_spec_binary(
    wt_mod,
    outcome_mod,
    .data = .data,
    estimand = estimand
  )
  fit <- aipw_mestimation(spec, conf_level = conf_level)
  components <- ipw_component_models(wt_mod, outcome_mod, fit)

  new_aipw(
    estimand = spec$estimand,
    wt_mod = components$wt_mod,
    outcome_mod = components$outcome_mod,
    estimates = fit$estimates,
    se_method = "mestimation",
    fit = fit$fit,
    effects = effects
  )
}

#' @description
#' The `default` method refuses a `wt_mod` of any other class with an error of
#' class `propensity_method_error`.
#'
#' @name aipw-methods
#' @exportS3Method causalgenerics::aipw default
aipw.default <- function(
  wt_mod,
  outcome_mod,
  ...,
  .data = NULL,
  estimand = "ate",
  conf_level = 0.95,
  effects = c("marginal", "conditional")
) {
  rlang::check_dots_empty()

  # Propensity scores, trimmed or refit or not, are the likeliest thing to be
  # handed over in place of the model, since `ipw()` users build weights from
  # them. They carry no score equations to stack, so the remedy names the model
  # they came from.
  abort(
    c(
      "{.fun aipw} does not know how to handle {.arg wt_mod} of class \\
      {.cls {class(wt_mod)}}.",
      i = "{.arg wt_mod} must be a fitted propensity score model: a binomial \\
      {.cls glm} of a binary exposure.",
      i = "Propensity scores, including those from {.fun ps_trim}, \\
      {.fun ps_refit}, and {.fun ps_trunc}, are not a model. To estimate on a \\
      trimmed sample, fit both models to the rows the trimming keeps."
    ),
    error_class = "propensity_method_error"
  )
}

# ---- checks -------------------------------------------------------------------

# The estimands the augmented estimator is written for, the ones `ipw()`
# estimates for a binary exposure. The arm weights and the tilt each one needs
# are in `aipw_binary_arms()`.
aipw_estimands <- c("ate", "att", "atu", "atm", "ato", "entropy")

# Read `estimand` as one of the supported estimands.
check_aipw_estimand <- function(estimand, call = rlang::caller_env()) {
  spelled <- rlang::is_string(estimand)

  if (spelled && estimand %in% aipw_estimands) {
    return(estimand)
  }

  found <- if (spelled) {
    "{.val {estimand}} is not one of them."
  } else {
    "{.arg estimand} has class {.cls {class(estimand)}} and length \\
    {length(estimand)}; an estimand is a single string."
  }

  abort(
    c(
      "{.arg estimand} must name an estimand {.fun aipw} supports.",
      x = found,
      i = "Supported estimands: {.val {aipw_estimands}}."
    ),
    error_class = "propensity_aipw_estimand_error",
    call = call
  )
}

# The confidence level the intervals are built at: a single number strictly
# between 0 and 1. Either endpoint gives an interval of no width or of infinite
# width, and anything else gives none at all.
check_aipw_conf_level <- function(conf_level, call = rlang::caller_env()) {
  if (
    rlang::is_scalar_double(conf_level) &&
      !is.na(conf_level) &&
      conf_level > 0 &&
      conf_level < 1
  ) {
    return(invisible(TRUE))
  }

  found <- if (is.numeric(conf_level) && length(conf_level) == 1L) {
    "{.arg conf_level} is {conf_level}."
  } else {
    "{.arg conf_level} has class {.cls {class(conf_level)}} and length \\
    {length(conf_level)}."
  }

  abort(
    c(
      "{.arg conf_level} must be a single number strictly between 0 and 1.",
      x = found
    ),
    error_class = "propensity_aipw_conf_level_error",
    call = call
  )
}

# The propensity score model of a binary exposure has a binomial family. A
# gaussian fit is the model `ipw()` reads a continuous exposure off, which the
# augmented estimator does not cover, so the refusal names where that exposure
# is estimated.
check_aipw_ps_family <- function(wt_mod, call = rlang::caller_env()) {
  family <- wt_mod[["family"]]
  if (is_binomial_family(family)) {
    return(invisible(TRUE))
  }

  described <- if (is.list(family) && family_is_named(family)) {
    "{.arg wt_mod} was fit with {.code {model_family_label(family)}}."
  } else {
    "{.arg wt_mod} names no family {.fun aipw} can read an exposure from."
  }

  abort(
    c(
      "{.fun aipw} supports a binary exposure, modeled by a propensity score \\
      model with a binomial family.",
      x = described,
      i = "Refit {.arg wt_mod} with {.fun stats::binomial}. For a continuous \\
      exposure, use {.fun ipw} with a weighted outcome model."
    ),
    error_class = "propensity_model_family_error",
    call = call
  )
}

# Reject a propensity score model fit with an offset. The stacked score and the
# rebuilt propensity scores are both written as the design times the
# coefficients, so an offset would be dropped from each and the fit estimated
# as one made without it. Both spellings are read off the fit itself rather
# than its model frame, which a fit refit from `.data` may no longer reach: an
# `offset()` term is recorded in the terms, and an `offset` argument in the
# offset the fit keeps.
check_aipw_ps_offset <- function(wt_mod, call = rlang::caller_env()) {
  has_offset <- !is.null(attr(stats::terms(wt_mod), "offset")) ||
    !is.null(wt_mod[["offset"]])

  if (!has_offset) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.arg wt_mod} was fit with an offset term.",
      x = "{.fun aipw} does not support offset terms in the propensity score \\
      model, because the stacked estimating equations do not include an \\
      offset.",
      i = "Refit {.arg wt_mod} without the offset."
    ),
    error_class = "propensity_ipw_offset_error",
    call = call
  )
}

# Both models are stacked at the unpenalized score of a glm or lm. An additive
# fit's coefficients are the root of a penalized score instead, so the solver
# would move them to a fit the caller never made and report on that one.
check_aipw_additive <- function(mod, arg, call = rlang::caller_env()) {
  if (!inherits(mod, "gam")) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun aipw} stacks {.arg {arg}} at the unpenalized score of a \\
      {.fun stats::glm}.",
      x = "{.arg {arg}} has class {.cls {class(mod)}}, whose coefficients are \\
      the root of a penalized score instead.",
      i = "Refit {.arg {arg}} with {.fun stats::glm}, writing each smooth \\
      term as explicit basis functions in the formula."
    ),
    error_class = "propensity_method_error",
    call = call
  )
}

# The outcome model of an augmented estimator is fit without weights: the
# weights are built from the propensity score model and applied to its
# residuals. A weighted outcome model is the one `ipw()` takes, and passing it
# here would apply the weights twice, so it is refused with a pointer there.
# Unit weights change nothing about the fit and pass.
check_aipw_unweighted_outcome <- function(
  outcome_mod,
  call = rlang::caller_env()
) {
  weights <- ipw_model_prior_weights(outcome_mod)
  if (is.null(weights) || all(weights == 1)) {
    return(invisible(TRUE))
  }

  abort(
    c(
      "{.fun aipw} takes an outcome model fit without weights.",
      x = "{.arg outcome_mod} was fit with {.arg weights} other than 1.",
      i = "{.fun aipw} builds the weights from {.arg wt_mod} and averages the \\
      outcome model's residuals with them. Refit {.arg outcome_mod} without \\
      {.arg weights}.",
      i = "To estimate the effect from an outcome model weighted with the \\
      propensity score weights, use {.fun ipw}."
    ),
    error_class = "propensity_aipw_weighted_outcome_error",
    call = call
  )
}

# Require the outcome model's own frame to be reachable. Unlike the propensity
# score model's, it cannot be stood in for by `.data`: it is where the offset
# and the response the model was fit to are read, and the response is what a
# supplied `.data` is checked against.
check_aipw_outcome_frame <- function(outcome_mod, call = rlang::caller_env()) {
  frame <- tryCatch(stats::model.frame(outcome_mod), error = function(e) e)
  if (!inherits(frame, "error")) {
    return(invisible(TRUE))
  }

  cause <- conditionMessage(frame)
  abort(
    c(
      "Can't reconstruct the data behind {.arg outcome_mod}.",
      x = "{cause}",
      i = "Refit {.arg outcome_mod} where its data is available, or fit it \\
      with {.code model = TRUE} so the model frame is kept.",
      i = "{.arg .data} cannot stand in here: {.fun aipw} reads the offset \\
      and the response {.arg outcome_mod} was fit to from its own model \\
      frame."
    ),
    error_class = "propensity_ipw_data_error",
    call = call
  )
}

# Both models enter the stack over one set of units, so they have to have been
# fit to the same rows, in the same order. The usual cause of a mismatch is a
# missing outcome: the outcome model drops the row and the propensity score
# model, which never reads the outcome, keeps it, and solving the two over either
# set of rows would describe a model that was not fit.
#
# The counts come from the fitted values each fit keeps, which exclude the rows
# a fit dropped whatever its `na.action` and are there without reevaluating the
# fitting call. `NROW()` rather than `length()`, since a multivariate fit keeps a
# matrix of them; such a model is refused before this as a matrix response, and
# counting its cells would report a mismatch that is not there.
#
# Equal counts settle nothing about which rows, so the values the two fits share
# are compared next, by `check_model_rows()` on the terms `ipw()` reads its fits
# on. The fits are compared whether or not `.data` is supplied, since the
# designs rebuilt from it are multiplied against the coefficients of both, so
# `.data` is no remedy the refusal can offer. A variable one fit reads as
# numbers and the other as labels, or as columns of another number, is refused
# first, as that: every row then differs, and the count would not say why.
check_aipw_rows <- function(wt_mod, outcome_mod, call = rlang::caller_env()) {
  n_ps <- NROW(wt_mod$fitted.values)
  n_out <- NROW(outcome_mod$fitted.values)

  if (!identical(n_ps, n_out)) {
    abort(
      c(
        "{.arg wt_mod} and {.arg outcome_mod} must be fit to the same rows.",
        x = "{.arg wt_mod} was fit to {n_ps} observation{?s}.",
        x = "{.arg outcome_mod} was fit to {n_out} observation{?s}.",
        i = "A missing outcome is the usual cause: the outcome model drops that \\
        row, and the propensity score model, which does not read the outcome, \\
        keeps it.",
        i = "Remove the rows with a missing value in any variable either \\
        model reads, and fit both models to what remains."
      ),
      error_class = "propensity_aipw_rows_mismatch_error",
      call = call
    )
  }

  # The outcome model's frame has been required already. A propensity score
  # model whose frame cannot be rebuilt is reported by the design extraction,
  # which names `.data` as the remedy and compares `.data` with both fits.
  ps_frame <- tryCatch(stats::model.frame(wt_mod), error = function(e) NULL)
  if (is.null(ps_frame)) {
    return(invisible(TRUE))
  }

  check_aipw_shared_types(ps_frame, stats::model.frame(outcome_mod), call)
  check_model_rows(
    wt_mod,
    outcome_mod,
    error_class = "propensity_aipw_rows_mismatch_error",
    exposure_type = "binary",
    wt_frame = ps_frame,
    offer_data = FALSE,
    call = call
  )
}

# Refuse two model frames that read a variable they share as two types: numbers
# in one and labels in the other, or a different number of columns in each. A
# name in parentheses is a column the frame adds itself, such as `(weights)`,
# rather than a variable either model reads. Numbers include logicals, dates,
# and the other values `rows_as_number()` reads as numbers, so a logical
# exposure in one frame and its 0/1 coding in the other are one type.
check_aipw_shared_types <- function(ps_frame, outcome_frame, call) {
  shared <- intersect(names(ps_frame), names(outcome_frame))
  shared <- shared[!startsWith(shared, "(")]

  for (column in shared) {
    ps_column <- ps_frame[[column]]
    out_column <- outcome_frame[[column]]
    if (
      identical(NCOL(ps_column), NCOL(out_column)) &&
        identical(aipw_reads_numbers(ps_column), aipw_reads_numbers(out_column))
    ) {
      next
    }

    kind_ps <- aipw_column_kind(ps_column)
    kind_out <- aipw_column_kind(out_column)
    abort(
      c(
        "{.arg wt_mod} and {.arg outcome_mod} must read the variables they \\
        share as the same type.",
        x = "{.val {column}} is {kind_ps} in the model frame of \\
        {.arg wt_mod} and {kind_out} in the model frame of \\
        {.arg outcome_mod}.",
        i = "A variable recoded between the two fits, such as a number \\
        turned into a factor, is the usual cause.",
        i = "Fit both models to the same data frame."
      ),
      error_class = "propensity_aipw_rows_mismatch_error",
      call = call
    )
  }

  invisible(TRUE)
}

# Whether a model frame column holds numbers, as the row comparison reads them.
aipw_reads_numbers <- function(x) {
  is.atomic(x) && is.double(rows_as_number(x))
}

# How a refusal names the type of a model frame column.
aipw_column_kind <- function(x) {
  kind <- if (is.factor(x)) {
    "factor"
  } else if (is.character(x)) {
    "character"
  } else if (is.logical(x)) {
    "logical"
  } else if (is.numeric(x)) {
    "numeric"
  } else {
    class(x)[[1]]
  }

  if (is.matrix(x)) {
    return(paste0("a ", kind, " matrix with ", ncol(x), " columns"))
  }
  if (kind %in% c("character", "logical", "numeric")) {
    return(kind)
  }
  paste0("a ", kind)
}

# Require the rows `.data` rebuilds to be the rows both models were fit to. The
# designs, the exposure, and the outcome are all read from `.data` once it is
# supplied, while the coefficients they are multiplied against were fit
# elsewhere, so a `.data` holding other rows, or the same rows in another order,
# would be solved without complaint into an estimate of neither.
#
# The propensity score model is checked here: the scores rebuilt from `.data`
# must match the fit's own, compared on the scale of the linear predictor as
# `check_outcome_data_rows()` compares the outcome model's predictions, against
# the sum of the sizes of the terms each one adds up. `ipw()` makes the same
# comparison through the weights the outcome model was fit with, which this
# estimator does not have. The outcome model, and the exposure `.data` holds,
# are then checked by the row checks `ipw()` makes on `.data`, which refuse a
# `.data` whose outcome or predictions are not the outcome model's and an
# exposure in a coding the outcome model was not fit to, on which the
# counterfactual designs would otherwise be written.
check_aipw_data_rows <- function(
  ps_mod,
  ps_X,
  rows_check,
  call = rlang::caller_env()
) {
  coefs <- stats::coef(ps_mod)
  coefs[is.na(coefs)] <- 0
  terms <- sweep(ps_X, 2L, coefs, `*`)
  differs <- rows_values_differ(
    rowSums(terms),
    as.vector(ps_mod$linear.predictors),
    scale = rowSums(abs(terms))
  )

  if (any(differs)) {
    n_differ <- sum(differs)
    n <- length(differs)
    abort(
      c(
        "{.arg .data} must hold the rows {.arg wt_mod} was fit to, in the \\
        order it was fit to them.",
        x = "In {n_differ} of its {n} rows, the propensity scores rebuilt \\
        from it differ from the fitted values of {.arg wt_mod}.",
        i = "{.arg .data} rebuilds the designs, the exposure, and the outcome, \\
        so rows sorted differently, a different sample of the same size, or a \\
        variable recoded since the fit are estimated as though the fits had \\
        been made to them.",
        i = "Supply the data frame the propensity score model was fit to, or \\
        omit {.arg .data}."
      ),
      error_class = "propensity_aipw_data_mismatch_error",
      call = call
    )
  }

  ipw_run_rows_check(
    rows_check,
    rows_error_class = "propensity_aipw_rows_mismatch_error",
    data_error_class = "propensity_aipw_data_mismatch_error",
    call = call
  )
}

# ---- spec ---------------------------------------------------------------------

# The spec the augmented stack is solved from. It has the shape of the binary
# `ipw()` spec, so the estimates table, the variance diagnostics, and the
# component models are read off it by the same code, and it differs where the
# estimator does: the outcome model carries no weights, and the estimand comes
# from the argument rather than from weights that record one.
aipw_spec_binary <- function(
  ps_mod,
  outcome_mod,
  .data = NULL,
  estimand = "ate",
  call = rlang::caller_env()
) {
  check_ipw_ps_response(ps_mod, fn = "aipw", call = call)
  check_ipw_offset(outcome_mod, fn = "aipw", call = call)
  check_ipw_outcome_family(outcome_mod, fn = "aipw", call = call)
  check_ipw_ps_case_weights(ps_mod, fn = "aipw", call = call)

  # The link is read from the fit and stacked as fit. The three supported are
  # the ones the propensity score block is written for; `ipw_inv_link()` serves
  # the outcome links too and would accept a log link here without complaint.
  ps_link <- ps_mod$family$link
  ps_link_supported <- c("logit", "probit", "cloglog")
  if (!isTRUE(ps_link %in% ps_link_supported)) {
    abort(
      c(
        "{.fun aipw} does not support the {.val {ps_link}} link for a binary \\
        propensity score model.",
        i = "Supported links: {.val {ps_link_supported}}.",
        i = "Refit {.arg wt_mod} with a supported link."
      ),
      error_class = "propensity_ipw_link_error",
      call = call
    )
  }

  exposure_name <- fmla_extract_left_chr(ps_mod)
  check_ipw_outcome_exposure(outcome_mod, exposure_name, call = call)

  extracted <- ipw_extract_ps_design(
    ps_mod,
    outcome_mod,
    .data = .data,
    exposure_name = exposure_name,
    exposure_type = "binary",
    check_exposure_levels = TRUE,
    fn = "aipw",
    fit_rows_checked = TRUE,
    call = call
  )

  designs <- ipw_binary_designs(
    outcome_mod,
    extracted$exposure,
    exposure_name,
    extracted$mm_data,
    rebuilt = !is.null(.data),
    fn = "aipw",
    call = call
  )

  # Without `.data` every value is read off the fits themselves, which the row
  # check has already compared with each other. With it, the design the outcome
  # scores are written over is rebuilt from `.data` too, so that it lines up
  # with the outcome values read from there, and `.data` is compared with both
  # fits.
  outcome_y <- ipw_outcome_numeric(extracted$outcome)
  if (is.null(.data)) {
    outcome_X <- model.matrix(outcome_mod)
  } else {
    outcome_X <- ipw_rebuild_design(
      outcome_mod,
      stats::delete.response(stats::terms(outcome_mod)),
      extracted$mm_data,
      call = call
    )
    check_aipw_data_rows(
      ps_mod,
      ps_X = extracted$ps_X,
      rows_check = extracted$rows_check,
      call = call
    )
  }

  list(
    exposure_type = "binary",
    estimand = estimand,
    n = length(designs$z),
    exposure = designs$z,
    exposure_levels = as.character(designs$exposure_values),
    ps = list(
      X = extracted$ps_X,
      link = ps_link,
      coefs = stats::coef(ps_mod),
      k = 2L
    ),
    stab = list(stabilized = FALSE, score = NULL, model = NULL),
    outcome = list(
      X = outcome_X,
      y = outcome_y,
      family = designs$family,
      link = designs$link,
      coefs = stats::coef(outcome_mod),
      X_counterfactual = designs$X_counterfactual,
      weights = NULL
    ),
    contrasts = designs$contrasts,
    by = NULL,
    focal_level = NULL,
    reference_level = NULL
  )
}

# ---- estimating equations -----------------------------------------------------

# The quantities an estimand standardizes and augments with, as functions of
# the propensity scores `e` and the 0/1 exposure `z`. `tilt` is the h the
# outcome model's predictions are averaged over, with `NULL` standing for the
# constant one, and `w1` and `w0` are the weights each arm's residuals are
# averaged with. Each arm's mean is then
#
#   mu_a = sum(h m_a) / sum(h) + sum(w_a (y - m_a)) / sum(w_a).
#
# The arm weights are the estimand's balancing weights, h(e) / e for an exposed
# unit and h(e) / (1 - e) for an unexposed one, read from the registry `ipw()`
# weights with, and the tilt of the ato, atm, and entropy is the h(e) from
# `ps_tilt_binary()`, so neither can drift from the definitions the weights use.
# The atm tilt `pmin(e, 1 - e)` has a kink at 0.5, which the stack carries as
# `ipw()` does: deli's central difference straddles it and averages the two
# one-sided slopes.
#
# The att and atu take their sample form. Their tilt is the focal arm's
# indicator rather than e or 1 - e, so the predictions are averaged over the
# focal units actually observed, and the focal arm's mean reduces to its
# observed mean: its weights are its own indicator, the same predictions are
# added and subtracted, and only the outcomes remain. The tilt h = e that the
# att's weights carry standardizes to the same population in expectation, and
# is what some other software stacks instead.
aipw_binary_arms <- function(estimand) {
  weight_fn <- ipw_binary_weight_fn(estimand)

  function(e, z) {
    tilt_e <- if (identical(estimand, "ate")) {
      NULL
    } else {
      ps_tilt_binary(e, estimand)
    }
    tilt <- switch(estimand, ate = NULL, att = z, atu = 1 - z, tilt_e)
    w <- weight_fn(e, z, list(tilt = tilt_e))
    list(tilt = tilt, w1 = z * w, w0 = (1 - z) * w)
  }
}

# The per-unit quantities of the augmented stack at the fitted models: the
# propensity score `e`, the 0/1 exposure `z`, the outcome `y`, the estimand's
# tilt and arm weights, and the outcome model's predictions with the exposure
# set to each level, `m1` and `m0`. The plug-in solution below averages them,
# and `augment()` reports them unit by unit, so both read the same numbers.
aipw_unit_parts <- function(spec, call = rlang::caller_env()) {
  inv_ps <- ipw_inv_link(spec$ps$link, call = call)
  e <- inv_ps(as.vector(spec$ps$X %*% spec$ps$coefs))

  # A score of exactly 0 or 1 leaves an arm weight undefined. The rebuild uses
  # the link's mathematical inverse, which saturates where the family's clamped
  # one would not, so a fit it cannot represent is refused rather than solved.
  check_ipw_ps_separation(sum(e == 0 | e == 1), call = call)

  beta <- spec$outcome$coefs
  inv_out <- ipw_inv_link(spec$outcome$link, call = call)

  list(
    e = e,
    z = spec$exposure,
    y = spec$outcome$y,
    arms = aipw_binary_arms(spec$estimand)(e, spec$exposure),
    m1 = inv_out(as.vector(spec$outcome$X_counterfactual$X1 %*% beta)),
    m0 = inv_out(as.vector(spec$outcome$X_counterfactual$X0 %*% beta))
  )
}

# The plug-in solution of the augmented stack, from the fitted models alone: the
# standardized predictions `nu`, the weighted residual means `delta`, and the
# augmented means `mu` that are their sums, each exposed first.
aipw_plugin <- function(spec, call = rlang::caller_env()) {
  parts <- aipw_unit_parts(spec, call = call)
  m1 <- parts$m1
  m0 <- parts$m0
  y <- parts$y
  arms <- parts$arms
  h <- arms$tilt

  nu <- if (is.null(h)) {
    c(nu1 = mean(m1), nu0 = mean(m0))
  } else {
    c(nu1 = stats::weighted.mean(m1, h), nu0 = stats::weighted.mean(m0, h))
  }
  delta <- c(
    delta1 = stats::weighted.mean(y - m1, arms$w1),
    delta0 = stats::weighted.mean(y - m0, arms$w0)
  )

  list(
    nu = nu,
    delta = delta,
    mu = c(mu1 = nu[[1]] + delta[[1]], mu0 = nu[[2]] + delta[[2]])
  )
}

# Theta for the augmented stack, seeded at the plug-in solution so the solver
# starts at the root: the fitted coefficients of both models, the plug-in
# blocks, and the contrasts of the means. The blocks the binary `ipw()` stack
# carries and this one does not are laid out empty, so the estimates table
# reads both layouts by the same names.
aipw_theta_layout <- function(spec, plugin) {
  mu <- plugin$mu

  ipw_layout_blocks(
    list(
      ps = spec$ps$coefs,
      out = spec$outcome$coefs,
      nu = plugin$nu,
      delta = plugin$delta,
      mu = mu,
      contrast = ipw_init_contrasts(spec$contrasts, mu[[1]], mu[[2]])
    ),
    c(
      "ps",
      "stab",
      "out",
      "nu",
      "delta",
      "mu",
      "contrast",
      "by_mu",
      "by_contrast"
    )
  )
}

# The stacked estimating functions, in the order theta is laid out: the
# propensity score model's binomial score at its own link, the outcome model's
# unweighted score, the standardized predictions, the weighted residual means,
# the augmented means as their sums, and the contrasts. The scores and the arm
# weights are recomputed from the propensity score block on every evaluation,
# so the sandwich variance accounts for the propensity score model having been
# estimated, and the outcome model's predictions from its own block, so it
# accounts for that model too.
#
# The mean rows hold no data. Each mean is a fixed function of the parameters
# before it, so its row contributes nothing to the meat at the root and its
# variance is read off the bread.
aipw_psi_binary <- function(spec, layout, call = rlang::caller_env()) {
  idx <- layout$idx
  x_ps <- spec$ps$X
  ps_link <- spec$ps$link
  inv_ps <- ipw_inv_link(ps_link, call = call)
  z <- spec$exposure
  x_out <- spec$outcome$X
  y <- spec$outcome$y
  family <- spec$outcome$family
  out_link <- spec$outcome$link
  inv_out <- ipw_inv_link(out_link, call = call)
  x1 <- spec$outcome$X_counterfactual$X1
  x0 <- spec$outcome$X_counterfactual$X0
  contrasts <- spec$contrasts
  arms_fn <- aipw_binary_arms(spec$estimand)
  n <- spec$n
  # Built once for the fit, so the report survives the solver's repeated
  # visits to the same undefined means.
  reporter <- ipw_contrast_reporter()

  function(theta) {
    th_ps <- theta[idx$ps]
    th_out <- theta[idx$out]
    th_nu <- theta[idx$nu]
    th_delta <- theta[idx$delta]
    th_mu <- theta[idx$mu]
    th_con <- theta[idx$contrast]

    ps_rows <- deli::ee_glm(
      th_ps,
      X = x_ps,
      y = z,
      distribution = "binomial",
      link = ps_link
    )
    e <- inv_ps(as.vector(x_ps %*% th_ps))

    out_rows <- ipw_outcome_rows(th_out, x_out, y, family, out_link, NULL)
    m1 <- inv_out(as.vector(x1 %*% th_out))
    m0 <- inv_out(as.vector(x0 %*% th_out))

    arms <- arms_fn(e, z)
    h <- arms$tilt
    nu_rows <- rbind(m1 - th_nu[[1]], m0 - th_nu[[2]])
    if (!is.null(h)) {
      nu_rows <- rbind(h * nu_rows[1, ], h * nu_rows[2, ])
    }
    delta_rows <- rbind(
      arms$w1 * (y - m1 - th_delta[[1]]),
      arms$w0 * (y - m0 - th_delta[[2]])
    )
    mu_rows <- rbind(
      rep((th_nu[[1]] - th_mu[[1]]) + th_delta[[1]], n),
      rep((th_nu[[2]] - th_mu[[2]]) + th_delta[[2]], n)
    )

    con_rows <- ipw_contrast_rows(
      contrasts,
      th_mu[[1]],
      th_mu[[2]],
      th_con,
      n,
      reporter = reporter
    )

    ipw_stack(list(ps_rows, out_rows, nu_rows, delta_rows, mu_rows, con_rows))
  }
}

# Lay out, build, and solve the augmented stack. The outcome model's rank guard
# runs first for the reason it does in `ipw_mestimation()`, after the checks on
# the counterfactual designs the spec has already made.
#
# An augmented risk is not bounded to (0, 1), so a ratio contrast can be
# undefined at the solution itself. Such a contrast has no root to seed and no
# row to stack, and solving without it leaves the rest of the system as it was:
# no other equation reads a contrast parameter. It is left out of the solve,
# reported as a missing row of the table, and announced once.
aipw_mestimation <- function(
  spec,
  conf_level = 0.95,
  call = rlang::caller_env()
) {
  check_ipw_model_rank(
    spec$outcome$coefs,
    "outcome_mod",
    fn = "aipw",
    call = call
  )

  plugin <- aipw_plugin(spec, call = call)
  mu <- plugin$mu
  tolerance <- aipw_bound_tolerance(spec$n)
  defined <- vapply(
    spec$contrasts,
    function(form) {
      ipw_contrast_defined(form, mu[[1]], tolerance) &&
        ipw_contrast_defined(form, mu[[2]], tolerance)
    },
    logical(1)
  )

  solved_spec <- spec
  if (!all(defined)) {
    solved_spec$contrasts <- spec$contrasts[defined]
  }

  layout <- aipw_theta_layout(solved_spec, plugin)
  build_psi <- function() aipw_psi_binary(solved_spec, layout, call = call)

  # The standard errors the solve has to resolve are those of the estimates
  # table: the augmented means and their contrasts. The blocks behind them can
  # hold a parameter with no variance to resolve. The att and atu fix the focal
  # arm's weighted residual mean at zero whenever the outcome model fits that
  # arm exactly, and an outcome that never varies within an arm separates the
  # outcome model, whose coefficients along that arm then have a variance no
  # step resolves. Either would refuse a fit whose reported standard errors
  # agree.
  fit <- ipw_mestimation_solve(
    solved_spec,
    layout,
    build_psi,
    conf_level = conf_level,
    resolve = unlist(layout$idx[c("mu", "contrast")]),
    fn = "aipw",
    call = call
  )

  fit <- aipw_settle_components(fit, layout, call = call)

  # Announced only once the solve has returned, so that a fit the solve goes
  # on to refuse is not first described as one with a few rows missing.
  if (!all(defined)) {
    warn_aipw_undefined_contrasts(
      spec,
      mu,
      spec$contrasts[!defined],
      tolerance = tolerance,
      call = call
    )
    fit$estimates <- aipw_restore_contrasts(fit$estimates, spec, conf_level)
  }

  fit
}

# How far from 0 or 1 rounding alone can carry an augmented risk over `n` rows.
# The risk is a mean prediction plus a weighted mean of residuals, each a ratio
# of sums over the rows, and every term of both sums is at most 1 in size,
# predictions and binary residuals alike. A weighted mean of `n` such terms
# carries an absolute rounding error of up to about `n` times the machine
# epsilon, in a direction the order of the rows sets, and four times that
# covers the two sums, the two divisions, and the addition. A risk that lies on
# a bound exactly, such as that of the focal arm of an att or atu whose focal
# outcomes never vary, can land that far to either side of it, so a risk within
# this distance of a bound is treated as on it: nothing in the arithmetic tells
# the two apart.
aipw_bound_tolerance <- function(n) {
  4 * n * .Machine$double.eps
}

# The covariances of the two models, read off the joint sandwich. The solve
# resolves the standard errors of the estimates table, and compares the others
# at the steps it settled on without letting them refuse the fit (see
# `ipw_solve_variance()`). A coefficient whose variance no step resolved, or
# that came back negative or not finite, has its row and column of its model's
# covariance reported as missing rather than as a number nothing supports. A
# coefficient whose standard error collapsed, as that of an arm the outcome
# model separates does, is kept as computed. Both are named in one warning. The
# sandwich is symmetric, and the blocks are made so exactly, since a block
# read off a solve that rounding perturbs can differ from its transpose in the
# last digits it resolves.
aipw_settle_components <- function(fit, layout, call = rlang::caller_env()) {
  theta <- stats::coef(fit$fit)
  scale <- max(abs(theta[is.finite(theta)]))
  models <- c(ps = "wt_mod", out = "outcome_mod")
  slots <- c(ps = "ps_vcov", out = "outcome_vcov")
  missing <- list()
  collapsed <- list()

  for (block in names(models)) {
    idx <- layout$idx[[block]]
    vc <- fit[[slots[[block]]]]
    vc <- (vc + t(vc)) / 2
    v <- ipw_settle_variance(diag(vc), scale)
    unresolved <- idx %in% fit$unsettled | !is.finite(v) | v < 0
    diag(vc)[!unresolved] <- v[!unresolved]
    vc[unresolved, ] <- NA_real_
    vc[, unresolved] <- NA_real_
    fit[[slots[[block]]]] <- vc

    se <- sqrt(pmax(v, 0))
    se[unresolved] <- NA_real_
    gone <- ipw_degenerate_se(unname(theta[idx]), se)
    missing[[models[[block]]]] <- rownames(vc)[unresolved]
    collapsed[[models[[block]]]] <- rownames(vc)[gone]
  }

  warn_aipw_component_se(
    missing,
    collapsed,
    compared = isTRUE(fit$compared),
    call = call
  )
  fit
}

# Report the coefficients `aipw_settle_components()` found, model by model.
# Only a fit solved at several step sizes had the standard errors of its
# estimates table compared between them. A fit solved directly was not
# compared, so the warning says nothing about its table. Where that solve
# failed or a row of the table collapsed, the solver or degenerate warning says
# so.
warn_aipw_component_se <- function(
  missing,
  collapsed,
  compared,
  call = rlang::caller_env()
) {
  lines <- character()
  for (model in names(missing)) {
    gone <- missing[[model]]
    if (length(gone) > 0) {
      # Only the outcome model's coefficients are in the conditional reading.
      line <- if (identical(model, "outcome_mod")) {
        cli::format_inline(
          "{.arg {model}}: the variance of {.val {gone}} can't be computed \\
          reliably, so {cli::qty(gone)}{?its/their} row{?s} and column{?s} \\
          of {.code vcov()}, and {?its/their} standard error{?s} in the \\
          conditional reading, are reported as missing."
        )
      } else {
        cli::format_inline(
          "{.arg {model}}: the variance of {.val {gone}} can't be computed \\
          reliably, so {cli::qty(gone)}{?its/their} row{?s} and column{?s} \\
          of {.code vcov()} on that model are reported as missing."
        )
      }
      lines <- c(lines, x = line)
    }
    small <- collapsed[[model]]
    if (length(small) > 0) {
      lines <- c(
        lines,
        x = cli::format_inline(
          "{.arg {model}}: the standard error{?s} of {.val {small}} \\
          {?is/are} zero, or so small beside the model's coefficients that \\
          the test statistic{?s} and the interval{?s} built from {?it/them} \\
          carry no information."
        )
      )
    }
  }
  if (length(lines) == 0) {
    return(invisible(FALSE))
  }
  # The lines are formatted already, and are passed on as text.
  lines <- gsub("}", "}}", gsub("{", "{{", lines, fixed = TRUE), fixed = TRUE)

  checked <- if (compared) {
    c(
      i = "The standard errors in the estimates table are checked \\
      separately: two neighboring step sizes agree on each of them to within \\
      about half a percent. That is a check that the steps agree, not a \\
      bound on the error."
    )
  }

  warn(
    c(
      "Some coefficients of the fitted models have no reliable standard error.",
      lines,
      checked,
      i = "The usual causes are a coefficient driven toward infinity, as the \\
      outcome model's is for an exposure group whose outcome never varies, \\
      and a covariate or an outcome far from zero compared with its spread."
    ),
    warning_class = "propensity_aipw_component_se_warning",
    call = call
  )

  invisible(TRUE)
}

# Report the ratio contrasts an augmented risk outside (0, 1) leaves undefined.
# `mu` holds the two augmented means, exposed first. A risk within `tolerance`
# of 0 or 1 is on that bound, and its cause is then the outcomes, not the
# augmentation.
warn_aipw_undefined_contrasts <- function(
  spec,
  mu,
  forms,
  tolerance = 0,
  call = rlang::caller_env()
) {
  levels <- spec$exposure_levels[c(2L, 1L)]
  risk <- unname(mu)
  bound <- ifelse(abs(risk - 1) <= tolerance, 1, NA_real_)
  bound[abs(risk) <= tolerance] <- 0
  excess <- as.character(signif(risk - 1, 3))
  value <- as.character(signif(risk, 3))
  outside <- !(risk > tolerance & risk < 1 - tolerance)
  where <- vapply(
    which(outside),
    function(i) aipw_risk_outside(i, risk[[i]], bound[[i]]),
    character(1)
  )
  names(where) <- rep("x", length(where))

  on_bound <- outside & !is.na(bound)
  causes <- c(
    if (any(on_bound)) {
      c(
        i = "A risk of 0 usually means that none of the units the mean is \\
        taken over had the event, and a risk of 1 that all of them did."
      )
    },
    if (any(outside & is.na(bound))) {
      c(
        i = "An augmented risk is the outcome model's mean prediction plus a \\
        weighted mean of its residuals, and that sum is not bounded to \\
        (0, 1), so a ratio of risks taken from it can be undefined. An \\
        exposure level with few events, or extreme propensity scores, is the \\
        usual cause."
      )
    }
  )

  warn(
    c(
      "The {.val {forms}} effect{?s} {?is/are} undefined for this fit and \\
      {?is/are} reported as missing.",
      where,
      causes,
      i = "The other effects are reported with their standard errors."
    ),
    warning_class = "propensity_aipw_contrast_warning",
    call = call
  )
}

# Where the `i`th augmented risk lies outside (0, 1), as a line of the warning
# that reads `levels`, `excess`, and `value` from the warning's own frame. A
# risk on a bound, `bound` being 0 or 1 or else missing, is reported as that
# bound. A risk off both bounds is above 1 or below 0. One above 1 is reported
# by how far it exceeds 1, since a value such as 1.00117 rounds to 1 at the
# precision a message reports.
aipw_risk_outside <- function(i, risk, bound) {
  at <- paste0(
    "The augmented risk at exposure level {.val {levels[[",
    i,
    "]]}}"
  )
  if (!is.na(bound)) {
    return(paste0(at, " is ", bound, ", on the boundary of (0, 1)."))
  }
  if (risk > 1) {
    return(paste0(at, " exceeds 1 by {excess[[", i, "]]}, outside (0, 1)."))
  }
  paste0(at, " is {value[[", i, "]]}, below 0 and outside (0, 1).")
}

# Put the contrasts the solve left out back into the estimates table as rows
# with nothing estimated, in the order the table always reports them, so that a
# fit with an undefined ratio has the shape of any other. The covariance the
# table carries grows to match, with the rows and columns of the missing
# contrasts missing too.
aipw_restore_contrasts <- function(estimates, spec, conf_level) {
  rows <- ipw_estimate_rows(spec)
  at <- match(
    paste(rows$effect, rows$contrast),
    ipw_effect_labels(estimates)
  )

  out <- ipw_estimates_frame(
    effect = rows$effect,
    contrast = rows$contrast,
    group = rows$group,
    estimate = estimates$estimate[at],
    std.err = estimates$std.err[at],
    conf_level = conf_level
  )

  solved_vcov <- attr(estimates, "ipw_vcov")
  labels <- ipw_effect_labels(out)
  vcov <- matrix(
    NA_real_,
    nrow = length(labels),
    ncol = length(labels),
    dimnames = list(labels, labels)
  )
  kept <- !is.na(at)
  vcov[kept, kept] <- solved_vcov[at[kept], at[kept]]
  attr(out, "ipw_vcov") <- vcov

  out
}
