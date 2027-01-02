#' Calculate propensity score weights
#'
#' @description
#' Compute inverse probability weights for causal inference under different
#' estimands. Each function targets a different population:
#'
#' - `wt_ate()`: **Average Treatment Effect** -- the full population.
#' - `wt_att()`: **Average Treatment Effect on the Treated** -- the treated
#'   (focal) group.
#' - `wt_atu()`: **Average Treatment Effect on the Untreated** -- the
#'   untreated (reference) group. `wt_atc()` is an alias.
#' - `wt_atm()`: **Average Treatment Effect for the Evenly Matchable** --
#'   units with the most overlap.
#' - `wt_ato()`: **Average Treatment Effect for the Overlap Population** --
#'   weights proportional to overlap. For a continuous exposure, the overlap
#'   population of a dose; see **Overlap weights for a continuous exposure**.
#' - `wt_dose_overlap()`: **Bounded overlap weights for a continuous
#'   exposure** -- a population that differs at every dose; see **Bounded
#'   overlap weights for a continuous exposure**. Its estimand is
#'   `"dose_overlap"`.
#' - `wt_entropy()`: **Entropy-weighted Average Treatment Effect** --
#'   the entropy-tilted population.
#' - `wt_cens()`: **Inverse probability of censoring weights** -- labels the
#'   estimand `"uncensored"`. The indicator is coded 1 for a censored unit and
#'   0 for one that remained uncensored, and a numeric `.propensity` is each
#'   unit's estimated probability of being censored, which is what
#'   `glm(censored ~ x, family = binomial())` fits; the model itself can be
#'   passed instead. For a factor or other two-level indicator, the focal level
#'   (the second level, or the one `.focal_level` names) is being censored. An
#'   uncensored unit's unstabilized weight is \eqn{1 / (1 - p)}, the
#'   reciprocal of its probability of remaining uncensored; stabilized, the
#'   numerator is the share of units that remained uncensored, or the
#'   probability of remaining uncensored a numerator model gives. A censored
#'   unit's weight is exactly 0, stabilized or not, since it has no outcome for
#'   the analysis to weight. A unit with a missing indicator, or one a trimmed
#'   score set aside, keeps a missing weight. 0.1.0 used the `wt_ate()`
#'   formula, which gives an uncensored unit the same weight under either
#'   coding and gave censored units a nonzero weight. Code that coded the
#'   indicator as 1 for remaining uncensored, as the 0.1.0 vignette did, must
#'   recode it, or it silently gets inverted weights; code that already passed
#'   1 for censored with the probability of being censored keeps its
#'   uncensored units' weights, and its censored units now get 0.
#'   `wt_cens()` does not build risk sets or accumulate probabilities over
#'   follow-up, so for a longitudinal analysis supply one minus the cumulative
#'   probability of remaining uncensored over the risk set the analysis uses.
#'   It accepts binary and continuous variables and refuses categorical ones;
#'   a continuous variable is weighted exactly as `wt_ate()` weights a
#'   continuous exposure, from its conditional density.
#'
#' `.propensity` accepts a numeric vector of predicted probabilities (or, for a
#' continuous exposure, fitted conditional means), a `data.frame` or matrix of
#' per-level probabilities, a fitted propensity score model, or a modified
#' propensity score created by [ps_trim()], [ps_trunc()], [ps_refit()], or
#' [ps_calibrate()].
#'
#' All functions return a [`psw`] object -- a numeric vector that tracks the
#' estimand, stabilization status, and any trimming or truncation applied.
#'
#' @details
#' ## Exposure types
#'
#' All weight functions but `wt_dose_overlap()` support binary exposures.
#' `wt_ate()`, `wt_ato()`, and `wt_cens()` also support continuous exposures,
#' and `wt_dose_overlap()` supports a continuous exposure alone. All except
#' `wt_cens()` and `wt_dose_overlap()` support categorical exposures. Naming an
#' exposure type a function does not support, or handing it an exposure
#' detection reads as one, is an error of class
#' `causalgenerics_unsupported_exposure_type`.
#'
#' - **Binary**: `.exposure` is a two-level vector (e.g., 0/1, logical, or a
#'   two-level factor). `.propensity` is a numeric vector of P(treatment | X),
#'   or a matrix or data frame holding it in one of its columns.
#' - **Categorical**: `.exposure` is a factor or character vector with 3+
#'   levels. `.propensity` must be a matrix or data frame with one column per
#'   level, where rows sum to 1. Every weight function but `wt_cens()` also
#'   takes a fitted [nnet::multinom()] and reads those columns off its fitted
#'   values, matching them to the levels of `.exposure` by name. A multinomial
#'   fit of only two levels reports a single probability and is read as a model
#'   of a binary exposure. Those per-level probabilities are the generalized
#'   propensity score of a multi-valued exposure (Imbens, 2000), and weighting
#'   by them is the multi-arm inverse probability estimator (Feng et al., 2012).
#' - **Continuous**: `.exposure` is a numeric vector of observed exposures, and
#'   `.propensity` holds their fitted conditional means given the covariates,
#'   or a model those means are read from. `.density` specifies the family of
#'   the conditional density. By default the weights are stabilized: the
#'   marginal density of the exposure divided by its conditional density, both
#'   evaluated at the observed exposure. `stabilize = FALSE` gives the inverse
#'   of the conditional density instead. `wt_ato()` and `wt_dose_overlap()`
#'   build overlap weights from the same densities, described under **Overlap
#'   weights for a continuous exposure** and **Bounded overlap weights for a
#'   continuous exposure**.
#' - **Auto** (default): Detects the exposure type from `.exposure`.
#'
#' ## Stabilization
#'
#' Stabilization multiplies the base weight by an estimated probability of the
#' level each unit took, for a binary or categorical exposure, or by an
#' estimated density at the exposure each unit took, for a continuous one. The
#' estimate may be marginal, such as \eqn{P(A)} or \eqn{f_A(A)}, or conditional
#' on variables \eqn{V} that a model of the exposure reads, such as
#' \eqn{f_{A|V}(A \mid V)}. Stabilization typically makes the weights less
#' variable. Whether it also makes an effect estimate more precise depends on
#' the estimator; see **Effect modification** in [ipw()]. When no
#' `stabilization_score` is supplied, that estimate is the marginal mean of
#' `.exposure` for a binary or categorical exposure, and for a continuous
#' exposure the marginal density in the family `.density` names, evaluated at
#' the sample mean of `.exposure` over the rows the propensity model kept and at
#' the scale the same estimator gives for it. Stabilization is supported for ATE
#' and censoring weights (`wt_ate()` and `wt_cens()`) alone. Overlap weights for
#' a continuous exposure, from `wt_ato()` and `wt_dose_overlap()`, also contain
#' the marginal density, as part of the weight rather than as a numerator, and
#' they are never stabilized.
#'
#' Whether it is applied is read from the exposure type unless `stabilize` says
#' so outright. A continuous exposure is stabilized, since the unstabilized
#' weight, the inverse of a density, carries the exposure's units and is not a
#' form of the weights the package recommends; a binary or categorical exposure
#' is left unstabilized, and `stabilize = TRUE` asks for it there.
#'
#' For a continuous exposure, `numerator` chooses how that marginal density is
#' estimated. `"marginal"`, the default, reads the family `.density` names at
#' the mean of `.exposure` and at the scale the same estimator gives for the
#' exposure's deviations from that mean. Both are computed over the rows the
#' propensity model kept, which are the rows the weights describe: a model that
#' dropped rows leaves `.propensity` missing at them, and those rows carry no
#' weight. The mean and the scale are parameters of the weights, and [ipw()]
#' estimates them alongside the rest of its parameter vector, so its standard
#' errors account for the numerator having been estimated. `"integrated"`
#' marginalizes the conditional density numerically instead: it averages
#' \eqn{f_{A|X}(t \mid X_i)} over the units at each of 50 points \eqn{t}
#' spanning `.exposure`, then interpolates that average back to each observed
#' exposure with a cubic spline. It estimates no parameters of its own, and it
#' is what WeightIt has done since version 2.0.0.
#'
#' The two estimate the same density in large samples when the family is normal
#' and the fitted conditional means are themselves normally distributed, since
#' an average of normal densities centered on normally distributed means is
#' again a normal density. They separate as those means grow skewed or bimodal,
#' or as the family's tails grow heavier than the normal's.
#'
#' The marginal numerator is the default because it is the published convention
#' (Robins et al., 2000; Naimi et al., 2014) and because it held up: in a
#' simulation study run for this package, over linear, skewed, heteroskedastic,
#' heavy-tailed, and bimodal designs, marginalizing never improved bias, root
#' mean squared error, or weighted covariate balance by more than Monte Carlo
#' noise, including in the scenarios drawn to favor it, and in the heavy-tailed
#' cells it was worse: it inflated the root mean squared error, and in some
#' replicates the interpolated density came back negative. The integrated
#' numerator is here for
#' agreement with WeightIt, and for a conditional density whose marginal has no
#' closed form in the same family. Being read off an interpolation rather than
#' a formula, it can dip below zero where the density on the grid comes close
#' to it, which is refused with an error of class `propensity_density_error`
#' rather than turned into a negative weight.
#'
#' The default numerator conditions on nothing, and `stabilization_score`
#' replaces it with one of your own, which leaves `numerator` nothing to
#' choose: the two cannot be supplied together. A numerator conditioning on a
#' variable the model the estimates are read from also reads, such as an
#' effect modifier, typically makes the weights less variable than the default
#' does. Fit that numerator and evaluate it at
#' the exposure each unit actually took, which is the shape the default already
#' has:
#'
#' ```
#' num <- glm(A ~ V, data = dat, family = binomial())
#' p <- fitted(num)
#' wt_ate(ps_mod, stabilize = TRUE,
#'        stabilization_score = ifelse(dat$A == 1, p, 1 - p))
#' ```
#'
#' Passing `fitted(num)` on its own is P(A = 1 | V) for every unit, which is not
#' the probability of the exposure an untreated unit took, so the untreated
#' weights would carry the wrong numerator. Whether a numerator may condition on
#' `V` at all is a question about the reported model rather than about the
#' weights; see **Effect modification** in [ipw()].
#'
#' There is a third way of writing the same thing: pass the fitted numerator
#' model to `stabilize` itself, and what it estimates becomes the numerator.
#'
#' ```
#' num <- glm(A ~ V, data = dat, family = binomial())
#' wt_ate(ps_mod, stabilize = num)
#'
#' num <- lm(A ~ V, data = dat)
#' wt_ate(dose_mod, stabilize = num)
#'
#' num <- nnet::multinom(Z ~ V, data = dat, trace = FALSE)
#' wt_ate(ps_mat, Z, exposure_type = "categorical", stabilize = num)
#' ```
#'
#' For a binary exposure the weights are then
#' \eqn{P(A = a_i \mid V_i) / f(a_i \mid X_i)}: the model's fitted probability
#' read at the level each unit actually took, which is \eqn{p_i} for a unit
#' with \eqn{A_i = 1} and \eqn{1 - p_i} for a unit with \eqn{A_i = 0}, over
#' the same denominator the unstabilized weights divide by. Writing it as the
#' model rather than as the numbers is what keeps the untreated units from
#' carrying \eqn{P(A = 1 \mid V)}, which is the mistake the
#' `stabilization_score` form has to be written around by hand.
#'
#' For a continuous exposure they are \eqn{f(A \mid V) / f(A \mid X)}: the
#' family `.density` names, read at the numerator model's fitted mean and at
#' the scale the same estimator gives for that model's residuals, over the same
#' family read at the propensity score model's fitted mean and residual scale.
#'
#' For a categorical exposure they are
#' \eqn{P(Z = z_i \mid V_i) / f(z_i \mid X_i)}: the multinomial model's fitted
#' probability of the level each unit took, gathered from the column named for
#' that level, over the same denominator again. The fit has to report a
#' probability for every level the exposure takes, and its columns are read by
#' name rather than by position, so a fit that declares those levels in another
#' order builds the same weights here. [ipw()] asks for the propensity score
#' model's own level order in addition, since the block it stacks reads the
#' coefficients positionally. Fitting a multinomial model of the exposure on the
#' stabilization terms is what the ipw package (van der Wal & Geskus, 2011) does
#' for a multi-valued exposure as well.
#'
#' The same contract governs all three, and it is a statement about the model
#' the estimates will be read from rather than about the weights. A numerator
#' conditioning on `V` builds a pseudo-population in which `V` still predicts
#' the exposure, so confounding by `V` remains there and what is estimated is
#' the effect conditional on `V` rather than the marginal one. The outcome
#' model, or the marginal structural model, must therefore include `V` (Robins
#' et al., 2000; Cole & Hernán, 2008; Hernán & Robins, 2020, Chapter 12). The
#' limiting case says it from the other end: with `V` the whole set of
#' confounders the numerator is the denominator, the weights collapse toward 1,
#' and the weighting has nothing left to do that the model is not already doing.
#' The useful case is a numerator conditioning on an effect modifier the
#' reported model reads anyway, which typically makes the weights less variable
#' without changing what a correctly specified model estimates.
#'
#' Handing the model over rather than the numbers it evaluates to is what lets
#' [ipw()] estimate it: the model's own estimating equations join the stacked
#' system, so the standard errors account for the numerator having been fitted,
#' where a `stabilization_score` is carried as a known constant. That accounting
#' has something to say only where the reported model is not saturated in the
#' variables the numerator reads. A numerator of a binary or categorical
#' exposure on an effect modifier is constant within each cell of the modifier
#' and the exposure, so a model saturated in those cells fits the same
#' coefficients with the numerator and without it, and the standard errors do
#' not move either.
#'
#' What a numerator model is held to is its shape rather than its provenance:
#' its class and family, the levels it declares for a categorical exposure, and
#' one fitted value per observation. A fit to a different dataset of the same
#' length passes every one of those and multiplies in a numerator belonging to
#' other rows, without a word, so fit the numerator model on the data the
#' weights are being built for.
#'
#' Only `wt_ate()` and `wt_cens()` stabilize at all, which follows from what the
#' other estimands are rather than from anything missing here. An `att`, `atu`,
#' `atm`, `ato`, or entropy weight already carries a tilting function where a
#' numerator would go, so an estimate of \eqn{P(A)} or \eqn{P(A \mid V)} put
#' there would move the population the weights target rather than how variable
#' they are. Asking for it is an error.
#'
#' [numerator_model()] reads the model back off the weights.
#'
#' ## Handling extreme weights
#'
#' Extreme weights signal positivity violations, poor model fit, or limited
#' overlap. You can address them by:
#'
#' - Choosing an overlap-focused estimand (`wt_ato()`, `wt_atm()`,
#'   `wt_entropy()`), which down-weight units in regions of poor overlap. For a
#'   continuous exposure, `wt_ato()` does the same, and the weights of
#'   `wt_dose_overlap()` are at most 1, though the population they describe
#'   changes with the dose.
#' - Trimming ([ps_trim()]) or truncating ([ps_trunc()]) propensity scores
#'   before computing weights.
#' - Calibrating weights with [ps_calibrate()].
#' - Stabilizing ATE and censoring weights: a continuous exposure is stabilized
#'   by default, and a binary or categorical one is with `stabilize = TRUE`.
#' - Choosing a heavier-tailed `.density` for a continuous exposure, which can
#'   hold down the weight of a unit whose exposure the propensity score model
#'   fits poorly.
#' - For a continuous exposure, which has no propensity score in (0, 1) to
#'   truncate, trimming the exposure model on its conditional density with
#'   `ps_trim(method = "density")`, or bounding the weights with [wt_trunc()].
#'
#' See the [halfmoon](https://CRAN.R-project.org/package=halfmoon) package
#' for weight diagnostics and visualization.
#'
#' ## Propensity scores at 0 and 1
#'
#' Propensity scores must lie strictly inside (0, 1), since a score at either
#' endpoint leaves the weight undefined. A score of exactly 0 or 1 is refused
#' with an error of class `propensity_range_error`. For a categorical exposure
#' that rule reads every cell of the matrix rather than only the column holding
#' each unit's observed level, which is the same open interval the binary path
#' enforces on the single score and its complement.
#'
#' [ipw()] applies a narrower rule to the propensity scores it rebuilds from its
#' own propensity score model. For a categorical exposure it refuses only a
#' probability of exactly zero at the level a unit was actually assigned, since
#' that alone leaves the unit's own weight undefined, and a column for a level
#' the unit was not assigned may reach zero without the fit being refused. The
#' difference is deliberate: the weight functions can refuse a matrix that holds
#' nothing [ipw()] would have objected to. The weights still have to be built
#' before [ipw()] can be reached, so the refusal here is the one to resolve.
#'
#' [nnet::multinom()] reaches the endpoints readily. Under separation the
#' softmax puts the probability at a unit's assigned level at exactly 1 in
#' double precision, and the columns for the other levels can underflow to
#' exactly 0. [ps_trunc()] is the repair for such a matrix: its categorical
#' matrix method reads the closed interval \eqn{[0, 1]}, so it accepts a cell of
#' exactly 0 or 1, pins every score below its threshold up to it, and
#' renormalizes each row to sum to 1. What it returns lies strictly inside
#' (0, 1) and weights like any other truncated matrix. That relaxation belongs
#' to the categorical matrix method alone: [ps_trim()] sets extreme scores to
#' missing and gains nothing from an endpoint, so it holds the open interval,
#' and so does the binary vector path of [ps_trunc()]. If the bounds a
#' truncation computes for itself leave a score at an endpoint anyway, which
#' `method = "pctl"` can do when the lower quantile of the scores is itself
#' zero, the call is refused and names the bound it computed; supply `lower` and
#' `upper` explicitly instead. Refitting the propensity score model so that it
#' does not separate remains the alternative.
#'
#' ## Factor levels with missing exposure levels
#'
#' When `.propensity` is a fitted model of a binary or categorical exposure,
#' the weight functions read its main-effect factor, character, and logical
#' terms over the rows it was fit to. If any exposure category is absent from a
#' factor level, the weight functions issue a warning of class
#' `propensity_wt_single_exposure_cluster_warning` that names the first five
#' such levels and counts the rest. The common case is a fixed effect per
#' cluster, as in `glm(a ~ x + factor(cluster), family = binomial())`, with a
#' cluster in which every unit is treated or none is. Such a model has no
#' finite maximum likelihood estimate, yet [glm()] converges without a warning,
#' and the propensity scores of the cluster's units are within rounding of the
#' exposure they all had. Their ATE weights are then near 1 rather than
#' extreme, and since those units have no counterpart under the other exposure
#' within their cluster, they can bias an estimate built from the weights, as
#' they can under `wt_att()` and `wt_atu()`. `wt_atm()`, `wt_ato()`, and, for a
#' binary exposure, `wt_entropy()` give them weights near 0 instead, so those
#' weights describe only the clusters in which both exposures occur. The
#' warning says which of the two applies to the weights being built. A
#' multinomial fit with a cluster that lacks one exposure level is the same
#' problem for that level.
#'
#' The weights are returned with the warning, and [ipw()] refuses such a
#' model; see **Clustered data** in [ipw()] for the remedies. Scores supplied
#' as a vector, a matrix, or a data frame carry no model to read and are not
#' checked. `wt_cens()` does not check its model, since a cluster in which no
#' unit is censored gives its units the correct weights of 1.
#'
#' ## Weight formulas
#'
#' ### Binary exposures
#'
#' For binary treatments (\eqn{A \in \{0, 1\}}), with propensity score
#' \eqn{e(X) = P(A=1 \mid X)}:
#'
#' - **ATE**: \eqn{w = \frac{A}{e(X)} + \frac{1-A}{1-e(X)}}
#' - **ATT**: \eqn{w = A + \frac{(1-A) \cdot e(X)}{1-e(X)}}
#' - **ATU**: \eqn{w = \frac{A \cdot (1-e(X))}{e(X)} + (1-A)}
#' - **ATM**: \eqn{w = \frac{\min(e(X), 1-e(X))}{A \cdot e(X) + (1-A) \cdot (1-e(X))}}
#' - **ATO**: \eqn{w = A \cdot (1-e(X)) + (1-A) \cdot e(X)}
#' - **Entropy**: \eqn{w = \frac{h(e(X))}{A \cdot e(X) + (1-A) \cdot (1-e(X))}}, where \eqn{h(e) = -[e \log(e) + (1-e) \log(1-e)]}
#'
#' The entropy weight tilts the propensity score by \eqn{h(e)}, the entropy of
#' the score itself, in the sense of Zhou, Matsouaka, and Thomas (2020). It is
#' not entropy balancing, which solves for weights that satisfy exact covariate
#' moment constraints rather than tilting a fitted propensity score.
#'
#' ### Continuous exposures
#'
#' `wt_ate()`, `wt_ato()`, `wt_cens()`, and `wt_dose_overlap()` support
#' continuous exposures. By default `wt_ate()` and `wt_cens()` build the
#' stabilized weight \eqn{w_i = f_A(A_i) / f_{A|X}(A_i \mid X_i)}, where
#' \eqn{f_A(A_i)} is the marginal density of the exposure at the observed
#' exposure and
#' \eqn{f_{A|X}(A_i \mid X_i)} is the generalized propensity score (Hirano and
#' Imbens, 2004): the conditional density of the exposure given the covariates,
#' evaluated at the observed exposure.
#'
#' The two densities are evaluated at different standardized values:
#'
#' * The conditional density at \eqn{z_i = (A_i - \hat{A}_i) / \sigma}, where
#'   \eqn{\hat{A}_i} is the fitted conditional mean in `.propensity` and
#'   \eqn{\sigma} is the residual scale.
#' * The marginal density at \eqn{z^A_i = (A_i - \bar{A}) / s_A}, where
#'   \eqn{\bar{A}} is the mean of `.exposure` over the rows the propensity
#'   model kept and \eqn{s_A} is the scale the same estimator gives for the
#'   deviations from it: the root mean square deviation of `.exposure` from
#'   \eqn{\bar{A}} (the standard deviation with divisor \eqn{n} rather than
#'   \eqn{n - 1}), unless the family estimates a scale of its own.
#'
#' Both moments are read over those rows whether the conditional scale was
#' estimated from the model's own residuals or supplied through `.sigma`, so
#' the two halves of the ratio describe one set of units. A dose model trimmed
#' with [ps_trim()] and not refit is the exception: its conditional density is
#' read at the scale the trim recorded, which was estimated over every unit
#' before any was set aside, while the marginal moments are read over the units
#' it kept. [ps_refit()] re-estimates the conditional scale over the kept units.
#'
#' Each standardized density is then divided by the scale that standardized it,
#' the Jacobian of that change of variable, which returns both to the units of
#' the exposure so that each integrates to one. For a standardized density
#' \eqn{g}, the weight is
#'
#' \deqn{w_i = \frac{g(z^A_i) / s_A}{g(z_i) / \sigma}}
#'
#' `.density` chooses the family \eqn{g}:
#'
#' | `.density` | \eqn{g(z)} |
#' | --- | --- |
#' | `"normal"`, [dens_normal()] | the standard normal density, the default |
#' | `"laplace"`, [dens_laplace()] | \eqn{\exp(-\lvert z \rvert) / 2} |
#' | [dens_t()] | Student's t with `df` degrees of freedom |
#' | `"kernel"`, [dens_kernel()] | a kernel density estimate of the standardized residuals |
#' | [dens_fn()], or a bare function | a density you write yourself |
#'
#' The numerator and the denominator take the same family, so the choice
#' describes the shape of the residuals rather than the estimand. A heavier tail
#' than the normal's, such as [dens_t()] or `"laplace"`, can hold down the
#' weight of a unit whose exposure the model fits poorly, and `"kernel"` assumes
#' no shape at all, at a cost: the kernel estimate is binned on a grid whose
#' range depends on the residuals and interpolated linearly, so it is not a
#' smooth function of the model's parameters, and [ipw()] refuses weights built
#' from it. A numerator model supplied to `stabilize` is read in the same
#' family. A `stabilization_score`
#' replaces the numerator outright and `stabilize = FALSE` leaves it out, so
#' under either the family describes the denominator alone. Under
#' `numerator = "integrated"` it describes both again, the numerator there being
#' the same conditional density averaged over the units rather than the same
#' family read at the exposure's own moments; see **Stabilization**.
#'
#' A unit whose exposure or fitted conditional mean is missing has no
#' standardized residual, and so no weight: the density is asked only about the
#' units that have one, and a kernel is fit on those. A dose model trimmed with
#' [ps_trim()] is the ordinary way this arises: the units it set aside have no
#' fitted mean. The trimmed object holds the fitted means but not the exposure,
#' so `.exposure` must be supplied when weights are built from it, or from its
#' [ps_refit()].
#'
#' The conditional means in `.propensity` can be read from the model that fit
#' them. `wt_ate()`, `wt_ato()`, and `wt_cens()` take a fitted [lm()], a
#' [glm()] fit with
#' [gaussian()] under any of its links, an [mgcv::gam()] fit with [gaussian()],
#' and a [MASS::rlm()], and read the exposure from the model's response when
#' `.exposure` is not supplied. Each of these reports its conditional mean on
#' the scale of the exposure, so a log, inverse, or square root link never has
#' to be undone. Any other subclass of [lm()] is read as an `lm`, because the
#' fitted conditional means are all the weights ask of a model. [ipw()] names
#' the classes it supports instead of accepting a subclass on those terms: it
#' stacks each model's own estimating equations, which it can only write for a
#' score it knows.
#'
#' A family whose spread changes with its fitted values, such as [poisson()] or
#' `quasi(variance = "mu")`, describes a different density for every unit, which
#' a single spread cannot stand in for, and is refused with an error of class
#' `propensity_model_family_error`. `quasi(variance = "constant")` is the
#' gaussian variance under another name and is accepted. A model of a binary
#' exposure is held to the same rule from the other side: only [binomial()] and
#' `quasibinomial()` fit the probability those weights divide by, so a model of
#' a conditional mean is refused there whatever its fitted values happen to fall
#' on, a linear probability model included.
#'
#' The conditional scale \eqn{\sigma} is estimated from the residuals of the
#' propensity score model. The default estimator is the pooled root mean square
#' \eqn{\sqrt{\mathrm{mean}((A - \hat{A})^2)}}, except for [dens_t()] and
#' [dens_laplace()], which estimate the scale by maximum likelihood under their
#' own family by default; `sigma_method = "rms"` in either constructor uses the
#' root mean square instead. See **The scale of the conditional density** in
#' [dens_t()] for details. `.sigma` supplies a scale of your own, a single
#' number or one for each unit, which the model methods do not do on their own.
#' It is refused alongside a density built with `sigma_method = "mle"`, which
#' would estimate the same quantity. Under the default marginal numerator the
#' same estimator is applied separately to the deviations of the exposure from
#' its mean, giving \eqn{s_A}; the conditional scale comes from the model's
#' residuals, so the two are estimated the same way from different quantities
#' and generally differ. An exposure that takes one value over the units with a
#' fitted mean leaves \eqn{s_A} at zero, and is refused under
#' `numerator = "marginal"` with an error of class `propensity_density_error`.
#'
#' Every model class has its scale estimated the same way, [MASS::rlm()]
#' included. `rlm` reports a robust scale estimate of its own in `fit$s`, which
#' resists the extreme residuals rather than pooling all of them; pass
#' `.sigma = fit$s` to use it instead. That is rarely what you want on the data
#' a robust fit is used for: the scale resists the very residuals the
#' conditional density is meant to cover, so the ratio can concentrate on a
#' handful of units. [ipw()] stacks a robust fit's own score with that scale
#' held fixed as a known constant, and reads `.sigma = fit$s` as a fixed scale
#' in the same way, propagating the uncertainty of neither.
#'
#' [ipw()] models the conditional density with a single conditional scale,
#' estimated jointly with the rest of the parameter vector, by the moment the
#' pooled root mean square is the root of or, for a density built with
#' `sigma_method = "mle"`, by the score of the family it names. A single
#' `.sigma` is taken instead as a known constant: the weights are rebuilt at the
#' number that was supplied, and the stacked system carries none of that
#' number's uncertainty. An observation-level `.sigma` is a different function
#' of the data with no counterpart in that estimating equation, and is refused
#' before anything is solved, with an error of class
#' `propensity_ipw_sigma_error`. Build weights with the default scale, or with
#' one number, when the outcome model is headed for [ipw()].
#'
#' A conditional density of exactly zero at a unit's own exposure is the
#' continuous counterpart of a propensity score of exactly 0 or 1: the weight it
#' leaves is infinite, and every estimate built from it is undefined. It is
#' refused with an error of class `propensity_density_error` naming the
#' observations it happened at. A light-tailed family at an outlying residual
#' reaches it, as does a density you write with bounded support, so the remedy
#' is a family with heavier tails, such as [dens_t()] or [dens_kernel()]. A zero
#' in the numerator is not refused: a marginal density of zero is a weight of
#' zero, which is a weight like any other.
#'
#' Stabilized weights from the normal family have a finite second moment only
#' while the marginal variance of the exposure stays below twice the variance of
#' the conditional density, \eqn{\mathrm{Var}(A) < 2\sigma^2}. Past that
#' boundary the weights have no finite variance, and estimates built from them
#' are erratic however large the sample is. Reaching it is reported with a
#' message of class `propensity_density_variance_message`; the weights are
#' still returned, and the report is informational because a well-fitting
#' model reaches the boundary in ordinary use. Explaining more of the exposure
#' lowers \eqn{\sigma^2} while the marginal variance is fixed by the data, so
#' a better fit tightens the boundary rather than escaping it, and a
#' heavier-tailed family sits at a different one. The boundary is a property of
#' the normal family read against the exposure's own marginal density, so
#' nothing is reported for an unstabilized weight, a supplied
#' `stabilization_score`, a numerator model supplied to `stabilize`,
#' `numerator = "integrated"`, another family, or an observation-level
#' `.sigma`.
#'
#' ### Overlap weights for a continuous exposure
#'
#' `wt_ato()` gives a continuous exposure the overlap weights of Li, Morgan,
#' and Zaslavsky (2018), extended to a dose. For unit \eqn{i} with covariates
#' \eqn{X_i} and dose \eqn{A_i}, the tilt is
#'
#' \deqn{h_i = 1 \Big/ \int_{q_{lo}}^{q_{hi}} \frac{f_A(a)^2}{f_{A|X}(a \mid X_i)} \, da}
#'
#' and the weight is
#'
#' \deqn{w_i = 1\{q_{lo} \le A_i \le q_{hi}\} \, h_i \,
#'   \frac{f_A(A_i)}{f_{A|X}(A_i \mid X_i)}}
#'
#' where \eqn{q_{lo}} and \eqn{q_{hi}} are the `alpha` and `1 - alpha`
#' quantiles of `.exposure`, the type 7 quantiles of [stats::quantile()], over
#' the units with an exposure and a fitted mean. The densities are those of
#' **Continuous exposures**: the family `.density` names, read at each unit's
#' fitted mean and the residual scale for the conditional density, and at the
#' exposure's mean and scale for the marginal one.
#'
#' When the density model is right, the covariates have the same distribution at
#' every dose in the range in the weighted population, so the exposure is
#' independent of them. A difference between two doses then describes one
#' population, weighted toward units for whom every dose in the range is
#' plausible given their covariates.
#'
#' If the dose range is cut into bins that hold equal shares of the doses, the
#' overlap tilt for a categorical exposure (Li and Li, 2019),
#' \eqn{(\sum_k 1/e_k)^{-1}}, where \eqn{e_k} is the probability, given the
#' covariates, that the dose is in bin \eqn{k}, approaches this tilt as the bins
#' get finer, up to a factor that is the same for every unit. When the density
#' model is right, no other tilt that depends only on the covariates gives
#' weights of this form, over the same dose range, a larger effective sample
#' size in large samples.
#'
#' The tilt has no units, so it does not change when the exposure is rescaled.
#' It is at most one over the squared share of the fitted marginal density that
#' the dose range covers. When the marginal family fits the doses, that share
#' is close to \eqn{1 - 2\alpha}, so the tilt is at most about
#' \eqn{1 / (1 - 2\alpha)^2}. When the family fits poorly, for example with
#' skewed doses or a few extreme ones, the tilt can be far above that. A
#' unit whose conditional density is zero on part of the dose range has a tilt
#' of zero: it has no chance of some doses in the range, and no weight.
#'
#' The weight itself has no such bound, unlike the overlap weight for a binary
#' exposure. A unit whose dose is unusual given its covariates can still get a
#' large weight, so check the effective sample size in the message described
#' below.
#'
#' The dose range and `alpha`:
#'
#' * The range is read from the observed doses rather than from the fitted
#'   marginal density, so it holds about \eqn{1 - 2\alpha} of the doses whether
#'   or not the marginal model is right. A dose that is rounded or heaped puts
#'   ties at the quantiles, and fewer units are then outside the range.
#' * A unit outside the range has a weight of exactly 0, which [wt_trunc()]
#'   leaves alone. With those units left out, the weights have a finite variance
#'   at every degree of overlap when the density model is right. If units
#'   outside the range kept the weight the formula gives them, the weights under
#'   the normal family would have no finite variance once the dose model
#'   explained half or more of the exposure's variance. A finite variance of the
#'   weights does not by itself make an interval valid; see
#'   **Continuous propensity score models** in [ipw()] for what simulations
#'   show. The fitted curve also describes only the doses in the range.
#' * `alpha = 0` integrates over every dose. That integral is finite under the
#'   normal family only while the marginal variance of the exposure is below
#'   twice every unit's conditional variance, which with one conditional
#'   variance for every unit means that the dose model explains less than half
#'   of the exposure's variance; under the Laplace family only while the
#'   marginal scale is below twice every unit's conditional scale; and under
#'   Student's t always. For a density written as a function the package cannot
#'   tell. Where the integral is not known to be finite, `alpha = 0` is refused
#'   with an error of class `propensity_tilt_divergent_error`.
#' * A range of no width, which a constant or nearly constant exposure gives,
#'   and a range that no unit's dose lies inside, which an `alpha` close to 0.5
#'   can give with few units, are refused with an error of class
#'   `propensity_tilt_alpha_error`. An exposure or a fitted mean missing for
#'   every unit is refused with one of class `propensity_tilt_exposure_error`.
#'
#' The tilt can be far smaller than the smallest positive double when the dose
#' model explains much of the exposure, so it is computed on the log scale and
#' reported relative to its largest value among the units inside the range.
#' Weighted estimates do not depend on that scale. The integral is exact for
#' the Laplace family, and for the normal family when `alpha` is 0. Otherwise
#' it is computed by tanh-sinh quadrature, refined until the log of every unit's
#' integral changes by at most 1e-9. If it does not converge, the error has
#' class `propensity_tilt_quadrature_error`; a density written as a function
#' that converges only to within 1e-4, as one with a kink can, gives a warning
#' of class `propensity_tilt_accuracy_warning`. A marginal density of zero over
#' the whole range, or a conditional density that covers the range for no
#' unit, is refused with an error of class `propensity_tilt_support_error`.
#'
#' A kernel density is refused, with an error of class
#' `propensity_tilt_kernel_error`. The integral divides by the conditional
#' density over the whole dose range, and a kernel estimate is rounding error
#' beyond a few bandwidths from the residuals it was fit on.
#'
#' With `numerator = "integrated"`, the marginal density in the tilt and in the
#' weight is the average of the conditional densities of the units with an
#' exposure and a fitted mean. The integral reads the exact average at each
#' point the quadrature uses, and for the Laplace family the integral is exact.
#' The weight reads the interpolated average at each unit's own dose, from the
#' grid and cubic spline `wt_ate()` uses. With the normal, t, and Laplace
#' families, an average of conditional densities makes the integral over every
#' dose finite in every sample, whether or not it is finite in the population.
#' A density function that is zero on part of the line, such as a uniform
#' density, can leave that integral infinite. Either way, the sample cannot
#' show whether the population's integral is finite, so `alpha = 0` is refused
#' with the integrated numerator, with an error of class
#' `propensity_tilt_divergent_error`. Any `.sigma` is refused with it, as in
#' `wt_ate()`.
#'
#' A dose model trimmed with [ps_trim()] is refused, refit or not. The trim kept
#' units by their own dose, so among them the conditional density is cut off on
#' part of the range. The error has class `propensity_tilt_modified_error`.
#' Truncated and calibrated scores are refused for a continuous exposure as they
#' are for `wt_ate()`. [wt_joint()] refuses overlap weights as a component.
#'
#' Each call reports the dose range, the number of units outside it, and the
#' effective sample size of the units inside it, \eqn{(\sum w)^2 / \sum w^2},
#' in a message of class `propensity_tilt_dose_range_message`. A call that left
#' `alpha` at its default is told so, since `alpha` is part of the estimand.
#' `options(propensity.quiet = TRUE)` silences the message.
#'
#' ### Bounded overlap weights for a continuous exposure
#'
#' `wt_dose_overlap()` gives a continuous exposure a second kind of overlap
#' weight, with the estimand `"dose_overlap"`. For unit \eqn{i} the weight is
#'
#' \deqn{w_i = \frac{f_A(A_i)}{f_{A|X}(A_i \mid X_i) + f_A(A_i)} =
#'   \frac{1}{1 + r_i}, \qquad
#'   r_i = \frac{f_{A|X}(A_i \mid X_i)}{f_A(A_i)}}
#'
#' where \eqn{r_i} is the ratio that the stabilized `wt_ate()` weight
#' \eqn{1 / r_i} inverts. The densities are those of **Continuous exposures**,
#' read at each unit's own dose. The weight lies in \eqn{(0, 1]} wherever the
#' marginal density is positive, and is at most 1 however poorly the dose model
#' overlaps, so it needs no dose range, no `alpha`, and no integral.
#'
#' For the normal, t, and Laplace families under `numerator = "marginal"`, the
#' weight is computed on the log scale, as `plogis()` of the difference of the
#' two log densities, so a dose far enough into the tails that both densities
#' are smaller than the smallest positive double still gets the weight their
#' ratio gives. A kernel density, a density function, and the integrated
#' numerator are computed on the natural scale, where a conditional density too
#' small for a double underflows to zero. A conditional density of zero at a
#' unit's dose is refused with an error of class `propensity_density_error`, as
#' it is for `wt_ate()`, and a marginal density of zero there gives the unit a
#' weight of 0. An exposure that takes one value over the units with a fitted
#' mean is refused with the same class under `numerator = "marginal"`.
#'
#' Every family `.density` accepts works, a kernel density included, because
#' the weights read the densities only at the observed doses. Both numerators
#' work: `numerator = "integrated"` reads \eqn{f_A} from the averaged
#' conditional density, interpolated at each dose, as `wt_ate()` does. The
#' weights are never stabilized, and `stabilize` is not an argument.
#'
#' These weights are not overlap weights for one population, and the estimate
#' they give needs care:
#'
#' * The population they target is different at every dose. At dose \eqn{a},
#'   a value \eqn{x} of the covariates counts in proportion to its share of the
#'   study population times
#'   \eqn{f_{A|X}(a \mid x) f_A(a) / (f_{A|X}(a \mid x) + f_A(a))}. That
#'   factor is at most the smaller of the two densities and at least half of
#'   it, so the mix of covariates changes with the dose.
#' * A difference between two doses, or a slope, therefore mixes the effect of
#'   the dose with the change in population between them.
#' * The exposure and the covariates are still associated in the weighted
#'   sample whenever the covariates predict the exposure. A weighted
#'   correlation or a balance table for these weights will then report
#'   imbalance. That imbalance is there by design and is not a fault in the
#'   weights or the dose model.
#' * These weights adjust for the covariates only in part. At each dose, the
#'   population they describe is between the study population and the units who
#'   received that dose: about halfway when the covariates predict little of the
#'   dose, and closer to the units who received it when they predict more. The
#'   curve fit with these weights is therefore usually between the curve fit
#'   with `wt_ato()` weights and the unweighted curve, and part of the
#'   confounding is left in it. In the simulated example in
#'   `vignette("propensity")`, where the dose model explains about a third of
#'   the dose's variance, it keeps about two thirds of the difference between
#'   those two curves.
#' * When overlap is poor, these weights are spread over more of the units than
#'   `wt_ato()` weights are. Fit the same curve with both and report both. A gap
#'   between the two curves is expected when the covariates that predict the
#'   dose also predict the outcome, at any degree of overlap, so it is not by
#'   itself a sign of poor overlap. To judge overlap, check the effective sample
#'   size that `wt_ato()` reports. [ipw()] computes intervals for both, and
#'   **Continuous propensity score models** there says what simulations show
#'   about them.
#'
#' A dose model trimmed with [ps_trim()] is refused, refit or not. The weight
#' needs densities the trim cut off, which are not estimated. The error has
#' class `propensity_tilt_modified_error`. Truncated and calibrated scores are
#' refused as they are for `wt_ate()`, and [wt_joint()] refuses these weights as
#' a component. An exposure or a fitted mean missing for every unit, or no unit
#' with both, is refused with an error of class
#' `propensity_tilt_exposure_error`. A binary or categorical exposure, whether
#' named in `exposure_type` or detected, is refused with an error of class
#' `causalgenerics_unsupported_exposure_type`, and a binomial model of the
#' exposure with one of class `propensity_method_error`, before its exposure is
#' read.
#'
#' ### Categorical exposures
#'
#' For \eqn{K}-level treatments, weights take the tilting-function form
#' \eqn{w_i = h(\mathbf{e}_i) / e_{i,Z_i}}, where \eqn{e_{i,Z_i}} is the
#' propensity for unit \eqn{i}'s observed level and \eqn{h(\cdot)} depends
#' on the estimand:
#'
#' - **ATE**: \eqn{h(\mathbf{e}) = 1}
#' - **ATT**: \eqn{h(\mathbf{e}) = e_{\text{focal}}}
#' - **ATU**: \eqn{h(\mathbf{e}) = 1 - e_{\text{focal}}}
#' - **ATM**: \eqn{h(\mathbf{e}) = \min(e_1, \ldots, e_K)}
#' - **ATO**: \eqn{h(\mathbf{e}) = \bigl(\sum_k 1/e_k\bigr)^{-1}}
#' - **Entropy**: \eqn{h(\mathbf{e}) = -\sum_k e_k \log(e_k)}
#'
#' @param .propensity Propensity scores, or for a continuous exposure the
#'   fitted conditional means of the exposure, in one of several forms:
#'   * A **numeric vector** of predicted probabilities for a binary exposure,
#'     or of fitted conditional means for a continuous one.
#'   * A **data frame** or **matrix** with one column per exposure level. Both
#'     shapes are read the same way, for categorical exposures and for binary
#'     ones alike, including the choice of column described under
#'     `.propensity_col`. That argument is itself a formal of the data frame
#'     methods only, so selecting a column by name means passing a data frame.
#'     A frame of probabilities predicted from a fitted tidymodels
#'     classification model has its columns named `.pred_<level>`, and the
#'     level a column holds is read from the part of the name after that
#'     prefix. A frame holding a `.pred_class` column, which the same models
#'     return when no prediction type is named, carries predicted levels rather
#'     than probabilities and is refused with an error of class
#'     `propensity_df_class_column_error`.
#'   * A fitted **propensity score model** -- fitted values are extracted
#'     automatically. For a binary exposure that is a [glm()] fit with
#'     [binomial()] or `quasibinomial()`, or a random-effects model fit with
#'     [lme4::glmer()] and [binomial()], whose fitted values are the
#'     cluster-specific probabilities that include each cluster's predicted
#'     random effects. An [lme4::glmer()] fit is read for a binary exposure
#'     only: one of another family is an error of class
#'     `propensity_model_family_error`; naming another exposure type for it,
#'     or a binomial fit whose response is detected as other than binary under
#'     `exposure_type = "auto"`, is an error of class
#'     `causalgenerics_unsupported_exposure_type`; and an [lme4::lmer()] fit
#'     has no method, an error of class `propensity_method_error`. [ipw()] has
#'     no standard error for weights from a random-effects model; see
#'     **Clustered data** there. A within-cluster model fit with
#'     [within_logit()] is read by every function here but `wt_cens()`; its
#'     fitted values are each unit's probability of exposure given its
#'     covariates and its cluster's count of exposed units, and a unit of a
#'     cluster in which every unit has the same exposure has none, so its
#'     weight is missing. For a
#'     continuous exposure, which
#'     `wt_ate()`, `wt_ato()`, and `wt_cens()` accept, it is a
#'     model of the conditional mean: [lm()], a [glm()] fit with [gaussian()]
#'     under any of its links, an [mgcv::gam()] fit with [gaussian()], or a
#'     [MASS::rlm()]. For a categorical exposure it is an [nnet::multinom()],
#'     whose fitted values hold the probability of every level; a multinomial
#'     fit of two levels reports a single probability and is read as a model of
#'     a binary exposure. Handing one exposure type a model of another, or a
#'     family whose spread changes with its fitted values, is an error of class
#'     `propensity_model_family_error`. The one exception is the multinomial
#'     fit, which offers no continuous type at all, so naming one for it is an
#'     error of class `causalgenerics_unsupported_exposure_type`. See
#'     **Exposure types** and **Continuous exposures** in Details.
#'   * A modified propensity score created by [ps_trim()], [ps_trunc()],
#'     [ps_refit()], or [ps_calibrate()].
#'
#'   For a binary exposure, `.propensity` is the probability of the focal
#'   level, so a numeric vector must be supplied on the scale of whichever
#'   level `.focal_level` or `.reference_level` resolves to. The model methods
#'   derive it from the fitted values, which give the probability of the
#'   response's second level, and subtract them from one when the resolved
#'   focal level is the first level instead. A data frame or matrix reduces to
#'   a single column, read on the same scale; see `.propensity_col` for how
#'   that column is chosen. A matrix reduces by those same rules, but
#'   `.propensity_col` belongs to the data frame methods alone, so a matrix
#'   whose column you want to name has to be converted with `as.data.frame()`
#'   first.
#'
#'   For a continuous exposure, `.propensity` is the conditional mean of the
#'   exposure. A data frame of a single column is read as that mean; a data
#'   frame of several columns is refused with an error of class
#'   `propensity_df_ambiguous_column_error` unless `.propensity_col` names the
#'   column to read, since a continuous exposure has no levels the columns
#'   could be matched against.
#' @param .exposure The exposure (treatment) variable. For binary exposures, a
#'   numeric 0/1 vector, logical, or two-level factor. For categorical
#'   exposures, a factor or character vector. For continuous exposures, a
#'   numeric vector. Optional when `.propensity` is a fitted model, in which
#'   case it is the model's response. Missing values are not counted as a level
#'   of their own,
#'   and are carried through to the weights as missing.
#' @param exposure_type The exposure type: `"auto"` (the default),
#'   `"binary"`, `"categorical"`, or `"continuous"`. With `"auto"` the type is
#'   detected from `.exposure`. Only `wt_ate()`, `wt_ato()`, `wt_cens()`, and
#'   `wt_dose_overlap()` support continuous exposures, `wt_cens()` does not
#'   support categorical ones, and `wt_dose_overlap()` supports a continuous
#'   exposure alone, so it takes `"auto"` or `"continuous"`; see **Exposure
#'   types** in Details. An unsupported type, whether named or detected, is an
#'   error of class `causalgenerics_unsupported_exposure_type`. A fitted [lm()]
#'   passed to a weight function other than these four is refused before its
#'   exposure is read, with an error of class `propensity_method_error`.
#'
#'   Detection reads a numeric exposure as categorical when it has fewer
#'   distinct values than a fifth of its length, so a dose that is rounded or
#'   heaped usually needs `exposure_type = "continuous"`.
#' @param .sigma The residual scale of the conditional density for continuous
#'   exposures: a single number applied to every unit, or one for each
#'   observation (e.g., `influence(model)$sigma`). Optional: with none
#'   supplied, including when `.propensity` is a fitted model, the scale is
#'   estimated from the residuals of `.exposure` around `.propensity`, by the
#'   pooled root mean square unless the family estimates a scale of its own.
#'
#'   The two shapes differ downstream. A single number is a constant the
#'   weights can be rebuilt from, so it is recorded in `density_meta()` as
#'   `sigma_value`, and [ipw()] reads it as a scale held fixed, propagating
#'   none of its uncertainty. A scale supplied for each observation is a
#'   function of the data that nothing rebuilds, so the record holds where it
#'   came from and nothing more, and [ipw()] refuses such weights; see
#'   **Continuous exposures** in Details.
#'
#'   A dose model trimmed with [ps_trim()] holds the scale its trim was read
#'   at, and weights built from it are read at that scale, which
#'   `density_meta()` records as `sigma_value` as well. A `.sigma` supplied
#'   with such a trim would be a second scale for the same density and is
#'   refused with an error of class `propensity_sigma_error`.
#'
#'   `.sigma` applies only to continuous exposures and must be numeric. A value
#'   missing for some observations but not all leaves those observations'
#'   weights missing, the way a missing score does; every other value must be
#'   positive and finite. A `.sigma` of another type, one supplied for another
#'   exposure type, one missing for every observation, and one holding a `NaN`
#'   or a value at or below zero or without a bound are refused with an error of
#'   class `propensity_sigma_error`. In `wt_ate()` and `wt_cens()` it is the
#'   third argument, so a value meant for `exposure_type` and supplied without
#'   a name arrives here: name `exposure_type` when you supply it. In
#'   `wt_ato()` and `wt_dose_overlap()` it comes after `...` and can only be
#'   supplied by name. A
#'   `.sigma` together with a density built with `sigma_method = "mle"`, which
#'   estimates the scale from the residuals, are two instructions about the same
#'   quantity and are refused with an error of class
#'   `propensity_density_error`.
#' @param .density The family of the conditional density for continuous
#'   exposures, described under **Continuous exposures** in Details. One of the
#'   strings `"normal"` (the default), `"laplace"`, or `"kernel"`; a
#'   specification built by [dens_normal()], [dens_laplace()], [dens_t()],
#'   [dens_kernel()], or [dens_fn()]; or a bare function of the standardized
#'   residual, which is wrapped with [dens_fn()].
#'
#'   A function is called on the whole vector of standardized residuals at once
#'   rather than on one residual at a time, and is called a second time for the
#'   numerator: on the standardized exposure under the marginal numerator, on
#'   the residuals around the numerator model's fitted means under a numerator
#'   model, and under `numerator = "integrated"` on the standardized grid,
#'   which holds 50 values for each unit. Each call must return one finite,
#'   non-negative value for each value it was given, not every one of them
#'   zero. Anything else is refused with an error of class
#'   `propensity_density_error`, which is also what a family other than the
#'   default gets for a binary or categorical exposure, whose weights are not
#'   built from densities. The default is accepted for every exposure type and
#'   ignored outside a continuous one.
#'
#'   `.density` comes after `...` and so can only be supplied by name. The
#'   family the weights were built from is recorded on the result and read back
#'   with [density_meta()].
#'
#'   Weights built from a dose model trimmed with [ps_trim()] are read under the
#'   family the trim recorded, whatever the default says. A `.density` that
#'   names another family, other parameters, or another `sigma_method` is
#'   refused with an error of class `propensity_density_error`.
#'
#'   `wt_ato()` refuses a kernel density for a continuous exposure, with an
#'   error of class `propensity_tilt_kernel_error`; see **Overlap weights for a
#'   continuous exposure** in Details. `wt_dose_overlap()` accepts every
#'   family, a kernel density included.
#' @param numerator How the marginal density that stabilizes a continuous
#'   exposure's weights is estimated:
#'   * `"marginal"`, the default, reads the family `.density` names at the mean
#'     of `.exposure` and at the scale the same estimator gives for the
#'     exposure's deviations from that mean, both computed over the rows the
#'     propensity model kept.
#'   * `"integrated"` averages the conditional densities of the units at each
#'     point of a grid spanning `.exposure`, then interpolates that average at
#'     each observed exposure.
#'
#'   See **Stabilization** in Details. `"integrated"` describes a continuous
#'   exposure alone, and needs a conditional density to marginalize: it is
#'   refused with an error of class `propensity_numerator_error` for a binary
#'   or categorical exposure, with `stabilize = FALSE`, with a
#'   `stabilization_score`, with a numerator model supplied to `stabilize`, and
#'   with any `.sigma`. The default is accepted for every exposure type and
#'   ignored outside a continuous one.
#'
#'   `numerator` comes after `...` and so can only be supplied by name. The
#'   numerator the weights were built from is recorded on the result and read
#'   back with [density_meta()].
#'
#'   `wt_ato()` reads the marginal density in the tilt as well as in the
#'   weight, and for a continuous exposure supports both. Under `"integrated"`
#'   it reads the exact average inside the tilt integral and the interpolated
#'   one at each unit's own dose, and it refuses `alpha = 0` with an error of
#'   class `propensity_tilt_divergent_error`. `wt_dose_overlap()` reads the
#'   marginal density in the weight alone and supports both. Both refuse
#'   `"integrated"` with any `.sigma`, as `wt_ate()` does.
#' @param alpha For `wt_ato()` with a continuous exposure, the trimming level
#'   of the dose range: a single number at least 0 and less than 0.5. The range
#'   runs from the `alpha` to the `1 - alpha` quantile of `.exposure`, and units
#'   outside it have a weight of 0. The default, 0.01, keeps 98% of the doses.
#'   `alpha` is part of the estimand, so report it with the estimate. `0` asks
#'   for no trimming, which is refused when the tilt does not exist over every
#'   dose. See **Overlap weights for a continuous exposure** in Details.
#'
#'   Any other value is refused with an error of class
#'   `propensity_tilt_alpha_error`, as is a value other than the default for a
#'   binary or categorical exposure, which has no dose range.
#' @param .treated `r lifecycle::badge("deprecated")` Use `.focal_level` instead.
#' @param .untreated `r lifecycle::badge("deprecated")` Use `.reference_level` instead.
#' @param .focal_level The value of `.exposure` representing the focal
#'   (treated) group. Every binary coding honors it: 0/1 numeric, logical,
#'   two-level factor, and two-level character exposures are all coded with the
#'   named level as focal, and a level the exposure never takes is an error.
#'   With no level named, a binary exposure defaults to its higher level, which
#'   is `1` for a 0/1 exposure, `TRUE` for a logical one, and the second of the
#'   two levels a factor or character exposure takes. Levels a factor declares
#'   but never takes are not candidates. Naming any other level reverses the
#'   coding, so `.propensity` must then hold the probability of the named
#'   level. Required for `wt_att()` and `wt_atu()` with categorical exposures.
#' @param .reference_level The value of `.exposure` representing the reference
#'   (control) group. For a binary exposure, naming it makes the exposure's
#'   other level focal, with the same consequence for `.propensity`, and a
#'   level the exposure never takes is an error. Automatically detected if not
#'   supplied.
#' @param ... These dots are for future extensions and must be empty.
#' @param stabilize Whether to multiply the weights by an estimate of the
#'   marginal probability of the exposure a unit took (binary or categorical) or
#'   of its density (continuous), and what that estimate is. It takes one of
#'   three forms:
#'
#'   * A logical or `NULL`. `TRUE` stabilizes the weights and `FALSE` leaves
#'     them unstabilized. `NULL`, the default, reads the answer from the
#'     exposure type: a continuous exposure is stabilized, and a binary or
#'     categorical exposure is not. Unstabilized weights for a continuous
#'     exposure are built, with an informational message that they are not
#'     recommended; `options(propensity.quiet = TRUE)` silences it.
#'   * A fitted model of the exposure, which stabilizes the weights on what that
#'     model estimates rather than on the marginal probability or density of the
#'     exposure.
#'
#'     For a binary exposure the model is a [binomial()] fit and the numerator
#'     is its fitted probability of the level each unit took, so the weights
#'     are \eqn{P(A = a_i \mid V_i) / f(a_i \mid X_i)} for the variables
#'     \eqn{V} the numerator model reads. For a continuous exposure the
#'     numerator is the family `.density` names, read at the model's fitted mean
#'     and at the scale the same estimator gives for the model's own residuals,
#'     so the weights are \eqn{f(A \mid V) / f(A \mid X)}. For a categorical
#'     exposure the model is an [nnet::multinom()] fit and the numerator is its
#'     fitted probability of the level each unit took, read from the column
#'     named for that level, so the weights are
#'     \eqn{P(Z = z_i \mid V_i) / f(z_i \mid X_i)}. The
#'     multinomial fit has to report a probability for every level the exposure
#'     has, matched by name rather than by position.
#'
#'     The model is recorded on the result, where [numerator_model()] reads it
#'     back, and [ipw()] estimates it alongside everything else so that the
#'     standard errors account for it having been fitted, whichever type the
#'     exposure is: a categorical exposure's multinomial score is stacked there
#'     the way a binary exposure's binomial one is. Conditioning the numerator
#'     on \eqn{V} changes what is estimated unless the model the estimates are
#'     read from also reads \eqn{V}; see **Stabilization** in Details.
#'
#'     Any [lm()], or anything built on one, is read this way, as is an
#'     [nnet::multinom()]. The model is held to the exposure: a fit whose spread
#'     changes with its fitted values, or a model of a conditional mean where a
#'     probability is needed, is refused with `propensity_model_family_error`,
#'     which is also what a model of a dose handed to a binary exposure, a
#'     [binomial()] model handed to a dose, a multinomial fit handed either of
#'     them, and a fit reporting some other set of levels than the exposure's
#'     are refused with. A model supplied together with `stabilization_score`
#'     or `numerator = "integrated"` is `propensity_numerator_error`. So is a
#'     model fit with case `weights`, which estimates the numerator in a
#'     reweighted sample rather than in the one the weights are being built
#'     for. A model with a fitted value for some other set of observations is
#'     `propensity_length_error`. That check counts the fitted values rather
#'     than reading which rows they came from, so a model fit to another dataset
#'     of the same length passes it: fit the numerator model on the data the
#'     weights are being built for.
#'
#'   Anything else is refused with an error of class
#'   `propensity_stabilize_error`. Stabilization is only supported by
#'   `wt_ate()` and `wt_cens()`, since the other estimands' weights already
#'   carry a tilting function where the numerator would go and stabilizing them
#'   would move the population they target rather than their variance. See
#'   **Stabilization** in Details.
#' @param stabilization_score Optional stabilization multiplier to use instead
#'   of the default described under **Stabilization**: the marginal mean of
#'   `.exposure`, or for a continuous exposure its marginal density in the
#'   family `.density` names.
#'   Either a single value
#'   applied to every weight or a numeric vector holding one value per
#'   observation, which is multiplied into the weights observation by
#'   observation. Every value must be positive and finite, and any other length
#'   or value is refused with an error of class
#'   `propensity_stabilization_score_error`. A per-observation score is recorded
#'   on the result in the order of the units: subsetting with `[` subsets it
#'   with the weights, elementwise arithmetic keeps it, and any other operation
#'   that changes the length of the weights drops it with a warning, since the
#'   score may no longer line up with them; see [psw]. Ignored when
#'   stabilization is off, whether because `stabilize` is `FALSE` or because
#'   the exposure type resolves the default that way.
#' @param .propensity_col Column to use when `.propensity` is a data frame
#'   with a binary or continuous exposure. Accepts a column name (quoted or
#'   unquoted) or numeric index. For a binary exposure the selected column is
#'   read as the probability of the resolved focal level; for a continuous one
#'   it is read as the conditional mean of the exposure.
#'
#'   With no column named and a binary exposure, the exposure's levels drive
#'   the choice. When the data frame has a column named for every level of
#'   `.exposure`, the column named for the resolved focal level is used,
#'   wherever it sits in the frame. Columns named `.pred_<level>`, the shape a
#'   fitted tidymodels classification model predicts probabilities in, are
#'   matched by the level after the prefix. Otherwise the second column is
#'   used, or the only column when the frame has just one. Falling back to
#'   position after `.focal_level` or `.reference_level` was supplied warns and
#'   reports the column used, since the named level could not be matched to a
#'   column; the fallback is silent when no level was named and when the frame
#'   has a single column.
#'
#'   With no column named and a continuous exposure, a frame of a single column
#'   is read as the conditional mean, and a frame of several columns is refused
#'   with an error of class `propensity_df_ambiguous_column_error`. There are no
#'   levels to read the names against, so nothing distinguishes one column of
#'   conditional means from another and there is no position worth trusting.
#'
#'   Ignored for categorical exposures, where all columns are used.
#'
#' @return A [`psw`] vector (a double vector with class `psw`) carrying
#'   these attributes:
#'   - `estimand`: character, e.g. `"ate"`, `"att"`, `"uncensored"`,
#'     `"dose_overlap"`.
#'   - `stabilized`: logical, whether stabilization was applied.
#'   - `stabilization_score`: double, the user-supplied stabilization score
#'     (one value, or one per observation), or `NULL` if none was supplied.
#'   - `trimmed`: logical, whether the propensity scores were trimmed.
#'   - `truncated`: logical, whether the propensity scores were truncated.
#'   - `calibrated`: logical, whether the propensity scores were calibrated.
#'   - `exposure_type`: character, the type of exposure the weights were built
#'     for, read back with [exposure_type()].
#'   - `density_meta`: for a continuous exposure, the record of how the
#'     weights were built from densities: the density family, the numerator
#'     that stabilized the weights (or `"none"`), where the residual scale came
#'     from, the single scale they were read at when there was one, and any
#'     numerator model. Overlap weights from `wt_ato()` also record the
#'     trimming level, the dose range, the number of units outside it, and the
#'     largest log tilt inside it; those from `wt_dose_overlap()` record the
#'     numerator they read, although they are not stabilized. Read back with
#'     [density_meta()]. `NULL` for a binary or categorical exposure.
#'   - `numerator_model`: for a binary or categorical exposure, the model
#'     supplied to `stabilize`, or `NULL`. Read back with [numerator_model()],
#'     which also reads a continuous exposure's model out of the density
#'     record.
#'
#' @examples
#' # -- Binary exposure, numeric propensity scores ----------------------
#' set.seed(123)
#' ps <- runif(100, 0.1, 0.9)
#' trt <- rbinom(100, 1, ps)
#'
#' wt_ate(ps, trt)
#' wt_att(ps, trt)
#' wt_atu(ps, trt)
#' wt_atc(ps, trt) # an alias of wt_atu()
#' wt_atm(ps, trt)
#' wt_ato(ps, trt)
#' wt_entropy(ps, trt)
#'
#' # Stabilized ATE weights, multiplied by the marginal treatment probabilities
#' wt_ate(ps, trt, stabilize = TRUE)
#'
#' # Inspect the result
#' w <- wt_ate(ps, trt)
#' estimand(w)
#' summary(w)
#'
#' # -- Overlap-focused estimands handle extreme PS better --------------
#' ps_extreme <- c(0.01, 0.02, 0.98, 0.99, rep(0.5, 4))
#' trt_extreme <- c(0, 0, 1, 1, 0, 1, 0, 1)
#'
#' max(wt_ate(ps_extreme, trt_extreme))
#' max(wt_ato(ps_extreme, trt_extreme))
#'
#' # -- From a fitted GLM -----------------------------------------------
#' x1 <- rnorm(100)
#' x2 <- rnorm(100)
#' trt2 <- rbinom(100, 1, plogis(0.5 * x1 + 0.3 * x2))
#' ps_model <- glm(trt2 ~ x1 + x2, family = binomial)
#'
#' # Exposure is extracted from the model automatically
#' wt_ate(ps_model)
#'
#' # -- Continuous exposure from a fitted model -------------------------
#' dose <- 1 + 0.5 * x1 - 0.3 * x2 + rnorm(100)
#' dose_model <- lm(dose ~ x1 + x2)
#'
#' # The exposure is read from the model, and the weights are stabilized, the
#' # default for a continuous exposure
#' w_dose <- wt_ate(dose_model)
#'
#' # A tail heavier than the normal's can hold down the weight of a unit whose
#' # dose the model fits poorly
#' wt_ate(dose_model, .density = dens_t(df = 4))
#'
#' # The stabilizing numerator can average the conditional density over the
#' # units instead of reading the same family at the exposure's own moments
#' w_int <- wt_ate(
#'   dose_model,
#'   .density = dens_t(df = 4),
#'   numerator = "integrated"
#' )
#'
#' # It can also be the conditional density a second model estimates, which is
#' # useful when the outcome model also includes the variables that model
#' # conditions on
#' num_model <- lm(dose ~ x1)
#' w_cond <- wt_ate(dose_model, stabilize = num_model)
#'
#' # Overlap weights for the dose, over the doses between its 0.01 and 0.99
#' # quantiles; units outside that range have a weight of 0
#' wt_ato(dose_model)
#'
#' # Bounded overlap weights, at most 1 for every unit, for a population that
#' # differs at every dose
#' w_bounded <- wt_dose_overlap(dose_model)
#' range(w_bounded)
#'
#' # What each set of weights records about how it was built
#' density_meta(w_dose)
#' density_meta(w_int)
#' density_meta(w_cond)
#'
#' # -- Data frame input ------------------------------------------------
#' ps_df <- data.frame(
#'   control = c(0.9, 0.7, 0.3, 0.1),
#'   treated = c(0.1, 0.3, 0.7, 0.9)
#' )
#' exposure <- c(0, 0, 1, 1)
#' wt_ate(ps_df, exposure)
#' wt_ate(ps_df, exposure, .propensity_col = "treated")
#'
#' # -- Censoring weights -----------------------------------------------
#' # cens_ps is the probability of being censored, and cens_ind is 1 for the
#' # units that were censored, which get a weight of 0
#' cens_ps <- runif(50, 0.05, 0.4)
#' cens_ind <- rbinom(50, 1, cens_ps)
#' wt_cens(cens_ps, cens_ind)
#' estimand(wt_cens(cens_ps, cens_ind))  # "uncensored"
#'
#' # A factor indicator names its censored level with `.focal_level`; here
#' # "lost" is the first level, so without it "kept" would be read as censored
#' cens_status <- factor(
#'   ifelse(cens_ind == 1, "lost", "kept"),
#'   levels = c("lost", "kept")
#' )
#' wt_cens(cens_ps, cens_status, .focal_level = "lost")
#'
#' @examplesIf requireNamespace("nnet", quietly = TRUE)
#' # -- Categorical exposure from a multinomial fit ---------------------
#' set.seed(5)
#' x3 <- rnorm(100)
#' dose_level <- factor(sample(c("low", "mid", "high"), 100, replace = TRUE))
#' cat_model <- nnet::multinom(dose_level ~ x3, trace = FALSE)
#'
#' # The fit reports one probability per level, and the exposure and its level
#' # order are read from the model
#' wt_ate(cat_model)
#'
#' # The same weights from the fitted matrix, which needs the exposure and its
#' # type supplied
#' ps_mat <- predict(cat_model, type = "probs")
#' wt_ate(ps_mat, dose_level, exposure_type = "categorical")
#'
#' # Stabilized, multiplied by the share of units at each level
#' wt_ate(ps_mat, dose_level, exposure_type = "categorical", stabilize = TRUE)
#'
#' # A multinomial model of the exposure on a modifier stabilizes the weights on
#' # the probability of the level each unit took given that modifier
#' v <- rbinom(100, 1, 0.5)
#' cat_num_model <- nnet::multinom(dose_level ~ v, trace = FALSE)
#' w_cat <- wt_ate(cat_model, stabilize = cat_num_model)
#' numerator_model(w_cat)
#'
#' @references
#' Barrett, M., D'Agostino McGowan, L., & Gerke, T. *Causal Inference in R*.
#' \url{https://www.r-causal.org/}
#'
#' Rosenbaum, P. R., & Rubin, D. B. (1983). The central role of the propensity
#' score in observational studies for causal effects. *Biometrika*, 70(1),
#' 41--55.
#'
#' Li, L., & Greene, T. (2013). A weighting analogue to pair matching in
#' propensity score analysis. *The International Journal of Biostatistics*,
#' 9(2), 215--234. (ATM weights)
#'
#' Li, F., Morgan, K. L., & Zaslavsky, A. M. (2018). Balancing covariates via
#' propensity score weighting. *Journal of the American Statistical
#' Association*, 113(521), 390--400. (ATO weights)
#'
#' Li, F., & Li, F. (2019). Propensity score weighting for causal inference
#' with multiple treatments. *The Annals of Applied Statistics*, 13(4),
#' 2389--2415. (Overlap weights for a categorical exposure)
#'
#' Zhou, Y., Matsouaka, R. A., & Thomas, L. (2020). Propensity score weighting
#' under limited overlap and model misspecification. *Statistical Methods in
#' Medical Research*, 29(12), 3721--3756. (Entropy weights)
#'
#' Hirano, K., & Imbens, G. W. (2004). The propensity score with continuous
#' treatments. In *Applied Bayesian Modeling and Causal Inference from
#' Incomplete-Data Perspectives* (pp. 73--84).
#'
#' Robins, J. M., Hernán, M. A., & Brumback, B. (2000). Marginal structural
#' models and causal inference in epidemiology. *Epidemiology*, 11(5),
#' 550--560. (Stabilized weights and the conditional numerator)
#'
#' Cole, S. R., & Hernán, M. A. (2008). Constructing inverse probability weights
#' for marginal structural models. *American Journal of Epidemiology*, 168(6),
#' 656--664. (Numerator covariates in the weighted model)
#'
#' Hernán, M. A., & Robins, J. M. (2020). *Causal Inference: What If*. Chapman &
#' Hall/CRC. (Chapter 12, stabilized weights and the conditional numerator)
#'
#' Imbens, G. W. (2000). The role of the propensity score in estimating
#' dose-response functions. *Biometrika*, 87(3), 706--710. (Generalized
#' propensity score of a multi-valued exposure)
#'
#' Feng, P., Zhou, X.-H., Zou, Q.-M., Fan, M.-Y., & Li, X.-S. (2012).
#' Generalized propensity score for estimating the average treatment effect of
#' multiple treatments. *Statistics in Medicine*, 31(7), 681--697.
#'
#' van der Wal, W. M., & Geskus, R. B. (2011). ipw: An R package for inverse
#' probability weighting. *Journal of Statistical Software*, 43(13), 1--23.
#' (Multinomial numerator model for a multi-valued exposure)
#'
#' Naimi, A. I., Moodie, E. E. M., Auger, N., & Kaufman, J. S. (2014).
#' Constructing inverse probability weights for continuous exposures: a
#' comparison of methods. *Epidemiology*, 25(2), 292--299.
#'
#' Austin, P. C., & Stuart, E. A. (2015). Moving towards best practice when
#' using inverse probability of treatment weighting (IPTW). *Statistics in
#' Medicine*, 34(28), 3661--3679.
#'
#' Greifer, N. *WeightIt: Weighting for Covariate Balance in Observational
#' Studies*. R package.
#' \url{https://CRAN.R-project.org/package=WeightIt} (the integrated
#' numerator, which WeightIt has computed for continuous treatments since
#' version 2.0.0)
#'
#' @seealso
#' * [psw()] for the returned weight vector class.
#' * [ps_trim()], [ps_trunc()], [ps_refit()], and [ps_calibrate()] for
#'   modifying propensity scores before weighting.
#' * [ipw()] for inverse-probability-weighted estimation of causal effects.
#' * [ps_tilt()] for the tilting function each weight divides by the propensity
#'   score of the received exposure level, which also standardizes a
#'   g-computation estimate to the same target population.
#'
#' @export
wt_ate <- function(
  .propensity,
  .exposure,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL
) {
  UseMethod("wt_ate")
}

#' @export
wt_ate.default <- function(
  .propensity,
  .exposure,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL
) {
  abort_no_method(.propensity)
}

#' @export
wt_ate.numeric <- function(
  .propensity,
  .exposure,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env(),
  user_env = rlang::caller_env(),
  sigma_source = NULL
) {
  check_call_arg(call)
  rlang::check_dots_empty(call = call)

  # Handle deprecation
  focal_params <- handle_focal_deprecation(
    .focal_level,
    .reference_level,
    .treated,
    .untreated,
    "wt_ate",
    user_env = user_env
  )
  .focal_level <- focal_params$.focal_level
  .reference_level <- focal_params$.reference_level
  check_focal_levels(.focal_level, .reference_level, call = call)

  exposure_type <- causalgenerics::match_exposure_type(
    exposure_type,
    .exposure,
    announce = !be_quiet(),
    call = call
  )

  # The default for `stabilize` is read from the exposure type, so it can only
  # be resolved once the type is known. Every other route funnels through this
  # method and forwards `stabilize` unchanged, so this is the single place the
  # per-type default is decided, and the single place a fitted numerator model
  # is read out of the argument that carries it.
  numerator_model <- as_numerator_model(stabilize)
  stabilize <- resolve_stabilize(stabilize, exposure_type, call = call)

  check_sigma(.sigma, exposure_type, length(.exposure), call = call)

  # The density is resolved once, here, for every route: the model, data frame,
  # and modified-score methods all funnel through this one, and `wt_cens()`
  # reaches the continuous formula through it as well. The numerator is resolved
  # in the same place and for the same reason.
  .density <- as_density_spec(.density, arg = ".density", call = call)
  check_density_arg(.density, exposure_type, call = call)

  # `sigma_source` says the spread in `.sigma` is one a trimming record holds
  # rather than one the caller wrote, and names how the record came by it. The
  # two checks below exist to keep a caller's spread from replacing the one the
  # family estimates, so a recorded spread, which is the family's own or one the
  # caller fixed when trimming, is not held to them.
  sigma_from_record <- !is.null(sigma_source)
  if (!sigma_from_record) {
    check_sigma_method(.sigma, .density, call = call)
  }

  numerator <- rlang::arg_match(numerator, error_call = call)
  check_numerator(
    numerator,
    exposure_type,
    stabilize = stabilize,
    stabilization_score = stabilization_score,
    .sigma = if (!sigma_from_record) .sigma,
    numerator_model = numerator_model,
    call = call
  )
  check_numerator_model(
    numerator_model,
    exposure_type,
    n = length(.exposure),
    stabilization_score = stabilization_score,
    call = call
  )

  # A continuous exposure is weighted from one conditional mean for each unit,
  # so a `.propensity` holding more than one of them is refused before the
  # lengths are compared. `check_lengths_match()` reads a matrix by its rows, so
  # a matrix with a row for each unit passes it, and the conditional density is
  # then evaluated over every cell rather than over one mean for each unit.
  if (exposure_type == "continuous") {
    .propensity <- check_continuous_ps_shape(.propensity, call = call)
  }

  # The exposure supplies the number of observations the score is checked
  # against, so a `.propensity` of a different length has to be caught first.
  # Otherwise a score that matches `.propensity` is reported against the
  # exposure's count, which describes the score rather than the mismatch that
  # made it wrong. The categorical route checks the two lengths against each
  # other in `calculate_categorical_weights()`.
  if (exposure_type %in% c("binary", "continuous")) {
    check_lengths_match(.propensity, .exposure, call = call)
  }

  # The score is checked again by `psw()`, which is the choke point for every
  # route that records one. It is checked here as well because the formulas
  # below multiply it into the weights first, and a length that neither matches
  # nor divides them recycles under a base R warning before the constructor is
  # reached. A score is only checked when it is used; `stabilize = FALSE`
  # ignores it, as documented.
  if (isTRUE(stabilize)) {
    stabilization_score <- check_stabilization_score(
      stabilization_score,
      length(.exposure),
      call = call
    )
  }

  if (exposure_type == "binary") {
    .propensity <- resolve_binary_propensity(
      .propensity,
      .exposure = .exposure,
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      call = call
    )
    check_ps_range(.propensity, call = call)
    wts <- ate_binary(
      .propensity = .propensity,
      .exposure = .exposure,
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      stabilize = stabilize,
      stabilization_score = stabilization_score,
      numerator_model = numerator_model,
      call = call
    )
  } else if (exposure_type == "continuous") {
    wts <- ate_continuous(
      .propensity = .propensity,
      .exposure = .exposure,
      .sigma = .sigma,
      .density = .density,
      numerator = numerator,
      numerator_model = numerator_model,
      stabilize = stabilize,
      stabilization_score = stabilization_score,
      sigma_source = sigma_source,
      call = call
    )
  } else {
    # For categorical, let calculate_categorical_weights handle all validation
    # including the more specific matrix checks
    wts <- calculate_categorical_weights(
      ps_matrix = .propensity,
      .exposure = .exposure,
      estimand = "ate",
      .focal_level = NULL,
      stabilize = stabilize,
      stabilization_score = stabilization_score,
      numerator_model = numerator_model,
      call = call
    )
  }

  # Create psw object with appropriate attributes. The stabilization score is
  # only recorded when the user supplied one and stabilization is on; the
  # default marginal stabilizer stores nothing so downstream code can tell the
  # cases apart.
  psw_obj <- psw(
    wts,
    "ate",
    stabilized = isTRUE(stabilize),
    stabilization_score = if (isTRUE(stabilize)) stabilization_score else NULL
  )

  # Preserve categorical attributes if they exist
  psw_obj <- preserve_categorical_attrs(psw_obj, wts, exposure_type)

  record_exposure_attrs(psw_obj, wts, exposure_type)
}

#' @export
#' @rdname wt_ate
wt_ate.data.frame <- function(
  .propensity,
  .exposure,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .propensity_col = NULL,
  .treated = NULL,
  .untreated = NULL
) {
  col_quo <- rlang::enquo(.propensity_col)
  handle_data_frame_weight_calculation(
    weight_fn_numeric = wt_ate.numeric,
    fn_name = "wt_ate",
    .propensity = .propensity,
    .exposure = .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical", "continuous"),
    .propensity_col_quo = col_quo,
    .sigma = .sigma,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    stabilize = stabilize,
    stabilization_score = stabilization_score,
    .density = .density,
    density_supplied = !missing(.density),
    numerator = numerator,
    .treated = .treated,
    .untreated = .untreated,
    ...
  )
}

#' @export
wt_ate.glm <- function(
  .propensity,
  .exposure = NULL,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- prepare_model_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical", "continuous"),
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_ate",
    call = call
  )

  # Call the numeric method
  wt_ate.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    .sigma = .sigma,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    stabilize = stabilize,
    stabilization_score = stabilization_score,
    .density = .density,
    numerator = numerator,
    call = call,
    ...
  )
}

# The model classes that fit a conditional mean reach this method: `lm()` itself,
# and `MASS::rlm()`, which inherits from it. A `glm` reaches its own method,
# which is otherwise the same route.
#' @export
wt_ate.lm <- function(
  .propensity,
  .exposure = NULL,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- prepare_model_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical", "continuous"),
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_ate",
    call = call
  )

  # Call the numeric method
  wt_ate.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    .sigma = .sigma,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    stabilize = stabilize,
    stabilization_score = stabilization_score,
    .density = .density,
    numerator = numerator,
    call = call,
    ...
  )
}

# The one class that fits a probability for every level of an exposure, which is
# what a categorical exposure's weights are read off. It reaches a method of its
# own because it inherits from neither `glm` nor `lm`: a `multinom` is
# `c("multinom", "nnet")`, so without this the fit would reach the default
# method. Dispatch is on `multinom` rather than on `nnet`, which is the neural
# network the fit is built on and reports no probability of an exposure.
#
# A continuous exposure is not one of the types offered here. A probability for
# each level is not a conditional mean with a spread, so there is no density for
# the weights to be a ratio of.
#' @export
wt_ate.multinom <- function(
  .propensity,
  .exposure = NULL,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)
  check_multinom_response(.propensity, call = call)

  args <- prepare_model_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical"),
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_ate",
    call = call
  )

  # Call the numeric method
  wt_ate.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    .sigma = .sigma,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    stabilize = stabilize,
    stabilization_score = stabilization_score,
    .density = .density,
    numerator = numerator,
    call = call,
    ...
  )
}


ate_binary <- function(
  .propensity,
  .exposure,
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = FALSE,
  stabilization_score = NULL,
  numerator_model = NULL,
  call = rlang::caller_env()
) {
  .exposure <- transform_exposure_binary(
    .exposure,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    call = call
  )

  unstabilized <- (.exposure / .propensity) +
    ((1 - .exposure) / (1 - .propensity))

  if (isTRUE(stabilize) && !is.null(numerator_model)) {
    # A fitted numerator is the conditional probability of the level each unit
    # took, so the weights are P(Z = z_i | V_i) / f(Z_i | X_i): the unstabilized
    # weights scaled unit by unit rather than by one number for each arm.
    wt <- unstabilized * numerator_model_probability(numerator_model)

    # The model itself travels back with the weights, the way a density record
    # does, so that it reaches the `psw` by the route every other exposure
    # record takes.
    attr(wt, "numerator_model") <- numerator_model
  } else if (isTRUE(stabilize) && is.null(stabilization_score)) {
    p1 <- ipw_default_stab_seed(.exposure)
    p0 <- 1 - p1

    wt <- (.exposure * p1 / .propensity) +
      ((1 - .exposure) * p0 / (1 - .propensity))
  } else if (isTRUE(stabilize) && !is.null(stabilization_score)) {
    wt <- unstabilized * stabilization_score
  } else {
    wt <- unstabilized
  }

  wt
}

ate_continuous <- function(
  .propensity,
  .exposure,
  .sigma,
  .density = dens_normal(),
  numerator = "marginal",
  numerator_model = NULL,
  stabilize = FALSE,
  stabilization_score = NULL,
  sigma_source = NULL,
  call = rlang::caller_env()
) {
  # Every quantity below is computed from the exposure and the fitted means
  # together, so an infinite value in either reaches all of them. It is refused
  # here, where the argument that carries it can still be named.
  check_continuous_finite(.exposure, ".exposure", call = call)
  check_continuous_finite(.propensity, ".propensity", call = call)

  # The conditional density f_{A|X}(A_i | X_i) is the one the propensity model
  # estimates, so its spread is the spread of that model's residuals: the
  # observation-level `.sigma` when the caller supplies one, the scale the
  # density asks to be fit by maximum likelihood when it asks for one, and the
  # pooled residual root mean square otherwise.
  sigma_i <- continuous_sigma(
    .exposure,
    .propensity,
    .sigma,
    density = .density,
    call = call
  )

  # What divides the conditional density: nothing at all when the weights are
  # not stabilized, a score the caller supplied when there is one, the density a
  # numerator model estimates when the caller stabilized on one, and otherwise
  # the numerator asked for. The combinations `check_numerator()` refuses cannot
  # reach here, so the three that answer for themselves are read first.
  numerator <- if (!isTRUE(stabilize)) {
    "none"
  } else if (!is.null(stabilization_score)) {
    "score"
  } else if (!is.null(numerator_model)) {
    "model"
  } else {
    numerator
  }

  # The conditional density the numerator model estimates is read at its own
  # fitted mean and its own residual spread, which are to that model what the
  # fitted means in `.propensity` and their pooled spread are to this one.
  mu_n <- NULL
  sigma_n <- NULL
  if (identical(numerator, "model")) {
    moments <- numerator_model_moments(numerator_model, .density, call = call)
    mu_n <- moments$mu
    sigma_n <- moments$sigma
  }

  # The marginal density f_A(A_i) is read at the exposure's moments over the
  # rows the propensity model kept, which no other numerator needs and a
  # constant exposure has no spread for. A model that dropped rows leaves no
  # fitted mean at them, so those rows carry no weight and belong to no
  # population the weights describe. Reading the marginal moments over them
  # while the conditional spread above is pooled over the rows that remain would
  # leave the two halves of the ratio describing different sets of units.
  #
  # Its spread is read by the estimator the family asks for, which is the one
  # the conditional density above was spread by, so the two halves of the ratio
  # are densities of the same width.
  mu_a <- NULL
  sigma_a <- NULL
  if (identical(numerator, "marginal")) {
    kept <- !is.na(.exposure) & !is.na(.propensity)
    exposure_kept <- .exposure[kept]
    mu_a <- mean(exposure_kept)
    sigma_a <- density_scale_estimate(
      exposure_kept - mu_a,
      .density,
      call = call
    )
    check_marginal_scale(sigma_a, .exposure, .propensity, call = call)
  }

  # Whether the weights this call is about to build have a finite second moment.
  # The boundary is read here rather than inside the ratio so that it is
  # reported once for a call the user made, and not again for every step of the
  # estimating equations `ipw()` rebuilds the same weights from.
  check_density_variance(
    .density,
    sigma = sigma_i,
    sigma_a = sigma_a,
    numerator = numerator,
    call = call
  )

  wt <- continuous_density_ratio(
    exposure = .exposure,
    mu = .propensity,
    sigma = sigma_i,
    density = .density,
    numerator = numerator,
    mu_a = mu_a,
    sigma_a = sigma_a,
    mu_n = mu_n,
    sigma_n = sigma_n,
    score = stabilization_score,
    call = call
  )

  if (identical(numerator, "none")) {
    alert_info(
      "Using unstabilized weights for continuous exposures is not recommended."
    )
  }

  # What the weights are a ratio of, recorded on them for a reader to inspect
  # and for `ipw()` to rebuild the same weights from. The record travels back
  # with the weights rather than beside them so that it reaches the `psw` the
  # same way the categorical attributes do.
  attr(wt, "density_meta") <- new_density_meta(
    density = .density,
    numerator = numerator,
    # A spread read from a trimming record keeps the source the record gave it.
    sigma = if (is.null(sigma_source)) {
      density_sigma_source(.sigma, .density)
    } else {
      sigma_source
    },
    # A spread of one number describes the conditional density of every unit, so
    # it is a constant the ratio can be rebuilt from and the record keeps it. One
    # number per observation describes each unit's density separately, and there
    # is no constant to keep. A spread estimated from the residuals, by either
    # estimator, is a function of the data rather than a constant, so there is
    # nothing to keep for it either.
    sigma_value = if (length(.sigma) == 1L) as.double(.sigma),
    numerator_model = numerator_model
  )

  wt
}


#' @export
#' @rdname wt_ate
wt_att <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  UseMethod("wt_att")
}

#' @export
wt_att.default <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  abort_no_method(.propensity)
}

#' @export
wt_att.numeric <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env(),
  user_env = rlang::caller_env()
) {
  check_call_arg(call)
  rlang::check_dots_empty(call = call)

  # Handle deprecation
  focal_params <- handle_focal_deprecation(
    .focal_level,
    .reference_level,
    .treated,
    .untreated,
    "wt_att",
    user_env = user_env
  )
  .focal_level <- focal_params$.focal_level
  .reference_level <- focal_params$.reference_level
  check_focal_levels(.focal_level, .reference_level, call = call)

  exposure_type <- causalgenerics::match_exposure_type(
    exposure_type,
    .exposure,
    c("auto", "binary", "categorical"),
    announce = !be_quiet(),
    call = call
  )

  if (exposure_type == "binary") {
    check_lengths_match(.propensity, .exposure, call = call)
    .propensity <- resolve_binary_propensity(
      .propensity,
      .exposure = .exposure,
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      call = call
    )
    check_ps_range(.propensity, call = call)
    wts <- att_binary(
      .propensity = .propensity,
      .exposure = .exposure,
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      call = call
    )
  } else {
    # For categorical, let calculate_categorical_weights handle all validation
    wts <- calculate_categorical_weights(
      ps_matrix = .propensity,
      .exposure = .exposure,
      estimand = "att",
      .focal_level = .focal_level,
      stabilize = FALSE,
      stabilization_score = NULL,
      numerator_model = NULL,
      call = call
    )
  }

  # Create psw object with appropriate attributes
  psw_obj <- psw(wts, "att")

  # Preserve categorical attributes if they exist
  psw_obj <- preserve_categorical_attrs(psw_obj, wts, exposure_type)

  psw_obj <- record_binary_focal_level(
    psw_obj,
    .exposure = .exposure,
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level
  )

  record_exposure_attrs(psw_obj, wts, exposure_type)
}

#' @export
#' @rdname wt_ate
wt_att.data.frame <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .propensity_col = NULL,
  .treated = NULL,
  .untreated = NULL
) {
  col_quo <- rlang::enquo(.propensity_col)
  handle_data_frame_weight_calculation(
    weight_fn_numeric = wt_att.numeric,
    fn_name = "wt_att",
    .propensity = .propensity,
    .exposure = .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical"),
    .propensity_col_quo = col_quo,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    ...
  )
}

#' @export
wt_att.glm <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- prepare_model_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical"),
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_att",
    call = call
  )

  # Call the numeric method
  wt_att.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    call = call,
    ...
  )
}

# The tilting estimands read the same matrix of level probabilities the ATE
# weights read, so a multinomial fit reaches them on the same terms. See
# `wt_ate.multinom()` for why the class needs a method of its own and why a
# continuous exposure is not among the types offered.
#' @export
wt_att.multinom <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)
  check_multinom_response(.propensity, call = call)

  args <- prepare_model_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical"),
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_att",
    call = call
  )

  # Call the numeric method
  wt_att.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    call = call,
    ...
  )
}

att_binary <- function(
  .propensity,
  .exposure,
  .focal_level = NULL,
  .reference_level = NULL,
  call = rlang::caller_env()
) {
  .exposure <- transform_exposure_binary(
    .exposure,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    call = call
  )

  tilted_binary_weights(.propensity, .exposure, "att")
}

#' @export
#' @rdname wt_ate
wt_atu <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  UseMethod("wt_atu")
}

#' @export
wt_atu.default <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  abort_no_method(.propensity)
}

#' @export
wt_atu.numeric <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env(),
  user_env = rlang::caller_env()
) {
  check_call_arg(call)
  rlang::check_dots_empty(call = call)

  # Handle deprecation
  focal_params <- handle_focal_deprecation(
    .focal_level,
    .reference_level,
    .treated,
    .untreated,
    "wt_atu",
    user_env = user_env
  )
  .focal_level <- focal_params$.focal_level
  .reference_level <- focal_params$.reference_level
  check_focal_levels(.focal_level, .reference_level, call = call)

  exposure_type <- causalgenerics::match_exposure_type(
    exposure_type,
    .exposure,
    c("auto", "binary", "categorical"),
    announce = !be_quiet(),
    call = call
  )

  if (exposure_type == "binary") {
    check_lengths_match(.propensity, .exposure, call = call)
    .propensity <- resolve_binary_propensity(
      .propensity,
      .exposure = .exposure,
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      call = call
    )
    check_ps_range(.propensity, call = call)
    wts <- atu_binary(
      .propensity = .propensity,
      .exposure = .exposure,
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      call = call
    )
  } else {
    # For categorical, let calculate_categorical_weights handle all validation
    wts <- calculate_categorical_weights(
      ps_matrix = .propensity,
      .exposure = .exposure,
      estimand = "atu",
      .focal_level = .focal_level,
      stabilize = FALSE,
      stabilization_score = NULL,
      numerator_model = NULL,
      call = call
    )
  }

  # Create psw object with appropriate attributes
  psw_obj <- psw(wts, "atu")

  # Preserve categorical attributes if they exist
  psw_obj <- preserve_categorical_attrs(psw_obj, wts, exposure_type)

  psw_obj <- record_binary_focal_level(
    psw_obj,
    .exposure = .exposure,
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level
  )

  record_exposure_attrs(psw_obj, wts, exposure_type)
}

#' @export
#' @rdname wt_ate
wt_atu.data.frame <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .propensity_col = NULL,
  .treated = NULL,
  .untreated = NULL
) {
  col_quo <- rlang::enquo(.propensity_col)
  handle_data_frame_weight_calculation(
    weight_fn_numeric = wt_atu.numeric,
    fn_name = "wt_atu",
    .propensity = .propensity,
    .exposure = .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical"),
    .propensity_col_quo = col_quo,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    ...
  )
}

#' @export
wt_atu.glm <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- prepare_model_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical"),
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_atu",
    call = call
  )

  # Call the numeric method
  wt_atu.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    call = call,
    ...
  )
}

#' @export
wt_atu.multinom <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)
  check_multinom_response(.propensity, call = call)

  args <- prepare_model_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical"),
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_atu",
    call = call
  )

  # Call the numeric method
  wt_atu.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    call = call,
    ...
  )
}

atu_binary <- function(
  .propensity,
  .exposure,
  .focal_level = NULL,
  .reference_level = NULL,
  call = rlang::caller_env()
) {
  .exposure <- transform_exposure_binary(
    .exposure,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    call = call
  )

  tilted_binary_weights(.propensity, .exposure, "atu")
}

#' @export
#' @rdname wt_ate
wt_atm <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  UseMethod("wt_atm")
}

#' @export
wt_atm.default <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  abort_no_method(.propensity)
}

#' @export
wt_atm.numeric <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env(),
  user_env = rlang::caller_env()
) {
  check_call_arg(call)
  rlang::check_dots_empty(call = call)

  # Handle deprecation
  focal_params <- handle_focal_deprecation(
    .focal_level,
    .reference_level,
    .treated,
    .untreated,
    "wt_atm",
    user_env = user_env
  )
  .focal_level <- focal_params$.focal_level
  .reference_level <- focal_params$.reference_level
  check_focal_levels(.focal_level, .reference_level, call = call)

  exposure_type <- causalgenerics::match_exposure_type(
    exposure_type,
    .exposure,
    c("auto", "binary", "categorical"),
    announce = !be_quiet(),
    call = call
  )

  if (exposure_type == "binary") {
    check_lengths_match(.propensity, .exposure, call = call)
    .propensity <- resolve_binary_propensity(
      .propensity,
      .exposure = .exposure,
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      call = call
    )
    check_ps_range(.propensity, call = call)
    wts <- atm_binary(
      .propensity = .propensity,
      .exposure = .exposure,
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      call = call
    )
  } else {
    # For categorical, let calculate_categorical_weights handle all validation
    wts <- calculate_categorical_weights(
      ps_matrix = .propensity,
      .exposure = .exposure,
      estimand = "atm",
      .focal_level = NULL,
      stabilize = FALSE,
      stabilization_score = NULL,
      numerator_model = NULL,
      call = call
    )
  }

  # Create psw object with appropriate attributes
  psw_obj <- psw(wts, "atm")

  # Preserve categorical attributes if they exist
  psw_obj <- preserve_categorical_attrs(psw_obj, wts, exposure_type)

  record_exposure_attrs(psw_obj, wts, exposure_type)
}

#' @export
#' @rdname wt_ate
wt_atm.data.frame <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .propensity_col = NULL,
  .treated = NULL,
  .untreated = NULL
) {
  col_quo <- rlang::enquo(.propensity_col)
  handle_data_frame_weight_calculation(
    weight_fn_numeric = wt_atm.numeric,
    fn_name = "wt_atm",
    .propensity = .propensity,
    .exposure = .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical"),
    .propensity_col_quo = col_quo,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    ...
  )
}

#' @export
wt_atm.glm <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- prepare_model_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical"),
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_atm",
    call = call
  )

  # Call the numeric method
  wt_atm.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    call = call,
    ...
  )
}

#' @export
wt_atm.multinom <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)
  check_multinom_response(.propensity, call = call)

  args <- prepare_model_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical"),
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_atm",
    call = call
  )

  # Call the numeric method
  wt_atm.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    call = call,
    ...
  )
}

atm_binary <- function(
  .propensity,
  .exposure,
  .focal_level = NULL,
  .reference_level = NULL,
  call = rlang::caller_env()
) {
  .exposure <- transform_exposure_binary(
    .exposure,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    call = call
  )

  tilted_binary_weights(.propensity, .exposure, "atm")
}


#' @export
#' @rdname wt_ate
wt_ato <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .treated = NULL,
  .untreated = NULL
) {
  UseMethod("wt_ato")
}

#' @export
wt_ato.default <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .treated = NULL,
  .untreated = NULL
) {
  abort_no_method(.propensity)
}

#' @export
wt_ato.numeric <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env(),
  user_env = rlang::caller_env(),
  alpha_supplied = !missing(alpha)
) {
  check_call_arg(call)
  rlang::check_dots_empty(call = call)

  # Handle deprecation
  focal_params <- handle_focal_deprecation(
    .focal_level,
    .reference_level,
    .treated,
    .untreated,
    "wt_ato",
    user_env = user_env
  )
  .focal_level <- focal_params$.focal_level
  .reference_level <- focal_params$.reference_level
  check_focal_levels(.focal_level, .reference_level, call = call)

  exposure_type <- causalgenerics::match_exposure_type(
    exposure_type,
    .exposure,
    c("auto", "binary", "categorical", "continuous"),
    announce = !be_quiet(),
    call = call
  )

  # The arguments of a continuous exposure are refused for the other types
  # unless they hold their defaults, with the classes `wt_ate()` refuses them
  # with. Every route funnels through this method, so this is the one place.
  continuous <- identical(exposure_type, "continuous")
  if (!continuous) {
    check_tilt_alpha_unused(alpha, exposure_type, call = call)
  }
  check_sigma(.sigma, exposure_type, length(.exposure), call = call)
  .density <- as_density_spec(.density, arg = ".density", call = call)
  check_density_arg(.density, exposure_type, call = call)
  check_sigma_method(.sigma, .density, call = call)
  numerator <- rlang::arg_match(numerator, error_call = call)
  check_numerator(
    numerator,
    exposure_type,
    stabilize = TRUE,
    stabilization_score = NULL,
    .sigma = .sigma,
    call = call
  )

  if (exposure_type == "binary") {
    check_lengths_match(.propensity, .exposure, call = call)
    .propensity <- resolve_binary_propensity(
      .propensity,
      .exposure = .exposure,
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      call = call
    )
    check_ps_range(.propensity, call = call)
    wts <- ato_binary(
      .propensity = .propensity,
      .exposure = .exposure,
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      call = call
    )
  } else if (continuous) {
    check_tilt_alpha(alpha, call = call)
    .propensity <- check_continuous_ps_shape(.propensity, call = call)
    check_lengths_match(.propensity, .exposure, call = call)
    wts <- ato_continuous(
      .propensity = .propensity,
      .exposure = .exposure,
      .sigma = .sigma,
      .density = .density,
      numerator = numerator,
      alpha = alpha,
      alpha_supplied = alpha_supplied,
      call = call
    )
  } else {
    # For categorical, let calculate_categorical_weights handle all validation
    wts <- calculate_categorical_weights(
      ps_matrix = .propensity,
      .exposure = .exposure,
      estimand = "ato",
      .focal_level = NULL,
      stabilize = FALSE,
      stabilization_score = NULL,
      numerator_model = NULL,
      call = call
    )
  }

  # Create psw object with appropriate attributes
  psw_obj <- psw(wts, "ato")

  # Preserve categorical attributes if they exist
  psw_obj <- preserve_categorical_attrs(psw_obj, wts, exposure_type)

  record_exposure_attrs(psw_obj, wts, exposure_type)
}

#' @export
#' @rdname wt_ate
wt_ato.data.frame <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .propensity_col = NULL,
  .treated = NULL,
  .untreated = NULL
) {
  col_quo <- rlang::enquo(.propensity_col)
  handle_data_frame_weight_calculation(
    weight_fn_numeric = wt_ato.numeric,
    fn_name = "wt_ato",
    .propensity = .propensity,
    .exposure = .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical", "continuous"),
    .propensity_col_quo = col_quo,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    .sigma = .sigma,
    .density = .density,
    density_supplied = !missing(.density),
    numerator = numerator,
    alpha = alpha,
    alpha_supplied = !missing(alpha),
    ...
  )
}

#' @export
wt_ato.glm <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- prepare_model_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical", "continuous"),
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_ato",
    call = call
  )

  # Read as the numeric method reads it, before the means are chosen by it.
  numerator <- rlang::arg_match(numerator, error_call = call)
  args$propensity <- integrated_dose_means(
    .propensity,
    args$propensity,
    numerator = numerator,
    exposure_type = args$exposure_type
  )

  # Call the numeric method
  wt_ato.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    .sigma = .sigma,
    .density = .density,
    numerator = numerator,
    alpha = alpha,
    alpha_supplied = !missing(alpha),
    call = call,
    ...
  )
}

# A model of a conditional mean: `lm()` itself, and the classes that inherit
# from it, such as `MASS::rlm()`. A `glm` reaches its own method.
#' @export
wt_ato.lm <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- prepare_model_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical", "continuous"),
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_ato",
    call = call
  )

  # Read as the numeric method reads it, before the means are chosen by it.
  numerator <- rlang::arg_match(numerator, error_call = call)
  args$propensity <- integrated_dose_means(
    .propensity,
    args$propensity,
    numerator = numerator,
    exposure_type = args$exposure_type
  )

  # Call the numeric method
  wt_ato.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    .sigma = .sigma,
    .density = .density,
    numerator = numerator,
    alpha = alpha,
    alpha_supplied = !missing(alpha),
    call = call,
    ...
  )
}

#' @export
wt_ato.multinom <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)
  check_multinom_response(.propensity, call = call)

  args <- prepare_model_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical"),
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_ato",
    call = call
  )

  # Call the numeric method
  wt_ato.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    .sigma = .sigma,
    .density = .density,
    numerator = numerator,
    alpha = alpha,
    call = call,
    ...
  )
}

ato_binary <- function(
  .propensity,
  .exposure,
  .focal_level = NULL,
  .reference_level = NULL,
  call = rlang::caller_env()
) {
  .exposure <- transform_exposure_binary(
    .exposure,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    call = call
  )

  tilted_binary_weights(.propensity, .exposure, "ato")
}

# Overlap weights for a continuous exposure. For unit i, with h_i the tilt of
# `tilt_log_integral()` and q_lo and q_hi the `alpha` and `1 - alpha` quantiles
# of the exposure,
#
#   w_i = 1{q_lo <= A_i <= q_hi} * h_i * f(A_i) / f(A_i | x_i).
#
# The tilt can run far below the smallest double, so it is taken relative to
# its largest value among the units inside the range, and each weight is
# assembled on the log scale and exponentiated once. Weighted estimates do not
# depend on that scale. A unit outside the range has weight 0, and a unit with
# no exposure or fitted mean has a missing weight and is in no count.
ato_continuous <- function(
  .propensity,
  .exposure,
  .sigma,
  .density = dens_normal(),
  numerator = "marginal",
  alpha = 0.01,
  alpha_supplied = TRUE,
  call = rlang::caller_env()
) {
  setup <- ato_tilt_setup(
    .propensity = .propensity,
    .exposure = .exposure,
    .sigma = .sigma,
    .density = .density,
    numerator = numerator,
    alpha = alpha,
    call = call
  )
  kept <- setup$kept
  dose_range <- setup$dose_range
  sigma_i <- setup$sigma_i
  mu_a <- setup$mu_a
  sigma_a <- setup$sigma_a

  inside <- which(
    kept & .exposure >= dose_range[1] & .exposure <= dose_range[2]
  )
  sigma_in <- if (length(sigma_i) == 1L) sigma_i else sigma_i[inside]

  # The integral is computed for the units inside the range only. A unit
  # outside has weight 0 whatever its tilt, and its tilt is not the scale.
  parts <- ato_continuous_log_parts(
    exposure = .exposure[inside],
    mu = .propensity[inside],
    sigma = sigma_in,
    density = .density,
    mu_a = mu_a,
    sigma_a = sigma_a,
    dose_range = dose_range,
    index = inside,
    mu_avg = setup$mu_avg,
    grid = setup$grid,
    call = call
  )
  log_tilt_max <- max(parts$log_tilt, na.rm = TRUE)

  log_w <- parts$log_tilt - log_tilt_max + parts$log_ratio

  wt <- rep(NA_real_, length(.exposure))
  wt[kept] <- 0
  wt[inside] <- exp(log_w)

  n_outside <- sum(kept) - length(inside)
  inform_tilt_dose_range(
    wt[inside],
    dose_range = dose_range,
    alpha = alpha,
    n_outside = n_outside,
    alpha_supplied = alpha_supplied
  )

  attr(wt, "density_meta") <- new_density_meta(
    density = .density,
    numerator = numerator,
    sigma = density_sigma_source(.sigma, .density),
    sigma_value = if (length(.sigma) == 1L) as.double(.sigma),
    alpha = alpha,
    dose_range = dose_range,
    n_outside = n_outside,
    log_tilt_max = log_tilt_max
  )

  wt
}

# The arithmetic of an overlap weight for the units inside the dose range, on
# the log scale: the log tilt, minus the log of the integral of
# `tilt_log_integral()`, and the log of the ratio of the marginal density to the
# conditional one at each unit's own dose. The weight is
# `exp(log_tilt - log_tilt_max + log_ratio)`, where `log_tilt_max` is the scale
# the caller sets. `wt_ato()` builds its weights from this and `ipw()` rebuilds
# them from it at every value of its parameters, so the two compute one weight.
#
# `step` freezes the quadrature at one level, as `tilt_log_integral()` does, and
# the step the integral reached is returned with the parts. `index` names the
# units for a conditional density of zero at a unit's own dose, which is
# refused as it is for `wt_ate()`. It is read on the log scale, where a density
# in the far tail is small but not zero.
#
# `mu_avg` and `grid` switch to the integrated numerator, the average of the
# conditional densities at the fitted means `mu_avg`. The integral reads that
# average exactly at each of its nodes, and the ratio at a unit's own dose reads
# it off `grid` and the spline, as `wt_ate()` does. Fitted means that do not
# vary leave every conditional density equal to the average, and the ratio is
# one exactly, as it is there. Whether they vary is read against `sigma` alone,
# with no floor for a large offset, as `is_constant()` explains: far from zero
# that floor reads means that differ by more than `sigma` as one, while the
# tilt still reads their distinct conditional densities.
ato_continuous_log_parts <- function(
  exposure,
  mu,
  sigma,
  density,
  mu_a,
  sigma_a,
  dose_range,
  index = seq_along(exposure),
  step = NULL,
  mu_avg = NULL,
  grid = NULL,
  call = rlang::caller_env()
) {
  z <- (exposure - mu) / sigma
  log_cond <- density_log_eval(density, z, call = call) - log(sigma)
  check_density_denominator(
    ifelse(log_cond == -Inf, 0, 1),
    z,
    index = index,
    call = call
  )

  log_marginal <- if (is.null(mu_avg)) {
    density_log_eval(density, (exposure - mu_a) / sigma_a, call = call) -
      log(sigma_a)
  } else if (is_constant(mu_avg, scale = sigma, offset = FALSE)) {
    log_cond
  } else {
    log(continuous_numerator_integrated(
      exposure = exposure,
      z = z,
      grid = grid,
      standardized = outer(grid, mu_avg, "-") / sigma,
      sigma = sigma,
      density = density,
      span = NULL,
      call = call
    ))
  }

  integral <- tilt_log_integral(
    mu,
    sigma,
    density,
    mu_a,
    sigma_a,
    dose_range,
    step = step,
    mu_avg = mu_avg,
    call = call
  )

  list(
    log_tilt = -integral$log_i,
    log_ratio = log_marginal - log_cond,
    step = integral$step
  )
}

# What `wt_ato()` and the `"ato"` tilt of `ps_tilt()` both read before the
# integral: the refusals of the overlap tilt, the dose range, the conditional
# scale, and the marginal moments. The range, the moments, and the scale all run
# over the units with an exposure and a fitted mean, the units the weights
# describe. With the integrated numerator there are no moments to read: the
# marginal density is the average of the conditional densities at those units'
# fitted means, `mu_avg`, interpolated to a unit's own dose from `grid`.
ato_tilt_setup <- function(
  .propensity,
  .exposure,
  .sigma,
  .density,
  numerator,
  alpha,
  call = rlang::caller_env()
) {
  check_continuous_finite(.exposure, ".exposure", call = call)
  check_continuous_finite(.propensity, ".propensity", call = call)
  check_tilt_density(.density, call = call)

  kept <- !is.na(.exposure) & !is.na(.propensity)
  check_tilt_fitted_means(.exposure, .propensity, call = call)
  dose_range <- tilt_dose_range(
    ifelse(kept, .exposure, NA_real_),
    alpha,
    call = call
  )

  integrated <- identical(numerator, "integrated")
  if (integrated && alpha == 0) {
    check_tilt_divergence(.density, numerator, NULL, NULL, call = call)
  }

  sigma_i <- continuous_sigma(
    .exposure,
    .propensity,
    .sigma,
    density = .density,
    call = call
  )

  if (integrated) {
    return(list(
      kept = kept,
      dose_range = dose_range,
      sigma_i = sigma_i,
      mu_a = NULL,
      sigma_a = NULL,
      mu_avg = .propensity[kept],
      grid = ipw_numerator_grid(.exposure[kept], numerator)
    ))
  }

  moments <- marginal_moments(.exposure, .propensity, .density, call = call)

  list(
    kept = kept,
    dose_range = dose_range,
    sigma_i = sigma_i,
    mu_a = moments$mu_a,
    sigma_a = moments$sigma_a
  )
}

# The moments of the marginal density: the family read at the exposure's mean,
# with its scale read by the estimator the conditional scale was, as in
# `wt_ate()`, over the units with an exposure and a fitted mean. An exposure
# that takes one value over those units leaves no scale to read.
marginal_moments <- function(
  .exposure,
  .propensity,
  .density,
  call = rlang::caller_env()
) {
  kept <- !is.na(.exposure) & !is.na(.propensity)
  exposure_kept <- .exposure[kept]
  mu_a <- mean(exposure_kept)
  sigma_a <- density_scale_estimate(
    exposure_kept - mu_a,
    .density,
    call = call
  )
  check_marginal_scale(sigma_a, .exposure, .propensity, call = call)

  list(mu_a = mu_a, sigma_a = sigma_a)
}

# `tilt_dose_range()` sees the exposure of the units with a fitted mean only, so
# where no unit has both, the missing fitted means are named here rather than
# reported there as a missing exposure. A missing exposure is left to it. Where
# exactly one unit has both, the range would be refused there for having no
# width, which blames the exposure for what the fitted means left out, so that
# case is named here too when other units have an exposure.
check_tilt_fitted_means <- function(
  .exposure,
  .propensity,
  call = rlang::caller_env()
) {
  observed <- !is.na(.exposure)
  both <- observed & !is.na(.propensity)

  if (sum(both) == 1L && any(observed & !both)) {
    unit <- which(both)
    n_missing <- sum(observed & !both)
    abort(
      c(
        "The overlap tilt needs more than one unit with an exposure and a
         fitted mean.",
        x = "Only unit {unit} has both: the fitted means are missing for the
             other {n_missing} unit{?s} with an exposure.",
        i = "Check the dose model, or the fitted means passed as
             {.arg .propensity}."
      ),
      error_class = "propensity_tilt_exposure_error",
      call = call
    )
  }

  if (!any(observed) || any(both)) {
    return(invisible(NULL))
  }

  n <- length(.propensity)
  cause <- if (all(is.na(.propensity))) {
    "The fitted means are missing for all {n} unit{?s}."
  } else {
    "No unit has both: the fitted means are missing for every unit with an
     exposure."
  }

  abort(
    c(
      "The overlap tilt needs at least one unit with an exposure and a fitted
       mean.",
      x = cause,
      i = "Check the dose model, or the fitted means passed as
           {.arg .propensity}."
    ),
    error_class = "propensity_tilt_exposure_error",
    call = call
  )
}

# The dose range overlap weights were built on, how many units it left out,
# and the effective sample size of the units inside it. The interval `ipw()`
# gives is too narrow when few units carry the weight, so the figure is
# reported with no judgment attached. `alpha` is part of the estimand, so a
# call that left it at its default is told so.
#
# The `"ato"` tilt of `ps_tilt()` reads the same range and reports it with
# `what = "tilt"`. A tilt has a value for every unit, inside the range or not,
# so the lines about the weights of 0 and the effective sample size are left
# out.
inform_tilt_dose_range <- function(
  weights,
  dose_range,
  alpha,
  n_outside,
  alpha_supplied,
  what = c("weights", "tilt")
) {
  what <- rlang::arg_match(what)
  if (be_quiet()) {
    return(invisible(FALSE))
  }

  subject <- if (identical(what, "tilt")) "Overlap tilt" else "Overlap weights"
  header <- if (alpha == 0) {
    "{subject} for every dose of {.arg .exposure}, with no trimming."
  } else {
    lower <- signif(dose_range[1], 3)
    upper <- signif(dose_range[2], 3)
    upper_level <- 1 - alpha
    "{subject} for doses from {lower} to {upper}, the {alpha} and
     {upper_level} quantiles of {.arg .exposure}."
  }

  defaulted <- if (!alpha_supplied) {
    c(
      i = "{.arg alpha} was not supplied and defaulted to 0.01. It is part of
           the estimand, so report it."
    )
  }

  if (identical(what, "tilt")) {
    inform(
      c(header, defaulted),
      message_class = "propensity_tilt_dose_range_message",
      dose_range = dose_range
    )
    return(invisible(TRUE))
  }

  n_inside <- length(weights)
  ess <- sum(weights, na.rm = TRUE)^2 / sum(weights^2, na.rm = TRUE)
  ess_shown <- round(ess)

  outside <- if (alpha != 0) {
    c(
      i = "{n_outside} unit{?s} outside that range {cli::qty(n_outside)}{?has/have}
           a weight of 0."
    )
  }

  where <- if (alpha != 0) " inside it"

  inform(
    c(
      header,
      outside,
      i = "The {n_inside} unit{?s}{where} {cli::qty(n_inside)}{?has/have} an
           effective sample size of {ess_shown}.",
      defaulted
    ),
    message_class = "propensity_tilt_dose_range_message",
    dose_range = dose_range,
    n_outside = n_outside,
    n_inside = n_inside,
    ess = ess
  )

  invisible(TRUE)
}

#' @export
#' @rdname wt_ate
wt_dose_overlap <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "continuous"),
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated")
) {
  UseMethod("wt_dose_overlap")
}

#' @export
wt_dose_overlap.default <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "continuous"),
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated")
) {
  abort_no_method(.propensity)
}

#' @export
wt_dose_overlap.numeric <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "continuous"),
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  call = rlang::current_env(),
  # Not read here. The route from a modified score passes it to every numeric
  # method, and without the argument it would be refused as an unused one.
  user_env = rlang::caller_env()
) {
  check_call_arg(call)
  rlang::check_dots_empty(call = call)

  exposure_type <- causalgenerics::match_exposure_type(
    exposure_type,
    .exposure,
    c("auto", "continuous"),
    announce = !be_quiet(),
    call = call
  )

  check_sigma(.sigma, exposure_type, length(.exposure), call = call)
  .density <- as_density_spec(.density, arg = ".density", call = call)
  check_sigma_method(.sigma, .density, call = call)
  numerator <- rlang::arg_match(numerator, error_call = call)
  check_numerator(
    numerator,
    exposure_type,
    stabilize = TRUE,
    stabilization_score = NULL,
    .sigma = .sigma,
    call = call
  )

  .propensity <- check_continuous_ps_shape(.propensity, call = call)
  check_lengths_match(.propensity, .exposure, call = call)

  wts <- dose_overlap_continuous(
    .propensity = .propensity,
    .exposure = .exposure,
    .sigma = .sigma,
    .density = .density,
    numerator = numerator,
    call = call
  )

  record_exposure_attrs(psw(wts, "dose_overlap"), wts, exposure_type)
}

#' @export
#' @rdname wt_ate
wt_dose_overlap.data.frame <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "continuous"),
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .propensity_col = NULL
) {
  col_quo <- rlang::enquo(.propensity_col)
  handle_data_frame_weight_calculation(
    weight_fn_numeric = wt_dose_overlap.numeric,
    fn_name = "wt_dose_overlap",
    .propensity = .propensity,
    .exposure = .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "continuous"),
    .propensity_col_quo = col_quo,
    .sigma = .sigma,
    .density = .density,
    density_supplied = !missing(.density),
    numerator = numerator,
    ...
  )
}

#' @export
wt_dose_overlap.glm <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "continuous"),
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  call = rlang::current_env()
) {
  check_call_arg(call)
  check_dose_overlap_model(.propensity, call = call)

  wt_dose_overlap.lm(
    .propensity,
    .exposure = .exposure,
    exposure_type = exposure_type,
    .sigma = .sigma,
    .density = .density,
    numerator = numerator,
    call = call,
    ...
  )
}

# A model of a conditional mean: `lm()` itself, and the classes that inherit
# from it, such as `MASS::rlm()`. A `glm` reaches its own method, which refuses
# a model of a binary exposure and then comes here.
#' @export
wt_dose_overlap.lm <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "continuous"),
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- prepare_model_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "continuous"),
    .focal_level = NULL,
    .reference_level = NULL,
    .treated = NULL,
    .untreated = NULL,
    fn_name = "wt_dose_overlap",
    call = call
  )

  # Read as the numeric method reads it, before the means are chosen by it.
  numerator <- rlang::arg_match(numerator, error_call = call)
  args$propensity <- integrated_dose_means(
    .propensity,
    args$propensity,
    numerator = numerator,
    exposure_type = args$exposure_type
  )

  wt_dose_overlap.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    exposure_type = args$exposure_type,
    .sigma = .sigma,
    .density = .density,
    numerator = numerator,
    call = call,
    ...
  )
}

# A model of the probability of a binary exposure has no conditional mean for
# the weights to read a density around, so it is refused before its exposure is
# read, as the weight functions with no continuous route refuse a model of a
# dose.
check_dose_overlap_model <- function(model, call = rlang::caller_env()) {
  if (!is_binomial_family(model[["family"]])) {
    return(invisible(NULL))
  }

  abort(
    c(
      "{.fun wt_dose_overlap} needs a model of the conditional mean of a
       continuous exposure.",
      x = "{.arg .propensity} was fit with
           {.code {model_family_label(model$family)}}, a model of the
           probability of a binary exposure.",
      i = "Use {.fun wt_ato} for overlap weights of a binary exposure."
    ),
    error_class = "propensity_method_error",
    call = call
  )
}

# Bounded overlap weights for a continuous exposure. For unit i, with r_i the
# ratio of the conditional density at its dose to the marginal one,
#
#   w_i = f(A_i) / (f(A_i | x_i) + f(A_i)) = 1 / (1 + r_i),
#
# which lies in (0, 1] wherever the marginal density is positive. The weights
# read both densities at the observed doses only, so they need no integral and
# no dose range, and every family works, a kernel included. Under the marginal
# numerator both densities are read on the log scale, where a density in the
# far tail is small but not zero, and the weight is `plogis()` of their
# difference. The integrated numerator is the interpolated average `wt_ate()`
# reads, so its weights are those of `wt_ate()` passed through `s / (1 + s)`.
dose_overlap_continuous <- function(
  .propensity,
  .exposure,
  .sigma,
  .density = dens_normal(),
  numerator = "marginal",
  call = rlang::caller_env()
) {
  check_continuous_finite(.exposure, ".exposure", call = call)
  check_continuous_finite(.propensity, ".propensity", call = call)
  check_dose_overlap_units(.exposure, .propensity, call = call)

  sigma_i <- continuous_sigma(
    .exposure,
    .propensity,
    .sigma,
    density = .density,
    call = call
  )

  if (identical(numerator, "integrated")) {
    wt <- dose_overlap_integrated_weights(
      exposure = .exposure,
      mu = .propensity,
      sigma = sigma_i,
      density = .density,
      call = call
    )
  } else {
    # With one unit that has both, the marginal scale would be zero because of
    # the missing fitted means, so that cause is named first.
    check_tilt_fitted_means(.exposure, .propensity, call = call)

    moments <- marginal_moments(.exposure, .propensity, .density, call = call)

    wt <- dose_overlap_marginal_weights(
      exposure = .exposure,
      mu = .propensity,
      sigma = sigma_i,
      density = .density,
      mu_a = moments$mu_a,
      sigma_a = moments$sigma_a,
      call = call
    )
  }

  attr(wt, "density_meta") <- new_density_meta(
    density = .density,
    numerator = numerator,
    sigma = density_sigma_source(.sigma, .density),
    sigma_value = if (length(.sigma) == 1L) as.double(.sigma)
  )

  wt
}

# The arithmetic of a dose-overlap weight under the marginal numerator, on the
# log scale: `plogis()` of the log marginal density at each unit's own dose
# less the log conditional density there. `wt_dose_overlap()` builds its
# weights with this and `ipw()` rebuilds them with it at every value of its
# parameters, so the two compute one weight.
#
# A conditional density of zero at a unit's own dose is refused, as it is for
# `wt_ate()`, although the weight there would be 1: the density family says
# that unit could not have received its dose. A kernel is fit on the
# standardized doses of the units the conditional density reads, as the
# marginal numerator of `wt_ate()` fits it.
dose_overlap_marginal_weights <- function(
  exposure,
  mu,
  sigma,
  density,
  mu_a,
  sigma_a,
  call = rlang::caller_env()
) {
  z <- (exposure - mu) / sigma
  log_cond <- density_log_eval(density, z, call = call) - log(sigma)
  check_density_denominator(
    ifelse(log_cond == -Inf, 0, 1),
    z,
    call = call
  )

  z_a <- (exposure - mu_a) / sigma_a
  z_a[is.na(z)] <- NA_real_
  log_marginal <- density_log_eval(density, z_a, call = call) - log(sigma_a)

  stats::plogis(log_marginal - log_cond)
}

# The arithmetic of a dose-overlap weight under the integrated numerator: the
# ratio `wt_ate()` reads, passed through `s / (1 + s)`. `grid` and `mu_avg` are
# those of `continuous_integrated_ratio()`, and left alone they are the
# weighted units' own. `wt_dose_overlap()` builds its weights with this and
# `ipw()` rebuilds them with it, so the two compute one weight. Whether the
# fitted means vary is read against `sigma` alone, as it is for the overlap
# weights of `wt_ato()`.
dose_overlap_integrated_weights <- function(
  exposure,
  mu,
  sigma,
  density,
  grid = NULL,
  mu_avg = NULL,
  call = rlang::caller_env()
) {
  ratio <- continuous_density_ratio(
    exposure = exposure,
    mu = mu,
    sigma = sigma,
    density = density,
    numerator = "integrated",
    grid = grid,
    mu_avg = mu_avg,
    offset = FALSE,
    call = call
  )

  stats::plogis(log(ratio))
}

# A marginal density read from an exposure that takes one value over the units
# with a fitted mean has a scale of zero. Every standardized dose is then 0 / 0,
# and every weight would be missing.
check_marginal_scale <- function(
  sigma_a,
  .exposure,
  .propensity,
  call = rlang::caller_env()
) {
  if (!isTRUE(sigma_a == 0)) {
    return(invisible(NULL))
  }

  observed <- !is.na(.exposure)
  kept <- observed & !is.na(.propensity)
  value <- .exposure[kept][[1]]
  n_missing <- sum(observed & !kept)
  missing_means <- if (n_missing > 0) {
    c(
      x = "The fitted means are missing for {n_missing} unit{?s} with an
           exposure."
    )
  }

  abort(
    c(
      "{.arg numerator} = {.val marginal} cannot be used with an exposure that
       does not vary.",
      x = "Every exposure with a fitted conditional mean is {.val {value}}, so
           the marginal density has a scale of zero.",
      missing_means,
      i = "The marginal density is read at the mean and scale of
           {.arg .exposure}. Check that it is the continuous exposure you meant
           to weight."
    ),
    error_class = "propensity_density_error",
    call = call
  )
}

# The marginal density is read over the units with an exposure and a fitted
# mean, so where no unit has both, there is no density to read, and the weights
# would all be missing. The cause is named rather than the result returned.
check_dose_overlap_units <- function(
  .exposure,
  .propensity,
  call = rlang::caller_env()
) {
  if (any(!is.na(.exposure) & !is.na(.propensity))) {
    return(invisible(NULL))
  }

  n <- length(.exposure)
  cause <- if (all(is.na(.exposure))) {
    "The exposure is missing for all {n} unit{?s}."
  } else if (all(is.na(.propensity))) {
    "The fitted means are missing for all {n} unit{?s}."
  } else {
    "No unit has both: the fitted means are missing for every unit with an
     exposure."
  }

  abort(
    c(
      "Overlap weights for a continuous exposure need at least one unit with
       an exposure and a fitted mean.",
      x = cause,
      i = "Check the exposure and the dose model, or the fitted means passed
           as {.arg .propensity}."
    ),
    error_class = "propensity_tilt_exposure_error",
    call = call
  )
}

#' @export
#' @rdname wt_ate
wt_entropy <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  UseMethod("wt_entropy")
}

#' @export
wt_entropy.default <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  abort_no_method(.propensity)
}

#' @export
wt_entropy.numeric <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env(),
  user_env = rlang::caller_env()
) {
  check_call_arg(call)
  rlang::check_dots_empty(call = call)

  # Handle deprecation
  focal_params <- handle_focal_deprecation(
    .focal_level,
    .reference_level,
    .treated,
    .untreated,
    "wt_entropy",
    user_env = user_env
  )
  .focal_level <- focal_params$.focal_level
  .reference_level <- focal_params$.reference_level
  check_focal_levels(.focal_level, .reference_level, call = call)

  exposure_type <- causalgenerics::match_exposure_type(
    exposure_type,
    .exposure,
    c("auto", "binary", "categorical"),
    announce = !be_quiet(),
    call = call
  )

  if (exposure_type == "binary") {
    check_lengths_match(.propensity, .exposure, call = call)
    .propensity <- resolve_binary_propensity(
      .propensity,
      .exposure = .exposure,
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      call = call
    )
    check_ps_range(.propensity, call = call)
    wts <- entropy_binary(
      .propensity = .propensity,
      .exposure = .exposure,
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      call = call
    )
  } else {
    # For categorical, let calculate_categorical_weights handle all validation
    wts <- calculate_categorical_weights(
      ps_matrix = .propensity,
      .exposure = .exposure,
      estimand = "entropy",
      .focal_level = NULL,
      stabilize = FALSE,
      stabilization_score = NULL,
      numerator_model = NULL,
      call = call
    )
  }

  # Create psw object with appropriate attributes
  psw_obj <- psw(wts, "entropy")

  # Preserve categorical attributes if they exist
  psw_obj <- preserve_categorical_attrs(psw_obj, wts, exposure_type)

  record_exposure_attrs(psw_obj, wts, exposure_type)
}

#' @export
#' @rdname wt_ate
wt_entropy.data.frame <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .propensity_col = NULL,
  .treated = NULL,
  .untreated = NULL
) {
  col_quo <- rlang::enquo(.propensity_col)
  handle_data_frame_weight_calculation(
    weight_fn_numeric = wt_entropy.numeric,
    fn_name = "wt_entropy",
    .propensity = .propensity,
    .exposure = .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical"),
    .propensity_col_quo = col_quo,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    ...
  )
}

#' @export
wt_entropy.glm <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- prepare_model_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical"),
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_entropy",
    call = call
  )

  # Call the numeric method
  wt_entropy.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    call = call,
    ...
  )
}

#' @export
wt_entropy.multinom <- function(
  .propensity,
  .exposure = NULL,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)
  check_multinom_response(.propensity, call = call)

  args <- prepare_model_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "categorical"),
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_entropy",
    call = call
  )

  # Call the numeric method
  wt_entropy.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    call = call,
    ...
  )
}

entropy_binary <- function(
  .propensity,
  .exposure,
  .focal_level = NULL,
  .reference_level = NULL,
  call = rlang::caller_env()
) {
  .exposure <- transform_exposure_binary(
    .exposure,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    call = call
  )

  tilted_binary_weights(.propensity, .exposure, "entropy")
}

# Every binary weight but the ate's is the estimand's tilt h(e) divided by the
# propensity score of the exposure level the unit received: h(e)/e for the focal
# level, h(e)/(1 - e) for the reference level. The ate's tilt is the constant 1,
# and its formula carries the stabilization arms instead.
tilted_binary_weights <- function(.propensity, .exposure, estimand) {
  ps_tilt_binary(.propensity, estimand) /
    (.exposure * .propensity + (1 - .exposure) * (1 - .propensity))
}

# --------------------------------------------------------------------
#  wt_atc() - alias for wt_atu()
# --------------------------------------------------------------------

#' @export
#' @rdname wt_ate
wt_atc <- wt_atu

# --------------------------------------------------------------------
#  wt_cens() - censoring weights
# --------------------------------------------------------------------

#' @export
#' @rdname wt_ate
wt_cens <- function(
  .propensity,
  .exposure,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL
) {
  UseMethod("wt_cens")
}

#' @export
wt_cens.default <- function(
  .propensity,
  .exposure,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL
) {
  abort_no_method(.propensity)
}

#' @export
wt_cens.numeric <- function(
  .propensity,
  .exposure,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env(),
  user_env = rlang::caller_env(),
  sigma_source = NULL
) {
  check_call_arg(call)

  # Resolved here rather than left to the ATE machinery, which would name
  # `wt_ate()` in the deprecation warning for an argument the user passed to
  # `wt_cens()`.
  focal_params <- handle_focal_deprecation(
    .focal_level,
    .reference_level,
    .treated,
    .untreated,
    "wt_cens",
    user_env = user_env
  )
  .focal_level <- focal_params$.focal_level
  .reference_level <- focal_params$.reference_level
  check_focal_levels(.focal_level, .reference_level, call = call)

  # Censoring is a two-level event, so the exposure type is resolved against the
  # types censoring weights answer rather than against the wider set the ATE
  # machinery answers.
  exposure_type <- causalgenerics::match_exposure_type(
    exposure_type,
    .exposure,
    c("auto", "binary", "continuous"),
    announce = !be_quiet(),
    call = call
  )

  # Get weights using ATE formula. `call` carries the frame this method was
  # dispatched into, so a rejection raised inside the ATE machinery still names
  # `wt_cens()`.
  wts <- wt_ate.numeric(
    .propensity = .propensity,
    .exposure = .exposure,
    .sigma = .sigma,
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = NULL,
    .untreated = NULL,
    stabilize = stabilize,
    stabilization_score = stabilization_score,
    .density = .density,
    numerator = numerator,
    call = call,
    sigma_source = sigma_source,
    ...
  )

  # The indicator is coded 1 for a censored unit, so the focal level is being
  # censored and the score is the probability of it. The ATE formula then gives
  # each uncensored unit the reciprocal of its probability of remaining
  # uncensored, with a stabilizer read for the level it took, and a censored
  # unit has no outcome the analysis of the uncensored units can weight, so it
  # carries weight zero in place of the formula's. A unit with a missing
  # indicator keeps its missing weight, and so does a unit a trimmed score set
  # aside, which the trimming record still names.
  if (identical(exposure_type, "binary")) {
    censored <- transform_exposure_binary(
      .exposure,
      .focal_level = .focal_level,
      .reference_level = .reference_level,
      call = call
    )
    values <- vec_data(wts)
    values[which(censored == 1 & !is.na(values))] <- 0
    wts <- restore_psw(values, wts, in_place = TRUE)
  }

  # Update estimand to "uncensored"
  estimand(wts) <- "uncensored"
  wts
}

#' @export
#' @rdname wt_ate
wt_cens.data.frame <- function(
  .propensity,
  .exposure,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .propensity_col = NULL,
  .treated = NULL,
  .untreated = NULL
) {
  col_quo <- rlang::enquo(.propensity_col)
  handle_data_frame_weight_calculation(
    weight_fn_numeric = wt_cens.numeric,
    fn_name = "wt_cens",
    .propensity = .propensity,
    .exposure = .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "continuous"),
    .propensity_col_quo = col_quo,
    .sigma = .sigma,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    stabilize = stabilize,
    stabilization_score = stabilization_score,
    .density = .density,
    density_supplied = !missing(.density),
    numerator = numerator,
    ...
  )
}

#' @export
wt_cens.glm <- function(
  .propensity,
  .exposure = NULL,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- prepare_model_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "continuous"),
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_cens",
    call = call
  )

  # Call the numeric method
  wt_cens.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    .sigma = .sigma,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    stabilize = stabilize,
    stabilization_score = stabilization_score,
    .density = .density,
    numerator = numerator,
    call = call,
    ...
  )
}

# The model classes that fit a conditional mean reach this method: `lm()` itself,
# and `MASS::rlm()`, which inherits from it. A `glm` reaches its own method,
# which is otherwise the same route.
#' @export
wt_cens.lm <- function(
  .propensity,
  .exposure = NULL,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL,
  call = rlang::current_env()
) {
  check_call_arg(call)

  args <- prepare_model_weight_args(
    .propensity,
    .exposure,
    exposure_type = exposure_type,
    valid_exposure_types = c("auto", "binary", "continuous"),
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    fn_name = "wt_cens",
    call = call
  )

  # Call the numeric method
  wt_cens.numeric(
    .propensity = args$propensity,
    .exposure = args$exposure,
    .sigma = .sigma,
    exposure_type = args$exposure_type,
    .focal_level = args$focal_level,
    .reference_level = args$reference_level,
    stabilize = stabilize,
    stabilization_score = stabilization_score,
    .density = .density,
    numerator = numerator,
    call = call,
    ...
  )
}

# --------------------------------------------------------------------
#  methods for `ps_trim()`
# --------------------------------------------------------------------

#' @export
wt_ate.ps_trim <- function(
  .propensity,
  .exposure,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_ate.numeric,
    modification_type = "trim",
    density_supplied = !missing(.density),
    .sigma = .sigma,
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    stabilize = stabilize,
    stabilization_score = stabilization_score,
    .density = .density,
    numerator = numerator,
    ...
  )
}

#' @export
wt_att.ps_trim <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_att.numeric,
    modification_type = "trim",
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    ...
  )
}

#' @export
wt_atu.ps_trim <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_atu.numeric,
    modification_type = "trim",
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    ...
  )
}

#' @export
wt_atm.ps_trim <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_atm.numeric,
    modification_type = "trim",
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    ...
  )
}

#' @export
wt_ato.ps_trim <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_ato.numeric,
    modification_type = "trim",
    density_supplied = !missing(.density),
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    .sigma = .sigma,
    .density = .density,
    numerator = numerator,
    alpha = alpha,
    alpha_supplied = !missing(alpha),
    ...
  )
}

#' @export
wt_ate.ps_trunc <- function(
  .propensity,
  .exposure,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_ate.numeric,
    modification_type = "trunc",
    .sigma = .sigma,
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    stabilize = stabilize,
    stabilization_score = stabilization_score,
    .density = .density,
    numerator = numerator,
    ...
  )
}

#' @export
wt_att.ps_trunc <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_att.numeric,
    modification_type = "trunc",
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    ...
  )
}

#' @export
wt_atu.ps_trunc <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_atu.numeric,
    modification_type = "trunc",
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    ...
  )
}

#' @export
wt_atm.ps_trunc <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_atm.numeric,
    modification_type = "trunc",
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    ...
  )
}

#' @export
wt_ato.ps_trunc <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_ato.numeric,
    modification_type = "trunc",
    density_supplied = !missing(.density),
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    .sigma = .sigma,
    .density = .density,
    numerator = numerator,
    alpha = alpha,
    alpha_supplied = !missing(alpha),
    ...
  )
}

#' @export
wt_entropy.ps_trim <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_entropy.numeric,
    modification_type = "trim",
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    ...
  )
}

#' @export
wt_entropy.ps_trunc <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_entropy.numeric,
    modification_type = "trunc",
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    ...
  )
}

#' @export
wt_cens.ps_trim <- function(
  .propensity,
  .exposure,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_cens.numeric,
    modification_type = "trim",
    density_supplied = !missing(.density),
    .sigma = .sigma,
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    stabilize = stabilize,
    stabilization_score = stabilization_score,
    .density = .density,
    numerator = numerator,
    ...
  )
}

#' @export
wt_cens.ps_trunc <- function(
  .propensity,
  .exposure,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_cens.numeric,
    modification_type = "trunc",
    .sigma = .sigma,
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    stabilize = stabilize,
    stabilization_score = stabilization_score,
    .density = .density,
    numerator = numerator,
    ...
  )
}

# --------------------------------------------------------------------
#  Categorical exposure weight calculations
# --------------------------------------------------------------------

calculate_categorical_weights <- function(
  ps_matrix,
  .exposure,
  estimand,
  .focal_level = NULL,
  stabilize = FALSE,
  stabilization_score = NULL,
  numerator_model = NULL,
  call = rlang::caller_env()
) {
  # Ensure exposure is a factor
  .exposure <- transform_exposure_categorical(
    .exposure,
    .focal_level,
    call = call
  )

  # The numerator is gathered from the model's fitted column named for the level
  # each unit took, so the levels the model reports have to be the levels the
  # exposure has. That is read here rather than where the rest of the model is
  # checked because the exposure has only just been made a factor: a character
  # exposure has no levels to compare until then.
  if (!is.null(numerator_model)) {
    check_multinom_levels(
      numerator_model,
      levels(.exposure),
      arg = "stabilize",
      remedy = "Fit the numerator model to the exposure being weighted.",
      call = call
    )
  }

  # Validate propensity score matrix
  ps_matrix <- check_ps_matrix(ps_matrix, .exposure, call = call)

  # Get dimensions
  n <- length(.exposure)
  k <- nlevels(.exposure)
  levels_exp <- levels(.exposure)

  # Extract the propensity score for each unit's actual exposure, e_{i,Z_i}.
  # `check_ps_matrix()` has put the columns in level order, so the integer code
  # of the exposure is the column to read.
  e_actual <- ps_matrix[cbind(seq_len(n), as.integer(.exposure))]

  # A unit whose level is missing has no column to read, so the index above
  # already returns a missing score for it. A row holding any missing score is
  # not a probability vector, so it has no score to read either. There is no
  # weight to give either unit, so both are missing here just as they are on
  # the binary and continuous paths.
  #
  # Which rows those are is worth reading only once the matrix is known to hold
  # a missing score at all: `complete.cases()` visits every cell and builds a
  # flag for every row, where `anyNA()` builds nothing and stops at the first
  # missing value it finds.
  missing_exposure <- is.na(.exposure)
  if (anyNA(ps_matrix)) {
    e_actual[!stats::complete.cases(ps_matrix)] <- NA_real_
  }

  if (!estimand %in% ipw_estimands) {
    abort(
      "Unknown estimand: {estimand}",
      error_class = "propensity_unknown_estimand_error",
      call = call
    )
  }

  # The tilting function h(e_i) reads the focal column for ATT and ATU and
  # treats every level alike otherwise.
  focal_idx <- NULL
  if (estimand %in% c("att", "atu")) {
    check_focal_level_required(.focal_level, estimand, call = call)
    focal_idx <- which(levels_exp == .focal_level)
  }
  h_e <- ps_tilt_categorical(ps_matrix, estimand, focal_idx)

  # Calculate weights: w_i = h(e_i) / e_{i,Z_i}
  weights <- h_e / e_actual

  # Apply stabilization only for ATE
  if (isTRUE(stabilize)) {
    if (estimand != "ate") {
      abort(
        "Stabilization is only supported for ATE with categorical exposures.",
        error_class = "propensity_stabilize_categorical_error",
        call = call
      )
    }

    if (!is.null(numerator_model)) {
      # A fitted numerator is the conditional probability of the level each unit
      # took, read out of the column named for that level rather than out of the
      # column in that position. A unit with no observed level names no column
      # and so takes a missing numerator, which is the answer the denominator
      # gather and the marginal stabilizer already give it.
      p_fit <- stats::fitted(numerator_model)
      column <- match(as.character(.exposure), colnames(p_fit))
      weights <- weights * p_fit[cbind(seq_len(n), column)]

      # The model itself travels back with the weights, the way the binary
      # route's does, so that it reaches the `psw` by the route every other
      # exposure record takes.
      attr(weights, "numerator_model") <- numerator_model
    } else if (!is.null(stabilization_score)) {
      weights <- weights * stabilization_score
    } else {
      # Every marginal is a share of the units with an observed level, so with
      # none observed each one is 0 / 0. Weights that are missing everywhere are
      # not an answer to the call that was made, so the degenerate stabilizer is
      # reported rather than returned.
      if (all(missing_exposure)) {
        abort(
          c(
            "Can't stabilize categorical weights when {.arg .exposure} has no
             observed values.",
            x = "Every observation is missing, so every marginal probability
                 is undefined.",
            i = "Supply {.arg stabilization_score}, or leave
                 {.code stabilize = FALSE}."
          ),
          error_class = "propensity_stabilize_categorical_error",
          call = call
        )
      }

      # For categorical, use marginal probabilities. `table()` counts only the
      # units with an observed level, so the denominator has to match or the
      # marginals sum to less than 1 whenever the exposure is missing.
      p_marginal <- table(.exposure) / sum(!missing_exposure)

      # Each unit's stabilizer is the marginal for the level it took, gathered
      # by name in one pass the way the fitted numerator above is. A unit with
      # no observed level names no marginal and so keeps the missing weight the
      # denominator gather has already given it. The marginals are dropped to a
      # bare numeric first so that the gather returns a vector rather than a
      # one-dimensional table whose dimnames would travel on into the weights.
      stab_wts <- as.numeric(p_marginal)[
        match(as.character(.exposure), names(p_marginal))
      ]

      weights <- weights * stab_wts
    }
  }

  # Add attributes for categorical weights
  attr(weights, "n_categories") <- k
  attr(weights, "category_names") <- levels_exp
  if (!is.null(.focal_level)) {
    attr(weights, "focal_category") <- .focal_level
  }

  weights
}

# ps_calib methods ----

#' @export
wt_ate.ps_calib <- function(
  .propensity,
  .exposure,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_ate.numeric,
    modification_type = "calib",
    .sigma = .sigma,
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    stabilize = stabilize,
    stabilization_score = stabilization_score,
    .density = .density,
    numerator = numerator,
    ...
  )
}

#' @export
wt_att.ps_calib <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_att.numeric,
    modification_type = "calib",
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    ...
  )
}

#' @export
wt_atu.ps_calib <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_atu.numeric,
    modification_type = "calib",
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    ...
  )
}

#' @export
wt_atm.ps_calib <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_atm.numeric,
    modification_type = "calib",
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    ...
  )
}

#' @export
wt_ato.ps_calib <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  alpha = 0.01,
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_ato.numeric,
    modification_type = "calib",
    density_supplied = !missing(.density),
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    .sigma = .sigma,
    .density = .density,
    numerator = numerator,
    alpha = alpha,
    alpha_supplied = !missing(alpha),
    ...
  )
}

#' @export
wt_dose_overlap.ps_trim <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "continuous"),
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated")
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_dose_overlap.numeric,
    modification_type = "trim",
    density_supplied = !missing(.density),
    exposure_type = exposure_type,
    .sigma = .sigma,
    .density = .density,
    numerator = numerator,
    ...
  )
}

#' @export
wt_dose_overlap.ps_trunc <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "continuous"),
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated")
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_dose_overlap.numeric,
    modification_type = "trunc",
    density_supplied = !missing(.density),
    exposure_type = exposure_type,
    .sigma = .sigma,
    .density = .density,
    numerator = numerator,
    ...
  )
}

#' @export
wt_dose_overlap.ps_calib <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "continuous"),
  ...,
  .sigma = NULL,
  .density = "normal",
  numerator = c("marginal", "integrated")
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_dose_overlap.numeric,
    modification_type = "calib",
    density_supplied = !missing(.density),
    exposure_type = exposure_type,
    .sigma = .sigma,
    .density = .density,
    numerator = numerator,
    ...
  )
}

#' @export
wt_entropy.ps_calib <- function(
  .propensity,
  .exposure,
  exposure_type = c("auto", "binary", "categorical"),
  .focal_level = NULL,
  .reference_level = NULL,
  ...,
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_entropy.numeric,
    modification_type = "calib",
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    ...
  )
}

#' @export
wt_cens.ps_calib <- function(
  .propensity,
  .exposure,
  .sigma = NULL,
  exposure_type = c("auto", "binary", "continuous"),
  .focal_level = NULL,
  .reference_level = NULL,
  stabilize = NULL,
  stabilization_score = NULL,
  ...,
  .density = "normal",
  numerator = c("marginal", "integrated"),
  .treated = NULL,
  .untreated = NULL
) {
  calculate_weight_from_modified_ps(
    .propensity = .propensity,
    .exposure = .exposure,
    weight_fn = wt_cens.numeric,
    modification_type = "calib",
    .sigma = .sigma,
    exposure_type = exposure_type,
    .focal_level = .focal_level,
    .reference_level = .reference_level,
    .treated = .treated,
    .untreated = .untreated,
    stabilize = stabilize,
    stabilization_score = stabilization_score,
    .density = .density,
    numerator = numerator,
    ...
  )
}
