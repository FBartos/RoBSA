.no_dots <- function(...) {
  if (...length()) .fail("Unsupported arguments. See the current function signature.")
}

.collect_dots <- function(...) {
  dots <- list(...)
  .named(dots, "arguments", "is_JASP")
  if (!"is_JASP" %in% names(dots) || is.null(dots$is_JASP)) {
    return(list(is_JASP=FALSE))
  }
  list(is_JASP=.flag(dots$is_JASP, "is_JASP"))
}

.format_law_label <- function(law, short_name = FALSE, remove_spike_0 = FALSE) {
  if (is.null(law) || isTRUE(attr(law, "prior_none", exact=TRUE))) return("None")
  if (identical(law$distribution, "point") && identical(law$lower, 0) && remove_spike_0) return("")
  # The contrast of a point prior has no effect.
  info <- BayesTools::bt_law_info(law, show_contrast = !identical(law$distribution, "point"))
  if (short_name) info$family_label else info$label
}

.setup_tables <- function(plan) {
  grid <- plan$grid
  prior_prob <- .weights(grid$log_weight)
  families <- unique(grid$family)
  dist_tab <- data.frame(
    distribution=families,
    models=vapply(families, function(f) sum(grid$family==f), 0L),
    prior_prob=vapply(families, function(f) sum(prior_prob[grid$family==f]), 0),
    row.names=NULL
  )
  comp_tab <- NULL
  if (length(plan$tests)) {
    comp_tab <- data.frame(
      component=plan$tests,
      models=vapply(plan$tests, function(term) sum(grid$included[,term]), 0L),
      prior_prob=vapply(plan$tests, function(term) sum(prior_prob[grid$included[,term]]), 0),
      row.names=NULL
    )
  }
  model_tab <- data.frame(
    Model=seq_along(grid$family),
    Distribution=grid$family,
    Intercept=vapply(seq_along(grid$family), function(i) .format_law_label(plan$intercept[[grid$family[i]]]), ""),
    Auxiliary=vapply(seq_along(grid$family), function(i) {
      f <- grid$family[i]
      if (f=="exp-aft") "None" else .format_law_label(plan$aux[[f]])
    }, ""),
    check.names=FALSE
  )
  for (term in names(plan$choices)) {
    model_tab[[term]] <- vapply(seq_along(grid$family), function(i) {
      side <- if (grid$included[i, term]) "alt" else "null"
      .format_law_label(plan$choices[[term]][[side]])
    }, "")
  }
  model_tab$prior_prob <- prior_prob
  list(distributions=dist_tab, components=comp_tab, models=model_tab)
}

# check_setup shares the constructor and returns before any chain starts.
#' Inspect the ensemble before fitting
#'
#' Check the formula, data, priors and fitting settings without sampling.
#' By default the printed overview gives model counts and prior probabilities
#' by family and by tested term. Counts include zero-weight models.
#' For each tested term the count and probability refer to its alternative.
#' Use `models = TRUE` to inspect prior labels before fitting. Avoid predictor
#' names `Model`, `Distribution`, `Intercept`, `Auxiliary` and `prior_prob`
#' in this display because they clash with its column labels.
#'
#' @inheritParams RoBSA
#' @param models If `TRUE`, show each model's family, priors and probability.
#' @param silent Suppress the printed overview. Validation still runs.
#' @param ... Optional logical `is_JASP` flag, validated only.
#' @returns Invisibly, a data frame with `model`, `family`, `prior_prob`
#'   and a logical `include:<term>` column for each predictor term.
#'   With `models = TRUE` the result is a list of compiled `bt_model`
#'   declarations in the same order.
#' @seealso [RoBSA()], [get_default_prior_aux()]
#' @examples
#' d <- data.frame(time = c(1, 2, 3, 4), observed = c(1, 0, 1, 1))
#' check_setup(Surv(time, observed) ~ 1, d)
check_setup <- function(formula, data, priors=NULL, test_predictors=NULL,
                        distributions=.families, distributions_weights=rep(1,length(distributions)),
                        prior_beta_null=get_default_prior_beta_null(),
                        prior_beta_alt=get_default_prior_beta_alt(),
                        prior_factor_null=get_default_prior_factor_null(),
                        prior_factor_alt=get_default_prior_factor_alt(),
                        prior_intercept=get_default_prior_intercept(),
                        prior_aux=get_default_prior_aux(),
                        chains=3, sample=5000, burnin=2000, adapt=500, thin=1, parallel=FALSE,
                        autofit=TRUE, autofit_control=set_autofit_control(),
                        convergence_checks=set_convergence_checks(),
                        save="all", seed=NULL, silent=FALSE, rescale_data=FALSE, models=FALSE, ...) {
  .flag(models,"models")
  .flag(silent,"silent")
  .collect_dots(...)
  setup <- function(...) RoBSA(formula=formula, data=data, priors=priors, test_predictors=test_predictors,
                distributions=distributions, distributions_weights=distributions_weights,
                prior_beta_null=prior_beta_null, prior_beta_alt=prior_beta_alt,
                prior_factor_null=prior_factor_null,
                prior_intercept=prior_intercept, prior_aux=prior_aux,
                chains=chains, sample=sample, burnin=burnin, adapt=adapt, thin=thin,
                parallel=parallel, autofit=autofit, autofit_control=autofit_control,
                convergence_checks=convergence_checks, save=save, seed=seed,
                silent=silent, rescale_data=rescale_data, only_priors=TRUE, ...)
  # The default takes the contrast of each factor, a stated template does not.
  plan <- if (missing(prior_factor_alt)) setup() else setup(prior_factor_alt=prior_factor_alt)
  if (!silent) {
    overview <- .setup_tables(plan)
    cat("Robust Bayesian survival analysis (set-up)\n")
    if (models) {
      cat("Models overview:\n")
      print(overview$models, row.names=FALSE)
    } else {
      cat("Distributions summary:\n")
      print(overview$distributions, row.names=FALSE)
      if (!is.null(overview$components)) {
        cat("\nComponents summary:\n")
        print(overview$components, row.names=FALSE)
      }
    }
  }
  invisible(if (models) plan$models else .grid_table(plan$grid))
}

#' Fit a robust Bayesian survival analysis
#'
#' Fit an ensemble of accelerated failure time (AFT) models to the same
#' observations. Compare survival distributions and predictor hypotheses
#' with inclusion Bayes factors. Average estimates and predictions using
#' posterior model probabilities.
#'
#' @param formula Two-sided formula with a [survival::Surv()] response,
#'   an intercept, named predictors and optional interactions. Offsets
#'   are unsupported. Use exact
#'   events, right or left censoring, or intervals. Supply finite endpoints
#'   and strictly increasing intervals. Zero is allowed for a right censor
#'   or interval start. Counting process and multistate responses are
#'   unsupported. The term labels `intercept` and `aux` are reserved.
#'   Terms can transform predictors, as in `log(x)`, `poly(x, 2)` and `factor(k)`.
#' @param data Nonempty data frame with one complete observation per row.
#'   Use finite numeric predictors or categorical predictors (factor,
#'   character or logical). Set factor levels explicitly to control their
#'   order. The first level is the reference under treatment coding.
#' @param priors Named list indexed by formula term. A single [prior()] or
#'   [prior_factor()] specifies the alternative. For a tested term, supply
#'   `list(null = ..., alt = ...)` to specify both hypotheses. Entries named
#'   `intercept` and `aux` are lists indexed by family and take precedence over
#'   the corresponding defaults. Use priors on the fitted coefficient scale
#'   without separate multipliers. With a single alternative for a tested
#'   term, the corresponding default supplies the null. Give a pair only
#'   for a tested term.
#' @param test_predictors Character vector of distinct formula term labels
#'   to test. `NULL` or `TRUE` tests all terms. `FALSE` or `""` tests none.
#'   Untested terms use their alternative in every model. Use the labels
#'   from R's formula terms, e.g. `~ x:g + z:g` gives `x:g` and `g:z`.
#' @param distributions Character vector of distinct AFT families. The default
#'   uses all five, [exp-aft], [weibull-aft], [lnorm-aft], [llogis-aft] and
#'   [gamma-aft]. Use these names as strings, e.g. `"exp-aft"`.
#' @param distributions_weights One finite nonnegative prior weight per
#'   family in the specified order, or named by family. At least one must
#'   be positive. Equal weights are the default. Zero disables a family.
#' @param prior_beta_null,prior_beta_alt Default null and alternative priors
#'   for terms containing only continuous predictors.
#' @param prior_factor_null,prior_factor_alt Default null and alternative
#'   priors for terms involving factors. See the factor coding rules in
#'   [RoBSA()].
#' @param prior_intercept Family-specific list of scalar priors for log time
#'   scale (mean log time for the log-normal family).
#' @param prior_aux Family-specific list of scalar priors with positive
#'   support for shape, or for the SD of log time in the log-normal family.
#'   The exponential family has no auxiliary parameter.
#' @param chains Positive number of JAGS chains per sampled model.
#' @param sample Draws to retain per chain before extensions, at least four.
#' @param burnin Number of initial draws to discard per chain after adaptation.
#' @param adapt Adaptation length per chain, in draws at the chosen thinning.
#' @param thin Iterations per draw. Each chain uses `sample * thin` sampling
#'   iterations before extensions, `burnin * thin` burn-in iterations and,
#'   where applicable, `adapt * thin` adaptation iterations. Use integer
#'   counts, with positive `thin` and nonnegative `burnin` and `adapt`.
#' @param parallel If `TRUE`, fit multiple sampled models on a PSOCK worker
#'   pool or parallelize chains for a single sampled model. Set the budget
#'   with `RoBSA.options(max_cores = 2L)`. See [RoBSA.options()].
#' @param autofit Allow retries and extend chains until the sampling criteria
#'   are met or the limits are reached.
#' @param autofit_control Settings from [set_autofit_control()].
#' @param convergence_checks Final assessment from [set_convergence_checks()].
#'   Use `NULL` to skip it. By default diagnostic failures warn, while a
#'   failed likelihood, sampling or evidence calculation blocks averaging.
#' @param save `"all"` keeps draws, diagnostics and evidence calculations.
#'   `"min"` keeps precomputed summaries and diagnostics. Prediction, sample
#'   extraction, plotting and updating require `"all"`.
#' @param seed Optional nonnegative integer for per-model sampling and
#'   bridge estimation. Prediction also uses this seed when resampling.
#' @param silent Suppress progress messages. Diagnostic warnings remain
#'   visible. Model workers run silently.
#' @param rescale_data Center continuous predictors and divide by their
#'   sample SD before forming interactions. This requires positive finite
#'   SDs. Priors and reported coefficients refer to the resulting design.
#'   Predictions reuse the fitted transformation.
#' @param ... Optional logical `is_JASP` to use available JASP progress
#'   callbacks outside the model worker pool.
#' @param only_priors Return the model specification without fitting.
#'
#' @details
#' A one-unit increase in the linear predictor multiplies each conditional
#' survival time quantile by `exp(1)` at fixed family and auxiliary value.
#' For example, without interactions, exponentiating a treatment coefficient
#' gives the ratio of survival time quantiles to the reference group.
#' The intercept is the log scale at zero values of the design columns
#' other than the intercept. With centered factor coding this corresponds
#' to averaging over levels on the linear predictor scale.
#'
#' Each tested term doubles the number of models per family. The grid warns
#' above 50 models and rejects more than 100,000. Families vary fastest,
#' then tested terms in formula order. The prior weight of a model is the
#' family weight times the selected prior weight of every predictor term,
#' including compulsory terms. Inclusion refers to the declared alternative.
#' A nonzero point null still counts as a null. Intercept and auxiliary
#' prior weights do not enter the model weights. Posterior probabilities
#' are proportional to effective prior probabilities times marginal
#' likelihoods. For inclusion odds and Bayes factors see [summary.RoBSA()].
#'
#' RoBSA compiles the design and priors for each model with BayesTools.
#' When all parameters are fixed, the observed log likelihood gives the
#' log marginal likelihood directly. Otherwise RoBSA samples with JAGS and
#' uses an independent JAGS likelihood replay for bridge sampling.
#' Exact events contribute a density in the observed time units.
#' Censored observations contribute the probability of the corresponding
#' time range. The response and design retain the input row order.
#' Within a model, rows with identical design values share a linear
#' predictor. Columns fixed at zero do not distinguish rows.
#'
#' RoBSA uses a joint slice sampler for eligible Gamma models when
#' `adapt * thin` gives at least 500 adaptation updates per chain and
#' the usual JAGS samplers otherwise. The joint sampler requires a free
#' intercept and shape, at most 32 free parameters and normal priors
#' with usable initial widths. At least one event time, one-sided
#' censoring time or lower endpoint of an interval must be positive.
#' Each chain must be able to start within the prior bounds, with the
#' intercept near the mean of the logged positive times and shape near one.
#'
#' With many observations and a large shape, even a long first adaptation
#' can learn poor directions. Automatic extensions adapt again. With
#' `autofit = FALSE` some coefficients can mix slowly. When extending a
#' joint fit manually with [BayesTools::bt_refit()], specify `adapt = 500`.
#'
#' @section Factor coding:
#' A main effect sets its factor's coding. Without a main effect, an
#' explicit interaction prior can set the coding of each unassigned factor.
#' Explicit declarations for a factor must agree across hypotheses and
#' terms. A point at zero imposes no restriction. Conflicts raise
#' `RoBSA_contrast_error`.
#'
#' The alternative factor template `prior_factor_alt` supplies the default coding.
#' The coding decides which priors a term accepts. Mean-difference and
#' orthonormal coding need [prior_factor()] with an `"mnormal"`, `"mt"` or
#' `"mcauchy"` distribution, treatment and independent coding a univariate
#' prior. A point at zero, a flat prior and [BayesTools::prior_regularized()] fit every
#' coding. Other priors, and stated templates with another contrast, raise an
#' error. For a product of two factors, a template with the contrast of one of them
#' fits if both or neither have mean-difference or orthonormal coding. Without a stated template the default standard normal has the form
#' that fits the coding.
#'
#' An orthonormal main effect for `g` and a treatment-coded main effect for
#' `h` give products of these bases for `g:h`. Such a term also accepts a normal
#' prior with mean zero and without truncation, or any prior that is symmetric
#' about zero if `g` has two levels. State it with [prior()], without a contrast.
#' A normal template with mean zero applies its SD and prior weight to the term.
#' Coding can change the covariance of level effects.
#'
#' @returns A locked `RoBSA` environment. Its `table` has one row per model.
#'   The columns from [check_setup()] identify the model, family, specified
#'   prior probability and alternatives. `status` is `exact`, `sampled`,
#'   `failed` or `excluded`. `logml` is the log marginal likelihood and
#'   `mcse_logml` its Monte Carlo standard error (zero for exact models).
#'   Inspect `issue` for the stage and reason for failure before excluding
#'   a model. `effective_prior` is the probability after any failure removal.
#'   `post_prob` is the posterior probability, zero for zero effective prior
#'   and unavailable for positive weights if averaging fails.
#'
#'   The fit also stores `controls`, `warnings`, `diagnostics`, `inference`
#'   and the model indices `rows` with positive effective prior. Full fits
#'   keep the `plan`, individual `components` and, when averaging succeeds,
#'   the joint `population`. With `only_priors = TRUE` the result is a list
#'   with the design, outcomes, grid, priors and model declarations.
#' @section Conditions:
#' Incompatible fits require refitting (`RoBSA_refit_required`).
#' Missing evidence raises `RoBSA_evidence_error` and operations requiring
#' discarded draws raise `RoBSA_storage_error`. RoBSA issues warnings of
#' class `RoBSA_warning`. Invalid inputs can raise `RoBSA_input_error` or
#' a BayesTools condition. Models can be compared or averaged only when all
#' have the same improper priors, such as `prior("flat", list())`, of the same
#' parameters. Otherwise RoBSA raises `RoBSA_improper_prior`.
#' @seealso [check_setup()], [check_RoBSA()], [update.RoBSA()],
#'   [summary.RoBSA()], [predict.RoBSA()], [calibrate_quartiles()]
#' @examples
#' \dontrun{
#' d <- data.frame(time = c(1, 2, 3, 4), observed = c(1, 0, 1, 1))
#' fit <- RoBSA(Surv(time, observed) ~ 1, d, distributions = "exp-aft",
#'              prior_intercept = list("exp-aft" = prior("point", list(1))))
#' summary(fit)
#' predict(fit, time = c(1, 3))
#'
#' data(cancer, package = "survival")
#' priors <- calibrate_quartiles(median_t = 5, iq_range_t = 10, prior_sd = 0.5)
#' df <- data.frame(
#'   time         = veteran$time / 12,
#'   status       = veteran$status,
#'   treatment    = factor(veteran$trt, levels = 1:2, labels = c("standard", "new")),
#'   karno_scaled = veteran$karno / 100
#' )
#' old <- RoBSA.options()
#' RoBSA.options(check_scaling = FALSE, max_cores = 2L)
#' fit <- RoBSA(
#'   Surv(time, status) ~ treatment + karno_scaled,
#'   data   = df,
#'   priors = list(
#'     treatment    = prior_factor("normal", list(mean = 0.30, sd = 0.15),
#'                                 list(0, Inf), contrast = "treatment"),
#'     karno_scaled = prior("normal", parameters = list(mean = 0, sd = 1))
#'   ),
#'   test_predictors = "treatment",
#'   prior_intercept = priors[["intercept"]],
#'   prior_aux       = priors[["aux"]],
#'   parallel = TRUE, seed = 1
#' )
#' do.call(RoBSA.options, old)
#' summary(fit)
#' }
RoBSA <- function(formula, data, priors=NULL, test_predictors=NULL,
                  distributions=.families, distributions_weights=rep(1,length(distributions)),
                  prior_beta_null=get_default_prior_beta_null(),
                  prior_beta_alt=get_default_prior_beta_alt(),
                  prior_factor_null=get_default_prior_factor_null(),
                  prior_factor_alt=get_default_prior_factor_alt(),
                  prior_intercept=get_default_prior_intercept(),
                  prior_aux=get_default_prior_aux(),
                  chains=3, sample=5000, burnin=2000, adapt=500, thin=1, parallel=FALSE,
                  autofit=TRUE, autofit_control=set_autofit_control(),
                  convergence_checks=set_convergence_checks(),
                  save="all", seed=NULL, silent=TRUE, rescale_data=FALSE, ..., only_priors=FALSE) {
  dots <- .collect_dots(...)
  defaults <- list(beta=list(null=prior_beta_null,alt=prior_beta_alt),
                   factor=list(null=prior_factor_null,alt=prior_factor_alt,standard=missing(prior_factor_alt)),
                   intercept=prior_intercept, aux=prior_aux)
  control <- .control(chains,sample,burnin,adapt,thin,parallel,autofit,autofit_control,
                      convergence_checks,save,seed,silent)
  plan <- .plan(formula,data,priors,test_predictors,distributions,distributions_weights,defaults,rescale_data)
  .check_improper(plan)
  plan$call <- match.call()
  if (.flag(only_priors,"only_priors")) return(plan)
  components <- .fit_components(plan, seq_along(plan$models), control, is_JASP=dots$is_JASP)
  .bind_ensemble(plan,components,control)
}

#' Update a fitted survival ensemble
#'
#' Add models, replace model weights, retry failed components or reassess
#' retained chains under different diagnostic limits. Successful fits keep
#' their original draws.
#'
#' @param object A [RoBSA()] fit saved with `save = "all"`.
#' @param refit_failed Retry failed models with positive weight. When
#'   reassessing a retained chain that failed convergence checks, reuse it
#'   if the new criteria accept it and sampling settings were left unchanged.
#'   Retries also apply when appending or reweighting models. Use `FALSE`
#'   to reassess without retrying failures. Models enabled for the first
#'   time still need fitting.
#' @param distribution One or more distinct family names as in [RoBSA()].
#'   Supply this argument to append models, including additional models
#'   from a family already fitted.
#' @param formula Optional two-sided formula for the added models. Use the
#'   same response and compatible predictor scaling, factor coding and
#'   interaction order. The default uses the union of existing predictors.
#'   An omitted term contributes zero to a nested model.
#' @param priors Term and family priors for added models as in [RoBSA()].
#'   If omitted, reuse the most recent alternative and last declared null
#'   for each term, and the stored family priors. A missing null uses the
#'   corresponding default. Supplying a list, even a partial one, uses
#'   defaults for unspecified entries instead of copying term-specific
#'   and family-specific declarations from `object$plan`.
#' @param test_predictors Terms to test in added models. The default `""`
#'   tests none, as does `FALSE`. Give labels to test a subset or `TRUE` or `NULL` to
#'   test all terms in the added formula.
#' @param model_weights With `distribution`, give one weight per added family
#'   (default one), multiplied by the chosen prior weights of all predictor
#'   terms. Otherwise replace the complete vector of model weights in model
#'   order, or name it by every ID in `object$plan$grid$id`. Repeated
#'   configurations acquire suffixes `#1`, `#2`, etc. Use finite nonnegative
#'   weights with at least one positive entry. A zero disables a family on
#'   addition or a single model on reweighting. The added weights enter
#'   the same normalization as the existing unnormalized model weights.
#'   Reweighting replaces those weights directly, without any further
#'   multiplication by prior weights.
#' @param prior_beta_null,prior_beta_alt Explicit replacements for the
#'   inherited continuous predictor defaults in added models.
#' @param prior_factor_null,prior_factor_alt Explicit replacements for the
#'   inherited factor defaults in added models. Keep existing factor coding.
#' @param prior_intercept,prior_aux Family-specific replacements for the
#'   intercept and auxiliary priors in added models. Existing models keep
#'   their priors. See [RoBSA()] for the roles of the priors.
#' @param chains,adapt,burnin,sample,thin,autofit,parallel,autofit_control,seed
#'   Sampling settings as in [RoBSA()]. Omitted settings inherit the fit's
#'   values. Supply these only for new models or retries, including models
#'   enabled for the first time. Use [RoBSA()] to resample successful models.
#'   An explicit `seed = NULL` clears the seed.
#' @param convergence_checks New final criteria from [set_convergence_checks()].
#'   Omit to keep the current checks or pass `NULL` to disable them.
#' @param save,silent Storage and progress settings as in [RoBSA()].
#'   `NULL` retains the fit's settings.
#' @inheritParams RoBSA
#' @details
#' Changing the final checks reassesses retained sampled models and
#' chains that failed those checks. Disabling a successful model preserves
#' its fit for reuse. The table marks it `excluded` while its weight is
#' zero. Terms absent from some models count as tested in the combined
#' ensemble. Use [check_RoBSA()] to inspect recorded warnings.
#'
#' @returns A new `RoBSA` record with updated probabilities and summaries.
#'   Its stored call is the original [RoBSA()] call.
#' @seealso [check_RoBSA()], [summary.RoBSA()], [check_setup()]
update.RoBSA <- function(object, refit_failed=TRUE, formula=NULL, priors=NULL,
                         test_predictors="", distribution=NULL, model_weights=NULL,
                         prior_beta_null=get_default_prior_beta_null(),
                         prior_beta_alt=get_default_prior_beta_alt(),
                         prior_factor_null=get_default_prior_factor_null(),
                         prior_factor_alt=get_default_prior_factor_alt(),
                         prior_intercept=get_default_prior_intercept(),
                         prior_aux=get_default_prior_aux(),
                         chains=NULL, adapt=NULL, burnin=NULL, sample=NULL, thin=NULL,
                         autofit=NULL, parallel=NULL, autofit_control=NULL,
                         convergence_checks=NULL, save=NULL, seed=NULL, silent=NULL, ...) {
  .require_fit(object,"update")
  refit_failed <- .flag(refit_failed,"refit_failed")
  dots <- .collect_dots(...)
  old <- object$controls
  supplied_controls <- list(chains=chains, adapt=adapt, burnin=burnin, sample=sample, thin=thin,
                            autofit=autofit, parallel=parallel, autofit_control=autofit_control,
                            convergence_checks=convergence_checks, save=save, seed=seed, silent=silent)
  changed_names <- names(supplied_controls)[!vapply(supplied_controls, is.null, TRUE)]
  if (!missing(convergence_checks)) changed_names <- union(changed_names, "convergence_checks")
  if (!missing(seed)) changed_names <- union(changed_names, "seed")
  old[changed_names] <- supplied_controls[changed_names]
  control <- do.call(.control,old)

  plan <- object$plan
  components <- object$components
  add <- !is.null(distribution)
  has_beta_null <- !missing(prior_beta_null)
  has_beta_alt <- !missing(prior_beta_alt)
  has_factor_null <- !missing(prior_factor_null)
  has_factor_alt <- !missing(prior_factor_alt)
  has_intercept <- !missing(prior_intercept)
  has_aux <- !missing(prior_aux)
  prior_override <- c(has_beta_null, has_beta_alt, has_factor_null,
                      has_factor_alt, has_intercept, has_aux)
  if (add) {
    if (is.null(formula)) formula <- plan$formula
    if (!inherits(formula,"formula") || length(formula)!=3L) {
      .fail("Use a two-sided survival formula when adding a model.")
    }
    if (is.null(model_weights)) model_weights <- rep(1,length(distribution))
    add_defaults <- plan$defaults
    if (has_beta_null) add_defaults$beta$null <- prior_beta_null
    if (has_beta_alt) add_defaults$beta$alt <- prior_beta_alt
    if (has_factor_null) add_defaults$factor$null <- prior_factor_null
    if (has_factor_alt) add_defaults$factor[c("alt","standard")] <- list(prior_factor_alt,FALSE)
    if (has_intercept) {
      if (!is.list(prior_intercept) || inherits(prior_intercept, "bt_law")) {
        .fail("Name the priors by family.")
      }
      .named(prior_intercept, "intercept", .families)
      add_defaults$intercept[names(prior_intercept)] <- prior_intercept
    }
    if (has_aux) {
      if (!is.list(prior_aux) || inherits(prior_aux, "bt_law")) {
        .fail("Name the priors by family.")
      }
      .named(prior_aux, "aux", .families)
      add_defaults$aux[names(prior_aux)] <- prior_aux
    }
    if (is.null(priors)) {
      frame <- tryCatch(stats::terms(formula,data=plan$data),error=function(e) .fail(conditionMessage(e)))
      keys <- attr(frame,"term.labels")
      active <- intersect(keys,names(plan$choices))
      # Retain both declared hypotheses for an existing test unless
      # explicitly overridden by replacement prior_* arguments.
      tested <- if (is.null(test_predictors) || isTRUE(test_predictors)) {
        keys
      } else if (isFALSE(test_predictors) || identical(test_predictors,"")) {
        character()
      } else test_predictors
      priors <- list()
      for (term in active) {
        choice <- plan$choices[[term]]
        is_fac <- length(plan$design$term_contrast[[term]]) > 0L
        ov_alt <- if (is_fac) has_factor_alt else has_beta_alt
        ov_null <- if (is_fac) has_factor_null else has_beta_null
        is_tested <- term %in% tested
        keep_null <- is_tested && !ov_null && !is.null(choice$null)
        # The coding of the factors is inherited, so these priors do not declare it.
        if (is_fac) choice <- lapply(choice,function(law) structure(law,RoBSA_template=TRUE))
        if (ov_alt && !keep_null) next
        if (!ov_alt && !keep_null) {
          priors[[term]] <- choice$alt
        } else if (!ov_alt && keep_null) {
          priors[[term]] <- list(alt=choice$alt, null=choice$null)
        } else {
          alt_law <- if (is_fac) prior_factor_alt else prior_beta_alt
          if (is_fac && inherits(alt_law, "bt_law")) attr(alt_law, "RoBSA_template") <- TRUE
          priors[[term]] <- list(alt=alt_law, null=choice$null)
        }
      }
      priors$intercept <- plan$intercept
      if (has_intercept) priors$intercept[names(prior_intercept)] <- prior_intercept
      priors$aux <- plan$aux
      if (has_aux) priors$aux[names(prior_aux)] <- prior_aux
    }
    extra <- .plan(formula,plan$data,priors,test_predictors,distribution,
                   model_weights,add_defaults,plan$scale,plan$design$contrast)
    plan <- .append_plan(plan,extra)
    components <- c(components,vector("list",length(extra$models)))
  } else {
    no_tests <- isFALSE(test_predictors) || identical(test_predictors, "")
    if (!is.null(formula) || !is.null(priors) || !no_tests || any(prior_override)) {
      .fail("Set 'distribution' when adding a model.")
    }
    if (!is.null(model_weights)) {
      if (!is.numeric(model_weights) || !is.null(dim(model_weights)) || length(model_weights)!=length(components) ||
          any(!is.finite(model_weights) | model_weights<0) || !any(model_weights>0)) {
        .fail("Supply one finite nonnegative model weight per component with positive total mass.")
      }
      if (!is.null(names(model_weights))) {
        .named(model_weights, "model_weights", plan$grid$id)
        if (!setequal(names(model_weights), plan$grid$id)) {
          .fail("Name 'model_weights' using every component ID.")
        }
        model_weights <- unname(model_weights[plan$grid$id])
      }
      plan$grid$log_weight <- log(model_weights)
    }
  }
  .check_improper(plan)
  # Fitting settings apply to new components or retries. Existing
  # draws retain their actual per-component settings. Do not silently
  # accept a request to resample a successful ensemble using update().
  sampling <- c("chains","sample","burnin","adapt","thin","parallel","autofit","autofit_control","seed")
  pending <- vapply(components,function(z) is.null(z) || z$status=="excluded" ||
    (refit_failed && z$status=="failed"),TRUE)
  if (!any(pending & is.finite(plan$grid$log_weight)) && any(changed_names %in% sampling)) {
    .fail("Sampling settings require a new or failed component. Use RoBSA() to refit a successful ensemble.")
  }
  to_fit <- integer()
  for (i in seq_along(components)) {
    z <- components[[i]]
    if (!is.finite(plan$grid$log_weight[i])) {
      z$status <- if (is.null(z$fit) && is.null(z$values)) "excluded" else z$status
      if (is.null(z$logml)) z$logml <- NA_real_
      components[[i]] <- z
      next
    }
    # Reuse a failed chain only when the new policy accepts it, or
    # when the caller disabled retries. Re-enabling a component with
    # unchanged diagnostics must follow the same retry rule.
    revised <- "convergence_checks" %in% changed_names
    reactivated <- i<=length(object$components) && !is.finite(object$plan$grid$log_weight[i])
    checkable <- !is.null(z$fit) && (z$status=="sampled" || identical(z$stage,"convergence"))
    reassess <- checkable && (revised || reactivated)
    if (reassess && pending[i]) {
      fails <- isTRUE(control$convergence_checks$remove_failed) &&
        length(.violations(z$diagnostics,control$convergence_checks))>0L
      reassess <- !fails && !any(changed_names %in% sampling)
    }
    if (reassess) components[[i]] <- .assess_sample(z,i,control) else if (pending[i]) {
      to_fit <- c(to_fit, i)
    }
  }
  if (length(to_fit)) {
    retries <- vapply(to_fit, function(i) {
      z <- components[[i]]
      if (is.null(z) || is.null(z$retry)) return(0L)
      if (identical(z$status, "failed") || !is.null(z$fit)) as.integer(z$retry) + 1L else as.integer(z$retry)
    }, 0L)
    components[to_fit] <- .fit_components(plan, to_fit, control, is_JASP=dots$is_JASP, retries=retries)
  }
  .bind_ensemble(plan,components,control)
}
