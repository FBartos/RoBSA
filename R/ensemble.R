# Bind every selected occurrence to one complete joint row. The columns
# omitted by a nested model are fixed zero effects. An exponential model
# has no shape coordinate, represented by an explicit undefined mask.
# See `.bind_ensemble()` for the model and estimand.
.source <- function(component, model, plan, i, events) {
  ids <- c(plan$design$ids, "aux")
  if (component$status=="exact") {
    value <- matrix(component$values,1L,dimnames=list(NULL,names(component$values)))
    atoms <- matrix(TRUE,1L,ncol(value),dimnames=dimnames(value))
    by_chain <- list(1L)
    generation <- 0L
  } else {
    x <- component$fit$population
    value <- as.matrix(x)
    atoms <- BayesTools::bt_sample_masks(x)$atom
    info <- BayesTools::bt_sample_info(x)
    by_chain <- split(seq_len(nrow(value)),info$chain)
    generation <- component$fit$generation
  }
  keep <- intersect(ids,colnames(value))
  values <- matrix(0,nrow(value),length(ids),dimnames=list(NULL,ids))
  fixed <- matrix(TRUE,nrow(values),ncol(values),dimnames=dimnames(values))
  values[,keep] <- value[,keep,drop=FALSE]
  fixed[,keep] <- atoms[,keep,drop=FALSE]
  if (plan$grid$family[i]=="exp-aft") {
    values[,"aux"] <- NA_real_
    fixed[,"aux"] <- NA
  }
  columns <- events[rep(i,nrow(value)),,drop=FALSE]
  chains <- lapply(by_chain,function(index) {
    z <- values[index,,drop=FALSE]
    if (component$status=="sampled") {
      iteration <- info$iteration[index]
      attr(z,"mcpar") <- c(iteration[1L],iteration[length(index)],component$fit$execution$thin)
    }
    z
  })
  BayesTools::bt_draws(chains, events=columns, atoms=fixed, defined=!is.na(values), generation=generation)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Evidence for a predictor alternative or a survival family
#'
#' Supplies event probabilities and log Bayes factors to `.bind_ensemble()`.
#'
#' @section Model and estimand of the inclusion Bayes factor:
#' Let \eqn{p_i} be effective prior mass on AFT model \eqn{i} and
#' \eqn{Z_i} its marginal likelihood for the same censored observations.
#' An event \eqn{A} selects one family or the models flagged in
#' `grid$included` for a term, including compulsory appearances.
#' The term complement combines explicit nulls and models omitting the term.
#' \deqn{B_{10}=\frac{P(A\mid y)}{P(A^c\mid y)}\frac{P(A^c)}{P(A)}.}
#'
#' @section Derivation:
#' 1. `.events()` supplies membership. Split positive-prior models into
#'    `on` and `off`. Sum `prior` on each side for its prior probability.
#' 2. Bayes' rule cancels the normalizer of the posterior model masses.
#'    With `weighted` equal to \eqn{b_i=\log p_i+\log Z_i},
#'    \deqn{\mathrm{log\_odds}=\log\sum_{i\in A} e^{b_i}-\log\sum_{i\in A^c}e^{b_i}.}
#'    `logsum` subtracts the maximum before exponentiation and adds it back
#'    after taking logs. `post` is the inverse logit of these log odds.
#' 3. Subtract the log prior odds to obtain `bf`. If either side is empty,
#'    the event probability stays at its prior value and the ratio is undefined.
#' 4. The report treats any label starting with `family:` as a distribution,
#'    so it mislabels an interaction such as `family:x` as distribution `x`.
#'
#' @section What must not change:
#' Use declared hypotheses even for nonzero nulls. Sum both sides directly
#' so rounding a displayed probability to one does not erase the other side.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths.R` and `tests/testthat/test-event-targets.R`.
#'
#' @param grid Model families and inclusion indicators.
#' @param prior Normalized effective prior probabilities.
#' @param logml Model log marginal likelihoods.
#' @return Event counts, probabilities and natural log Bayes factors.
#' @noRd
.inference <- function(grid,prior,logml) {
  events <- .events(grid)
  active <- which(prior>0)
  logsum <- function(x) max(x)+log(sum(exp(x-max(x))))
  report <- function(label) {
    on <- active[events[active,label]]
    off <- setdiff(active,on)
    p <- sum(prior[on])
    if (!length(on) || !length(off)) {
      post <- p
      bf <- NA_real_
    } else {
      # Evaluate both odds in log space even when a displayed probability
      # rounds to one. Unselected models contribute no spurious evidence.
      weighted <- log(prior) + logml
      log_odds <- logsum(weighted[on]) - logsum(weighted[off])
      post <- stats::plogis(log_odds)
      bf <- log_odds - log(p) + log(sum(prior[off]))
    }
    data.frame(component=if (startsWith(label,"family:")) "distribution" else "inclusion",
               parameter=sub("^family:","",label), n_models=length(on), prior_prob=p, post_prob=post, log_BF=bf)
  }
  do.call(rbind,lapply(colnames(events),report))
}

.model_diagnostics <- function(components) {
  output <- lapply(seq_along(components), function(i) {
    table <- components[[i]]$diagnostics
    if (is.null(table)) return(NULL)
    table$parameter <- .coefficient_label(table$parameter)
    data.frame(component=paste0("diagnostics/",i),table,row.names=NULL)
  })
  if (!any(lengths(output))) return(data.frame(component=character(),parameter=character(),
    MCMC_error=numeric(),MCMC_SD_error=numeric(),ESS=numeric(),R_hat=numeric()))
  do.call(rbind,output)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior model mass and the joint survival population
#'
#' Combines component records for `RoBSA()` and updates.
#'
#' @section Model and estimand of the model average:
#' For model \eqn{i}, let \eqn{\Pi_i} be the joint prior on
#' coefficients and auxiliary and \eqn{L_i} the likelihood from `.score()`.
#' Given effective model probabilities \eqn{p_i}, the posterior law is
#' \deqn{Z_i=\int L_i(\theta)\,d\Pi_i(\theta),\qquad w_i=\frac{p_i Z_i}{\sum_k p_k Z_k},\qquad P(i,d\theta\mid y)=w_i\,\frac{L_i(\theta)}{Z_i}d\Pi_i(\theta).}
#' The integral collapses to a likelihood for fixed parameters. Otherwise
#' the component supplies an estimate of log evidence and its Monte Carlo error.
#' Improper priors in \eqn{\Pi_i} are defined up to constants shared by all models.
#' `.check_improper()` refuses models with unmatched improper priors, whose
#' arbitrary constants would leave model odds and Bayes factors unidentified.
#'
#' @section Derivation:
#' 1. The initial weights multiply the family weight by each selected term
#'    weight, including compulsory terms. Reweighting supplies whole-model
#'    weights. Keep the normalized `prior_prob`. If removal is requested,
#'    zero failed weights and renormalize the remainder for `effective_prior`.
#'    Zero-prior models are excluded. A remaining failure or no active model
#'    prevents formation of the population.
#' 2. Send `logml`, `prior` and statuses to `BayesTools::bt_model_weights()`
#'    for `post_prob` and use `.inference()` for event comparisons.
#' 3. `.source()` gives `BayesTools::bt_draws()` one exact row or the
#'    sampled chains with their iteration metadata. Align columns on the
#'    union design. Absent predictors are fixed at zero. Exponential `aux`
#'    is undefined. Retain the atom and defined masks and repeat each
#'    model's events for every row.
#' 4. Send these `blocks` and \eqn{\log p_i+\log Z_i} for active `rows`
#'    to `BayesTools::bt_ensemble()`. Each of \eqn{n_i} rows in model
#'    \eqn{i} carries mass \eqn{w_i/n_i}. Compact storage computes the
#'    same default summaries before releasing the population.
#'
#' @section What must not change:
#' A longer chain cannot raise a model's mass. Preserve failure states,
#' original priors, aligned rows and the distinction between absent
#' coefficients and an undefined auxiliary.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ensemble.R` and `tests/testthat/test-maths.R`.
#'
#' @param plan Fitted designs, events and component priors.
#' @param components Records in grid order.
#' @param control Failure policy and storage settings.
#' @return A survival analysis record.
#' @noRd
.bind_ensemble <- function(plan, components, control) {
  table <- .grid_table(plan$grid)
  table$status <- vapply(components,"[[","","status")
  table$logml <- vapply(components,"[[",0,"logml")
  table$mcse_logml <- vapply(components,function(z) {
    if (z$status=="exact") 0 else if (z$status=="sampled") z$evidence$bridge$mcse_logml else NA_real_
  },0)
  table$status[table$prior_prob==0] <- "excluded"
  table$issue <- vapply(components,function(z) if (is.null(z$issue)) NA_character_ else z$issue,"")
  prior <- table$prior_prob
  failed <- table$status=="failed"
  if (any(failed) && isTRUE(control$convergence_checks$remove_failed)) {
    prior[failed] <- 0
    if (sum(prior)>0) prior <- prior/sum(prior)
  }
  table$effective_prior <- prior
  inference <- population <- NULL
  table$post_prob <- ifelse(prior==0,0,NA_real_)
  rows <- which(prior>0)
  if (length(rows) && !any(failed[rows])) {
    table$post_prob <- BayesTools::bt_model_weights(table$logml,prior,table$status)
    inference <- .inference(plan$grid,prior,table$logml)
    events <- .events(plan$grid)
    blocks <- lapply(rows,function(i) .source(components[[i]],plan$models[[i]],plan,i,events))
    names(blocks) <- as.character(rows)
    population <- BayesTools::bt_ensemble(blocks,log(prior[rows])+table$logml[rows])
  }
  diagnostics <- .model_diagnostics(components)
  comp_warnings <- unlist(lapply(components, function(z) z$warnings), use.names=FALSE)
  warnings <- unique(c(plan$warnings, comp_warnings))
  warnings <- warnings[!is.na(warnings) & nzchar(warnings)]
  # Older readers may ignore the log-time offset in a saved cell. Mark
  # every update too, including those that retain earlier declarations.
  details <- list(schema=3L,call=plan$call,table=table,inference=inference,
                  diagnostics=diagnostics,warnings=warnings,controls=control,rows=rows,
                  tested_terms=plan$tests,term_names=names(plan$choices),
                  component_priors=plan$component_priors)
  full <- c(details,list(components=components,plan=plan,population=population,
                 capabilities=c("prediction","samples","update","plots")))
  fit <- BayesTools::bt_record("RoBSA",full)
  if (control$save=="all") return(fit)

  # The compact contract retains precomputed summaries and diagnostics,
  # with neither model chains nor bridge arrays held via closures.
  retained <- if (!is.null(inference)) {
    est <- .term_estimates(fit, FALSE)
    cond <- .term_estimates(fit, TRUE)
    list(
      estimates = est,
      estimates_axes = if (!is.null(est)) .robsa_estimates_axes(plan$design, as.character(est$parameter)) else NULL,
      conditional = cond,
      conditional_axes = if (!is.null(cond)) .robsa_estimates_axes(plan$design, as.character(cond$parameter)) else NULL,
      family = .family_estimates(fit),
      individual = .model_estimates(fit)
    )
  }
  BayesTools::bt_record("RoBSA", c(details,list(retained=retained,capabilities=character())))
}

# The occurrence model column refers to rows in x$rows.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint draws under one conditioning event
#'
#' Supplies posterior rows for summaries and plots.
#'
#' @section Model and estimand of the selected population:
#' For AFT models with posterior mass \eqn{w_i} and \eqn{n_i} retained rows,
#' let \eqn{A} select the whole ensemble, a family or a term inclusion event.
#' A compulsory term present in every active model leaves all masses unchanged.
#' The conditional mass of occurrence \eqn{j} from model \eqn{i} is
#' \deqn{q_{ij}=\frac{1[i\in A]w_i}{n_i\sum_{k\in A}w_k}.}
#'
#' @section Derivation:
#' 1. `.bind_ensemble()` provides the joint population. Pass it and `event`
#'    to `BayesTools::bt_samples()` to restrict and renormalize the rows.
#'    A zero-mass event precludes sampling and pooled prediction.
#'    `.term_estimates()` skips such terms in conditional summaries.
#' 2. With `n` and optional `seed`, sample whole occurrences with replacement
#'    according to \eqn{q_{ij}}. Each selected occurrence then has mass \eqn{1/n}.
#'
#' @section What must not change:
#' Keep each draw's parameters together and preserve the event identity.
#' Index the fitted table through `x$rows` using the returned model index.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ensemble.R`.
#'
#' @param x Fitted ensemble retaining samples.
#' @param event Optional term or prefixed family label.
#' @param n,seed Optional resampling size and seed.
#' @return A weighted joint sample projection.
#' @name survival_samples
#' @noRd
NULL

#' Extract joint posterior draws and model-averaged estimates
#'
#' Use `survival_samples()` to select aligned rows of the weighted ensemble.
#' Each row supplies the predictor coefficients and the auxiliary parameter
#' from the same model and draw. Use `coef()` for model-averaged posterior
#' means and `as.data.frame()` for full-precision tables.
#'
#' @param x A [RoBSA()] fit, or a [summary.RoBSA()] result for conversion.
#'   Sample extraction requires `save = "all"`.
#' @param event Optional formula term label to condition on its alternative,
#'   or a family name prefixed with `"family:"`, e.g. `"family:weibull-aft"`.
#'   Without an event use all active models. A declared event with no
#'   active model raises `bt_empty_event`.
#' @param n Optional positive integer. By default keep all selected draws
#'   with their posterior weights. Supply `n` to resample that many joint
#'   rows with replacement and return equal weights.
#' @param seed Optional nonnegative integer for resampling. Requires `n`.
#' @param object A [RoBSA()] fit.
#' @param row.names Optional row names for the resulting data frame.
#' @param optional,stringsAsFactors Accepted for compatibility. Columns
#'   retain their table names and character labels regardless of these settings.
#' @param ... Reserved. Additional arguments are rejected.
#'
#' @details
#' An active model has positive effective prior probability and a successful
#' fit. Each contributes its posterior probability, renormalized within
#' the event and divided equally among its rows. A fully fixed model supplies
#' one row. Use `exp(info$log_weight)` for the weights of the returned rows.
#'
#' The columns are the fitted design coefficients (`x$plan$design$ids`)
#' and `aux`. A term absent from a model contributes zero. For a term
#' under its null hypothesis, the rows contain posterior draws under the
#' declared null prior. A point null contributes its fixed value. The exponential
#' auxiliary is undefined (`NA`). The meaning of `aux` varies by family.
#' Use \code{\link[BayesTools:bt_sample_masks]{BayesTools::bt_sample_masks()}} for the `defined` and `atom` matrices.
#' A fixed value has `atom = TRUE` and an undefined value has `atom = NA`.
#' Compact fits retain coefficient means and summary tables at the default
#' probabilities.
#'
#' @returns `survival_samples()` returns a `bt_samples` object. Use
#'   `as.matrix()` for values and `info <- BayesTools::bt_sample_info(draws)`
#'   for `model`, `chain`, `iteration`, `source`, `occurrence` and `log_weight`.
#'   For draws from fit `x`, `x$rows[info$model]` gives the original model
#'   numbers. A source row can occur more than once after resampling.
#'
#'   `coef()` returns a named numeric vector of predictor means, including
#'   factor level contributions, on the fitted log time scale. These are
#'   the ensemble estimates from [summary.RoBSA()] with the default factor
#'   transformation. The vector is empty for an intercept-only
#'   model. Intercepts and auxiliaries are available by family through
#'   `summary(object, parameters = TRUE)`.
#'
#'   `as.data.frame()` returns a model overview for a fit or stacks the
#'   tables of a summary, with `component` and `parameter` first.
#' @seealso [predict.RoBSA()], [summary.RoBSA()]
survival_samples <- function(x, event=NULL, n=NULL, seed=NULL) {
  .require_fit(x,"samples")
  .check_evidence(x)
  if (!is.null(event) && (!is.character(event) || length(event)!=1L ||
      !event %in% colnames(.events(x$plan$grid)))) .fail("Specify an inclusion event or a 'family:' event.")
  BayesTools::bt_samples(x$population, event=event,n=n,seed=seed)
}
