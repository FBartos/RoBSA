# Bind every selected occurrence to one complete joint row. The columns
# omitted by a nested model are fixed zero effects. An exponential model
# has no shape coordinate, represented by an explicit undefined mask.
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
  details <- list(schema=2L,call=plan$call,table=table,inference=inference,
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

# A character condition names a tested term, or one family prefixed by
# 'family:'. The occurrence model column refers to rows in x$rows.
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
#' and `aux`. A term absent from a model contributes zero. A term under
#' its null contributes according to its declared null prior. The exponential
#' auxiliary is undefined (`NA`). The meaning of `aux` varies by family.
#' Use [BayesTools::bt_sample_masks()] for the `defined` and `atom` matrices.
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
