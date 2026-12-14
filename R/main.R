.no_dots <- function(...) {
  if (...length()) .fail("Unsupported arguments. See the current function signature.")
}

# check_setup shares the constructor and returns before any chain starts.
check_setup <- function(formula, data, ..., models=FALSE) {
  args <- list(...)
  .flag(models,"models")
  if ("only_priors" %in% names(args)) .fail("Use 'models' to request model declarations.")
  plan <- do.call(RoBSA,c(list(formula=formula,data=data,only_priors=TRUE),args))
  if (models) plan$models else .grid_table(plan$grid)
}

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
                  save="all", seed=NULL, silent=TRUE, rescale_data=FALSE, only_priors=FALSE) {
  defaults <- list(beta=list(null=prior_beta_null,alt=prior_beta_alt),
                   factor=list(null=prior_factor_null,alt=prior_factor_alt),
                   intercept=prior_intercept, aux=prior_aux)
  control <- .control(chains,sample,burnin,adapt,thin,parallel,autofit,autofit_control,
                      convergence_checks,save,seed,silent)
  plan <- .plan(formula,data,priors,test_predictors,distributions,distributions_weights,defaults,rescale_data)
  if (.flag(only_priors,"only_priors")) return(plan)
  components <- lapply(seq_along(plan$models),function(i) .fit_component(plan,i,control))
  .bind_ensemble(plan,components,control)
}

update.RoBSA <- function(object, refit_failed=TRUE, formula=NULL, priors=NULL,
                         test_predictors=FALSE, distribution=NULL, model_weights=NULL, ...) {
  .require_fit(object,"update")
  refit_failed <- .flag(refit_failed,"refit_failed")
  old <- object$controls
  changes <- list(...)
  .named(changes,"settings",names(old))
  old[names(changes)] <- changes
  control <- do.call(.control,old)
  plan <- object$plan
  components <- object$components
  add <- !is.null(distribution)
  if (add) {
    if (is.null(formula)) formula <- plan$formula
    if (!inherits(formula,"formula") || length(formula)!=3L) {
      .fail("Use a two-sided survival formula when adding a model.")
    }
    if (is.null(model_weights)) model_weights <- rep(1,length(distribution))
    if (is.null(priors)) {
      frame <- tryCatch(stats::terms(formula,data=plan$data),error=function(e) .fail(conditionMessage(e)))
      keys <- attr(frame,"term.labels")
      active <- intersect(keys,names(plan$choices))
      # Retain both declared hypotheses for an existing test. A nonzero
      # or continuous null must not be silently replaced by the zero spike.
      tested <- if (is.null(test_predictors) || isTRUE(test_predictors)) keys else test_predictors
      priors <- setNames(lapply(active,function(term) {
        choice <- plan$choices[[term]]
        if (term %in% tested && !is.null(choice$null)) choice else choice$alt
      }), active)
      priors$intercept <- plan$intercept
      priors$aux <- plan$aux
    }
    extra <- .plan(formula,plan$data,priors,test_predictors,distribution,
                   model_weights,plan$defaults,plan$scale,plan$design$contrast)
    plan <- .append_plan(plan,extra)
    components <- c(components,vector("list",length(extra$models)))
  } else {
    if (!is.null(formula) || !is.null(priors) || !identical(test_predictors,FALSE)) {
      .fail("Set 'distribution' when adding a model.")
    }
    if (!is.null(model_weights)) {
      if (!is.numeric(model_weights) || !is.null(dim(model_weights)) || length(model_weights)!=length(components) ||
          any(!is.finite(model_weights) | model_weights<0) || !any(model_weights>0)) {
        .fail("Supply one finite nonnegative model weight per component with positive total mass.")
      }
      plan$grid$log_weight <- log(model_weights)
    }
  }
  # Fitting settings apply to new components or retries. Existing
  # draws retain their actual per-component settings. Do not silently
  # accept a request to resample a successful ensemble using update().
  sampling <- c("chains","sample","burnin","adapt","thin","parallel","autofit","autofit_control","seed")
  pending <- vapply(components,function(z) is.null(z) || z$status=="excluded" ||
    (refit_failed && z$status=="failed"),TRUE)
  if (!any(pending & is.finite(plan$grid$log_weight)) && any(names(changes) %in% sampling)) {
    .fail("Sampling settings require a new or failed component. Use RoBSA() to refit a successful ensemble.")
  }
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
    revised <- "convergence_checks" %in% names(changes)
    reactivated <- i<=length(object$components) && !is.finite(object$plan$grid$log_weight[i])
    checkable <- !is.null(z$fit) && (z$status=="sampled" || identical(z$stage,"convergence"))
    reassess <- checkable && (revised || reactivated)
    if (reassess && pending[i]) {
      fails <- isTRUE(control$convergence_checks$remove_failed) &&
        length(.violations(z$diagnostics,control$convergence_checks))>0L
      reassess <- !fails && !any(names(changes) %in% sampling)
    }
    if (reassess) components[[i]] <- .assess_sample(z,i,control) else if (pending[i]) {
      components[[i]] <- .fit_component(plan,i,control)
    }
  }
  .bind_ensemble(plan,components,control)
}
