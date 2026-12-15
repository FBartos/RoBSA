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
  if (is.null(law)) return("None")
  if (isTRUE(attr(law, "prior_none", exact=TRUE))) return("None")
  if (identical(law$distribution, "point") && identical(law$lower, 0) && remove_spike_0) return("")
  if (inherits(law, "structured_law") && !is.null(law$factor_law)) {
    law <- law$factor_law
  }
  if (short_name) return(law$distribution)
  params <- paste(format(unlist(law$parameters), digits=4, trim=TRUE), collapse=", ")
  support <- if (law$distribution != "point" && (is.finite(law$lower) || is.finite(law$upper))) {
    sprintf(" [%g, %g]", law$lower, law$upper)
  } else ""
  paste0(law$distribution, "(", params, ")", support)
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
  plan <- RoBSA(formula=formula, data=data, priors=priors, test_predictors=test_predictors,
                distributions=distributions, distributions_weights=distributions_weights,
                prior_beta_null=prior_beta_null, prior_beta_alt=prior_beta_alt,
                prior_factor_null=prior_factor_null, prior_factor_alt=prior_factor_alt,
                prior_intercept=prior_intercept, prior_aux=prior_aux,
                chains=chains, sample=sample, burnin=burnin, adapt=adapt, thin=thin,
                parallel=parallel, autofit=autofit, autofit_control=autofit_control,
                convergence_checks=convergence_checks, save=save, seed=seed,
                silent=silent, rescale_data=rescale_data, only_priors=TRUE)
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
                   factor=list(null=prior_factor_null,alt=prior_factor_alt),
                   intercept=prior_intercept, aux=prior_aux)
  control <- .control(chains,sample,burnin,adapt,thin,parallel,autofit,autofit_control,
                      convergence_checks,save,seed,silent)
  plan <- .plan(formula,data,priors,test_predictors,distributions,distributions_weights,defaults,rescale_data)
  plan$call <- match.call()
  if (.flag(only_priors,"only_priors")) return(plan)
  components <- .fit_components(plan, seq_along(plan$models), control, is_JASP=dots$is_JASP)
  .bind_ensemble(plan,components,control)
}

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
    if (has_factor_alt) add_defaults$factor$alt <- prior_factor_alt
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
