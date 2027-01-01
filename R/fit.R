# Goodness of Monte Carlo sampling is assessed on actual free coordinates,
# excluding each declared point law. Structural constants need no MCMC.
#' Control adaptive sampling and final convergence checks
#'
#' Use `set_autofit_control()` to limit retries and sampling extensions.
#' Use `set_convergence_checks()` to assess the final draws separately.
#' Both apply to free coordinates. Set an individual diagnostic bound to
#' `NULL` to omit it. Supply finite numbers for all other bounds. With
#' `autofit = FALSE`, final checks still apply. Use `convergence_checks = NULL`
#' in [RoBSA()] to skip them.
#'
#' @name RoBSA_control
#' @param max_Rhat Maximum R-hat, at least one. With one chain, R-hat
#'   is unavailable. A missing R-hat alone does not fail a parameter
#'   with an available effective sample size.
#' @param min_ESS Minimum effective sample size, at least zero.
#' @param max_error Positive upper limit on the Monte Carlo standard error
#'   of the mean, in the units of the fitted parameter.
#' @param max_SD_error Maximum ratio of that error to posterior SD. Use
#'   a positive fraction at most one.
#' @param check_indicators Logical compatibility flag with no effect on
#'   the checks. RoBSA assesses the free parameters within each model.
#' @param remove_failed If `TRUE`, assign failed models zero effective
#'   prior probability and renormalize over the remaining models. This
#'   changes the model space and includes failures of the final diagnostics.
#'   By default a diagnostic violation warns and the model remains eligible.
#'   A failed likelihood, sampling or evidence calculation then prevents
#'   averaging for the whole ensemble.
#' @param balance_probability Logical compatibility flag. RoBSA reports the
#'   original and effective model probabilities separately and does not
#'   rebalance groups of hypotheses.
#' @param max_time Per-model limit checked between attempts and extensions.
#'   Supply `NULL` or a list containing nonnegative `time` and a `unit` of
#'   `"secs"`, `"mins"`, `"hours"`, `"days"`, `"weeks"` or `"years"`.
#' @param sample_extend Positive integer number of additional draws per chain
#'   per extension or `"auto"` for a size based on the diagnostics.
#' @param restarts Nonnegative integer limit on retries after backend errors
#'   during initial fitting.
#' @param max_extend Nonnegative integer limit on extensions per model.
#' @details
#' Inspect `summary(fit, type = "diagnostics")` for the measured values.
#' An unavailable diagnostic counts as a violation when its bound is
#' enabled and the coefficient has no ESS. An unmet adaptive target can
#' produce `RoBSA_autofit_warning`. A violation of the final criteria
#' produces `RoBSA_convergence_warning`. Use [check_RoBSA()] to review
#' the recorded messages.
#' @returns Each constructor returns a named list of settings.
#' @seealso [RoBSA()], [update.RoBSA()], [diagnostics()]
set_convergence_checks <- function(max_Rhat=1.05, min_ESS=500, max_error=NULL,
                                   max_SD_error=NULL, check_indicators=FALSE,
                                   remove_failed=FALSE, balance_probability=TRUE) {
  c(.limits(BayesTools::bt_convergence_checks(max_Rhat,min_ESS,max_error,max_SD_error)),
    list(check_indicators=.flag(check_indicators,"check_indicators"),
         remove_failed=.flag(remove_failed,"remove_failed"),
         balance_probability=.flag(balance_probability,"balance_probability")))
}

#' @rdname RoBSA_control
set_autofit_control <- function(max_Rhat=1.05, min_ESS=500, max_error=NULL, max_SD_error=NULL,
                                max_time=list(time=60,unit="mins"), sample_extend=1000,
                                restarts=10, max_extend=10, check_indicators=FALSE) {
  settings <- .limits(BayesTools::bt_autofit_control(max_Rhat,min_ESS,max_error,max_SD_error,
                                                     max_time,sample_extend,restarts,max_extend))
  settings$check_indicators <- .flag(check_indicators,"check_indicators")
  settings[names(formals(set_autofit_control))]
}

.limits <- function(settings) {
  tryCatch(settings, bt_engine_control_error=function(e) .fail(conditionMessage(e)))
}

.validate_control <- function(x, constructor) {
  if (!is.list(x)) .fail("Use the appropriate settings constructor for each control.")
  .named(x,"control",names(formals(constructor)))
  do.call(constructor,x)
}

.control <- function(chains, sample, burnin, adapt, thin, parallel, autofit, autofit_control,
                     convergence_checks, save, seed, silent) {
  chains <- .count(chains,"chains")
  parallel <- .flag(parallel,"parallel")
  if (!is.character(save) || length(save)!=1L || !save %in% c("all","min")) .fail("Use 'all' or 'min' storage.")
  if (!is.null(seed)) seed <- .count(seed,"seed",0L)
  list(chains=chains,sample=.count(sample,"sample",4L),burnin=.count(burnin,"burnin",0L),
       adapt=.count(adapt,"adapt",0L),thin=.count(thin,"thin"),parallel=parallel,
       autofit=.flag(autofit,"autofit"),
       autofit_control=.validate_control(autofit_control,set_autofit_control),
       convergence_checks=if (!is.null(convergence_checks)) .validate_control(convergence_checks,set_convergence_checks),
       save=save,seed=seed,silent=.flag(silent,"silent"))
}

.chain_diagnostics <- function(fit) {
  free <- names(Filter(function(x) x$distribution!="point", fit$model$priors))
  BayesTools::bt_chain_stats(as.matrix(fit$population)[,free,drop=FALSE],
                             BayesTools::bt_sample_info(fit$population)$chain)
}

# R-hat of a single chain is unavailable and passes. A parameter that never
# moves has no ESS and fails.
.check_diagnostics <- function(diagnostics, limits) {
  BayesTools::bt_check_convergence(diagnostics,limits,required=diagnostics$parameter[is.na(diagnostics$ESS)])
}

.violations <- function(diagnostics, limits) {
  if (is.null(limits)) return(character())
  failed <- .check_diagnostics(diagnostics,limits)$failed
  if (length(failed)) sprintf("%s (%s)",names(failed),failed) else character()
}

.model_seed <- function(seed, index, attempt = 0L, retry = 0L) {
  if (!is.null(seed)) {
    as.integer((as.double(seed)+104729*(index-1)+7907*retry+attempt)%%.Machine$integer.max)
  }
}

# The Gamma scale and shape move together. Learn the slice directions
# near the data, with chain-specific starts that keep the initial mean
# exp(intercept) * shape fixed. Otherwise keep the usual JAGS samplers.
.gamma_block <- function(model, time, chains) {
  sites <- model$sites
  # FactorSlice learns principal directions for at most 32 scalar sites.
  if (length(sites) > 32L) return(NULL)
  intercept <- model$design$ids[model$design$terms == "intercept"]
  coordinates <- c(intercept, "aux")
  if (!all(model$bindings[coordinates] %in% names(sites)) ||
      !all(vapply(model$priors, function(law) isTRUE(law$distribution %in% c("normal","point")), TRUE))) {
    return(NULL)
  }

  positive <- time[time > 0]
  if (!length(positive)) return(NULL)
  spread <- if (chains == 1L) 0 else seq(-1, 1, length.out=chains) / sqrt(length(positive))
  location <- mean(log(positive)) - spread
  aux <- exp(spread)
  inside <- function(x, law) all(x > law$lower & x < law$upper)
  if (!inside(location, model$priors[[intercept]]) || !inside(aux, model$priors$aux)) return(NULL)
  inits <- lapply(seq_len(chains), function(i) {
    BayesTools::bt_initial(model, setNames(c(location[i], aux[i]), coordinates))
  })

  sites <- lapply(sites, function(site) {
    site$role <- "coefficient"
    site$term <- model$groups[[site$id]]
    site$scale <- BayesTools::bt_sampler_scale(site$law)
    site
  })
  if (any(vapply(sites, function(site) is.null(site$scale), TRUE))) return(NULL)
  block <- list(method="FactorSlice", nodes=names(sites))
  list(model=BayesTools::bt_sampler_program(model, list(block), sites), inits=inits)
}

.sample_component <- function(model, index, control, cores = 1L, retry = 0L, inits = NULL) {
  policy <- control$autofit_control
  if (!control$autofit) policy[c("restarts","max_extend")] <- 0L
  assess <- function(fit, checks, required) .check_diagnostics(.chain_diagnostics(fit),checks)
  runtime_warnings <- character()
  record <- function(message) runtime_warnings <<- unique(c(runtime_warnings,message))
  fit <- withCallingHandlers(
    do.call(BayesTools::bt_autofit, c(
      list(model=model,cores=as.integer(cores),seed=.model_seed(control$seed,index,retry=retry),inits=inits),
      control[c("chains","sample","burnin","adapt","thin","silent")],
      list(control=policy,assess=assess)
    )),
    warning=function(w) {
      message <- sprintf("Model (%d): %s",index,conditionMessage(w))
      record(message)
      if (inherits(w,"bt_autofit_warning")) {
        .warn(message,"RoBSA_autofit_warning",model=index)
        invokeRestart("muffleWarning")
      }
    }
  )
  diagnostics <- .chain_diagnostics(fit)
  bad <- if (control$autofit) .violations(diagnostics,policy)
  if (length(bad)) {
    message <- sprintf("Model %d reached 'max_extend' or 'max_time'. Inspect %s.",index,paste(bad,collapse=", "))
    record(message)
    .warn(message,"RoBSA_autofit_warning",model=index,diagnostics=diagnostics)
  }
  list(fit=fit,diagnostics=diagnostics,settings=control,
       runtime_warnings=runtime_warnings,retry=as.integer(retry))
}

.exact_component <- function(model, family, y) {
  values <- vapply(model$priors,function(law) law$parameters$location,0)
  eta <- drop(model$design$matrix %*% values[model$design$ids])
  aux <- if (family=="exp-aft") 1 else values[["aux"]]
  logml <- sum(.score(y$time,eta,aux,family,y$status,y$end))
  if (!is.finite(logml)) .fail("The exact log likelihood exceeds numerical range.", "RoBSA_score_error")
  list(status="exact", values=values, logml=logml,
       runtime_warnings=character(), convergence_warnings=character(), warnings=character(), retry=0L)
}

.is_exact_model <- function(model) {
  all(vapply(model$priors, function(law) law$distribution=="point", TRUE))
}

.fit_component <- function(plan, i, control, cores = 1L, retry = 0L) {
  if (!is.finite(plan$grid$log_weight[i])) {
    return(list(status="excluded", logml=NA_real_,
                runtime_warnings=character(), convergence_warnings=character(), warnings=character(), retry=0L))
  }
  model <- plan$models[[i]]
  if (!control$silent) message(sprintf("Fitting model %d of %d.",i,length(plan$models)))
  stage <- "likelihood"
  sampled <- tryCatch({
    if (.is_exact_model(model)) {
      return(.exact_component(model,plan$grid$family[i],plan$outcomes))
    }
    stage <- "sampling"
    # With short adaptation, directions can reflect the transient from
    # shape one. Use the default adaptation budget as the minimum.
    # The engine runs thin updates per adaptation step.
    block <- if (plan$grid$family[i] == "gamma-aft" &&
                 as.double(control$adapt) * control$thin >= 500) {
      .gamma_block(model, plan$outcomes$time, control$chains)
    }
    if (!is.null(block)) model <- block$model
    .sample_component(model,i,control,cores=cores,retry=retry,inits=block$inits)
  }, error=function(e) {
    message <- sprintf("Model %d failed during %s. %s",i,stage,conditionMessage(e))
    .warn(message,"RoBSA_component_warning",model=i,stage=stage)
    list(status="failed",stage=stage,issue=message,logml=NA_real_,
         runtime_warnings=message,convergence_warnings=character(),warnings=message,retry=as.integer(retry))
  })
  if (identical(sampled$status,"failed")) return(sampled)
  .assess_sample(sampled,i,control)
}

# A change of final diagnostic thresholds can change acceptance without
# changing the sampled population. Reuse an existing evidence calculation
# if it is available, even after a stricter intermediate assessment.
.assess_sample <- function(sampled,i,control) {
  result <- sampled[c("fit","diagnostics","settings")]
  result$evidence <- sampled$evidence
  retry <- if (is.null(sampled$retry)) 0L else as.integer(sampled$retry)
  result$retry <- retry
  runtime_warnings <- if (is.null(sampled$runtime_warnings)) character() else sampled$runtime_warnings
  conv_warnings <- character()
  bad <- .violations(result$diagnostics,control$convergence_checks)
  if (length(bad)) {
    report <- sprintf("Model %d failed convergence checks. Inspect %s.",i,paste(bad,collapse=", "))
    conv_warnings <- report
    .warn(report,"RoBSA_convergence_warning",model=i,diagnostics=result$diagnostics)
    if (isTRUE(control$convergence_checks$remove_failed)) {
      result$runtime_warnings <- runtime_warnings
      result$convergence_warnings <- conv_warnings
      result$warnings <- unique(c(runtime_warnings, conv_warnings))
      return(c(list(status="failed",stage="convergence",issue=report,logml=NA_real_),result))
    }
  }
  if (is.null(result$evidence)) {
    bridge_warnings <- character()
    evidence <- tryCatch(
      withCallingHandlers(
        BayesTools::bt_bridge(result$fit,seed=.model_seed(result$settings$seed,i,7919L,retry=retry),
                              maxiter=50000L,silent=control$silent),
        warning=function(w) {
          bridge_warnings <<- unique(c(bridge_warnings, sprintf("Model (%d): %s", i, conditionMessage(w))))
        }
      ),
      error=identity
    )
    runtime_warnings <- unique(c(runtime_warnings, bridge_warnings))
    if (inherits(evidence,"error") || !isTRUE(evidence$converged)) {
      reason <- if (inherits(evidence,"error")) conditionMessage(evidence) else "The bridge did not converge."
      message <- sprintf("Model %d failed during evidence. %s",i,reason)
      runtime_warnings <- unique(c(runtime_warnings, message))
      result$runtime_warnings <- runtime_warnings
      result$convergence_warnings <- conv_warnings
      result$warnings <- unique(c(runtime_warnings, conv_warnings))
      .warn(message,"RoBSA_component_warning",model=i,stage="evidence")
      return(c(list(status="failed",stage="evidence",issue=message,logml=NA_real_),result))
    }
    if (isFALSE(evidence$usable_evidence) && !length(bridge_warnings)) {
      msg <- sprintf("Model (%d): Bridge sampling posterior exploration is inadequate.", i)
      runtime_warnings <- unique(c(runtime_warnings, msg))
      .warn(msg, "RoBSA_bridge_warning", model=i)
    }
    result$evidence <- evidence
  }
  result$runtime_warnings <- runtime_warnings
  result$convergence_warnings <- conv_warnings
  result$warnings <- unique(c(runtime_warnings, conv_warnings))
  c(list(status="sampled",logml=result$evidence$logml),result)
}

.load_worker <- function(paths) {
  .libPaths(paths)
  loadNamespace("RoBSA")
  NULL
}
environment(.load_worker) <- baseenv()

.run_component_worker <- function(job, plan, control, cores) {
  caught <- list()
  component <- withCallingHandlers(
    .fit_component(plan, job$index, control, cores=cores, retry=job$retry),
    warning=function(w) {
      caught <<- c(caught, list(w))
      invokeRestart("muffleWarning")
    }
  )
  list(component=component, warnings=caught)
}

.fitting_priority <- function(plan, indices) {
  complexity <- vapply(indices, function(i) {
    sum(vapply(plan$models[[i]]$priors, function(law) law$distribution!="point", TRUE))
  }, 0L)
  order(complexity, decreasing=TRUE)
}

.fit_components <- function(plan, indices, control, is_JASP = FALSE, retries = rep(0L, length(indices))) {
  if (!length(indices)) return(list())
  out <- vector("list", length(indices))
  is_sampled <- vapply(indices, function(i) {
    is.finite(plan$grid$log_weight[i]) && !.is_exact_model(plan$models[[i]])
  }, logical(1))
  sampled_pos <- which(is_sampled)
  local_pos <- which(!is_sampled)
  max_cores <- RoBSA.get_option("max_cores")
  workers <- if (control$parallel && length(sampled_pos) > 1L) min(length(sampled_pos), max_cores) else 1L

  if (workers > 1L) {
    all_warnings <- vector("list", length(indices))
    for (pos in local_pos) {
      local_job <- .run_component_worker(list(index=indices[pos], retry=retries[pos]),
                                         plan=plan, control=control, cores=1L)
      out[[pos]] <- local_job$component
      all_warnings[[pos]] <- local_job$warnings
    }
    sampled_idx <- indices[sampled_pos]
    priority <- .fitting_priority(plan, sampled_idx)
    dispatch_jobs <- lapply(priority, function(k) {
      list(index=sampled_idx[k], retry=retries[sampled_pos[k]])
    })
    worker_control <- control
    worker_control$silent <- TRUE
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl), add=TRUE)
    parallel::clusterCall(cl, .load_worker, .libPaths())
    jobs <- parallel::parLapplyLB(cl, dispatch_jobs, .run_component_worker,
                                  plan=plan, control=worker_control, cores=1L)
    inv_order <- order(priority)
    reordered <- jobs[inv_order]
    for (k in seq_along(sampled_pos)) {
      pos <- sampled_pos[k]
      out[[pos]] <- reordered[[k]]$component
      all_warnings[[pos]] <- reordered[[k]]$warnings
    }
    for (pos in seq_along(indices)) {
      for (w in all_warnings[[pos]]) warning(w)
    }
    return(out)
  }

  inner_cores <- if (control$parallel && length(sampled_pos) == 1L) min(control$chains, max_cores) else 1L
  start_fn <- if (isTRUE(is_JASP)) get0("startProgressbar", mode="function")
  tick_fn <- if (isTRUE(is_JASP)) get0("progressbarTick", mode="function")
  if (is.function(start_fn)) do.call(start_fn, list(length(indices)))
  for (pos in seq_along(indices)) {
    out[[pos]] <- .fit_component(plan, indices[pos], control, cores=inner_cores, retry=retries[pos])
    if (is.function(tick_fn)) do.call(tick_fn, list())
  }
  out
}
