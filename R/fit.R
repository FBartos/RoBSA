# Goodness of Monte Carlo sampling is assessed on actual free coordinates,
# excluding each declared point law. Structural constants need no MCMC.
set_convergence_checks <- function(max_Rhat=1.05, min_ESS=500, max_error=NULL,
                                   max_SD_error=NULL, check_indicators=FALSE,
                                   remove_failed=FALSE, balance_probability=TRUE) {
  limits <- list(max_Rhat=max_Rhat,min_ESS=min_ESS,max_error=max_error,max_SD_error=max_SD_error)
  for (key in names(limits)) {
    value <- limits[[key]]
    if (!is.null(value) && (!is.numeric(value) || length(value)!=1L || !is.finite(value) ||
        value<=0 || (key=="max_Rhat" && value<1))) .fail(sprintf("Invalid '%s' limit.",key))
  }
  c(limits, list(check_indicators=.flag(check_indicators,"check_indicators"),
                 remove_failed=.flag(remove_failed,"remove_failed"),
                 balance_probability=.flag(balance_probability,"balance_probability")))
}

set_autofit_control <- function(max_Rhat=1.05, min_ESS=500, max_error=NULL, max_SD_error=NULL,
                                max_time=list(time=60,unit="mins"), sample_extend=1000,
                                restarts=10, max_extend=10, check_indicators=FALSE) {
  checks <- set_convergence_checks(max_Rhat,min_ESS,max_error,max_SD_error,
                                   check_indicators=check_indicators)
  if (!is.list(max_time) || !is.numeric(max_time$time) || length(max_time$time)!=1L ||
      is.na(max_time$time) || max_time$time<=0 || !is.character(max_time$unit) ||
      length(max_time$unit)!=1L || !max_time$unit %in% c("secs","mins","hours","days","weeks","years")) {
    .fail("Specify positive 'max_time' with a time and unit.")
  }
  c(checks[1:4],list(max_time=max_time,sample_extend=.count(sample_extend,"sample_extend"),
                     restarts=.count(restarts,"restarts",0L),max_extend=.count(max_extend,"max_extend",0L),
                     check_indicators=checks$check_indicators))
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
  values <- as.matrix(fit$population)
  model <- fit$model
  free <- names(Filter(function(x) x$distribution!="point", model$priors))
  draws <- BayesTools::bt_sample_info(fit$population)
  ids <- split(seq_len(nrow(values)),draws$chain)
  do.call(rbind,lapply(free,function(key) {
    y <- values[,key]
    chain <- lapply(ids,function(i) y[i])
    within <- mean(vapply(chain,stats::var,numeric(1)))
    rhat <- NA_real_
    if (length(chain)>1L) {
      between <- stats::var(vapply(chain,mean,numeric(1)))
      rhat <- if (within>0) sqrt(1-1/length(chain[[1L]]) + between/within) else Inf
    }
    ess <- if (all(vapply(chain,stats::var,numeric(1))>0)) {
      sum(vapply(chain, function(z) as.numeric(coda::effectiveSize(coda::mcmc(z))), numeric(1)))
    } else 0
    data.frame(parameter=key, R_hat=rhat, ESS=ess, error=if (ess>0) stats::sd(y)/sqrt(ess) else Inf,
               SD_error=if (ess>0) 1/sqrt(ess) else Inf)
  }))
}

.violations <- function(d, limits) {
  if (is.null(limits)) return(character())
  result <- character()
  metrics <- c(max_Rhat="R_hat",min_ESS="ESS",max_error="error",max_SD_error="SD_error")
  for (name in names(metrics)) {
    if (is.null(limits[[name]])) next
    field <- metrics[[name]]
    v <- d[[field]]
    bad <- if (field=="ESS") v<limits[[name]] else v>limits[[name]]
    ids <- which(bad)
    if (length(ids)) result <- c(result,sprintf("%s %s %.4g",d$parameter[ids],field,v[ids]))
  }
  result
}

.model_seed <- function(seed, index, attempt = 0L) {
  if (!is.null(seed)) as.integer((as.double(seed)+104729*(index-1)+attempt)%%.Machine$integer.max)
}

.sample_component <- function(model, index, control, cores = 1L) {
  policy <- control$autofit_control
  start <- Sys.time()
  elapsed <- function() {
    if (identical(policy$max_time$unit, "years")) {
      as.numeric(difftime(Sys.time(), start, units="days")) / 365.25 > policy$max_time$time
    } else {
      as.numeric(difftime(Sys.time(), start, units=policy$max_time$unit)) > policy$max_time$time
    }
  }
  settings <- control[c("chains","sample","burnin","adapt","thin","silent")]
  settings$cores <- as.integer(cores)
  retries <- if (control$autofit) policy$restarts else 0L
  warnings <- character()
  for (attempt in 0:retries) {
    settings$seed <- .model_seed(control$seed,index,attempt)
    fit <- tryCatch(do.call(BayesTools::bt_fit, c(list(model=model),settings)), bt_engine_backend_error=identity)
    if (!inherits(fit,"error")) break
    if (!control$autofit || attempt==policy$restarts || elapsed()) stop(fit)
    msg <- sprintf("Retrying model %d after a JAGS error. %s",index,conditionMessage(fit))
    warnings <- c(warnings, msg)
    .warn(msg)
  }
  count <- 0L
  repeat {
    diagnostics <- .chain_diagnostics(fit)
    if (!control$autofit) break
    bad <- .violations(diagnostics,policy)
    if (!length(bad)) break
    if (count>=policy$max_extend || elapsed()) {
      msg <- sprintf("Model %d reached 'max_extend' or 'max_time'. Inspect %s.", index, paste(bad,collapse=", "))
      warnings <- c(warnings, msg)
      .warn(msg, "RoBSA_autofit_warning", model=index, diagnostics=diagnostics)
      break
    }
    fit <- BayesTools::bt_refit(fit,policy$sample_extend,cores=settings$cores)
    count <- count+1L
  }
  list(fit=fit,diagnostics=diagnostics,settings=control,warnings=warnings)
}

.exact_component <- function(model, family, y) {
  values <- vapply(model$priors,function(law) law$parameters$location,0)
  eta <- drop(model$design$matrix %*% values[model$design$ids])
  aux <- if (family=="exp-aft") 1 else values[["aux"]]
  logml <- sum(.score(y$time,eta,aux,family,y$status,y$end))
  if (!is.finite(logml)) .fail("The exact log likelihood exceeds numerical range.", "RoBSA_score_error")
  list(status="exact", values=values, logml=logml, warnings=character())
}

.is_exact_model <- function(model) {
  all(vapply(model$priors, function(law) law$distribution=="point", TRUE))
}

.fit_component <- function(plan, i, control, cores = 1L) {
  if (!is.finite(plan$grid$log_weight[i])) return(list(status="excluded", logml=NA_real_, warnings=character()))
  model <- plan$models[[i]]
  if (!control$silent) message(sprintf("Fitting model %d of %d.",i,length(plan$models)))
  stage <- "likelihood"
  sampled <- tryCatch({
    if (.is_exact_model(model)) {
      return(.exact_component(model,plan$grid$family[i],plan$outcomes))
    }
    stage <- "sampling"
    .sample_component(model,i,control,cores=cores)
  }, error=function(e) {
    message <- sprintf("Model %d failed during %s. %s",i,stage,conditionMessage(e))
    .warn(message,"RoBSA_component_warning",model=i,stage=stage)
    list(status="failed",stage=stage,issue=message,logml=NA_real_,warnings=message)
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
  warnings <- if (is.null(sampled$warnings)) character() else sampled$warnings
  bad <- .violations(result$diagnostics,control$convergence_checks)
  if (length(bad)) {
    report <- sprintf("Model %d failed convergence checks. Inspect %s.",i,paste(bad,collapse=", "))
    warnings <- unique(c(warnings, report))
    .warn(report,"RoBSA_convergence_warning",model=i,diagnostics=result$diagnostics)
    if (isTRUE(control$convergence_checks$remove_failed)) {
      result$warnings <- warnings
      return(c(list(status="failed",stage="convergence",issue=report,logml=NA_real_),result))
    }
  }
  if (is.null(result$evidence)) {
    evidence <- tryCatch(BayesTools::bt_bridge(result$fit,seed=.model_seed(result$settings$seed,i,7919L),
                                                maxiter=50000L,silent=control$silent),
                         error=identity)
    if (inherits(evidence,"error") || !isTRUE(evidence$converged)) {
      reason <- if (inherits(evidence,"error")) conditionMessage(evidence) else "The bridge did not converge."
      message <- sprintf("Model %d failed during evidence. %s",i,reason)
      warnings <- unique(c(warnings, message))
      result$warnings <- warnings
      .warn(message,"RoBSA_component_warning",model=i,stage="evidence")
      return(c(list(status="failed",stage="evidence",issue=message,logml=NA_real_),result))
    }
    result$evidence <- evidence
  }
  result$warnings <- warnings
  c(list(status="sampled",logml=result$evidence$logml),result)
}

.load_worker <- function(paths) {
  .libPaths(paths)
  loadNamespace("RoBSA")
  NULL
}
environment(.load_worker) <- baseenv()

.run_component_worker <- function(i, plan, control, cores) {
  caught <- list()
  component <- withCallingHandlers(
    .fit_component(plan, i, control, cores=cores),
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
  indices[order(complexity, decreasing=TRUE)]
}

.fit_components <- function(plan, indices, control, is_JASP = FALSE) {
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
    for (pos in local_pos) {
      out[[pos]] <- .fit_component(plan, indices[pos], control, cores=1L)
    }
    sampled_idx <- indices[sampled_pos]
    dispatch_idx <- .fitting_priority(plan, sampled_idx)
    worker_control <- control
    worker_control$silent <- TRUE
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl), add=TRUE)
    parallel::clusterCall(cl, .load_worker, .libPaths())
    jobs <- parallel::parLapplyLB(cl, dispatch_idx, .run_component_worker,
                                  plan=plan, control=worker_control, cores=1L)
    by_index <- match(sampled_idx, dispatch_idx)
    reordered <- jobs[by_index]
    for (k in seq_along(sampled_pos)) {
      out[[sampled_pos[k]]] <- reordered[[k]]$component
      for (w in reordered[[k]]$warnings) warning(w)
    }
    return(out)
  }

  inner_cores <- if (control$parallel && length(sampled_pos) == 1L) min(control$chains, max_cores) else 1L
  start_fn <- if (isTRUE(is_JASP)) get0("startProgressbar", mode="function")
  tick_fn <- if (isTRUE(is_JASP)) get0("progressbarTick", mode="function")
  if (is.function(start_fn)) do.call(start_fn, list(length(indices)))
  for (pos in seq_along(indices)) {
    out[[pos]] <- .fit_component(plan, indices[pos], control, cores=inner_cores)
    if (is.function(tick_fn)) do.call(tick_fn, list())
  }
  out
}
