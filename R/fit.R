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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Monte Carlo diagnostics within a survival component
#'
#' Selects the sampled coordinates for `.check_diagnostics()`.
#'
#' @section Model and estimand of the monitored parameters:
#' Given the retained chains of one model, assess the posterior mean error,
#' relative error, effective sample size and scale ratio of every free
#' coefficient and auxiliary parameter.
#'
#' @section Derivation:
#' 1. Take `free` from the declared laws, excluding point masses. Select the
#'    corresponding columns of `fit$population` in prior order.
#' 2. Pass the draws and their chain labels to `BayesTools::bt_chain_stats()`.
#'    For equal chain lengths and estimated spectral densities at zero
#'    \eqn{S_j(0)}, the squared error of the pooled mean is estimated by
#'    \eqn{\mathrm{mean}_j S_j(0)/N} for \eqn{N} draws in total.
#'
#' @section What must not change:
#' Do not classify a constant sampled column as a fixed parameter.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-policy.R` and `tests/testthat/test-gamma-block.R`.
#' @noRd
.chain_diagnostics <- function(fit) {
  free <- names(Filter(function(x) x$distribution!="point", fit$model$priors))
  BayesTools::bt_chain_stats(as.matrix(fit$population)[,free,drop=FALSE],
                             BayesTools::bt_sample_info(fit$population)$chain)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Convergence criteria for a component
#'
#' Applies the adaptive or final limits to `.chain_diagnostics()`.
#'
#' @section Model and estimand of the diagnostic decision:
#' For each free parameter compare the estimated mean error and its ratio
#' to posterior SD with their maxima, ESS with its minimum and the scale
#' ratio with its maximum. Only enabled limits count.
#'
#' @section Derivation:
#' 1. Mark parameters with missing ESS as `required`. A missing enabled
#'    statistic then fails. A missing scale ratio alone with available ESS
#'    is allowed, as for a single chain.
#' 2. `BayesTools::bt_check_convergence()` returns all violations and the
#'    requested growth factor for automatic extension.
#'
#' @section What must not change:
#' Check unrounded values. Keep final failure removal separate from the
#' decision to extend sampling.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-policy.R` and `tests/testthat/test-compatibility.R`.
#' @noRd
.check_diagnostics <- function(diagnostics, limits) {
  BayesTools::bt_check_convergence(diagnostics,limits,required=diagnostics$parameter[is.na(diagnostics$ESS)])
}

# See `.check_diagnostics()` for which statistics fail.
.violations <- function(diagnostics, limits) {
  if (is.null(limits)) return(character())
  failed <- .check_diagnostics(diagnostics,limits)$failed
  if (length(failed)) sprintf("%s (%s)",names(failed),failed) else character()
}

# Keep the seed tied to the model index across schedules in `.fit_components()`.
.model_seed <- function(seed, index, attempt = 0L, retry = 0L) {
  if (!is.null(seed)) {
    as.integer((as.double(seed)+104729*(index-1)+7907*retry+attempt)%%.Machine$integer.max)
  }
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint slice update of Gamma shape and regression coefficients
#'
#' Supplies the sampler declaration and initial values for `.fit_component()`.
#'
#' @section Model and estimand of the Gamma block:
#' For \eqn{T_i\mid\beta,a\sim\mathrm{Gamma}(a,\mathrm{scale}=e^{X_i\beta})},
#' condition on the observed events and censoring ranges. Write `x` for
#' the free regression coefficients and positive shape `aux` on their
#' original scales. With fixed coordinates held at their point values,
#' the log target is the observed log likelihood of `Cells::logDensity()`
#' plus the sum of the declared normal log priors on their supports.
#'
#' @section Derivation:
#' 1. Require both the intercept and shape among the free `sites`. Allow
#'    normal laws, including truncations, and point laws only. The block
#'    contains every free site. The limit of 32 matches the dimension
#'    supported for learned directions by BayesTools.
#' 2. Given `positive`, the \eqn{n>0} positive recorded times, put
#'    \eqn{m=\sum_i\log t_i/n}. For each chain take `spread` \eqn{r} equally
#'    spaced from \eqn{-1/\sqrt n} to \eqn{1/\sqrt n}, or zero for one
#'    chain. Set `location` to \eqn{m-r} and `aux` to \eqn{e^r}. At zero
#'    predictor values the starting mean lifetime is \eqn{e^{m-r}e^r=e^m}.
#'    These times can be censoring limits. They only set starts.
#' 3. Require both starts strictly inside their prior bounds for every
#'    chain. `BayesTools::bt_initial()` sets those two coordinates.
#'    `BayesTools::bt_sampler_scale()` supplies a width for each free site.
#'    If a width or a valid start is unavailable, keep the ordinary samplers.
#' 4. `BayesTools::bt_sampler_program()` assigns `FactorSlice` to the block.
#'    After adaptation the widths and learned basis are fixed. The kernel
#'    uses learned axes and coordinate sweeps, or random directions if the
#'    basis is unavailable. Their selection is independent of `x` here.
#'    For a fixed direction \eqn{d}, the line is \eqn{x+td} inside all
#'    bounds. Its length Jacobian \eqn{\lVert d\rVert} is constant.
#' 5. For log target \eqn{D}, draw a slice height with log
#'    \eqn{D(x)-E}, where \eqn{E} is unit exponential. Place zero uniformly
#'    in a unit interval, divide 31 further steps uniformly between its
#'    ends, expand while on the slice and intersect with the support.
#'    A trial in \eqn{(l,r)} has density \eqn{1/(r-l)}. Accept if
#'    \eqn{D(x+td)-D(x)\ge -E}, otherwise shrink the rejected side.
#' 6. From the accepted point the same grid and limits have equal
#'    probability. All crossed internal grid points are on the slice.
#'    Each rejected point lies outside the segment joining the two states,
#'    so the reverse move has the same successive brackets. Uniform mass under
#'    the target curve gives a reversible line step. No separate
#'    Metropolis correction or change to log shape is involved.
#'
#' @section What must not change:
#' Keep shape on its physical scale. The mean constraint applies only to
#' the initial intercept and shape. Fixed nonzero slopes remain in the
#' likelihood. Sampler eligibility must never alter a prior or its support.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gamma-block.R`, `tests/testthat/test-cells.R` and `maths/checks/cells.py`.
#' @noRd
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Retained posterior chains for a component
#'
#' Runs the selected sampler with the declared adaptation and extension policy.
#'
#' @section Model and estimand of the sampled component:
#' Given the model, data and settings, target the joint posterior of `.model()`
#' and retain the draw order and chain membership for evidence and prediction.
#'
#' @section Derivation:
#' 1. Pass `inits`, the component seed and sampling counts to
#'    `BayesTools::bt_autofit()`. With automatic fitting disabled set
#'    `restarts` and `max_extend` to zero.
#' 2. The assessment uses `.chain_diagnostics()` and `.check_diagnostics()`.
#'    Extensions append draws after a new adaptation with the supplied budget.
#' 3. Recompute diagnostics on the retained sample and record any unmet
#'    adaptive limits before the separate final assessment.
#'
#' @section What must not change:
#' Keep warm-up out of the posterior sample. Do not silently drop warnings
#' or replace the requested sample size.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-policy.R` and `tests/testthat/test-gamma-block.R`.
#' @noRd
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Evidence of a fully fixed survival model
#'
#' Evaluates the original outcomes directly.
#'
#' @section Model and estimand of the point-prior integral:
#' Given a point prior at \eqn{\theta_0}, marginal likelihood is
#' \eqn{\int L(y\mid\theta)\,d\delta_{\theta_0}(\theta)=L(y\mid\theta_0)}.
#'
#' @section Derivation:
#' 1. Read the locations into `values` and form `eta` by multiplying the
#'    original design by those values in design ID order. Exponential uses
#'    shape one. Other families take their fixed `aux`.
#' 2. Independence makes `logml` the sum of the observed log contributions
#'    from `.score()` in the original row order.
#'
#' @section What must not change:
#' Preserve normalizing constants and event time Jacobians. A nonfinite
#' result is a scoring failure.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths.R` and `tests/testthat/test-ensemble.R`.
#' @noRd
.exact_component <- function(model, family, y) {
  values <- vapply(model$priors,function(law) law$parameters$location,0)
  eta <- drop(model$design$matrix %*% values[model$design$ids])
  aux <- if (family=="exp-aft") 1 else values[["aux"]]
  logml <- sum(.score(y$time,eta,aux,family,y$status,y$end))
  if (!is.finite(logml)) .fail("The exact log likelihood exceeds numerical range.", "RoBSA_score_error")
  list(status="exact", values=values, logml=logml,
       runtime_warnings=character(), convergence_warnings=character(), warnings=character(), retry=0L)
}

# Only the point-prior integral in `.exact_component()` needs no draws.
.is_exact_model <- function(model) {
  all(vapply(model$priors, function(law) law$distribution=="point", TRUE))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Choice of computation for a survival component
#'
#' Uses the current settings when fitting, activating or retrying one model.
#'
#' @section Model and estimand of the component calculation:
#' Conditional on grid row `i` with positive prior mass, compute its log
#' evidence and posterior population as required by `.bind_ensemble()`.
#' Every sampling route targets the same declared component posterior.
#'
#' @section Derivation:
#' 1. Return an excluded record at zero weight. For all point laws use
#'    `.exact_component()`.
#' 2. For Gamma only, try `.gamma_block()` when the effective adaptation
#'    count `adapt * thin` is at least 500. The default count is a policy
#'    for learning directions. Even a long adaptation from near shape one
#'    can give poor directions at a large, tightly concentrated shape.
#' 3. For an eligible block use its local model and starts. Otherwise pass
#'    the original model and default starts to `.sample_component()`.
#'    Record the failure stage or proceed to `.assess_sample()`.
#'
#' @section What must not change:
#' The choice depends on the declaration, observations and settings before
#' sampling. Preserve the plan, requested counts and support on both routes.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-gamma-block.R` and `tests/testthat/test-ensemble.R`.
#' @noRd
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Final diagnostics and evidence from retained draws
#'
#' Assesses a sampled component on first fit or after a change of limits.
#'
#' @section Model and estimand of the evidence estimate:
#' For a fitted component with prior measure \eqn{P} and observed likelihood
#' \eqn{L}, estimate \eqn{\log Z=\log\int L(y\mid\theta)\,dP(\theta)}.
#' Improper prior constants must be common across compared models as in
#' `.check_improper()`.
#'
#' @section Derivation:
#' 1. Apply final `convergence_checks`. A violation warns. With
#'    `remove_failed` it returns a failed record retaining the sample.
#' 2. Reuse an existing `evidence` estimate for these draws. Otherwise
#'    `BayesTools::bt_bridge()` combines the observed likelihood and prior.
#'    For joint kernel \eqn{q}, normalized reference \eqn{g} and bridge
#'    function \eqn{h} on common coordinates, both expectations integrate
#'    the same product up to normalization, so
#'    \deqn{Z=\frac{E_g[h q]}{E_{q/Z}[h g]}.}
#' 3. Return a failure on a bridge error or lack of convergence. Preserve
#'    exploration warnings with the estimate when the bridge converged.
#'
#' @section What must not change:
#' Changing a diagnostic limit cannot change the prior or the retained draws.
#' Distinguish a missing estimate from an estimated small marginal likelihood.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-compatibility.R` and `tests/testthat/test-ensemble.R`.
#' @noRd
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

# Evaluate `.fit_component()` and return its warnings in the same record.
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

# See `.fit_components()` for how the ordering is undone.
.fitting_priority <- function(plan, indices) {
  complexity <- vapply(indices, function(i) {
    sum(vapply(plan$models[[i]]$priors, function(law) law$distribution!="point", TRUE))
  }, 0L)
  order(complexity, decreasing=TRUE)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Placement of fitted components in an ensemble
#'
#' Coordinates evaluation of `.fit_component()` for the requested indices.
#'
#' @section Model and estimand of the ordering of component results:
#' Each requested grid index identifies one fixed statistical target,
#' component seed when specified, and retry count. Its result belongs at
#' the same position in the returned list regardless of execution order.
#'
#' @section Derivation:
#' 1. Separate positive-weight sampled models from fixed and excluded ones.
#'    With several workers, order sampled jobs by decreasing free dimension.
#' 2. Attach the original index and retry count to each job. Undo `priority`
#'    with `inv_order` before assembling records and reporting warnings.
#'    A single sampled model can instead use the worker budget for its chains.
#'
#' @section What must not change:
#' Keep seeds, diagnostics and evidence attached to their own grid rows.
#' The scheduling order must never determine model probabilities.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-compatibility.R`.
#' @noRd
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
