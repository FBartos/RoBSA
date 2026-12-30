# Match the ratio of interquartile range to median at unit scale.
# The AFT multiplier then supplies the requested median exactly.
#' Calibrate prior distributions from survival quartiles
#'
#' Choose priors for the intercept and auxiliary parameter of each family
#' from a target median survival time and interquartile range.
#'
#' @param median_t Positive finite median survival time.
#' @param iq_range_t Positive finite interquartile range in the same units.
#' @param prior_sd Positive finite prior SD or a pair of SDs for the
#'   intercept and auxiliary parameter, respectively. The auxiliary SD
#'   is on the original scale of the shape or log-time SD. A single value
#'   applies to both priors. The intercept SD is on the log time scale.
#' @inheritParams RoBSA
#' @param verbose Print each calibrated location as a message.
#' @param search_bounds1 Two increasing finite limits for the log-scale location.
#' @param search_bounds2 Two increasing positive finite search limits for
#'   the auxiliary parameter.
#'
#' @details
#' At unit scale, match the ratio of interquartile range to median by
#' varying the auxiliary parameter. Then shift the location to match the
#' median. The targets describe the survival distribution at the two
#' prior means with all predictor contributions set to zero. Integrating
#' over the priors can give different quartiles. The exponential model
#' uses only the median, though a positive interquartile range is still
#' required. Calibration fails when the requested values cannot be
#' matched within the bounds. These bounds constrain calibration only
#' and leave the resulting priors untruncated.
#'
#' @returns A list with `intercept` and `aux` lists indexed by family.
#'   The normal intercept prior is centered at the calibrated location.
#'   The log-normal auxiliary prior has the calibrated shape or log-time
#'   SD as its arithmetic mean. Exponential models have no auxiliary entry.
#' @seealso [calibrate_meta_analytic()], [RoBSA()]
#' @examples
#' priors <- calibrate_quartiles(median_t = 5, iq_range_t = 10, prior_sd = 0.5)
calibrate_quartiles <- function(median_t,iq_range_t,prior_sd=.5,distributions=.families,
                                verbose=FALSE,search_bounds1=c(-100,100),search_bounds2=c(.01,100)) {
  .flag(verbose,"verbose")
  positive <- function(v) is.numeric(v) && all(is.finite(v) & v>0)
  if (!positive(median_t) || length(median_t)!=1L || !positive(iq_range_t) || length(iq_range_t)!=1L ||
      !positive(prior_sd) || !length(prior_sd) %in% 1:2) .fail("Use positive survival times and prior SDs.")
  if (!is.numeric(search_bounds1) || length(search_bounds1)!=2L || !all(is.finite(search_bounds1)) ||
      !positive(search_bounds2) || length(search_bounds2)!=2L ||
      diff(search_bounds1)<=0 || diff(search_bounds2)<=0) .fail("Supply increasing pairs of search bounds.")
  prior_sd <- rep_len(prior_sd,2L)
  intercept <- aux <- list()
  for (family in .check_families(distributions)) {
    quant <- function(a) .aft(family,"q",0,a,c(.25,.5,.75))
    shape <- 1
    if (family!="exp-aft") {
      target <- function(z) {
        q <- quant(exp(z))
        log(q[3]-q[1])-log(q[2])-log(iq_range_t)+log(median_t)
      }
      bounds <- log(search_bounds2)
      values <- vapply(bounds,target,0)
      if (anyNA(values) || prod(sign(values))>0) {
        .fail(sprintf("The quartile ratio cannot be matched for %s. Adjust 'search_bounds2'.",family))
      }
      shape <- exp(stats::uniroot(target,bounds,tol=1e-10)$root)
      v <- log1p((prior_sd[2L]/shape)^2)
      aux[[family]] <- prior("lognormal",list(log(shape)-v/2,sqrt(v)))
    }
    location <- log(median_t)-log(quant(shape)[2L])
    if (!is.finite(location) || location < search_bounds1[1L] || location > search_bounds1[2L]) {
      .fail(sprintf("The location for %s lies outside 'search_bounds1'.",family))
    }
    intercept[[family]] <- prior("normal",list(location,prior_sd[1L]))
    if (verbose) message(sprintf("%s location %.5g",family,location))
  }
  list(intercept=intercept,aux=aux)
}

.flex <- list("exp-aft"=c("exp","rate"),"weibull-aft"=c("weibull","scale","shape"),
              "gamma-aft"=c("gamma","rate","shape"),"lnorm-aft"=c("lnorm","meanlog","sdlog"),
              "llogis-aft"=c("llogis","scale","shape"))

.flex_parameters <- function(fit, aft_sign = TRUE) {
  if (!inherits(fit,"flexsurvreg")) .fail("Use a flexsurvreg model.")
  family <- switch(fit$dlist$name,
    "exp"="exp-aft", "weibull"=, "weibull.quiet"="weibull-aft","lnorm"=,"lognormal"="lnorm-aft",
    "llogis"="llogis-aft", "gamma"="gamma-aft")
  if (is.null(family)) .fail("Unsupported flexsurv distribution.")
  d <- .flex[[family]]
  b <- stats::coef(fit)
  covariance <- fit[["cov"]]
  if (!is.matrix(covariance) || !is.numeric(covariance) ||
      !identical(dim(covariance),c(length(b),length(b))) ||
      any(!is.finite(diag(covariance)) | diag(covariance)<0)) {
    .fail("The flexsurv covariance is unavailable. Refit with 'hessian = TRUE'.")
  }
  s <- sqrt(diag(covariance))
  # Intercept-only exponential fits can return an unnamed scalar pair.
  if (family=="exp-aft" && length(b)==1L && is.null(names(b)) && is.null(names(s))) {
    names(b) <- names(s) <- "rate"
  }
  if (!all(d[-1L] %in% names(b)) || !identical(names(b),names(s)) || any(!is.finite(c(b,s)))) {
    .fail("The flexsurv estimates and their standard errors are unavailable or misaligned.")
  }
  # flexsurv coefficients use log rate for exponential and gamma models.
  # Every covariate on this predictor reverses sign on the AFT scale.
  if (aft_sign && d[2L]=="rate") b[!names(b) %in% d[3L]] <- -b[!names(b) %in% d[3L]]
  if (any(grepl("[(]",setdiff(names(b),d[-1L]),fixed=FALSE))) {
    .fail("Auxiliary regressions or transformed names are unavailable in this converter.")
  }
  names(b)[names(b)==d[2L]] <- "intercept"
  if (length(d)==3L) names(b)[names(b)==d[3L]] <- "aux"
  if (anyDuplicated(names(b))) .fail("The flexsurv coefficient names conflict with the family parameters.")
  data.frame(parameter=names(b),estimate=unname(b),se=unname(s))
}

#' Extract survival estimates on the AFT scale
#'
#' Convert flexsurv coefficients and Wald intervals to the parameterization
#' used by [RoBSA()]. Exponential and gamma log rates and their slopes
#' change sign. Auxiliary estimates and interval endpoints are exponentiated.
#'
#' @param fit A [flexsurv::flexsurvreg()] fit for a supported AFT family
#'   with covariates on the location parameter only. Use simple coefficient
#'   names without parentheses and a fitted covariance matrix (`hessian = TRUE`).
#'   Supported distributions are `"exp"`, `"weibull"`, `"lnorm"`, `"llogis"`
#'   and `"gamma"`. Avoid the slope names `intercept` and `aux`. These names
#'   identify distribution parameters even when a family has no auxiliary.
#' @returns A list with `intercept`, `aux` when present and `parameters`
#'   for any slopes, indexed by coefficient name. Each entry contains
#'   the fitted estimate (`mean`) and approximate 95 percent Wald limits
#'   (`lCI` and `uCI`) based on 1.96 standard errors on the coefficient
#'   scale. The intercept and slopes are on the log time scale. The
#'   auxiliary is the shape or, for log-normal models, the SD of log time.
#' @seealso [calibrate_meta_analytic()]
extract_flexsurv <- function(fit) {
  p <- .flex_parameters(fit)
  result <- list()
  for (j in seq_len(nrow(p))) {
    id <- p$parameter[j]
    b <- p$estimate[j]+c(0,-1.96,1.96)*p$se[j]
    if (id=="aux") b <- exp(b)
    item <- setNames(as.list(b),c("mean","lCI","uCI"))
    if (id %in% c("intercept","aux")) result[[id]] <- item else result$parameters[[id]] <- item
  }
  result
}

#' Create meta-analytic predictive priors from historical data
#'
#' Fit an intercept-only [flexsurv::flexsurvreg()] model to each data set
#' and pool its estimates separately by family and parameter using
#' random-effects meta-analysis. Requires the flexsurv package.
#'
#' @param datasets Nonempty list of data frames with positive finite `time`
#'   and binary `status` (1 for an event, 0 for right censoring). Use a
#'   common time unit across studies and for the intended analysis.
#' @inheritParams RoBSA
#' @param prior_mu Prior on the meta-analytic mean.
#' @param prior_tau Prior with nonnegative support on the between-study SD.
#' @param ... Sampling settings such as `chains`, `sample` and `seed` passed
#'   to [BayesTools::bt_fit()] for each meta-analysis.
#'
#' @details
#' Pooling uses the unconstrained flexsurv scales. These are log rate for
#' exponential and gamma, log scale for Weibull and log-logistic, mean log
#' time for log-normal, and log shape or log SD for the auxiliary parameter.
#' Each study contributes its estimate with sampling variance given by
#' its squared standard error. The model adds the between-study variance
#' to that variance. The same `prior_mu` and `prior_tau` are used in each
#' separate analysis. Covariances between estimates are unused.
#'
#' The posterior mean of the pooled log rate is negated for the AFT
#' intercept. Other locations use the corresponding pooled posterior
#' mean directly. The predictive SD is the square root of the sum of
#' the posterior sample variance of the pooled mean and the squared
#' posterior mean of heterogeneity. For an auxiliary parameter these
#' two prior settings are `meanlog` and `sdlog`.
#'
#' @returns A list with `intercept` and `aux` lists indexed by family.
#'   Intercept priors are normal. Auxiliary priors are log-normal, with
#'   no entry for the exponential family.
#' @seealso [calibrate_quartiles()], [extract_flexsurv()]
calibrate_meta_analytic <- function(datasets,distributions=.families,
                                    prior_mu=prior("cauchy",list(0,100)),
                                    prior_tau=prior("cauchy",list(0,10),list(0,Inf)),...) {
  if (!requireNamespace("flexsurv",quietly=TRUE)) .fail("Install flexsurv to calibrate from historical data.")
  if (!is.list(datasets) || !length(datasets) || !all(vapply(datasets,function(d) {
    is.data.frame(d) && nrow(d)>0 && all(c("time","status") %in% names(d)) &&
      all(is.finite(d$time) & d$time>0) && all(d$status %in% 0:1)
  },logical(1)))) .fail("Use data frames containing positive 'time' and binary 'status' columns.")
  .check_law(prior_mu,"prior_mu")
  .check_law(prior_tau,"prior_tau")
  if (prior_tau$lower<0) .fail("The heterogeneity prior must have nonnegative support.")
  result <- list(intercept=list(),aux=list())
  for (family in .check_families(distributions)) {
    estimates <- lapply(datasets,function(d) {
      fit <- flexsurv::flexsurvreg(Surv(time,status)~1,data=d,dist=.flex[[family]][1L])
      # Pool on the flexsurv parameter scale (log-rate for exp/gamma),
      # matching the historical prior_mu coordinate, then negate AFT location below.
      .flex_parameters(fit, aft_sign = FALSE)
    })
    for (id in estimates[[1L]]$parameter) {
      collect <- function(field) vapply(estimates,function(z) z[[field]][z$parameter==id],0)
      model <- BayesTools::bt_model("model {
        for(i in 1:K) { y[i] ~ dnorm(mu, 1/(tau^2 + se[i]^2)) }
      }",list(y=collect("estimate"),se=collect("se"),K=length(datasets)),
         list(mu=prior_mu,tau=prior_tau))
      fit <- BayesTools::bt_fit(model,...)
      draws <- as.matrix(fit$population)
      # Preserve the historical plug-in predictive SD convention.
      location <- mean(draws[,"mu"])
      if (id=="intercept" && family %in% c("exp-aft","gamma-aft")) location <- -location
      spread <- sqrt(stats::var(draws[,"mu"])+mean(draws[,"tau"])^2)
      law <- if (id=="intercept") "normal" else "lognormal"
      result[[id]][[family]] <- prior(law,list(location,spread))
    }
  }
  result
}
