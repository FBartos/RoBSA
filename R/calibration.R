# Match the ratio of interquartile range to median at unit scale.
# The AFT multiplier then supplies the requested median exactly.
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
