test_that("all five families agree with independent event and tail probabilities", {
  t <- c(.02,.4,1.3,4,10)
  eta <- c(-.6,.1,.9,.03,-.7)
  a <- 1.4
  s <- exp(eta)
  ref <- list(
    "exp-aft"=list(f=dexp(t,1/s),F=pexp(t,1/s),S=pexp(t,1/s,FALSE)),
    "weibull-aft"=list(f=dweibull(t,a,s), F=pweibull(t,a,s), S=pweibull(t,a,s,FALSE)),
    "lnorm-aft"=list(f=dlnorm(t,eta,a), F=plnorm(t,eta,a), S=plnorm(t,eta,a,FALSE)),
    "llogis-aft"=list(f=a/t*(t/s)^a/(1+(t/s)^a)^2, F=1/(1+(s/t)^a), S=1/(1+(t/s)^a)),
    "gamma-aft"=list(f=dgamma(t,a,scale=s),F=pgamma(t,a,scale=s),S=pgamma(t,a,scale=s,lower.tail=FALSE)))
  for (family in names(ref)) {
    expected <- ref[[family]]
    expect_equal(.aft(family,"density",eta,a,t),expected$f,tolerance=1e-8)
    expect_equal(.aft(family,"p",eta,a,t),expected$F,tolerance=1e-8)
    expect_equal(.aft(family,"survival",eta,a,t),expected$S,tolerance=1e-8)
    expect_equal(.aft(family,"hazard",eta,a,t),expected$f/expected$S,tolerance=1e-8)
    expect_equal(.aft(family,"q",eta[1:4],a,expected$F[1:4]),t[1:4],tolerance=1e-7)
    expect_equal(.aft(family,"survival",eta,a,0),rep(1,5))
  }
  expect_equal(llogis_aft_log_survival(1,-500,3),-1500,tolerance=1e-8)
  expect_equal(weibull_aft_log_hazard(0,.3,1),-.3)
  expect_true(is.na(llogis_aft_mean(1,.8)))
  expect_true(is.na(llogis_aft_sd(1,1.8)))
  expect_error(lnorm_aft_survival(1,.3,0),class="RoBSA_input_error")
})

test_that("censoring, intervals and row order survive compilation and replay", {
  previous <- RoBSA.options()
  on.exit(do.call(RoBSA.options,previous))
  RoBSA.options(check_scaling=FALSE)
  d <- data.frame(lo=c(.5,.2,NA,1,.1),hi=c(.5,NA,.8,1,1.2),x=c(-1,1,.4,.7,-.8))
  eta <- .2+.4*d$x
  for (family in .families) {
    sp <- list(intercept=setNames(list(prior("point",list(.2))),family),x=prior("point",list(.4)))
    if (family!="exp-aft") sp$aux <- setNames(list(prior("point",list(1.3))),family)
    fit <- RoBSA(Surv(lo,hi,type="interval2")~x,d,distributions=family,priors=sp,test_predictors=FALSE)
    p <- function(t,j) .aft(family,"p",eta[j],1.3,t)
    expected <- sum(.aft(family,"log_density",eta[c(1,4)],1.3,d$lo[c(1,4)])) +
      log1p(-p(.2,2)) + log(p(.8,3)) + log(p(1.2,5)-p(.1,5))
    expect_equal(fit$table$logml,expected,tolerance=1e-8)
    expect_identical(fit$table$status,"exact")
    sp$x <- prior("normal",list(0,.3))
    model <- RoBSA(Surv(lo,hi,type="interval2")~x,d,distributions=family,priors=sp,
                   test_predictors=FALSE,chains=1L,sample=150L,burnin=100L,adapt=500L,
                   seed=82L,autofit=FALSE,convergence_checks=NULL)
    expect_identical(model$table$status,"sampled")
    score <- BayesTools::bt_jags_target(model$components[[1L]]$fit)
    expect_equal(score(c(mu_x=.4)),expected,tolerance=1e-8)
  }
  expect_equal(.score(100,0,1,"exp-aft",3L,101),-100+log1p(-exp(-1)),tolerance=1e-8)
  expect_error(.outcomes(Surv(t,s)~1,data.frame(t=0,s=1)),class="RoBSA_input_error")
  expect_equal(.outcomes(Surv(t,s,type="left")~1,data.frame(t=1:2,s=0:1))$status,c(2L,1L))
})

test_that("the sampled log evidence and posterior recover independent integration", {
  d <- data.frame(time=c(.4,.6,.7,.9,1,2),status=c(1,0,1,1,0,1))
  fit <- RoBSA(Surv(time,status)~1,d,distributions="exp-aft",
               prior_intercept=list("exp-aft"=prior("normal",list(0,.7))),
               seed=123L,chains=2,sample=2500,adapt=500,burnin=300,
               autofit=FALSE,convergence_checks=NULL)
  kernel <- function(x) exp(-sum(d$status)*x - sum(d$time)*exp(-x) + dnorm(x,0,.7,log=TRUE))
  evidence <- integrate(kernel,-Inf,Inf,rel.tol=1e-10)$value
  location <- integrate(function(x) x*kernel(x),-Inf,Inf,rel.tol=1e-10)$value/evidence
  expect_lt(abs(fit$table$logml-log(evidence)),max(.01,5*fit$table$mcse_logml))
  expect_lt(abs(summary(fit,parameters=TRUE)$estimates_intercept$Mean-location),.05)
  expect_false("bridgesampling" %in% names(getNamespaceImports("RoBSA")))
})

test_that("quartile calibration and flexsurv transformations agree on time units", {
  z <- calibrate_quartiles(median_t=5,iq_range_t=3)
  for (family in .families) {
    meanlog <- z$intercept[[family]]$parameters$mean
    shape <- if (family=="exp-aft") 1 else {
      pars <- z$aux[[family]]$parameters
      exp(pars$meanlog+pars$sdlog^2/2)
    }
    q <- .aft(family,"q",meanlog,shape,c(.25,.5,.75))
    expect_equal(q[2],5,tolerance=1e-7)
    if (family!="exp-aft") expect_equal(q[3]-q[1],3,tolerance=1e-7)
  }
  skip_if_not_installed("flexsurv")
  d <- data.frame(time=seq(.2,2,length.out=50),status=1)
  for (name in c("exp","gamma","weibull","lnorm","llogis")) {
    f <- flexsurv::flexsurvreg(Surv(time,status)~1,data=d,dist=name)
    est <- extract_flexsurv(f)
    if (name %in% c("exp","gamma")) {
      expect_equal(est$intercept$mean,-log(unname(f$res["rate","est"])),tolerance=1e-6)
      expect_lt(est$intercept$lCI,est$intercept$uCI)
    }
  }
})
