test_that("only models with the same improper priors are compared", {
  flat <- prior("flat", list())
  plan <- function(..., formula=Surv(time,status)~x, distributions=c("exp-aft","lnorm-aft")) {
    RoBSA(formula,.toy(),distributions=distributions,rescale_data=TRUE,only_priors=TRUE,...)
  }
  refused <- function(object, parameter) {
    expect_error(object, paste0("improper prior of '",parameter,"'"), class="RoBSA_improper_prior", fixed=TRUE)
  }
  refused(plan(priors=list(x=flat)),"x")
  refused(plan(prior_beta_alt=flat),"x")
  refused(plan(priors=list(intercept=list("exp-aft"=flat))),"intercept")
  refused(check_setup(Surv(time,status)~x,.toy(),priors=list(x=flat),distributions="exp-aft",
                      rescale_data=TRUE,silent=TRUE),"x")

  # the auxiliary parameter belongs to its family
  scale <- BayesTools::prior_jeffreys("scale")
  refused(plan(priors=list(aux=list("lnorm-aft"=scale)),test_predictors=FALSE),"aux (lnorm-aft)")
  refused(plan(priors=list(aux=list("weibull-aft"=scale,"lnorm-aft"=scale)),test_predictors=FALSE,
               distributions=c("weibull-aft","lnorm-aft")),"aux (weibull-aft)', 'aux (lnorm-aft)")

  # the same parameter with different improper priors
  both <- plan(formula=Surv(time,status)~1,priors=list(aux=list("gamma-aft"=scale)),distributions="gamma-aft")
  both$grid$log_weight <- c(0,0)
  both$component_priors <- list(list(aux=scale),list(aux=BayesTools::prior_jeffreys("gamma_shape")))
  both$grid$family <- rep("gamma-aft",2L)
  refused(RoBSA:::.check_improper(both),"aux (gamma-aft)")

  # the same improper prior in every model, a single model or no prior mass
  expect_no_error(plan(priors=list(x=flat),test_predictors=FALSE))
  expect_no_error(plan(priors=list(x=flat),formula=Surv(time,status)~x+g,test_predictors="g"))
  expect_no_error(plan(prior_intercept=list("exp-aft"=flat,"lnorm-aft"=flat)))
  expect_no_error(plan(priors=list(x=flat,aux=list("lnorm-aft"=scale)),test_predictors=FALSE,distributions="lnorm-aft"))
  expect_no_error(plan(priors=list(intercept=list("exp-aft"=flat)),distributions_weights=c(1,0)))
  expect_no_error(plan(priors=list(x=prior("uniform",list(-1,1)))))
})

test_that("shared flat priors give Bayes factors that do not depend on units", {
  old <- RoBSA.options()
  on.exit(do.call(RoBSA.options,old))
  RoBSA.options(check_scaling=FALSE)
  # The flat prior of x and the point priors leave one integral per model.
  fit <- function(data) RoBSA(Surv(time,status)~x+g,data,
    priors=list(x=prior("flat", list()),g=list(null=prior("point",list(0)),alt=prior_factor("point",list(.5),contrast="treatment")),
                intercept=list("exp-aft"=prior("point",list(0)))),
    test_predictors="g",distributions="exp-aft",chains=2,sample=1000,burnin=200,adapt=200,
    autofit=FALSE,convergence_checks=NULL,seed=1)
  d <- .toy()
  marginal <- function(shift) stats::integrate(Vectorize(function(b) {
    eta <- b*d$x+shift*(d$g=="B")
    exp(sum(ifelse(d$status==1,-eta,0)-d$time*exp(-eta)))
  }),-Inf,Inf,rel.tol=1e-9)$value
  exact <- log(marginal(.5)/marginal(0))
  first <- fit(d)
  expect_lt(abs(diff(first$table$logml)-exact),.02)
  d2 <- transform(d,x=10*x)
  expect_lt(abs(diff(fit(d2)$table$logml)-exact),.02)

  # adding or enabling a model without the flat prior is refused before fitting
  expect_error(update(first,distribution="exp-aft",formula=Surv(time,status)~g),class="RoBSA_improper_prior")
})
