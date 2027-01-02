test_that("log Bayes factors never overwrite posterior probabilities", {
  priors <- list(intercept=list("exp-aft"=prior("point",list(.1))),
                 x=list(null=prior("point",list(.25),prior_weights=2),alt=prior("point",list(.7))))
  f <- RoBSA(Surv(time,status)~x,.toy(),distributions="exp-aft",
             rescale_data=TRUE,priors=priors)
  expected <- f$table$logml[2L]-f$table$logml[1L]
  for (inverse in c(FALSE,TRUE)) {
    value <- summary(f,logBF=TRUE,BF01=inverse)
    target <- if (inverse) -expected else expected
    field <- if (inverse) "log_BF01" else "log_BF10"
    expect_equal(value$components$post_prob[1L],f$table$post_prob[2L])
    expect_equal(value$components[[field]][1L],target)
    long <- as.data.frame(value)
    long <- long[long$component=="inclusion",]
    expect_equal(long[[field]][1L],target)
    expect_equal(long$post_prob[1L],f$table$post_prob[2L])
  }
})

test_that("factor interaction cell labels use term axes rather than the global order", {
  d <- data.frame(time=seq_len(12)/3,status=rep(c(0,1,1),4),
                  g=factor(rep(LETTERS[1:3],4)),h=factor(rep(LETTERS[1:3],each=4)))
  f <- RoBSA(Surv(time,status)~h:g+g+h,d,distributions="exp-aft",chains=1L,sample=300L,
             burnin=150L,adapt=500L,autofit=FALSE,seed=71L,convergence_checks=NULL,test_predictors=FALSE)
  cells <- expand.grid(h=LETTERS[1:3],g=LETTERS[1:3])
  X <- BayesTools::bt_design_at(f$plan$design,cells)
  terms <- f$plan$design$terms=="h:g"
  coefficients <- colMeans(as.matrix(survival_samples(f))[,colnames(X)[terms],drop=FALSE])
  expected <- drop(X[,terms,drop=FALSE] %*% coefficients)
  summary <- summary(f)$estimates
  label <- paste0("h[",cells$h,"]:g[",cells$g,"]")
  # the reference levels have no rows
  shown <- cells$h!="A" & cells$g!="A"
  expect_equal(summary$Mean[match(label[shown],summary$parameter)],unname(expected[shown]))
  expect_false(any(label[!shown] %in% summary$parameter))
})

test_that("a conditioning event and a prediction grid can be selected independently", {
  d <- .toy()
  law <- prior_factor("mnormal", list(0,.35),contrast="orthonormal")
  f <- RoBSA(Surv(time,status)~x:g,d,rescale_data=TRUE,prior_factor_alt=law,distributions="exp-aft",
             seed=15L,chains=1,sample=250L,burnin=100L,adapt=500L,autofit=FALSE,convergence_checks=NULL)
  expect_identical(f$plan$design$contrast[["g"]],"orthonormal")
  grid <- data.frame(x=c(.3,.5),g=c("A","B"))
  z <- predict(f,1,new_data=grid,predictor="x:g",conditional=TRUE,summarize=FALSE)
  expect_identical(unique(z$rows$model),2L)
  expect_equal(z$values,predict(f,1,new_data=grid,conditional="x:g",summarize=FALSE)$values)
  expected <- predict(f,1,new_data=grid,averaged=FALSE)[["2"]]
  expect_equal(predict(f,1,new_data=grid,conditional="x:g")$Mean,expected$Mean)
  expect_equal(nrow(predict(f,1,predictor="x:g",conditional=TRUE)),2L)
  expect_equal(nrow(predict(f,1,predictor="g",conditional="x:g",covariates_data=grid["x"])),4L)
  g <- .toy_fit()
  xgrid <- data.frame(x=c(1,.5),g="A")
  with_x <- predict(g,1,new_data=xgrid,predictor="x",conditional=TRUE)
  with_cov <- predict(g,1,predictor="x",conditional=TRUE,covariates_data=xgrid["x"])
  expect_equal(with_x$Mean,with_cov$Mean)
  expect_gt(diff(with_x$Mean)^2,0)
  expect_error(predict(g,1,conditional="missing"),class="RoBSA_input_error")
  expect_equal(nrow(plot_survival(f,predictor="g",conditional="x:g",
                                 samples=100L,plot_type="data")$metadata$grid),2L)
})

test_that("likelihood and hazard domains are checked before evaluation", {
  expect_error(exp_aft_hazard(-5,0),class="RoBSA_input_error")
  expect_error(weibull_aft_log_hazard(-5,0,2),class="RoBSA_input_error")
  expect_error(exp_aft_hazard(1:3,1:2),class="RoBSA_input_error")
  expect_error(weibull_aft_hazard(1:2,1,1:3),class="RoBSA_input_error")
  expect_equal(weibull_aft_hazard(Inf,0,c(.5,1,2)),c(0,1,Inf))
  expect_equal(lnorm_aft_hazard(c(0,Inf),0,.4),c(0,0))
  expect_equal(llogis_aft_hazard(Inf,0,c(.5,2)),c(0,0))
  expect_equal(gamma_aft_hazard(Inf,c(-.5,.5),3),exp(c(.5,-.5)))
  expect_equal(gamma_aft_log_hazard(Inf,2,.75),-2)
  expect_error(.Call(C_aft_log,1,0,1,1L,4L,0),"observation code")
  expect_error(.Call(C_aft_log,1,0,-1,1L,1L,0),"positive finite auxiliary")
  expect_error(.Call(C_aft_log,-1,0,1,1L,1L,0),"Invalid survival times")
  expect_error(.Call(C_aft_log,1,0,1,1L,3L,.5),"interval bounds")
  expect_error(.score(1,0,1,"gamma-aft",3L,.5),class="RoBSA_score_error")
  expect_equal(nrow(check_setup(Surv(t,s)~x,data.frame(t=1,s=1,x=0))),10L)
})

test_that("plotting a rare auxiliary renormalizes log mass within its own family", {
  z <- RoBSA(Surv(time,status)~1,.toy(),distributions=c("exp-aft","weibull-aft"),
             priors=list(intercept=list("exp-aft"=prior("point",list(0)),
                                        "weibull-aft"=prior("point",list(50))),
                         aux=list("weibull-aft"=prior("point",list(5)))))
  expect_equal(z$table$post_prob[2],0)
  expect_error(prepare_survival_plot(z,type=c("trace","hazard")),class="RoBSA_input_error")
  expect_equal(plot_models(z,"aux",plot_type="data")$layers[[2L]]$data$probability[1L],1)
  expect_equal(summary(z,parameters=TRUE)$estimates_aux$Mean,5)
  for (panel in list(plot_models(z,"aux",plot_type="data"),plot(z,"intercept",plot_type="data")[["weibull-aft"]],
                     plot_survival(z,plot_type="data",samples=NULL))) {
    expect_gt(length(ggplot2::ggplot_build(draw_survival_plot(panel,"ggplot"))$data),0L)
  }
})

test_that("new diagnostic limits reassess retained draws and restore successful evidence", {
  f <- RoBSA(Surv(time,status)~1,.toy(),distributions=c("exp-aft","lnorm-aft"),
             priors=list(intercept=list("exp-aft"=prior("point",list(0)))),
             chains=1,sample=150L,burnin=50L,adapt=500L,seed=9L,
             autofit=FALSE,convergence_checks=NULL)
  strict <- set_convergence_checks(min_ESS=1e9,remove_failed=TRUE)
  expect_warning(restricted <- update(f,convergence_checks=strict),class="RoBSA_convergence_warning")
  expect_identical(restricted$table$status,c("exact","failed"))
  expect_equal(restricted$table$effective_prior,c(1,0))
  expect_equal(restricted$table$post_prob,c(1,0))
  restored <- update(restricted,refit_failed=FALSE,convergence_checks=NULL)
  expect_identical(restored$table,f$table)
  expect_identical(restored$components[[2]]$fit,f$components[[2]]$fit)
  expect_error(update(f,sample=300L),class="RoBSA_input_error")
})

test_that("disjoint formula additions preserve the union for subsequent families", {
  f <- RoBSA(Surv(time,status)~x,.toy(),distributions="exp-aft",test_predictors=FALSE,
             rescale_data=TRUE,chains=1,sample=150L,adapt=500L,burnin=100L,
             seed=21L,autofit=FALSE,convergence_checks=NULL)
  g <- update(f,distribution="weibull-aft",formula=Surv(time,status)~g)
  z <- update(g,distribution="lnorm-aft")
  expect_equal(z$table[["include:x"]],c(TRUE,FALSE,TRUE))
  expect_equal(z$table[["include:g"]],c(FALSE,TRUE,TRUE))
  laws <- list(intercept=list("exp-aft"=prior("point",list(0)),"weibull-aft"=prior("point",list(.1))),
               aux=list("weibull-aft"=prior("point",list(1))),
               x=list(null=prior("point",list(.25),prior_weights=2),alt=prior("point",list(.7))))
  a <- RoBSA(Surv(time,status)~x,.toy(),distributions="exp-aft",priors=laws,rescale_data=TRUE)
  b <- update(a,distribution="weibull-aft",test_predictors="x")
  expect_identical(b$table$status,rep("exact",4L))
  expect_equal(b$table$prior_prob,c(2,1,2,1)/6)
  expect_equal(b$plan$models[[3]]$priors$mu_x,laws$x$null)
})

test_that("historical calibration validates uncertainty and returns proper predictive laws", {
  skip_if_not_installed("flexsurv")
  d <- .toy()
  no_cov <- flexsurv::flexsurvreg(Surv(time,status)~1,data=d,dist="exp",hessian=FALSE)
  expect_error(extract_flexsurv(no_cov),class="RoBSA_input_error")
  historical <- list(d,transform(d,time=1.2*time),transform(d,time=.8*time))
  fitted <- calibrate_meta_analytic(historical,distributions=c("exp-aft","lnorm-aft"),
    chains=1L,sample=300L,adapt=500L,burnin=100L,seed=5L)
  expect_identical(fitted$intercept[["exp-aft"]]$distribution,"normal")
  expect_identical(fitted$intercept[["lnorm-aft"]]$distribution,"normal")
  expect_null(fitted$aux[["exp-aft"]])
  expect_identical(fitted$aux[["lnorm-aft"]]$distribution,"lognormal")
})

test_that("transformed predictors have summaries and predictions", {
  set.seed(4)
  d <- data.frame(x=exp(rnorm(40,.5,.6)),k=rep(1:4,10),g=factor(rep(c("a","b"),each=20)))
  d$time <- rexp(40,exp(-.4*log(d$x)))
  d$status <- rep(c(1,1,1,0),10)
  fit <- function(formula,...) RoBSA(formula,d,distributions="exp-aft",chains=1L,sample=200L,burnin=100L,adapt=300L,autofit=FALSE,
                                     seed=3L,convergence_checks=NULL,test_predictors=FALSE,rescale_data=TRUE,...)
  mean_at <- function(f,rows) {
    b <- as.matrix(survival_samples(f))
    X <- BayesTools::bt_design_at(f$plan$design,rows)
    unname(colMeans(exp(b[,colnames(X),drop=FALSE] %*% t(X))))
  }
  f <- fit(Surv(time,status)~log(x)+g)
  expect_equal(predict(f,type="mean")$Mean,mean_at(f,data.frame(x=mean(d$x),g=factor("a",levels(d$g)))))
  at <- data.frame(x=c(1,3),g=factor(c("a","b")))
  expect_equal(predict(f,type="mean",new_data=at)$Mean,mean_at(f,at))
  expect_identical(nrow(predict(f,type="mean",predictor="g")),2L)
  expect_equal(attr(predict(f,type="mean",predictor="log(x)",covariates_data=data.frame(x=1:3)),"grid")$x,1:3)
  expect_error(predict(f,type="mean",new_data=data.frame(g="a")),class="RoBSA_input_error")

  # Both columns of the polynomial, also with compact storage
  f <- fit(Surv(time,status)~poly(x,2)*g)
  ids <- f$plan$design$ids[f$plan$design$terms=="poly(x, 2)"]
  draws <- as.matrix(survival_samples(f))
  expect_length(ids,2L)
  columns <- paste0("poly(x, 2)[",1:2,"]")
  expect_equal(unname(coef(f,standardized_coefficients=TRUE)[columns]),unname(colMeans(draws[,ids])))
  expect_true(all(columns %in% summary(f)$estimates$parameter))
  expect_true(all(is.finite(coef(f))))
  expect_equal(predict(f,type="mean",new_data=at)$Mean,mean_at(f,at))
  expect_equal(coef(fit(Surv(time,status)~poly(x,2)*g,save="min")),coef(f))
  expect_s3_class(plot(f,"poly(x, 2)[1]",plot_type="ggplot"),"ggplot")

  # x and its square use the same x
  f <- fit(Surv(time,status)~x+I(x^2))
  expect_identical(names(attr(predict(f,type="mean"),"grid")),"x")
  expect_equal(predict(f,type="mean")$Mean,mean_at(f,data.frame(x=mean(d$x))))

  # A factor made from a number
  f <- fit(Surv(time,status)~factor(k)+cut(x,c(0,1,3,50)))
  for (name in c("k","factor(k)")) expect_equal(attr(predict(f,type="mean",predictor=name),"grid")$k,1:4)
  grid <- attr(predict(f,type="mean",predictor="cut(x, c(0, 1, 3, 50))"),"grid")
  expect_identical(as.character(cut(grid$x,c(0,1,3,50))),levels(cut(d$x,c(0,1,3,50))))
})

test_that("factors of several columns are predicted at observed combinations", {
  set.seed(1)
  d <- data.frame(age=rep(c(32,48,64),12),onset=rep(c(30,40,45),12),g=rep(c("a","b"),18),
                  time=rexp(36),status=rep(c(1,1,1,0),9))
  fit <- function(formula) RoBSA(formula,d,distributions="exp-aft",chains=1L,sample=100L,burnin=50L,adapt=100L,autofit=FALSE,
                                 seed=1L,convergence_checks=NULL,test_predictors=FALSE)
  term <- "cut(age - onset, c(0, 5, 10, 50))"
  f <- fit(Surv(time,status)~cut(age-onset,c(0,5,10,50))+g)
  p <- predict(f,type="mean",predictor=term)
  expect_equal(attr(p,"grid")[c("age","onset")],data.frame(age=c(32,48,64),onset=c(30,40,45)))
  expect_equal(p$Mean,predict(f,type="mean",new_data=data.frame(d[1:3,c("age","onset")],g="a"))$Mean)
  # Each supplied row is crossed with the combinations.
  expect_identical(attr(predict(f,type="mean",predictor=term,covariates_data=data.frame(g=c("a","b"))),"grid")$age,rep(c(32,48,64),2))
  expect_error(predict(f,type="mean",predictor=term,covariates_data=data.frame(age=40)),"all of age, onset",class="RoBSA_input_error")
  expect_error(predict(f,type="mean",predictor=term,covariates_data=data.frame(age=32)),"no row with these values of age",class="RoBSA_input_error")
  expect_identical(nrow(predict(f,type="mean",predictor=term,covariates_data=data.frame(age=40,onset=38))),1L)
  # The means of age and onset sum to no level of the factor.
  f <- fit(Surv(time,status)~factor(age+onset)*g)
  expect_equal(unlist(attr(predict(f,type="mean"),"grid")[c("age","onset")]),c(age=32,onset=30))
  expect_identical(nrow(predict(f,type="mean",predictor="factor(age + onset):g")),6L)
  # Two factors that share a column
  f <- fit(Surv(time,status)~cut(age-onset,c(0,5,10,50)):factor(age))
  expect_equal(attr(predict(f,type="mean",predictor=paste0(term,":factor(age)")),"grid")$age,c(32,48,64))

  # The rows match the columns that are given.
  d <- expand.grid(age=c(42,44),onset=c(32,40),rep=1:9)
  d$time <- rexp(36); d$status <- rep(c(1,1,1,0),9)
  f <- fit(Surv(time,status)~cut(age-onset,c(0,5,15)))
  term <- "cut(age - onset, c(0, 5, 15))"
  p <- predict(f,type="mean",predictor=term,covariates_data=data.frame(age=c(42,44)))
  expect_equal(attr(p,"grid"),data.frame(age=c(42,42,44,44),onset=c(40,32,40,32)))
  expect_equal(p$Mean,predict(f,type="mean",new_data=attr(p,"grid"))$Mean)
  # .4 - .1 and .5 - .2 are different numbers, both printed as 0.3.
  d <- expand.grid(baseline=c(.1,.2),followup=c(.4,.5),target=c(.3,.5,.1),rep=1:3)
  d$change <- d$followup-d$baseline; d$time <- rexp(36); d$status <- rep(c(1,1,1,0),9)
  p <- predict(fit(Surv(time,status)~factor(change>target)),type="mean",predictor="factor(change > target)",covariates_data=data.frame(change=.5-.2))
  expect_identical(attr(p,"grid")$target,c(.3,.1))
  expect_identical(attr(p,"grid")$change,rep(.5-.2,2))
  d <- expand.grid(dose=seq(0,1,.1)[c(4,9)],count=c(100000L,250000L),rep=1:9); d$time <- rexp(36); d$status <- rep(c(1,1,1,0),9)
  f <- fit(Surv(time,status)~factor(dose*count>60000)*factor(count))
  p <- predict(f,type="mean",predictor="factor(dose * count > 60000)",covariates_data=data.frame(dose=.3))
  expect_identical(attr(p,"grid")$dose,rep(d$dose[1L],2))
  expect_identical(attr(p,"grid")$count,c(100000L,250000L))
  for (dose in list(.3*(1+2e-8),NA_real_,NaN,Inf,-Inf,c(.3,NA),c(.3,Inf),"0.3",factor("0.3"))) {
    expect_error(predict(f,type="mean",predictor="factor(dose * count > 60000)",covariates_data=data.frame(dose=dose)),"dose",class="RoBSA_input_error")
    if (anyNA(dose) || any(!is.finite(as.numeric(dose)))) {
      expect_error(predict(f,type="mean",predictor="factor(dose * count > 60000)",covariates_data=data.frame(dose=dose,count=100000)),"dose",class="RoBSA_input_error")
    }
  }
  p <- predict(f,type="mean",predictor="factor(dose * count > 60000)",covariates_data=data.frame(count=100000))
  expect_identical(with(attr(p,"grid"),dose*count>60000),c(FALSE,TRUE))
  d <- expand.grid(age=c(42,44),onset=c(32,40),rep=1:9); d$time <- rexp(36); d$status <- rep(c(1,1,1,0),9)
  # Transformations keep the mean, SD and median of the training data.
  f <- fit(Surv(time,status)~cut(scale(age-onset),c(-5,0,5))+age)
  expect_equal(attr(predict(f,type="mean"),"grid"),data.frame(age=43,onset=36))
  f <- fit(Surv(time,status)~factor(age-onset>median(age-onset)))
  p <- predict(f,type="mean",predictor="factor(age - onset > median(age - onset))")
  expect_identical(with(attr(p,"grid"),age-onset>median(d$age-d$onset)),c(FALSE,TRUE))
})

test_that("random survival times recycle their parameters", {
  for (n in c(1L,2L,5L)) {
    set.seed(1); u <- runif(n)
    eta <- c(0,1,2); shape <- c(1.5,2)
    use <- function(x) rep_len(x,n)
    set.seed(1); expect_equal(exp_aft_r(n,eta),qexp(u,exp(-use(eta))))
    set.seed(1); expect_equal(weibull_aft_r(n,eta,shape),qweibull(u,use(shape),exp(use(eta))))
    set.seed(1); expect_equal(lnorm_aft_r(n,eta,shape),qlnorm(u,use(eta),use(shape)))
    set.seed(1); expect_equal(llogis_aft_r(n,eta,shape),exp(use(eta)+qlogis(u)/use(shape)))
    set.seed(1); expect_equal(gamma_aft_r(n,eta,shape),qgamma(u,use(shape),scale=exp(use(eta))))
  }
  expect_identical(exp_aft_r(0L,0),numeric())
  expect_identical(gamma_aft_r(0L,c(0,1),2),numeric())
})
