# Coincident level names make an axis swap possible without any
# missing values, so compare the actual design cells and likelihood.
.axis_data <- function() {
  data.frame(time=c(.4,.9,1.2,1.5,1.9,2.2,2.8,3.1,3.6,4.1,4.7,5.2),
             status=c(1,0,1,1,0,1,1,1,0,1,1,1),
             g=factor(rep(LETTERS[1:3],4)),h=factor(rep(LETTERS[1:3],each=4)),
             x=seq(-1.1,1.1,length.out=12),z=rep(c(-1,1,-.5,.5),3))
}

test_that("a nonreference interaction axis cannot silently use treatment coding", {
  d <- .axis_data()
  priors <- list(intercept=list("exp-aft"=prior("point",list(0))),
    g=prior_factor("point",list(.2),contrast="independent"),
    "g:h"=prior_factor("point",list(.3),contrast="independent"))
  f <- RoBSA(Surv(time,status)~g+g:h,d,distributions="exp-aft",priors=priors,test_predictors=FALSE)
  expect_identical(f$plan$design$contrast,c(g="independent",h="independent"))
  expect_equal(sum(f$plan$design$terms=="g:h"),9)
  expect_equal(f$table$logml,sum(-.5*d$status-exp(-.5)*d$time),tolerance=1e-10)
  cells <- expand.grid(g=LETTERS[1:3],h=LETTERS[1:3])
  expect_equal(predict(f,1,new_data=cells)$Mean,rep(exp(-exp(-.5)),9),tolerance=1e-10)
})

test_that("interaction-only contrasts and point nulls use a consistent declared product", {
  d <- .axis_data()
  for (basis in c("orthonormal","meandif","independent")) {
    law <- prior_factor(if (basis=="independent") "normal" else "mnormal",list(0,.35),contrast=basis)
    models <- check_setup(Surv(time,status)~g:h,d,distributions="exp-aft",
                          priors=list("g:h"=law),models=TRUE)
    design <- models[[1L]]$design
    expect_identical(design,models[[2L]]$design)
    expect_equal(unname(design$contrast),rep(basis,2L))
    # Independent reference, with each axis normalized in its own units.
    map <- if (basis=="independent") diag(3) else {
      H <- stats::contr.helmert(3)
      H <- sweep(H,2L,sqrt(colSums(H^2)),"/")
      if (basis=="meandif") H/sqrt(2/3) else H
    }
    cells <- expand.grid(g=seq_len(ncol(map)),h=seq_len(ncol(map)))
    product <- vapply(seq_len(nrow(cells)),function(i) {
      map[as.integer(d$g),cells$g[i]]*map[as.integer(d$h),cells$h[i]]
    },numeric(nrow(d)))
    expect_equal(unname(design$matrix[,design$terms=="g:h"]),unname(product),tolerance=1e-10)
    mixed <- check_setup(Surv(time,status)~g+g:h,d,distributions="exp-aft",
                         priors=list(g=law,"g:h"=law),models=TRUE)
    expect_equal(unname(mixed[[1L]]$design$contrast),rep(basis,2L))
  }
})

test_that("unowned axes use explicit coding independent of input order", {
  d <- .axis_data()
  centered <- prior_factor("mnormal",list(0,.5),contrast="orthonormal")
  treatment <- prior_factor("normal",list(0,.5),contrast="treatment")
  plan <- function(priors) RoBSA(Surv(time,status)~x:g+g:z,d,priors=priors,
    distributions="exp-aft",only_priors=TRUE,rescale_data=TRUE)
  p <- plan(list("g:z"=centered))
  q <- plan(list("x:g"=centered))
  expect_identical(p$design$contrast,c(g="orthonormal"))
  expect_identical(p$design$matrix,q$design$matrix)
  expect_equal(p$choices[["x:g"]]$alt$parameters,list(mean=0,sd=1))
  expect_error(plan(list("x:g"=centered,"g:z"=treatment)),class="RoBSA_contrast_error")
  expect_error(plan(list("g:z"=list(alt=centered,null=treatment))),class="RoBSA_contrast_error")
  declared_null <- plan(list("g:z"=list(alt=prior("point",list(0)),null=centered)))
  expect_identical(declared_null$design$contrast,c(g="orthonormal"))
  expect_error(check_setup(Surv(time,status)~g*h,d,
    priors=list(g=centered,h=treatment,"g:h"=centered)),class="RoBSA_contrast_error")
  # A zero point has no basis preference against a nonzero law.
  neutral <- prior_factor("point",list(0),contrast="treatment")
  point_main <- check_setup(Surv(time,status)~g+g:h,d,models=TRUE,
    priors=list(g=neutral,"g:h"=centered),distributions="exp-aft",test_predictors=FALSE)
  expect_identical(point_main[[1L]]$design$contrast,c(g="orthonormal",h="orthonormal"))
  # With no conflicting explicit interaction law the main effects own
  # their individual bases and the default normal applies on the product.
  fit <- RoBSA(Surv(time,status)~g*h,d,priors=list(g=centered,h=treatment),
               distributions="exp-aft",only_priors=TRUE)
  expect_identical(fit$design$contrast,c(g="orthonormal",h="treatment"))
})

test_that("adding families preserves reversed interaction axes, priors and original likelihoods", {
  d <- .axis_data()
  point <- function(x) prior("point",list(x))
  for (formula in list(Surv(time,status)~h:g+g+h,Surv(time,status)~x:g+g+x)) {
    terms <- attr(stats::terms(formula),"term.labels")
    key <- terms[3L]
    laws <- setNames(list(point(.15),point(-.3),list(
      null=prior("point",list(.1),prior_weights=2),alt=point(.45))),terms)
    laws$intercept <- list("exp-aft"=point(0),"weibull-aft"=point(0),"lnorm-aft"=point(0))
    laws$aux <- list("weibull-aft"=point(1),"lnorm-aft"=point(.6))
    f <- RoBSA(formula,d,priors=laws,distributions="exp-aft",test_predictors=key,rescale_data=TRUE)
    added <- update(f,distribution="weibull-aft",test_predictors=key,model_weights=3)
    expect_identical(added$plan$design,f$plan$design)
    expect_equal(added$table$logml,rep(f$table$logml,2L),tolerance=1e-8)
    expect_equal(added$table$prior_prob,c(2,1,6,3)/12)
    expect_equal(predict(added,1,new_data=d)$Mean,predict(f,1,new_data=d)$Mean,tolerance=1e-8)
    isolated <- update(f,distribution="lnorm-aft",formula=Surv(time,status)~z,
                       priors=list(z=point(.15),intercept=laws$intercept,aux=laws$aux))
    joint <- update(isolated,distribution="weibull-aft",test_predictors=key)
    expect_true(key %in% joint$plan$design$terms)
    expect_identical(joint$plan$design$term_contrast[[key]],f$plan$design$term_contrast[[key]])
    expect_equal(joint$plan$design$matrix[,f$plan$design$ids],f$plan$design$matrix)
    expect_equal(joint$table$logml[1:2],f$table$logml)
    expect_equal(joint$table$prior_prob,c(2,1,1,2,1)/7)
    expect_equal(joint$table[["include:z"]],c(FALSE,FALSE,TRUE,TRUE,TRUE))
    expect_equal(joint$table[[paste0("include:",key)]],c(FALSE,TRUE,FALSE,FALSE,TRUE))
    for (bad in list("bad",123)) {
      expect_error(update(f,distribution="lnorm-aft",formula=bad),class="RoBSA_input_error")
    }
  }
})

test_that("reactivated components retain or retry failed chains as requested", {
  d <- .toy()
  strict <- set_convergence_checks(min_ESS=1e9,remove_failed=TRUE)
  expect_warning(f <- RoBSA(Surv(time,status)~1,d,distributions=c("exp-aft","lnorm-aft"),
    priors=list(intercept=list("exp-aft"=prior("point",list(0)))),
    chains=1,sample=150L,burnin=50L,adapt=500L,seed=9L,
    autofit=FALSE,convergence_checks=strict),class="RoBSA_convergence_warning")
  disabled <- update(f,model_weights=c(1,0))
  expect_warning(retry <- update(disabled,model_weights=c(1,1),refit_failed=TRUE),
                 class="RoBSA_convergence_warning")
  expect_false(identical(retry$components[[2]]$fit,f$components[[2]]$fit))
  relaxed <- update(disabled,model_weights=c(1,1),convergence_checks=NULL)
  expect_identical(relaxed$components[[2]]$fit,f$components[[2]]$fit)
  expect_identical(relaxed$table$status,c("exact","sampled"))
  expect_warning(still <- update(f,convergence_checks=set_convergence_checks(min_ESS=1e8,remove_failed=TRUE)),
                 class="RoBSA_convergence_warning")
  expect_false(identical(still$components[[2]]$fit,f$components[[2]]$fit))
  expect_error(update(relaxed,seed=98),class="RoBSA_input_error")
})

test_that("a Normal template supplies scales and weights on the fitted mixed basis", {
  d <- .axis_data()
  g <- prior_factor("mnormal",list(0,.35),contrast="orthonormal")
  h <- prior_factor("normal",list(0,.35),contrast="treatment")
  alt <- prior_factor("normal",list(0,.75),contrast="independent",prior_weights=4)
  null <- prior_factor("normal",list(0,.08),contrast="treatment",prior_weights=3)
  plan <- RoBSA(Surv(time,status)~g*h,d,priors=list(g=g,h=h),
    prior_factor_alt=alt,prior_factor_null=null,distributions="exp-aft",
    test_predictors="g:h",only_priors=TRUE)
  expect_identical(plan$design$contrast,c(g="orthonormal",h="treatment"))
  expect_equal(sum(plan$design$terms=="g:h"),4L)
  expect_equal(plan$grid$log_weight,log(c(3,4)))
  expect_equal(plan$choices[["g:h"]]$alt$parameters$sd,.75)
  expect_equal(plan$choices[["g:h"]]$null$parameters$sd,.08)
  expect_identical(plan$choices$g$alt,g)
  expect_identical(plan$choices$h$alt,h)
  expect_error(check_setup(Surv(time,status)~g*h,d,distributions="exp-aft",
    priors=list(g=g,h=h),prior_factor_alt=prior_factor("gamma",list(1,1),contrast="treatment")),
    class="RoBSA_contrast_error")
  invalid <- list(intercept=list("weibull-aft"="malformed"))
  expect_error(check_setup(Surv(time,status)~1,d,distributions="exp-aft",priors=invalid),
               class="RoBSA_input_error")
})

test_that("the contrasts of a factor decide between univariate and multivariate priors", {
  d <- .axis_data()
  plan <- function(priors,formula=Surv(time,status)~g*x,...) {
    RoBSA(formula,d,priors=priors,distributions="exp-aft",only_priors=TRUE,rescale_data=TRUE,...)
  }
  for (basis in c("meandif","orthonormal")) {
    g <- prior_factor("mnormal",list(0,.5),contrast=basis)
    expect_error(prior_factor("normal",list(0,.5),contrast=basis),"multivariate",class="BayesTools_invalid_law")
    expect_error(plan(list(g=g,"g:x"=prior("normal",list(0,1)))),"multivariate prior",class="BayesTools_contrast_prior")
    # the default prior has the form of the coding, and a stated one is never converted
    fitted <- plan(list(g=g))
    expect_identical(fitted$choices[["g:x"]]$alt,prior_factor("mnormal",list(0,1),contrast=basis))
    for (sd in c(.5,1)) {
      template <- prior_factor("normal",list(0,sd),contrast="treatment")
      expect_error(plan(list(g=g),prior_factor_alt=template),"factor coding of this term",class="RoBSA_contrast_error")
      expect_error(plan(list(g=g),prior_factor_null=template),"factor coding of this term",class="RoBSA_contrast_error")
      expect_error(check_setup(Surv(time,status)~g*x,d,priors=list(g=g),distributions="exp-aft",rescale_data=TRUE,prior_factor_alt=template),class="RoBSA_contrast_error")
    }
    expect_s3_class(check_setup(Surv(time,status)~g*x,d,priors=list(g=g),distributions="exp-aft",rescale_data=TRUE,silent=TRUE),"data.frame")
    expect_identical(plan(NULL,prior_factor_alt=g)$choices[["g:x"]]$alt,g)
  }
  expect_error(prior_factor("mnormal",list(0,.5),contrast="treatment"),class="BayesTools_invalid_law")
})

test_that("a template fits a product if its contrast is that of one factor", {
  d <- .axis_data()
  for (coding in list(c("independent","treatment"),c("orthonormal","meandif"))) {
    law <- function(basis,sd,weight=1) prior_factor(if (basis %in% c("independent","treatment")) "normal" else "mnormal",list(0,sd),contrast=basis,prior_weights=weight)
    mains <- list(g=law(coding[[1]],.4),h=law(coding[[2]],.4))
    alt <- law(coding[[2]],.75,4)
    null <- law(coding[[1]],.09,3)
    plan <- RoBSA(Surv(time,status)~g*h,d,priors=mains,prior_factor_alt=alt,prior_factor_null=null,
                  distributions="exp-aft",test_predictors="g:h",only_priors=TRUE,rescale_data=TRUE)
    expect_identical(plan$design$contrast,c(g=coding[[1]],h=coding[[2]]))
    expect_identical(plan$choices[["g:h"]]$alt,alt)
    expect_identical(plan$choices[["g:h"]]$null,null)
  }
})

test_that("update() keeps the default prior of products of two codings", {
  d <- .axis_data()
  for (coding in list(c("treatment","independent"),c("orthonormal","meandif"),c("treatment","orthonormal"))) {
    laws <- lapply(coding,function(basis) prior_factor(if (basis %in% c("treatment","independent")) "normal" else "mnormal",list(0,.4),contrast=basis))
    fit <- RoBSA(Surv(time,status)~g*h,d,priors=list(g=laws[[1]],h=laws[[2]]),distributions="exp-aft",test_predictors=FALSE,
                 chains=1L,sample=60L,burnin=50L,adapt=100L,autofit=FALSE,seed=3L,convergence_checks=NULL)
    more <- update(fit,distribution="weibull-aft")
    expect_identical(more$plan$design$contrast,c(g=coding[[1]],h=coding[[2]]))
    expect_equal(more$plan$component_priors[[2L]][["g:h"]],fit$plan$component_priors[[1L]][["g:h"]])
    # a stated template is not converted, also if it equals the default
    if (!"treatment" %in% coding) {
      expect_error(update(fit,distribution="weibull-aft",prior_factor_alt=get_default_prior_factor_alt()),class="RoBSA_contrast_error")
    }
  }
})
