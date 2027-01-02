test_that("cell likelihoods replay each original row with changing shape and predictor", {
  # Interleaved groups include tied events, right censoring at zero, a cell
  # without events, interval endpoints shared by different observations, and a
  # repeated observation of each censoring type.
  d <- data.frame(
    lo=c(.4,.1,.4,0,NA,1,.1,.3,0,.7,1,.2,.1,.6,NA,0,.3),
    hi=c(.4,NA,.4,.6,.3,1,.8,NA,NA,.7,1,.2,.9,NA,.3,.6,NA),
    g=factor(c(1,2,1,1,1,2,2,3,2,1,2,1,2,3,1,1,3)))
  plan <- RoBSA(Surv(lo,hi,type="interval2")~g, d, only_priors=TRUE)
  for (i in seq_along(plan$models)) {
    m <- plan$models[[i]]
    family <- plan$grid$family[i]
    expect_identical(m$design$matrix, plan$design$matrix)
    expect_equal(m$data$K, if (plan$grid$included[i,"g"]) 3L else 1L)
    expect_lt(m$data$M, nrow(d))
    fit <- BayesTools::bt_fit(m, chains=1L, sample=40L, burnin=30L, adapt=500L, seed=1903L)
    score <- BayesTools::bt_jags_target(fit)
    b <- matrix(0, 3L, ncol(plan$design$matrix),
                dimnames=list(NULL,plan$design$ids))
    b[,1] <- c(.25,-.2,.7)
    if (plan$grid$included[i,"g"]) b[,2:3] <- c(.1,.2,.1,.3,-.4,.7)
    shape <- c(1.3, .7, 1.3)
    values <- if (family=="exp-aft") b else cbind(b, aux=shape)
    reference <- vapply(1:3, function(j) {
      eta <- drop(plan$design$matrix %*% b[j,])
      # Use the original interval2 endpoints and densities in time units.
      scale <- exp(eta)
      a <- shape[j]
      cdf <- function(t) switch(family,
        "exp-aft"=pexp(t,1/scale),
        "weibull-aft"=pweibull(t,a,scale),
        "lnorm-aft"=plnorm(t,eta,a),
        "llogis-aft"=1/(1+(scale/t)^a),
        "gamma-aft"=pgamma(t,a,scale=scale))
      t <- d$lo
      event <- switch(family,
        "exp-aft"=dexp(t,1/scale),
        "weibull-aft"=dweibull(t,a,scale),
        "lnorm-aft"=dlnorm(t,eta,a),
        "llogis-aft"=a/scale*(t/scale)^(a-1)/(1+(t/scale)^a)^2,
        "gamma-aft"=dgamma(t,a,scale=scale))
      prob <- cdf(ifelse(is.na(d$hi),Inf,d$hi)) - cdf(ifelse(is.na(t),0,t))
      exact <- !is.na(t) & !is.na(d$hi) & t==d$hi
      sum(log(event[exact])) + sum(log(prob[!exact]))
    }, 0)
    expect_equal(score(values), reference, tolerance=1e-12)
  }
})

test_that("Gamma cells use transformed columns, fixed slopes and fitted contrasts", {
  d <- expand.grid(x=c(-2,-1,1,2), g=factor(1:3))
  d$time <- seq(.3,1.4,length.out=nrow(d))
  d$status <- rep(c(0,1,1,1),3)
  laws <- list("I(x^2)"=prior("point",list(.25)),
               g=prior_factor("mnormal",list(0,.5),contrast="orthonormal"))
  plan <- RoBSA(Surv(time,status)~I(x^2)*g, d, distributions="gamma-aft",
                priors=laws, rescale_data=TRUE, test_predictors=FALSE, only_priors=TRUE)
  model <- plan$models[[1L]]
  expect_equal(model$data$K,6L)
  expect_identical(plan$design$contrast[["g"]],"orthonormal")
  block <- .gamma_block(model,d$time,1L)
  fit <- BayesTools::bt_fit(block$model, inits=block$inits, chains=1L, sample=40L,
                            burnin=30L, adapt=500L, seed=349111L)
  b <- setNames(seq_along(plan$design$ids)/10,plan$design$ids)
  b[plan$design$terms=="I(x^2)"] <- .25
  scale <- exp(drop(plan$design$matrix %*% b))
  ll <- ifelse(d$status==1L, dgamma(d$time,2,scale=scale,log=TRUE),
               pgamma(d$time,2,scale=scale,lower.tail=FALSE,log.p=TRUE))
  expect_equal(BayesTools::bt_jags_target(fit)(c(b,aux=2)),sum(ll),tolerance=1e-12)
  expect_error(RoBSA(Surv(time,status)~offset(x),d,only_priors=TRUE),
               class="BayesTools_design_error")
})

test_that("cell keys preserve distinct doubles and nonzero point nulls", {
  d <- data.frame(time=c(1,1+.Machine$double.eps,1,1), status=1L,
                  x=c(1,1,1+.Machine$double.eps,1))
  old <- RoBSA.options()
  on.exit(do.call(RoBSA.options, old))
  RoBSA.options(check_scaling=FALSE)
  p <- RoBSA(Surv(time,status)~x, d, distributions="llogis-aft",
             prior_beta_null=prior("point", list(.25)), only_priors=TRUE)
  m <- p$models[[1L]]
  expect_equal(m$data$K, 2L)
  expect_equal(m$data$count, c(2L,1L,1L))
  expect_equal(m$data$cell, c(1L,1L,2L))
})

test_that("concentrated cells retain the original event likelihood", {
  width <- 1e-11
  origin <- log(86400)
  eta <- origin + width*c(-.125,0,.125)
  for (family in c("lnorm-aft","weibull-aft")) {
    aux <- if (family=="lnorm-aft") width else 1/width
    for (spread in c(0,width)) {
      d <- data.frame(time=rep(86400*c(1-spread,1+spread),128L),status=1L)
      plan <- RoBSA(Surv(time,status)~1, d, distributions=family, only_priors=TRUE,
                    prior_intercept=setNames(list(prior("normal",list(origin,10*width))),family),
                    prior_aux=setNames(list(prior("point",list(aux))),family))
      m <- plan$models[[1L]]
      fit <- BayesTools::bt_fit(m, chains=1L, sample=40L, burnin=30L, adapt=500L, seed=349109L)
      score <- BayesTools::bt_jags_target(fit)
      reference <- vapply(eta, function(mu) sum(.score(d$time,mu,aux,family,1L)), 0)
      values <- cbind(mu_intercept=eta,aux=aux)
      expect_lt(max(abs(score(values)-reference)),1e-8)
    }
  }
})
