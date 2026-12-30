test_that("cell likelihoods replay each original row with changing shape and predictor", {
  # Interleaved groups include tied events, right censoring at zero, a cell
  # without events, and interval endpoints shared by different observations.
  d <- data.frame(
    lo=c(.4,.1,.4,0,NA,1,.1,.3,0,.7,1,.2,.1,.6),
    hi=c(.4,NA,.4,.6,.3,1,.8,NA,NA,.7,1,.2,.9,NA),
    g=factor(c(1,2,1,1,1,2,2,3,2,1,2,1,2,3)))
  plan <- RoBSA(Surv(lo,hi,type="interval2")~g, d, only_priors=TRUE)
  y <- plan$outcomes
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
      sum(.score(y$time, eta, shape[j], family, y$status, y$end))
    }, 0)
    expect_equal(score(values), reference, tolerance=1e-12)
  }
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
      fit <- BayesTools::bt_fit(plan$models[[1L]], chains=1L, sample=40L, burnin=30L,
                                adapt=500L, seed=349109L)
      score <- BayesTools::bt_jags_target(fit)
      reference <- vapply(eta, function(mu) sum(.score(d$time,mu,aux,family,1L)), 0)
      expect_lt(max(abs(score(cbind(mu_intercept=eta,aux=aux))-reference)),1e-8)
    }
  }
})
