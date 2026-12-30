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

test_that("a saved cell with a separate replay graph updates to schema 3", {
  d <- data.frame(time=exp(rep(c(.1,.14,.18,.22),3)), status=1L)
  f <- RoBSA(Surv(time,status)~1, d, distributions=c("exp-aft","lnorm-aft"),
             distributions_weights=c(1,0),
             prior_intercept=list("exp-aft"=prior("point",list(.16)),
                                  "lnorm-aft"=prior("normal",list(0,.15))),
             prior_aux=list("lnorm-aft"=prior("invgamma",list(5,.6))),
             chains=2L, sample=300L, burnin=150L, adapt=500L, seed=78143L,
             autofit=FALSE, convergence_checks=NULL)
  expect_identical(f$schema,3L)
  fields <- as.list.environment(f$plan$models[[2L]],all.names=TRUE)
  expect_equal(fields$data$status,5L)
  expect_equal(fields$replay$data$status,5L)
  fields$data$status <- fields$replay$data$status <- 4L
  saved <- as.list.environment(f,all.names=TRUE)
  saved$schema <- 2L
  saved$plan$models[[2L]] <- BayesTools::bt_record("bt_model",fields)
  old <- BayesTools::bt_record("RoBSA",saved)
  expect_identical(update(old)$schema,3L)
  active <- update(old,model_weights=c(1,1))
  expect_identical(old$schema,2L)
  expect_identical(active$schema,3L)
  expect_equal(active$table$status[2L],"sampled")
  expect_identical(active$table$logml,update(f,model_weights=c(1,1))$table$logml)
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
      expect_equal(m$data$status, if (spread > 0) 5L else 4L)
      sample_cell <- function(model) {
        BayesTools::bt_fit(model, chains=1L, sample=40L, burnin=30L, adapt=500L, seed=349109L)
      }
      fit <- sample_cell(m)
      score <- BayesTools::bt_jags_target(fit)
      reference <- vapply(eta, function(mu) sum(.score(d$time,mu,aux,family,1L)), 0)
      values <- cbind(mu_intercept=eta,aux=aux)
      expect_lt(max(abs(score(values)-reference)),1e-8)
      fields <- as.list.environment(m,all.names=TRUE)
      if (spread > 0) {
        # A saved cell can have a positive offset under the old grouped code.
        fields$data$status <- 4L
        old <- sample_cell(BayesTools::bt_record("bt_model",fields))
        expect_identical(BayesTools::bt_jags_target(old)(values), score(values))
      } else {
        fields$data$status <- 5L
        expect_error(sample_cell(BayesTools::bt_record("bt_model",fields)))
      }
    }
  }
})
