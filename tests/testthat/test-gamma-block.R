test_that("the Gamma block starts across chains and survives extension", {
  d <- .toy()
  d$time <- d$time * 100
  fit <- RoBSA(Surv(time,status)~g, d, distributions="gamma-aft", seed=7361L,
               chains=3, sample=300, adapt=500, burnin=150, autofit=FALSE,
               convergence_checks=NULL)
  expect_identical(fit$table$status, rep("sampled",2))
  for (i in seq_along(fit$components)) {
    component <- fit$components[[i]]$fit
    expect_true("BayesTools::FactorSlice" %in% names(component$execution$samplers))
    model <- fit$plan$models[[i]]
    block <- .gamma_block(model,d$time,3L)
    starts <- do.call(rbind,lapply(block$inits,unlist))
    expect_equal(nrow(unique(starts)),3L)
    expect_equal(starts[,1]+log(starts[,2]),rep(mean(log(d$time)),3))
    expect_equal(starts[2,2], c(aux=1))
    expect_identical(block$model$sampler_plan[[1L]]$nodes,names(model$sites))
    longer <- BayesTools::bt_refit(component, 50L, adapt=500L)
    expect_equal(nrow(as.matrix(longer$population)),3L*350L)
    expect_true("BayesTools::FactorSlice" %in% names(longer$execution$samplers))
  }
})

test_that("Gamma starts respect the declared priors and observations", {
  d <- .toy()
  block <- function(priors=NULL, time=d$time) {
    plan <- RoBSA(Surv(time,status)~1, d, distributions="gamma-aft",
                  priors=priors, only_priors=TRUE)
    .gamma_block(plan$models[[1L]], time, 1L)
  }
  expect_equal(block()$inits[[1L]]$coefficient1, mean(log(d$time)))
  expect_null(block(time=rep(0,nrow(d))))
  expect_null(block(list(intercept=list("gamma-aft"=prior("point", list(1))))))
  expect_null(block(list(aux=list("gamma-aft"=prior("point", list(1))))))
  expect_null(block(list(aux=list("gamma-aft"=prior("normal", list(2,1),list(1.5,Inf))))))
  expect_null(block(list(intercept=list("gamma-aft"=prior("cauchy", list(0,1))))))
})

test_that("a shared Student scale keeps the ordinary Gamma sampler", {
  d <- .toy()
  law <- prior_factor("mt",list(0,.35,3),contrast="orthonormal")
  plan <- RoBSA(Surv(time,status)~g,d,priors=list(g=law),distributions="gamma-aft",
                test_predictors=FALSE,only_priors=TRUE)
  expect_null(.gamma_block(plan$models[[1L]],d$time,3L))
})

test_that("the Gamma block stays within the FactorSlice dimension limit", {
  block <- function(n) {
    # Intercept, n - 1 contrasts and shape.
    d <- data.frame(g=factor(rep(seq_len(n), each=2L)), time=seq_len(2L*n), status=1)
    plan <- RoBSA(Surv(time,status)~g, d, distributions="gamma-aft",
                  test_predictors=FALSE, only_priors=TRUE)
    model <- plan$models[[1L]]
    expect_length(model$sites, n+1L)
    .gamma_block(model,d$time,1L)
  }
  expect_length(block(31L)$model$sampler_plan[[1L]]$nodes, 32L)
  expect_null(block(32L))
})

test_that("Gamma sampling uses the current adaptation budget on activation and retry", {
  joint <- function(fit) {
    expect_identical(fit$table$status[[2L]], "sampled")
    "BayesTools::FactorSlice" %in% names(fit$components[[2L]]$fit$execution$samplers)
  }
  dormant <- RoBSA(Surv(time,status)~1, .toy(), distributions=c("exp-aft","gamma-aft"),
    distributions_weights=c(1,0), priors=list(intercept=list("exp-aft"=prior("point",list(0)))),
    seed=97103L, chains=2L, sample=180L, adapt=500L,
    burnin=150L, autofit=FALSE, convergence_checks=NULL)
  wake <- function(adapt, thin=1L) {
    update(dormant, model_weights=c(1,1), adapt=adapt, thin=thin)
  }
  expect_false(joint(wake(499L)))
  expect_true(joint(wake(500L)))
  expect_true(joint(wake(250L,2L)))

  strict <- set_convergence_checks(min_ESS=1e9, remove_failed=TRUE)
  expect_warning(failed <- update(dormant, model_weights=c(1,1), convergence_checks=strict),
                 class="RoBSA_convergence_warning")
  expect_identical(failed$table$status[[2L]], "failed")
  retry <- function(adapt) {
    update(failed, adapt=adapt, convergence_checks=NULL)
  }
  expect_false(joint(retry(499L)))
  expect_true(joint(retry(500L)))
})

test_that("a Gamma block with censoring agrees with integration over log scale and shape", {
  d <- data.frame(lo=c(.35,.8,1.7,1.2,NA,.6), hi=c(.35,.8,1.7,NA,.9,1.4))
  laws <- list(intercept=list("gamma-aft"=prior("normal",list(0,.8),list(-1.6,1.6))),
               aux=list("gamma-aft"=prior("normal",list(1,1),list(.25,3.8))))
  f <- RoBSA(Surv(lo,hi,type="interval2")~1, d, distributions="gamma-aft", priors=laws,
             chains=3L, sample=1200L, burnin=400L, adapt=500L, seed=169963L,
             autofit=FALSE, convergence_checks=NULL)
  fit <- f$components[[1L]]$fit
  expect_true("BayesTools::FactorSlice" %in% names(fit$execution$samplers))

  # Composite Simpson weights in log scale and shape. All constants
  # independent of the two parameters cancel from posterior means.
  integrate_means <- function(n) {
    w <- c(1,rep(c(4,2),n/2-1),4,1)
    b <- rep(seq(-1.6,1.6,length.out=n+1),n+1)
    a <- rep(seq(.25,3.8,length.out=n+1),each=n+1)
    s <- exp(b)
    mass <- as.vector(outer(w,w)) * dnorm(b,0,.8) * dnorm(a,1,1) *
      dgamma(.35,a,scale=s) * dgamma(.8,a,scale=s) * dgamma(1.7,a,scale=s) *
      pgamma(1.2,a,scale=s,lower.tail=FALSE) * pgamma(.9,a,scale=s) *
      (pgamma(1.4,a,scale=s)-pgamma(.6,a,scale=s))
    c(weighted.mean(b,mass),weighted.mean(a,mass),weighted.mean(a*b,mass))
  }
  target <- integrate_means(120)
  expect_lt(max(abs(target-integrate_means(60))),1e-5)
  draws <- as.matrix(fit$population)[,c("mu_intercept","aux")]
  draws <- cbind(draws,product=draws[,1]*draws[,2])
  stats <- BayesTools::bt_chain_stats(draws,BayesTools::bt_sample_info(fit$population)$chain)
  expect_lt(max(abs(colMeans(draws)-target)/stats$MCMC_error),5)
})
