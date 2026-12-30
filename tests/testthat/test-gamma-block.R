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
    longer <- BayesTools::bt_refit(component, 50L)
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

test_that("Gamma sampling uses the adaptation budget for each component", {
  sampled <- function(adapt, thin) {
    # The ordinary samplers can warn about incomplete adaptation here.
    fit <- suppressWarnings(RoBSA(Surv(time,status)~g, .toy(), distributions="gamma-aft",
      seed=97103L, chains=2L, sample=180L, adapt=adapt, thin=thin, burnin=150L,
      autofit=FALSE, convergence_checks=NULL), classes="bt_engine_adaptation_warning")
    expect_identical(fit$table$status,rep("sampled",2L))
    sites <- vapply(fit$plan$models,function(m) length(m$sites),0L)
    joint <- vapply(fit$components,function(z) {
      "BayesTools::FactorSlice" %in% names(z$fit$execution$samplers)
    },TRUE)
    unname(joint[order(sites)])
  }
  expect_identical(sampled(0L,1L),c(FALSE,FALSE))
  expect_identical(sampled(7L,2L),c(TRUE,FALSE))
  expect_identical(sampled(8L,2L),c(TRUE,TRUE))
})
