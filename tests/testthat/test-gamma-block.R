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
