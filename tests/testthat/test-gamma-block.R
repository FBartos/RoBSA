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
