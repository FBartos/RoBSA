test_that("a higher-order quantity uses one shared scale and conditional population", {
  d <- .toy()
  d$g <- factor(rep(LETTERS[1:3],length.out=nrow(d)))
  joint <- prior_factor("mt",list(0,.35,3),contrast="orthonormal")
  f <- RoBSA(Surv(time,status)~g,d,priors=list(g=joint),distributions="exp-aft",
    chains=1,sample=500L,adapt=500L,burnin=100L,seed=12,autofit=FALSE,convergence_checks=NULL)
  expect_length(f$plan$models[[2L]]$structured$global,1L)
  expect_true(all(is.finite(f$table$logml)))
  p <- plot(f,"g",prior=TRUE,plot_type="data")
  expect_setequal(vapply(p$layers,"[[","","role"),c("posterior","prior"))
  view <- survival_samples(f,"g")
  expect_true(all(BayesTools::bt_sample_info(view)$model==2L))
})

test_that("chains preserve thinning and extend together", {
  expect_warning(f <- RoBSA(Surv(time,status)~1,.toy(),distributions="exp-aft",chains=2L,
    sample=150L,thin=2L,burnin=100L,adapt=500L,seed=1L,convergence_checks=NULL,
    autofit_control=set_autofit_control(min_ESS=1e9,sample_extend=50L,max_extend=1L)),
    class="RoBSA_autofit_warning")
  info <- BayesTools::bt_sample_info(survival_samples(f))
  expect_equal(as.numeric(table(info$chain)),c(200,200))
  expect_equal(diff(info$iteration[info$chain==1]),rep(2,199))
  expect_equal(summary(f,type="diagnostics")$diagnostics$parameter,"intercept")
  expect_named(f$diagnostics,c("component","parameter","MCMC_error","MCMC_SD_error","ESS","R_hat"))
  expect_equal(f$table$status,"sampled")
})

test_that("the compact prior comparison excludes undefined auxiliary axes", {
  f <- .toy_fit(save="min")
  results <- summary(f,conditional=TRUE,parameters=TRUE)
  expect_identical(results$estimates_aux$component,"family/lnorm-aft")
  expect_identical(as.data.frame(summary(f,type="individual")$individual),f$retained$individual)
  expect_error(summary(f,probs=.5),class="RoBSA_storage_error")
  # Plain-data summary (no language attribute), $call works, $component filters, and structured axes populated
  expect_null(attr(results, "robsa_call", exact = TRUE))
  expect_true(is.call(results$call))
  expect_true(length(results$estimates_conditional$component) == nrow(results$estimates_conditional))
  expect_true(nrow(results$estimates_conditional[results$estimates_conditional$component == "conditional/g", ]) > 0L)
  expect_true(is.data.frame(BayesTools::bt_table_axes(results$estimates)))
})

test_that("model weights respect predictor inclusion even when the null is a continuous interval", {
  d <- .toy()
  laws <- list(g=list(null=prior_factor("uniform",list(-.1,.1),contrast="treatment",prior_weights=2),
                      alt=prior_factor("beta",list(3,3),contrast="treatment")))
  f <- RoBSA(Surv(time,status)~g,d,priors=laws,distributions=c("exp-aft","lnorm-aft"),
             distributions_weights=c(2,1),chains=1L,sample=300L,burnin=100L,adapt=500L,
             seed=1L,autofit=FALSE,convergence_checks=NULL)
  expect_equal(f$table$prior_prob,c(4,2,2,1)/9)
  x <- summary(f)
  expect_equal(x$components$prior_prob[1],1/3)
  expect_equal(x$components$post_prob[1],sum(f$table$post_prob[3:4]))
  conditional <- BayesTools::bt_sample_info(survival_samples(f,event="g"))
  expect_identical(unique(conditional$model),3:4)
  expect_lt(max(abs(as.matrix(survival_samples(f))[1:600,"mu_g"])),.1)
})

test_that("public controls and prior errors stop before fitting", {
  d <- .toy()
  setup <- function(...) check_setup(Surv(time,status)~g,d,...)
  expect_error(setup(priors=list(wrong=prior("point",list(0)))),class="RoBSA_input_error")
  expect_error(setup(distributions=c("exp-aft","exp-aft")),class="RoBSA_input_error")
  expect_error(setup(priors=list(aux=list("exp-aft"=prior("normal",list(0,1))))),class="RoBSA_input_error")
  expect_error(setup(autofit_control=list(unknown=1)),class="RoBSA_input_error")
  expect_error(setup(priors=list(aux=list("gamma-aft"=prior("point",list(0))))),class="RoBSA_input_error")
  expect_error(setup(priors=list(g=list(null=prior("point",list(0))))),class="RoBSA_input_error")
  expect_error(RoBSA.options(unknown=2),class="RoBSA_input_error")
  expect_identical(RoBSA.get_option("distributions"),.families)
  expect_error(setup(priors=list(g=list(null=prior_factor("mnormal",list(0,1),contrast="meandif"),
                                  alt=prior_factor("normal",list(0,1),contrast="treatment")))),
               class="RoBSA_contrast_error")
  expect_error(check_setup(Surv(time,status)~g,d,seed=-1),class="RoBSA_input_error")
})

test_that("a portable model and detached panels declare their own dispatch", {
  models <- check_setup(Surv(time,status)~1,.toy(),distributions="exp-aft",models=TRUE)
  model <- unserialize(serialize(models[[1L]],NULL))
  expect_identical(model$modules,"RoBSA")
  run <- BayesTools::bt_fit(model,chains=1L,sample=150L,burnin=100L,adapt=500L,seed=82L)
  expect_true("RoBSA" %in% names(run$execution$modules))
  score <- BayesTools::bt_jags_target(run)
  expect_equal(score(c(mu_intercept=0)),-sum(.toy()$time),tolerance=1e-8)
  fit <- RoBSA(Surv(time,status)~1,.toy(),distributions="exp-aft",
               prior_intercept=list("exp-aft"=prior("point",list(.1))),seed=82L)
  panel <- BayesTools::bt_prepare_plot(fit,type="survival",samples=NULL)
  expect_identical(panel,prepare_survival_plot(fit,type="survival",samples=NULL))
  expect_s3_class(BayesTools::bt_draw_plot(unserialize(serialize(panel,NULL)),plot_type="ggplot"),"ggplot")
})
