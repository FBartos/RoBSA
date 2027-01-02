test_that("competing families and events share a single population", {
  fit <- .toy_fit()
  tab <- as.data.frame(fit)
  expect_equal(nrow(tab),8L)
  expect_true(all(tab$status=="sampled"))
  expect_equal(sum(tab$post_prob),1)
  expect_equal(tab$post_prob,exp(tab$logml)/sum(exp(tab$logml)))
  expect_equal(summary(fit)$components$post_prob[1],sum(tab$post_prob[tab[["include:x"]]]))
  all <- survival_samples(fit)
  info <- BayesTools::bt_sample_info(all)
  aux <- as.matrix(all)[,"aux"]
  expect_identical(is.na(aux),tab$family[info$model]=="exp-aft")
  expect_identical(BayesTools::bt_sample_masks(all)$defined[,"aux"],!is.na(aux))
  x <- BayesTools::bt_samples(survival_samples(fit,"x"),"mu_x")
  g <- BayesTools::bt_samples(survival_samples(fit,"g"),"mu_g")
  expect_error(BayesTools::bt_join_samples(x,g),class="bt_incompatible_samples")
  # Predict the first two study rows using the same joint occurrence
  # for all calculations. A separate shuffle of the shape would fail.
  grid <- .toy()[1:2,c("x","g")]
  X <- BayesTools::bt_design_at(fit$plan$design,grid)
  set.seed(102)
  previous <- .Random.seed
  z <- predict(fit,c(.1,2),new_data=grid,summarize=FALSE,samples=200L)
  expect_identical(.Random.seed,previous)
  expect_equal(dim(z$values),c(200L,4L))
  reference <- t(vapply(seq_len(nrow(z$values)),function(j) {
    id <- z$rows$model[j]
    b <- as.matrix(fit$components[[id]]$fit$population)[z$rows$source[j],]
    eta <- rep(drop(X %*% b[colnames(X)]),each=2)
    if (tab$family[id]=="exp-aft") exp(-c(.1,2)*exp(-eta)) else
      plnorm(c(.1,2),eta,b["aux"],lower.tail=FALSE)
  },numeric(4)))
  expect_equal(z$values,unname(reference),tolerance=1e-8)
  for (type in c("survival","density","hazard")) {
    all <- predict(fit,c(.1,2),type=type)
    parts <- predict(fit,c(.1,2),type=type,averaged=FALSE)
    expect_equal(all$Mean,drop(vapply(parts,function(z) z$Mean,numeric(2)) %*% tab$post_prob))
  }
  expect_s3_class(data.frame(summary(fit,conditional=TRUE)),"data.frame")
  expect_identical(names(as.data.frame(fit))[1:2],c("component","parameter"))
  expect_identical(as.data.frame(fit)[names(fit$table)[-1]],fit$table[-1])
  expect_identical(data.frame(fit,check.names=FALSE),as.data.frame(fit))
  copy <- unserialize(serialize(fit,NULL))
  expect_equal(predict(copy,1),predict(fit,1))
  expect_true(all(predict(fit,1,predictor="g",conditional=TRUE,summarize=FALSE)$rows$model %in%
                    which(tab[["include:g"]])))
})

test_that("constant, failed and disabled model states are distinct", {
  families <- c("exp-aft","gamma-aft","weibull-aft")
  point <- prior("point",list(0))
  fit <- RoBSA(Surv(time,status)~1,.toy(),distributions=families,distributions_weights=c(1,1,0),
               priors=list(intercept=list("exp-aft"=point)),chains=1,adapt=500L,sample=4L,
               burnin=100L,seed=12L,autofit=FALSE,convergence_checks=NULL) |>
    suppressWarnings()
  expect_identical(fit$table$status,c("exact","failed","excluded"))
  expect_identical(fit$components[[2]]$stage,"evidence")
  expect_true(all(is.na(fit$table$post_prob[1:2])))
  expect_equal(fit$table$post_prob[3],0)
  expect_error(summary(fit),class="RoBSA_evidence_error")
  expect_error(predict(fit,1),class="RoBSA_evidence_error")
  exact <- update(fit,model_weights=c(1,0,0))
  expect_equal(exact$table$post_prob,c(1,0,0))
  expect_equal(predict(exact,1)$Mean,exp(-1))
  expect_equal(summary(exact,parameters=TRUE)$estimates_intercept$SD,0)
  restored <- update(fit,sample=300L)
  expect_identical(restored$table$status,c("exact","sampled","excluded"))
  expect_equal(restored$table$post_prob[3],0)
  expect_gt(restored$table$post_prob[1],0)
  expect_gt(restored$table$post_prob[2],0)
  expect_error(summary(structure(list(),class="RoBSA")),class="RoBSA_refit_required")
})

test_that("nonzero nulls and explicit model weights are retained through updates", {
  laws <- list(x=list(null=prior("point",list(.2),prior_weights=3),
                      alt=prior("point",list(.6))),intercept=list("exp-aft"=prior("point",list(0))))
  fit <- RoBSA(Surv(time,status)~x,.toy(),distributions="exp-aft",rescale_data=TRUE,
               priors=laws,autofit=FALSE)
  expect_equal(fit$table$prior_prob,c(.75,.25))
  average <- sum(fit$table$post_prob*c(.2,.6))
  fitted <- summary(fit,conditional=TRUE,standardized_coefficients=TRUE)
  expect_equal(fitted$estimates_conditional$Mean[1],.6)
  expect_equal(fitted$estimates$Mean[1],average)
  expect_equal(summary(fit)$estimates$Mean[1],average/sd(.toy()$x))
  # An intervening estimation-only addition must not erase the null
  # prior or its prior weight for later tests of the same term.
  added <- update(fit,distribution="exp-aft")
  both <- update(added,distribution="exp-aft",test_predictors="x")
  expect_equal(as.matrix(survival_samples(both))[,"mu_x"],c(.2,.6,.6,.2,.6))
  expect_equal(both$table$prior_prob,c(3,1,1,3,1)/9)
  compact <- update(fit,model_weights=c(1,2),save="min")
  copy <- unserialize(serialize(compact,NULL))
  expect_null(copy$population)
  expect_null(copy$components)
  expect_equal(copy$table$prior_prob,c(1/3,2/3))
  expect_equal(summary(copy)$estimates,summary(update(fit,model_weights=c(1,2)))$estimates)
  expect_error(survival_samples(copy),class="RoBSA_storage_error")
  expect_error(diagnostics_trace(copy),class="RoBSA_storage_error")
  expect_error(update(copy),class="RoBSA_storage_error")
  expect_error(predict(copy,1),class="RoBSA_storage_error")
  base <- RoBSA(Surv(time,status)~1,.toy(),distributions="exp-aft",rescale_data=TRUE,
                prior_intercept=laws$intercept)
  expanded <- update(base,distribution="exp-aft",formula=Surv(time,status)~x,
                     priors=laws,test_predictors="x")
  expect_equal(as.matrix(survival_samples(expanded))[,"mu_x"],c(0,.2,.6))
  expect_equal(expanded$table$prior_prob,c(.2,.6,.2))
  expect_error(update(base, distribution="exp-aft",formula=Surv(time,1-status)~1),
               class="RoBSA_input_error")
})

test_that("undefined survival moments stay visible", {
  p <- list(intercept=list("llogis-aft"=prior("point",list(0))),
            aux=list("llogis-aft"=prior("point",list(.8))))
  fit <- RoBSA(Surv(time,status)~1,.toy(),distributions="llogis-aft",priors=p)
  expect_warning(z <- predict(fit,type="mean"),class="RoBSA_prediction_warning")
  expect_equal(z$undefined_mass,1)
  expect_true(is.na(z$Mean))
})

test_that("interactions use the fitted basis and each term is tested once", {
  d <- .toy()
  d$g <- factor(rep(LETTERS[1:3],length.out=nrow(d)))
  fit <- RoBSA(Surv(time,status)~x*g,d,rescale_data=TRUE,test_predictors="x:g",
               distributions="exp-aft",prior_factor_alt=prior_factor("mnormal",list(0,.5),contrast="orthonormal"),
               chains=2,sample=300L,burnin=100L,adapt=500L,autofit=FALSE,
               seed=6L,convergence_checks=NULL)
  expect_equal(nrow(fit$table),2L)
  expect_equal(fit$table[["include:x:g"]],c(FALSE,TRUE))
  tab <- summary(fit,conditional=TRUE)$estimates_conditional
  expect_equal(sum(startsWith(tab$parameter,"x:g[")),3L)
  expect_lt(abs(sum(tab$Mean[startsWith(tab$parameter,"x:g[")])),1e-8)
  expect_error(predict(fit,1,new_data=data.frame(x=1,g="Z")),class="bt_error")
  expect_error(check_setup(Surv(time,status)~x,d,distributions_weights=rep(0,5),test_predictors=FALSE,rescale_data=TRUE),
               class="RoBSA_input_error")
})

test_that("all panel types replay from ordinary data in either renderer", {
  fit <- .toy_fit()
  set.seed(16)
  seed <- .Random.seed
  panels <- list(plot(fit,"x",prior=TRUE,plot_type="data"),plot_models(fit,"g",plot_type="data"),
    diagnostics_trace(fit,"x",plot_type="data"), diagnostics_autocorrelation(fit,"g",plot_type="data"),
    diagnostics_density(fit,"intercept",plot_type="data"),
    plot_survival(fit,predictor="g",plot_type="data",samples=120),
    plot_hazard(fit,predictor="g",plot_type="data",samples=120),
    plot_density(fit,predictor="g",plot_type="data",samples=120))
  expect_identical(seed,.Random.seed)
  rm(fit)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  for (panel in unserialize(serialize(panels,NULL))) {
    drawn <- draw_survival_plot(panel)
    if (inherits(panel,"bt_plot_collection")) expect_named(drawn,names(panel)) else expect_s3_class(drawn,"bt_plot_spec")
    graph <- draw_survival_plot(panel,"ggplot")
    if (!inherits(graph,"ggplot")) graph <- graph[[1L]]
    expect_gt(length(ggplot2::ggplot_build(graph)$data),0L)
  }
})

test_that("prior curves are the declared densities weighted by prior model probability", {
  fit <- .toy_fit()
  curve <- function(panel,role) {
    layer <- Filter(function(z) z$role==role && z$type=="line",panel$layers)[[1L]]
    layer$data
  }
  for (fitted in c(TRUE,FALSE)) {
    spread <- if (fitted) 1 else 1/sd(.toy()$x)
    x <- curve(plot(fit,"x",prior=TRUE,plot_type="data",standardized_coefficients=fitted),"prior")
    expect_equal(x$y,.5*dnorm(x$x,0,spread),tolerance=1e-8)
    x <- curve(plot(fit,"x",prior=TRUE,conditional=TRUE,plot_type="data",standardized_coefficients=fitted),"prior")
    expect_equal(x$y,dnorm(x$x,0,spread),tolerance=1e-8)
  }
  # Curves and point masses share one panel and add up to one.
  panel <- plot(fit,"x",plot_type="data")
  x <- curve(panel,"posterior")
  spike <- Filter(function(z) z$type=="spike",panel$layers)[[1L]]$data
  expect_equal(spike$x,0)
  expect_lt(abs(sum(diff(x$x)*(x$y[-1]+x$y[-nrow(x)])/2)+spike$mass-1),.005)
  # The intercept has one panel per family and factor terms one curve per level.
  expect_identical(names(plot(fit,"intercept",plot_type="data")),unique(fit$table$family))
  d <- .toy()
  d$g <- factor(rep(LETTERS[1:3],length.out=nrow(d)))
  fit <- RoBSA(Surv(time,status)~g,d,distributions="exp-aft",test_predictors=FALSE,
               prior_factor_alt=prior_factor("mnormal",list(0,.5),contrast="orthonormal"),
               chains=1,sample=300L,burnin=100L,adapt=500L,autofit=FALSE,seed=6L,convergence_checks=NULL)
  panel <- plot(fit,"g",prior=TRUE,plot_type="data")
  groups <- vapply(panel$layers,"[[","","group")
  expect_identical(unique(groups),summary(fit)$estimates$parameter)
  # Each centered level effect has variance .5^2 * 2/3.
  x <- curve(panel,"prior")
  expect_equal(x$y,dnorm(x$x,0,.5*sqrt(2/3)),tolerance=1e-8)
})

test_that("a plot shows one printed level of a factor", {
  fit <- .toy_fit()
  term <- prepare_survival_plot(fit, "posterior", "g")
  level <- prepare_survival_plot(fit, "posterior", "g[B]")
  curve <- function(panel) Filter(function(layer) layer$type == "line" && layer$group == "g[B]", panel$layers)[[1L]]$data
  expect_equal(curve(level), curve(term))
  expect_error(prepare_survival_plot(fit, "posterior", "g[A]"), "summary() prints", fixed = TRUE, class = "RoBSA_input_error")
  expect_error(prepare_survival_plot(fit, "posterior", "g[C]"), "summary() prints", fixed = TRUE, class = "RoBSA_input_error")
})

test_that("a chain that never moves fails and a retry names its model", {
  model <- BayesTools::bt_model("model { y ~ dnorm(x, 1) }", list(y = 1), list(x = BayesTools::prior("normal", list(0, 1))))
  fit <- BayesTools::bt_fit(model, chains = 2, sample = 20, burnin = 10, adapt = 10, seed = 1)
  chains <- fit$execution
  for (value in list(c(1, 1), 1:2)) {
    for (j in 1:2) chains$chains[[j]][, "x"] <- value[j]
    diagnostics <- .chain_diagnostics(BayesTools:::.bind_fit(model, chains, 1L))
    expect_match(.violations(diagnostics, set_convergence_checks()), "x .*R_hat")
  }
  broken <- BayesTools::bt_model("model { y ~ dnorm(x, unknown) }", list(y = 1), model$priors)
  control <- .control(1, 20, 10, 10, 1, FALSE, TRUE, set_autofit_control(restarts = 1), NULL, "all", 1, TRUE)
  expect_warning(expect_error(.sample_component(broken, 2L, control)), "Model \\(2\\): .*Retrying", class = "RoBSA_warning")
})
