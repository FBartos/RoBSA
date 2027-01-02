# Coefficients in the units of the data and the effects of factor levels

.coding_data <- function() {
  set.seed(21)
  d <- data.frame(x=rnorm(48,3,2),z=rnorm(48,-1,.5),f=factor(rep(c("a","b","c"),16)),g=factor(rep(c("u","v"),each=24)))
  d$time <- rexp(48,exp(-.2*d$x+.3*(d$f=="b")))
  d$status <- rep(c(1,1,1,0),12)
  d
}

.coding_fit <- function(formula,contrast="meandif",...) {
  family <- if (contrast %in% c("meandif","orthonormal")) "mnormal" else "normal"
  RoBSA(formula,.coding_data(),distributions=c("exp-aft","weibull-aft"),rescale_data=TRUE,
        prior_factor_alt=prior_factor(family,list(0,.5),contrast=contrast),
        chains=1L,sample=150L,burnin=100L,adapt=300L,autofit=FALSE,seed=4L,convergence_checks=NULL,...)
}

# The log scale at rows of the data from the raw coefficients in the chosen units
.linear_predictor <- function(f,rows,standardized) {
  values <- RoBSA:::.coefficient_map(f,standardized,"raw")
  draws <- RoBSA:::.quantity_draws(f,values$matrix)$values
  design <- f$plan$design
  if (!standardized) design <- BayesTools::bt_original_design(design,f$plan$data)$design
  draws %*% t(BayesTools::bt_design_at(design,rows))
}

test_that("raw coefficients in both units give the same predictions", {
  d <- .coding_data()
  for (contrast in c("meandif","treatment","independent")) {
    for (formula in list(Surv(time,status)~x*f,Surv(time,status)~x:z+f,Surv(time,status)~f:x:z)) {
      f <- .coding_fit(formula,contrast,test_predictors=FALSE)
      expect_equal(unname(.linear_predictor(f,d,FALSE)),unname(.linear_predictor(f,d,TRUE)),tolerance=1e-10)
    }
  }
})

test_that("default rows are effects of levels in the units of the data", {
  d <- .coding_data()
  f <- .coding_fit(Surv(time,status)~x*f,test_predictors=FALSE)
  draws <- as.matrix(survival_samples(f))
  weight <- exp(BayesTools::bt_sample_info(survival_samples(f))$log_weight)
  b <- function(term) draws[,f$plan$design$ids[f$plan$design$terms==term],drop=FALSE]
  C <- contr.meandif(3)
  slope <- drop(b("x"))/sd(d$x)
  slopes <- b("x:f") %*% t(C)/sd(d$x)
  levels <- b("f") %*% t(C)-mean(d$x)*slopes
  expected <- colSums(cbind(slope,levels,slopes)*weight)/sum(weight)
  names(expected) <- c("x",paste0("f[dif: ",letters[1:3],"]"),paste0("x:f[dif: ",letters[1:3],"]"))
  expect_equal(coef(f)[names(expected)],expected)
  expect_length(coef(f),7L)
  expect_identical(names(coef(f,coefficient_coding="raw")),c("x","f{1}","f{2}","x:f{1}","x:f{2}"))
  raw <- colSums(draws[,f$plan$design$ids[-1L]]*weight)/sum(weight)
  expect_equal(unname(coef(f,TRUE,"raw")),unname(raw))

  # The intercept has the predictors at zero and is separate for each family.
  s <- summary(f,parameters=TRUE)$estimates_intercept
  family <- f$table$family[f$rows[BayesTools::bt_sample_info(survival_samples(f))$model]]
  at_zero <- draws[,"mu_intercept"]-mean(d$x)*slope
  for (own in unique(family)) {
    on <- family==own
    expect_equal(s$Mean[s$component==paste0("family/",own)],sum(at_zero[on]*weight[on])/sum(weight[on]))
  }
  # Individual models have the same rows.
  one <- summary(f,type="individual")$individual
  one <- one[one$component=="model/1",]
  expect_identical(one$parameter,c("intercept",names(coef(f))))
  on <- family=="exp-aft"
  expect_equal(one$Mean[one$parameter=="x"],mean(slope[on]))
  # and chain diagnostics those of the fit
  expect_setequal(unique(summary(f,type="diagnostics")$diagnostics$parameter),
                  c("intercept","aux",names(coef(f,coefficient_coding="raw"))))
})

test_that("treatment contrasts have no row for the reference level", {
  f <- .coding_fit(Surv(time,status)~f*g,"treatment",test_predictors=FALSE)
  rows <- c("f[b]","f[c]","g[v]","f[b]:g[v]","f[c]:g[v]")
  expect_identical(names(coef(f)),rows)
  expect_identical(names(coef(f,coefficient_coding="raw")),rows)
  f <- .coding_fit(Surv(time,status)~g,"independent",test_predictors=FALSE)
  expect_identical(names(coef(f)),c("g[u]","g[v]"))
})

test_that("terms that the formula leaves out have rows, conditional rows and plots in original units", {
  d <- .coding_data()
  f <- .coding_fit(Surv(time,status)~x:z)
  product <- as.matrix(survival_samples(f))[,f$plan$design$ids[f$plan$design$terms=="x:z"]]
  weight <- exp(BayesTools::bt_sample_info(survival_samples(f))$log_weight)
  s <- summary(f,conditional=TRUE)
  expect_setequal(s$estimates$parameter,c("x","z","x:z"))
  expect_equal(coef(f)[["x"]],-mean(d$z)*sum(product*weight)/sum(weight)/(sd(d$x)*sd(d$z)))
  expect_identical(names(coef(f,standardized_coefficients=TRUE)),"x:z")
  on <- product!=0
  given <- s$estimates_conditional
  expect_equal(given$Mean[given$parameter=="x"],-mean(d$z)*sum((product*weight)[on])/sum(weight[on])/(sd(d$x)*sd(d$z)))
  expect_match(paste(capture.output(print(s)),collapse=" "),"leaves out",fixed=TRUE)
  expect_no_match(paste(capture.output(print(summary(f,standardized_coefficients=TRUE))),collapse=" "),"leaves out",fixed=TRUE)
  panel <- plot(f,"x",prior=TRUE,plot_type="data")
  curve <- Filter(function(z) z$role=="prior" && z$type=="line",panel$layers)[[1L]]$data
  expect_equal(curve$y,.5*dnorm(curve$x,0,abs(mean(d$z))/(sd(d$x)*sd(d$z))),tolerance=1e-8)
  expect_error(plot(f,"x",standardized_coefficients=TRUE),"standardized_coefficients = FALSE",class="RoBSA_input_error")
  # Chains are those of the fitted coefficients.
  expect_error(diagnostics_trace(f,"x",plot_type="data"),"has no chains of its own",class="RoBSA_input_error")
  # the prior of the intercept at zero has a part of the slopes
  whole <- .coding_fit(Surv(time,status)~x,test_predictors=FALSE)
  curve <- Filter(function(z) z$role=="prior",plot(whole,"intercept",prior=TRUE,plot_type="data")[[1L]]$layers)[[1L]]$data
  expect_equal(curve$y,dnorm(curve$x,0,sqrt(25+(mean(d$x)/sd(d$x))^2)),tolerance=1e-8)
})

test_that("models without a term have a part of its interaction", {
  f <- .coding_fit(Surv(time,status)~x*z)
  s <- summary(f,conditional=TRUE)
  expect_match(paste(capture.output(print(s)),collapse=" "),"The inclusion of x, z refers to the means",fixed=TRUE)
  info <- BayesTools::bt_sample_info(survival_samples(f))
  # A term of the formula is conditional on its own alternative in both units.
  on <- f$plan$grid$included[f$rows[info$model],"x"]>0
  values <- RoBSA:::.quantity_draws(f,RoBSA:::.coefficient_map(f)$matrix["x",,drop=FALSE])$values[on]
  weight <- exp(info$log_weight)[on]
  given <- s$estimates_conditional
  expect_equal(given$Mean[given$parameter=="x"],sum(values*weight)/sum(weight))
  fitted <- summary(f,conditional=TRUE,standardized_coefficients=TRUE)$estimates_conditional
  expect_identical(given$component,fitted$component)
  # One that only original units have needs the interaction behind it.
  f <- .coding_fit(Surv(time,status)~x:z)
  info <- BayesTools::bt_sample_info(survival_samples(f))
  on <- f$plan$grid$included[f$rows[info$model],"x:z"]>0
  values <- RoBSA:::.quantity_draws(f,RoBSA:::.coefficient_map(f)$matrix["x",,drop=FALSE])$values[on]
  weight <- exp(info$log_weight)[on]
  given <- summary(f,conditional=TRUE)$estimates_conditional
  expect_equal(given$Mean[given$parameter=="x"],sum(values*weight)/sum(weight))
})

test_that("both sides of a pair of priors are checked", {
  expect_error(.coding_fit(Surv(time,status)~f,priors=list(f=list(null=0,alt=prior("normal",list(0,1))))),
               "Supply a BayesTools prior for 'f'",class="RoBSA_error")
})

test_that("compact fits keep the default units and coding", {
  formula <- Surv(time,status)~x*f
  f <- .coding_fit(formula,test_predictors="x:f")
  compact <- .coding_fit(formula,test_predictors="x:f",save="min")
  expect_identical(coef(compact),coef(f))
  for (type in c("ensemble","individual")) {
    a <- summary(compact,type=type,parameters=TRUE)
    b <- summary(f,type=type,parameters=TRUE)
    expect_identical(capture.output(print(a))[-(1:8)],capture.output(print(b))[-(1:8)])
  }
  expect_error(coef(compact,standardized_coefficients=TRUE),class="RoBSA_storage_error")
  expect_error(summary(compact,coefficient_coding="raw"),class="RoBSA_storage_error")
  expect_error(coef(f,coefficient_coding="levels"),"effects",class="RoBSA_input_error")
  expect_error(summary(f,standardized_coefficients=NA),class="RoBSA_input_error")
  expect_error(summary(f,transform_factors=TRUE),class="RoBSA_input_error")
})
