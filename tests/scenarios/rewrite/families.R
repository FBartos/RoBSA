# Which accelerations and survival families are supported by the historical
# simulation? Use the same seven model specifications and posterior budgets
# as the development reference, with one active core by default.
library(RoBSA)
d <- readRDS(file.path("tests","results","fits","df.RDS"))
print(summary(d))
run <- function(rhs, seed, ...) {
  formula <- stats::as.formula(paste("Surv(time, event) ~",rhs))
  fit <- RoBSA(formula,data=d,rescale_data=TRUE,seed=seed,...)
  print(summary(fit, type="models"))
  print(summary(fit, conditional=TRUE))
  fit
}

single <- run("1", 1)
regression <- run("x_cont + x_bin + x_fac3", 2, test_predictors=FALSE)
# Likelihood-based reference in the same units. Population shrinkage and
# Monte Carlo error can shift the fitted coefficients away from the MLE.
if (requireNamespace("flexsurv",quietly=TRUE)) {
  scaled <- transform(d,x_cont=as.numeric(scale(x_cont)))
  fitted <- summary(regression,type="individual")$individual
  for (family in c("exp","weibull","lnorm","llogis","gamma")) {
    ref <- flexsurv::flexsurvreg(Surv(time,event)~x_cont+x_bin+x_fac3,data=scaled,dist=family)
    print(extract_flexsurv(ref))
    print(fitted[fitted$family==paste0(family,"-aft"),])
  }
}
continuous <- run("x_cont", 3)
binary <- run("x_bin", 4)
orthonormal <- run("x_fac3", 5,
  priors=list(x_fac3=prior_factor("mnormal",list(0,.25),contrast="orthonormal")),
  test_predictors="x_fac3")
tailored <- run("x_cont + x_fac3", 6,
  priors=list(x_fac3=list(alt=prior_factor("beta",list(3,3),contrast="treatment"),
                          null=prior_factor("uniform",list(-.1,.1),contrast="treatment"))),
  distributions=c("gamma-aft","weibull-aft","lnorm-aft","llogis-aft"),
  distributions_weights=c(3,1,1,1),test_predictors="x_fac3",
  prior_intercept=list("gamma-aft"=prior("normal",list(1,1)),
                       "weibull-aft"=prior("normal",list(2,1)),
                       "lnorm-aft"=prior("normal",list(1,3)),
                       "llogis-aft"=prior("normal",list(1,4))))
baseline <- RoBSA(Surv(time,event)~1,data=d,distributions="exp-aft",seed=7)
expanded <- update(baseline,distribution="lnorm-aft")
expanded <- update(expanded,distribution="gamma-aft",formula=Surv(time,event)~x_cont)
compact <- update(expanded,model_weights=c(1,2,3),save="min")
print(summary(compact))
print(summary(compact,type="diagnostics"))
# Replay the same prepared plot, including its factor settings, after saving.
panel <- plot_survival(regression,predictor="x_fac3",plot_type="data")
print(panel$metadata$grid)
draw_survival_plot(unserialize(serialize(panel,NULL)))
