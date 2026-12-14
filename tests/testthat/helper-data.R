.toy <- function() data.frame(time=c(.5,1,.2,.8,.1,.1,.8,.4,.2,.8),
  status=c(0,1,1,0,0,1,0,0,1,1),x=c(.2,.8,.1,.3,.5,.4,.2,.1,.8,.9),
  g=c("A","A","A","B","B","B","A","A","B","B"))

.toy_fit <- function(...) RoBSA(Surv(time,status)~x+g,.toy(),
  distributions=c("exp-aft","lnorm-aft"), rescale_data=TRUE, seed=7L, chains=2,
  sample=180L, adapt=500L, burnin=150L, autofit=FALSE, convergence_checks=NULL,...)
