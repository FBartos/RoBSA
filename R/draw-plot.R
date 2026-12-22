.diagnostic_type <- function(type) {
  choices <- c("trace", "density", "autocorrelation")
  if (identical(type, "densities")) type <- "density"
  hit <- if (is.character(type) && length(type) == 1L && !is.na(type)) pmatch(type, choices) else NA
  if (is.na(hit)) .fail("Specify a trace, density or autocorrelation diagnostic.")
  choices[hit]
}

draw_survival_plot <- function(panel, plot_type = "base", dots_prior = NULL, ...) {
  if (!inherits(panel, c("bt_plot_spec", "bt_plot_collection"))) .fail("Prepare a survival plot before drawing.")
  if (!is.null(dots_prior)) {
    if (!is.list(dots_prior)) .fail("Supply 'dots_prior' as a named list.")
    .named(dots_prior, "dots_prior", c("col", "lty", "lwd", "col.fill"))
  }
  if (identical(plot_type, "data")) return(panel)
  tryCatch(BayesTools::bt_draw_plot(panel, plot_type = plot_type, dots_prior = dots_prior, ...),
           BayesTools_plot_input = function(e) .fail(conditionMessage(e)))
}

plot.RoBSA <- function(x,parameter=NULL,conditional=FALSE,plot_type="base",prior=FALSE,dots_prior=NULL,...) {
  panel <- prepare_survival_plot(x,"posterior",parameter,conditional,prior)
  draw_survival_plot(panel,plot_type,dots_prior=dots_prior,...)
}

plot_models.RoBSA <- function(x,parameter=NULL,conditional=FALSE,plot_type="base",
                        order="decreasing",order_by="model",...) {
  panel <- prepare_survival_plot(x,"models",parameter,conditional,order=order,order_by=order_by)
  draw_survival_plot(panel,plot_type,...)
}

plot_prediction <- function(x,type="survival",time_range=NULL,new_data=NULL,predictor=NULL,
                            covariates_data=NULL,conditional=FALSE,plot_type="base",samples=10000L,...) {
  if (!is.character(type) || length(type)!=1L || !type %in% c("survival","density","hazard")) {
    .fail("Specify a survival, density or hazard curve.")
  }
  panel <- prepare_survival_plot(x,if (type=="density") "event_density" else type,
    time_range=time_range,new_data=new_data,predictor=predictor,covariates_data=covariates_data,
    conditional=conditional,samples=samples)
  draw_survival_plot(panel,plot_type,...)
}

plot_survival <- function(x,time_range=NULL,new_data=NULL,predictor=NULL,covariates_data=NULL,
                          conditional=FALSE,plot_type="base",samples=10000L,...) {
  plot_prediction(x,type="survival",time_range=time_range,new_data=new_data,predictor=predictor,
                  covariates_data=covariates_data,conditional=conditional,plot_type=plot_type,
                  samples=samples,...)
}

plot_density <- function(x,time_range=NULL,new_data=NULL,predictor=NULL,covariates_data=NULL,
                         conditional=FALSE,plot_type="base",samples=10000L,...) {
  plot_prediction(x,type="density",time_range=time_range,new_data=new_data,predictor=predictor,
                  covariates_data=covariates_data,conditional=conditional,plot_type=plot_type,
                  samples=samples,...)
}

plot_hazard <- function(x,time_range=NULL,new_data=NULL,predictor=NULL,covariates_data=NULL,
                        conditional=FALSE,plot_type="base",samples=10000L,...) {
  plot_prediction(x,type="hazard",time_range=time_range,new_data=new_data,predictor=predictor,
                  covariates_data=covariates_data,conditional=conditional,plot_type=plot_type,
                  samples=samples,...)
}

diagnostics.RoBSA <- function(fit,parameter=NULL,type="trace",plot_type="base",show_models=NULL,
                              lags=30L,title=is.null(show_models) || length(show_models)>1L,...) {
  type <- .diagnostic_type(type)
  panel <- prepare_survival_plot(fit,type,parameter,show_models=show_models,lags=lags,title=title)
  draw_survival_plot(panel,plot_type,...)
}

diagnostics_trace.RoBSA <- function(fit,parameter=NULL,plot_type="base",show_models=NULL,
                                    title=is.null(show_models) || length(show_models)>1L,...) {
  diagnostics(fit,parameter,"trace",plot_type=plot_type,show_models=show_models,title=title,...)
}

diagnostics_density.RoBSA <- function(fit,parameter=NULL,plot_type="base",show_models=NULL,
                                      title=is.null(show_models) || length(show_models)>1L,...) {
  diagnostics(fit,parameter,"density",plot_type=plot_type,show_models=show_models,title=title,...)
}

diagnostics_autocorrelation.RoBSA <- function(fit,parameter=NULL,plot_type="base",show_models=NULL,
                                              lags=30L,title=is.null(show_models) || length(show_models)>1L,...) {
  diagnostics(fit,parameter,"autocorrelation",plot_type=plot_type,show_models=show_models,
              lags=lags,title=title,...)
}
