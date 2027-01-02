.diagnostic_type <- function(type) {
  choices <- c("trace", "density", "autocorrelation")
  if (identical(type, "densities")) type <- "density"
  hit <- if (is.character(type) && length(type) == 1L && !is.na(type)) pmatch(type, choices) else NA
  if (is.na(hit)) .fail("Specify a trace, density or autocorrelation diagnostic.")
  choices[hit]
}

#' @rdname prepare_survival_plot
#' @order 2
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

#' Plot a posterior distribution
#'
#' Display model-averaged or conditional posterior distributions, with
#' optional prior curves. A factor term shows a distribution for the effect of each
#' level, without a reference level. For predicted curves see [plot_prediction()].
#'
#' Predictor effects are on the log time scale, in the units of the supplied predictors
#' unless `standardized_coefficients = TRUE`. Within a panel
#' the posterior weights sum to one for each displayed quantity. Spikes
#' give the probability at fixed values. The continuous curve is a
#' weighted kernel density scaled by the remaining probability. Prior
#' overlays use the same models and normalize their effective prior
#' probabilities within the panel.
#'
#' @inheritParams prepare_survival_plot
#' @param conditional If `TRUE`, restrict the plot to the alternative for
#'   the selected predictor term. This option requires a predictor.
#' @param ... Graphical settings passed to [draw_survival_plot()], including
#'   `main` for the title, `xlab` and `ylab` for axis labels, `xlim` and
#'   `ylim` for axis limits, `col` and `col.fill` for line and fill colors,
#'   and `lty` and `lwd` for line type and width.
#' @returns For `"data"`, the prepared plot or collection. For `"ggplot"`,
#'   a ggplot object or collection. Base graphics return the drawn
#'   specification or list of specifications invisibly.
#' @seealso [RoBSA()], [plot_models()], [prepare_survival_plot()]
#' @examples
#' \dontrun{
#' data(cancer, package = "survival")
#' priors <- calibrate_quartiles(median_t = 5, iq_range_t = 10, prior_sd = 0.5)
#' df <- data.frame(
#'   time         = veteran$time / 12,
#'   status       = veteran$status,
#'   treatment    = factor(veteran$trt, levels = 1:2, labels = c("standard", "new")),
#'   karno_scaled = veteran$karno / 100
#' )
#' old <- RoBSA.options()
#' RoBSA.options(check_scaling = FALSE, max_cores = 2L)
#' fit <- RoBSA(
#'   Surv(time, status) ~ treatment + karno_scaled,
#'   data   = df,
#'   priors = list(
#'     treatment    = prior_factor("normal", list(mean = 0.30, sd = 0.15),
#'                                 list(0, Inf), contrast = "treatment"),
#'     karno_scaled = prior("normal", parameters = list(mean = 0, sd = 1))
#'   ),
#'   test_predictors = "treatment",
#'   prior_intercept = priors[["intercept"]],
#'   prior_aux       = priors[["aux"]],
#'   parallel = TRUE, seed = 1
#' )
#' do.call(RoBSA.options, old)
#' # Model-averaged log time ratio for the new treatment versus standard
#' plot(fit, parameter = "treatment")
#' }
plot.RoBSA <- function(x,parameter=NULL,conditional=FALSE,plot_type="base",prior=FALSE,dots_prior=NULL,
                       standardized_coefficients=FALSE,...) {
  panel <- prepare_survival_plot(x,"posterior",parameter,conditional,prior,
                                 standardized_coefficients=standardized_coefficients)
  draw_survival_plot(panel,plot_type,dots_prior=dots_prior,...)
}

#' Compare estimates across survival models
#'
#' Plot the posterior mean and central 95 percent interval for each model
#' and the average over the displayed models. Marker sizes reflect posterior
#' model probabilities within the panel. The final row summarizes the
#' posterior mixture using these probabilities. Its interval uses the
#' quantiles of the mixture. The point layer records `model`, `probability`,
#' `x` (mean), `lower`, `upper` and `y` (row position). The average row
#' has `model = NA` and `probability = 1`.
#'
#' @name plot_models
#' @inheritParams plot.RoBSA
#' @inheritParams prepare_survival_plot
#' @inherit plot.RoBSA return
#' @seealso [plot.RoBSA()], [summary.RoBSA()]
#' @examples
#' \dontrun{
#' data(cancer, package = "survival")
#' priors <- calibrate_quartiles(median_t = 5, iq_range_t = 10, prior_sd = 0.5)
#' df <- data.frame(
#'   time         = veteran$time / 12,
#'   status       = veteran$status,
#'   treatment    = factor(veteran$trt, levels = 1:2, labels = c("standard", "new")),
#'   karno_scaled = veteran$karno / 100
#' )
#' old <- RoBSA.options()
#' RoBSA.options(check_scaling = FALSE, max_cores = 2L)
#' fit <- RoBSA(
#'   Surv(time, status) ~ treatment + karno_scaled,
#'   data   = df,
#'   priors = list(
#'     treatment    = prior_factor("normal", list(mean = 0.30, sd = 0.15),
#'                                 list(0, Inf), contrast = "treatment"),
#'     karno_scaled = prior("normal", parameters = list(mean = 0, sd = 1))
#'   ),
#'   test_predictors = "treatment",
#'   prior_intercept = priors[["intercept"]],
#'   prior_aux       = priors[["aux"]],
#'   parallel = TRUE, seed = 1
#' )
#' do.call(RoBSA.options, old)
#' # Compare the treatment effect across models and with the average.
#' plot_models(fit, parameter = "treatment")
#' }
plot_models.RoBSA <- function(x,parameter=NULL,conditional=FALSE,plot_type="base",
                        order="decreasing",order_by="model",standardized_coefficients=FALSE,...) {
  panel <- prepare_survival_plot(x,"models",parameter,conditional,order=order,order_by=order_by,
                                 standardized_coefficients=standardized_coefficients)
  draw_survival_plot(panel,plot_type,...)
}

#' Plot predicted survival, hazard or event density
#'
#' Plot the posterior mean and pointwise central 95 percent interval for
#' each prediction row. The three shortcuts select the corresponding
#' quantity in `plot_prediction()`. Lines and ribbons use [predict.RoBSA()]
#' with model averaging over the selected population. Time is in response
#' units. The hazard curve averages draw-specific hazards and the ribbons
#' describe uncertainty in the curves at each time.
#'
#' @param type One of `"survival"`, `"hazard"` or `"density"`.
#' @inheritParams predict.RoBSA
#' @inheritParams prepare_survival_plot
#' @param samples Number of joint posterior rows to resample for the
#'   curves. By default, resample 10,000 rows with replacement, using the
#'   fit seed when available. Use `NULL` for all weighted draws.
#' @param ... Graphical settings passed to [draw_survival_plot()].
#' @returns For `"data"`, the prepared `bt_plot_spec`. For `"ggplot"`, a
#'   ggplot object. Base graphics return the drawn specification invisibly.
#' @seealso [predict.RoBSA()], [plot.RoBSA()]
#' @examples
#' \dontrun{
#' data(cancer, package = "survival")
#' priors <- calibrate_quartiles(median_t = 5, iq_range_t = 10, prior_sd = 0.5)
#' df <- data.frame(
#'   time         = veteran$time / 12,
#'   status       = veteran$status,
#'   treatment    = factor(veteran$trt, levels = 1:2, labels = c("standard", "new")),
#'   karno_scaled = veteran$karno / 100
#' )
#' old <- RoBSA.options()
#' RoBSA.options(check_scaling = FALSE, max_cores = 2L)
#' fit <- RoBSA(
#'   Surv(time, status) ~ treatment + karno_scaled,
#'   data   = df,
#'   priors = list(
#'     treatment    = prior_factor("normal", list(mean = 0.30, sd = 0.15),
#'                                 list(0, Inf), contrast = "treatment"),
#'     karno_scaled = prior("normal", parameters = list(mean = 0, sd = 1))
#'   ),
#'   test_predictors = "treatment",
#'   prior_intercept = priors[["intercept"]],
#'   prior_aux       = priors[["aux"]],
#'   parallel = TRUE, seed = 1
#' )
#' do.call(RoBSA.options, old)
#' # Compare treatment levels at the observed mean of karno_scaled.
#' plot_survival(fit, predictor = "treatment")
#' plot_hazard(fit, predictor = "treatment")
#' plot_density(fit, predictor = "treatment")
#' }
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

#' @rdname plot_prediction
plot_survival <- function(x,time_range=NULL,new_data=NULL,predictor=NULL,covariates_data=NULL,
                          conditional=FALSE,plot_type="base",samples=10000L,...) {
  plot_prediction(x,type="survival",time_range=time_range,new_data=new_data,predictor=predictor,
                  covariates_data=covariates_data,conditional=conditional,plot_type=plot_type,
                  samples=samples,...)
}

#' @rdname plot_prediction
plot_density <- function(x,time_range=NULL,new_data=NULL,predictor=NULL,covariates_data=NULL,
                         conditional=FALSE,plot_type="base",samples=10000L,...) {
  plot_prediction(x,type="density",time_range=time_range,new_data=new_data,predictor=predictor,
                  covariates_data=covariates_data,conditional=conditional,plot_type=plot_type,
                  samples=samples,...)
}

#' @rdname plot_prediction
plot_hazard <- function(x,time_range=NULL,new_data=NULL,predictor=NULL,covariates_data=NULL,
                        conditional=FALSE,plot_type="base",samples=10000L,...) {
  plot_prediction(x,type="hazard",time_range=time_range,new_data=new_data,predictor=predictor,
                  covariates_data=covariates_data,conditional=conditional,plot_type=plot_type,
                  samples=samples,...)
}

#' Inspect convergence of sampled survival models
#'
#' Compare chains for each free coefficient of the selected term and
#' model. A factor level selects the coefficients that contribute to it.
#' Fixed coefficients and models without chains are skipped. Use
#' `summary(fit, type = "diagnostics")` for numerical diagnostics and
#' `summary(fit, type = "individual")` for estimates by active model.
#' Diagnostics require at least one retained chain with a free coefficient
#' for the selection. Density and autocorrelation plots require variation
#' within each displayed chain.
#'
#' @name diagnostics
#' @param fit A [RoBSA()] fit saved with `save = "all"`.
#' @param parameter Term, coefficient ID, displayed level, `"intercept"`
#'   or `"aux"`. Defaults to the first predictor term or the intercept
#'   for an intercept-only model. See `fit$plan$design$ids` for coefficient
#'   IDs. Reference levels fixed at zero are unavailable.
#' @param type Use `"trace"` for iteration traces, `"density"` (also
#'   `"densities"`) for overlaid chain densities or `"autocorrelation"`
#'   for autocorrelations. The three main names can be abbreviated.
#' @inheritParams prepare_survival_plot
#' @param title Include model numbers in panel titles. Defaults to `TRUE`
#'   unless a single model number is supplied.
#' @param ... Graphical settings passed to [draw_survival_plot()].
#' @inherit plot.RoBSA return
#' @seealso [summary.RoBSA()], [check_RoBSA()], [set_convergence_checks()]
diagnostics.RoBSA <- function(fit,parameter=NULL,type="trace",plot_type="base",show_models=NULL,
                              lags=30L,title=is.null(show_models) || length(show_models)>1L,...) {
  type <- .diagnostic_type(type)
  panel <- prepare_survival_plot(fit,type,parameter,show_models=show_models,lags=lags,title=title)
  draw_survival_plot(panel,plot_type,...)
}

#' @rdname diagnostics
#' @aliases diagnostics_trace
diagnostics_trace.RoBSA <- function(fit,parameter=NULL,plot_type="base",show_models=NULL,
                                    title=is.null(show_models) || length(show_models)>1L,...) {
  diagnostics(fit,parameter,"trace",plot_type=plot_type,show_models=show_models,title=title,...)
}

#' @rdname diagnostics
#' @aliases diagnostics_density
diagnostics_density.RoBSA <- function(fit,parameter=NULL,plot_type="base",show_models=NULL,
                                      title=is.null(show_models) || length(show_models)>1L,...) {
  diagnostics(fit,parameter,"density",plot_type=plot_type,show_models=show_models,title=title,...)
}

#' @rdname diagnostics
#' @aliases diagnostics_autocorrelation
diagnostics_autocorrelation.RoBSA <- function(fit,parameter=NULL,plot_type="base",show_models=NULL,
                                              lags=30L,title=is.null(show_models) || length(show_models)>1L,...) {
  diagnostics(fit,parameter,"autocorrelation",plot_type=plot_type,show_models=show_models,
              lags=lags,title=title,...)
}
