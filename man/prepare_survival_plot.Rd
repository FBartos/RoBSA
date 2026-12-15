\name{prepare_survival_plot}
\alias{prepare_survival_plot}
\alias{draw_survival_plot}
\alias{plot.RoBSA}
\alias{plot_models}
\alias{plot_models.RoBSA}
\alias{plot_prediction}
\alias{plot_survival}
\alias{plot_hazard}
\alias{plot_density}
\alias{diagnostics}
\alias{diagnostics.RoBSA}
\alias{diagnostics_density}
\alias{diagnostics_density.RoBSA}
\alias{diagnostics_trace}
\alias{diagnostics_trace.RoBSA}
\alias{diagnostics_autocorrelation}
\alias{diagnostics_autocorrelation.RoBSA}
\title{Prepare and render survival or diagnostic plots}
\description{
Plot preparation returns a serializable table. Base and ggplot2
renderers consume this same table without needing a fitted analysis.
The same operations are available through \code{BayesTools::bt_prepare_plot()}
and \code{BayesTools::bt_draw_plot()} with RoBSA loaded.
}
\usage{
prepare_survival_plot(x, type = "posterior", parameter = NULL,
  conditional = FALSE, prior = FALSE, show_models = NULL, lags = 30L,
  order = "decreasing", order_by = "model", time_range = NULL,
  new_data = NULL, predictor = NULL, covariates_data = NULL, samples = 10000L,
  title = TRUE)

draw_survival_plot(panel, plot_type = "base", dots_prior = NULL, ...)

\method{plot}{RoBSA}(x, parameter = NULL, conditional = FALSE, plot_type = "base",
  prior = FALSE, dots_prior = NULL, ...)

\method{plot_models}{RoBSA}(x, parameter = NULL, conditional = FALSE, plot_type = "base",
  order = "decreasing", order_by = "model", ...)

plot_prediction(x, type = "survival", time_range = NULL, new_data = NULL,
  predictor = NULL, covariates_data = NULL, conditional = FALSE,
  plot_type = "base", samples = 10000L, ...)

plot_survival(x, time_range = NULL, new_data = NULL, predictor = NULL,
  covariates_data = NULL, conditional = FALSE, plot_type = "base",
  samples = 10000L, ...)

plot_hazard(x, time_range = NULL, new_data = NULL, predictor = NULL,
  covariates_data = NULL, conditional = FALSE, plot_type = "base",
  samples = 10000L, ...)

plot_density(x, time_range = NULL, new_data = NULL, predictor = NULL,
  covariates_data = NULL, conditional = FALSE, plot_type = "base",
  samples = 10000L, ...)

\method{diagnostics}{RoBSA}(fit, parameter = NULL, type = "trace", plot_type = "base",
  show_models = NULL, lags = 30L,
  title = is.null(show_models) || length(show_models) > 1L, ...)

\method{diagnostics_trace}{RoBSA}(fit, parameter = NULL, plot_type = "base",
  show_models = NULL,
  title = is.null(show_models) || length(show_models) > 1L, ...)

\method{diagnostics_density}{RoBSA}(fit, parameter = NULL, plot_type = "base",
  show_models = NULL,
  title = is.null(show_models) || length(show_models) > 1L, ...)

\method{diagnostics_autocorrelation}{RoBSA}(fit, parameter = NULL, plot_type = "base",
  show_models = NULL, lags = 30L,
  title = is.null(show_models) || length(show_models) > 1L, ...)
}
\arguments{
\item{x,fit}{A \code{\link{RoBSA}} fit retaining samples.}
\item{panel}{A previously prepared \code{RoBSA_plot}.}
\item{type}{For preparation choose \code{posterior}, \code{models},
\code{survival}, \code{hazard}, \code{event_density} or one of the
diagnostic types \code{trace}, \code{density}, \code{autocorrelation}.
For \code{plot_prediction} choose survival, hazard or density.}
\item{parameter}{A formula term, coefficient identifier, intercept or aux.}
\item{conditional}{Show only models including the parameter or predictor.
Prediction curves also accept an explicit conditioning term.}
\item{prior}{Add a simulated prior overlay. The continuous density and
discrete mass are displayed separately.}
\item{show_models,lags}{Model numbers for diagnostics and maximum
autocorrelation lag in retained draws.}
\item{order,order_by}{Increasing or decreasing order by model, estimate,
probability or BF. Within one comparison, ordering by log evidence is
equivalent to ordering by Bayes factors against a common reference.}
\item{time_range}{Increasing nonnegative time limits. Exact zero is
omitted on density and hazard curves to allow infinite boundary limits.}
\item{new_data,predictor,covariates_data,samples}{Prediction rows or
covariate settings and the joint display draw count. See
\code{\link{predict.RoBSA}}.}
\item{plot_type}{Use \code{"data"} for a prepared object,
\code{"base"} for base graphics or \code{"ggplot"} for ggplot2.}
\item{dots_prior}{Optional named list of prior styling arguments (\code{col},
\code{lty}, \code{lwd}, \code{col.fill}).}
\item{title}{Logical indicating whether panel titles should be displayed.}
\item{...}{Arguments passed to the corresponding prediction or diagnostic
function, base plot settings or ggplot2 labels.}
}
\value{
A prepared table with panel, series and geometry columns, and the
prediction grid where applicable. Rendering returns this object invisibly
for base graphics or returns a ggplot object.
}
