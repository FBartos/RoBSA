\name{get_default_prior_aux}
\alias{get_default_prior_aux}
\alias{get_default_prior_intercept}
\alias{get_default_prior_beta_alt}
\alias{get_default_prior_beta_null}
\alias{get_default_prior_factor_alt}
\alias{get_default_prior_factor_null}
\alias{prior}
\alias{prior_factor}
\alias{prior_informed}
\alias{prior_informed_medicine_names}
\alias{calibrate_quartiles}
\alias{calibrate_meta_analytic}
\alias{extract_flexsurv}
\title{Specify and calibrate prior distributions for survival analysis}
\description{
Use the prior constructors from \pkg{BayesTools}. Defaults are point zero
versus standard normal for slopes, treatment coding for factors, normal
with SD five for log-scale intercepts, and standard half-normal auxiliary
parameters. An exponential model has no auxiliary. Explicitly specify
\code{contrast} when calling \code{prior_factor} to select the fitted basis.
}
\usage{
get_default_prior_intercept()
get_default_prior_aux()
get_default_prior_beta_null()
get_default_prior_beta_alt()
get_default_prior_factor_null()
get_default_prior_factor_alt()

calibrate_quartiles(median_t, iq_range_t, prior_sd = .5,
  distributions = .families, verbose = FALSE,
  search_bounds1 = c(-100,100), search_bounds2 = c(.01,100))

calibrate_meta_analytic(datasets, distributions = .families,
  prior_mu = prior("cauchy",list(0,100)),
  prior_tau = prior("cauchy",list(0,10),list(0,Inf)), ...)

extract_flexsurv(fit)
}
\arguments{
\item{median_t,iq_range_t}{Positive median time and interquartile range.}
\item{prior_sd}{Prior SD, or separate SDs for intercept and auxiliary.
The auxiliary SD is on its original scale.}
\item{distributions}{AFT families. See \code{\link{RoBSA}}.}
\item{verbose}{Show calibrated locations.}
\item{search_bounds1,search_bounds2}{Finite bounds for the log-scale location
and positive auxiliary parameter.}
\item{datasets}{A list of historical data frames with positive \code{time}
and binary \code{status} (one denotes a failure).}
\item{prior_mu,prior_tau}{Laws on the meta-analytic mean and heterogeneity.}
\item{fit}{A \code{flexsurvreg} fit with covariates on its location parameter only.}
\item{...}{Sampling controls passed to \code{BayesTools::bt_fit}.}
}
\details{
Quartile calibration solves the ratio of interquartile range to median
at unit scale, then shifts the location to the target median. The exponential
uses only the median. The auxiliary log-normal prior has the calibrated
shape or log-time SD as its arithmetic mean.
Historical calibration pools flexsurv estimates in unconstrained coordinates
with a random effects model and uses the square root of the posterior
variance of the mean plus the squared posterior mean heterogeneity as
the predictive SD. Log rates and corresponding slopes for exponential
and gamma models reverse sign on the AFT scale.
}
\value{
Prior laws or named lists of intercept and auxiliary laws. The extractor
returns AFT estimates and transformed Wald intervals.
}
\seealso{\code{BayesTools::prior()}, \code{BayesTools::prior_factor()}}
