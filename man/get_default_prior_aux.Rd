\name{get_default_prior_aux}
\alias{get_default_prior_aux}
\alias{get_default_prior_intercept}
\alias{get_default_prior_beta_alt}
\alias{get_default_prior_beta_null}
\alias{get_default_prior_factor_alt}
\alias{get_default_prior_factor_null}
\alias{prior}
\alias{prior_none}
\alias{prior_factor}
\alias{prior_informed}
\alias{prior_informed_medicine_names}
\alias{contr.orthonormal}
\alias{contr.meandif}
\alias{contr.independent}
\alias{calibrate_quartiles}
\alias{calibrate_meta_analytic}
\alias{extract_flexsurv}
\title{Specify and calibrate prior distributions for survival analysis}
\description{
Use the prior constructors from \pkg{BayesTools} and RoBSA's \code{prior_factor}
wrapper, which defaults to \code{contrast = "orthonormal"} to preserve the
historical survival factor prior parameterization. Defaults for \code{RoBSA()}
are point zero versus standard normal for slopes, treatment coding for factors,
normal with SD five for log-scale intercepts, and standard half-normal auxiliary
parameters. An exponential model has no auxiliary.
}
\usage{
prior_factor(distribution, parameters,
  truncation = list(lower = -Inf, upper = Inf), prior_weights = 1,
  contrast = "orthonormal")

prior_none(prior_weights = 1)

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
\item{distribution,parameters,truncation,prior_weights,contrast}{Prior
specification passed to \code{\link[BayesTools]{prior_factor}} or
\code{prior_none}. In RoBSA, \code{prior_factor} defaults to
\code{contrast = "orthonormal"}.}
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
Historical calibration pools flexsurv estimates on the flexsurv unconstrained
parameter scale (log-rate for exponential and gamma, log-scale for Weibull and
log-logistic, meanlog for log-normal, and log-auxiliary for shape or sdlog)
with a random effects model using \code{prior_mu} and \code{prior_tau}, then
negates the posterior mean location for exponential and gamma AFT intercepts.
It uses the square root of the posterior variance of the mean plus the squared
posterior mean heterogeneity as the predictive SD. \code{extract_flexsurv}
returns estimates directly on the AFT sign convention.
}
\value{
Prior laws or named lists of intercept and auxiliary laws. The extractor
returns AFT estimates and transformed Wald intervals.
}
\seealso{\code{BayesTools::prior()}, \code{BayesTools::prior_factor()}}
