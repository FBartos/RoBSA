\name{survival_samples}
\alias{survival_samples}
\alias{coef.RoBSA}
\alias{summary.RoBSA}
\alias{predict.RoBSA}
\alias{print.RoBSA}
\alias{print.summary.RoBSA}
\alias{as.data.frame.RoBSA}
\alias{as.data.frame.summary.RoBSA}
\title{Weighted posterior estimates, family evidence and predictions}
\description{Use aligned occurrences from the joint model ensemble.}
\usage{
survival_samples(x, event = NULL, n = NULL, seed = NULL)

\method{coef}{RoBSA}(object, ...)

\method{summary}{RoBSA}(object, type = "ensemble", conditional = FALSE, exp = FALSE,
  parameters = FALSE, probs = c(.025,.975), logBF = FALSE, BF01 = FALSE,
  transform_factors = TRUE, short_name = FALSE, remove_spike_0 = FALSE, ...)

\method{predict}{RoBSA}(object, time = NULL, new_data = NULL, predictor = NULL,
  covariates_data = NULL, type = c("survival","hazard","density","mean","sd"),
  summarize = TRUE, averaged = TRUE, conditional = FALSE, samples = NULL, ...)

\method{print}{RoBSA}(x, ...)

\method{print}{summary.RoBSA}(x, digits = NULL, ...)

\method{as.data.frame}{RoBSA}(x, row.names = NULL, optional = FALSE,
  stringsAsFactors = FALSE, ...)

\method{as.data.frame}{summary.RoBSA}(x, row.names = NULL, optional = FALSE,
  stringsAsFactors = FALSE, ...)
}
\arguments{
\item{x,object}{A \code{\link{RoBSA}} fit or its summary for print and conversion.}
\item{event}{A tested term name or \code{"family:"} followed by a distribution name.}
\item{n,samples,seed}{Optional resampling size and seed. The default uses
all draws with their posterior weights. Predictions inherit the fit seed.
Within one prediction the same selected row supplies every quantity.}
\item{type}{For summary choose \code{ensemble}, \code{models}, \code{individual}
or \code{diagnostics}. For prediction choose \code{survival}, \code{density},
\code{hazard}, \code{mean} or \code{sd}.}
\item{conditional}{Include a separate summary for each term conditional
on its own alternative. For prediction, use \code{TRUE} to select
the alternative of \code{predictor} or give a term label such as
\code{"x:g"} to condition independently of the prediction grid.}
\item{exp}{Append exponentiated estimate columns (\code{exp(Mean)},
\code{exp(Median)} and \code{exp(CI_...)}) to ensemble and individual summaries.
Auxiliary parameters receive \code{NA} in exponentiated columns.}
\item{probs}{Quantile probabilities for the empirical weighted CDF, reported as
\code{CI_<probability>} next to the median.}
\item{digits}{Number of printed decimal places. By default, three, and Bayes factors have digits that suit their size.}
\item{logBF,BF01}{Use natural log Bayes factors and/or invert their orientation.}
\item{transform_factors}{Report level contributions in the fitted contrast basis.
For interactions the numeric slope is per fitted design unit.}
\item{parameters}{Add the intercept and auxiliary estimates of each family, or
their priors in the model overview.}
\item{short_name,remove_spike_0}{Shorten the prior labels or omit zero spikes in
the model overview.}
\item{time}{Finite nonnegative times. Omit for a mean or SD.}
\item{new_data}{Complete prediction rows. When supplied these rows take
precedence over automatic grid generation, including for conditional predictions.}
\item{predictor,covariates_data}{For a term name, vary its factors over
the fitted levels unless already specified in the covariate data frame.
Supply numeric predictor values in that frame to vary a continuous
predictor. Remaining defaults are the first level of a factor and the
observed mean of a continuous predictor.}
\item{summarize,averaged}{Return weighted summaries or draws, for the
full ensemble or separately for each model.}
\item{row.names,optional,stringsAsFactors}{Standard data frame conversion arguments.}
\item{...}{Print arguments. Other methods reserve these arguments.}
}
\details{
The intercept and auxiliary parameters are summarized within each family.
Absent auxiliary values are undefined, including the exponential model.
An undefined log-logistic moment leaves the prediction summary unavailable
and reports the affected probability mass. Mean hazards and SDs are posterior
means of the respective conditional functions. The default quantile and
coefficient summaries and model table remain available under compact storage.
}
\value{
\code{survival_samples} returns a \code{bt_samples} projection. See
\code{BayesTools::bt_sample_info()} for the selected model, chain,
iteration and log weight. For this projection, index the fitted table
through \code{x$rows[info$model]}. Prediction returns a table or a list
of draws with selected row metadata, time and grid. The matrix has one
row per draw and one column per prediction, with time varying fastest.
The returned metadata already use original model indices. Prediction tables
contain \code{Mean}, \code{SD}, \code{Median}, \code{CI_0.025} and
\code{CI_0.975}.

Summary returns a \code{summary.RoBSA} list. The ensemble type contains
\code{components_distributions}, \code{components}, \code{estimates} and the
requested \code{estimates_conditional}, \code{estimates_intercept} and
\code{estimates_aux}. The other types contain \code{models},
\code{diagnostics} or \code{individual}. All tables lead with
\code{component} and \code{parameter} at full precision, and
\code{as.data.frame()} stacks them. The data frame of a fit is its model overview.
}
