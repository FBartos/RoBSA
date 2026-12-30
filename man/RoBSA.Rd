\name{RoBSA}
\alias{RoBSA}
\alias{RoBSA-package}
\alias{Surv}
\alias{is.RoBSA}
\alias{check_RoBSA}
\alias{check_setup}
\alias{update.RoBSA}
\alias{RoBSA.options}
\alias{RoBSA.get_option}
\alias{set_convergence_checks}
\alias{set_autofit_control}
\title{Fit an ensemble of accelerated failure time models}
\description{
Fit each model to the same observations and compute normalized evidence with
BayesTools. An exact constant component uses the observed likelihood directly.
A sampled component uses an independent JAGS likelihood replay for the
bridge estimator. Inclusion and family probabilities refer to explicit
hypotheses, including a nonzero null when specified.
}
\usage{
RoBSA(formula, data, priors = NULL, test_predictors = NULL,
  distributions = .families, distributions_weights = rep(1, length(distributions)),
  prior_beta_null = get_default_prior_beta_null(),
  prior_beta_alt = get_default_prior_beta_alt(),
  prior_factor_null = get_default_prior_factor_null(),
  prior_factor_alt = get_default_prior_factor_alt(),
  prior_intercept = get_default_prior_intercept(),
  prior_aux = get_default_prior_aux(),
  chains = 3, sample = 5000, burnin = 2000, adapt = 500, thin = 1,
  parallel = FALSE, autofit = TRUE, autofit_control = set_autofit_control(),
  convergence_checks = set_convergence_checks(),
  save = "all", seed = NULL, silent = TRUE, rescale_data = FALSE,
  ..., only_priors = FALSE)

check_setup(formula, data, priors = NULL, test_predictors = NULL,
  distributions = .families, distributions_weights = rep(1, length(distributions)),
  prior_beta_null = get_default_prior_beta_null(),
  prior_beta_alt = get_default_prior_beta_alt(),
  prior_factor_null = get_default_prior_factor_null(),
  prior_factor_alt = get_default_prior_factor_alt(),
  prior_intercept = get_default_prior_intercept(),
  prior_aux = get_default_prior_aux(),
  chains = 3, sample = 5000, burnin = 2000, adapt = 500, thin = 1,
  parallel = FALSE, autofit = TRUE, autofit_control = set_autofit_control(),
  convergence_checks = set_convergence_checks(),
  save = "all", seed = NULL, silent = FALSE, rescale_data = FALSE,
  models = FALSE, ...)

check_RoBSA(fit)

is.RoBSA(x)

\method{update}{RoBSA}(object, refit_failed = TRUE, formula = NULL, priors = NULL,
  test_predictors = "", distribution = NULL, model_weights = NULL,
  prior_beta_null = get_default_prior_beta_null(),
  prior_beta_alt = get_default_prior_beta_alt(),
  prior_factor_null = get_default_prior_factor_null(),
  prior_factor_alt = get_default_prior_factor_alt(),
  prior_intercept = get_default_prior_intercept(),
  prior_aux = get_default_prior_aux(),
  chains = NULL, adapt = NULL, burnin = NULL, sample = NULL, thin = NULL,
  autofit = NULL, parallel = NULL, autofit_control = NULL,
  convergence_checks = NULL, save = NULL, seed = NULL, silent = NULL, ...)

set_convergence_checks(max_Rhat = 1.05, min_ESS = 500, max_error = NULL,
  max_SD_error = NULL, check_indicators = FALSE, remove_failed = FALSE,
  balance_probability = TRUE)

set_autofit_control(max_Rhat = 1.05, min_ESS = 500, max_error = NULL,
  max_SD_error = NULL, max_time = list(time = 60, unit = "mins"),
  sample_extend = 1000, restarts = 10, max_extend = 10,
  check_indicators = FALSE)

RoBSA.options(...)

RoBSA.get_option(name)
}
\arguments{
\item{formula}{A two-sided formula with a \code{\link[survival]{Surv}}
response, an intercept, named predictors and optional interactions.
Use exact events, right or left censoring, or intervals. Time and upper
bounds must be finite. Zero is permitted for a right censor or interval
start. Counting-process and multi-state responses are unavailable.}
\item{data}{A data frame with one complete observation per row.}
\item{priors}{A named list of term priors or pairs named \code{null} and
\code{alt}. Use named lists by distribution for \code{intercept} and
\code{aux}. See \code{\link{get_default_prior_aux}}.}
\item{test_predictors}{Formula term labels for which to fit both hypotheses.
By default the initial fit tests all terms. Set to \code{FALSE} to use
the alternative laws for estimation only. When adding a model, explicitly
name the terms to test. When 'priors' is omitted, a new test reuses
the most recently supplied alternative and the last declared null for
each term. A term with no earlier null uses the matching default.}
\item{distributions, distribution}{AFT families. The default fit uses
\code{exp-aft}, \code{weibull-aft}, \code{lnorm-aft},
\code{llogis-aft} and \code{gamma-aft}. Supply \code{distribution}
to add new models without refitting earlier successful models.}
\item{distributions_weights, model_weights}{Nonnegative prior weights.
On initial fit or model addition, one per distribution, multiplied by the
chosen prior weight of every predictor term (both tested and compulsory
untested terms). For reweighting, one per existing model, either positionally
in canonical formula-ordered model order or named by every component ID in
\code{object$plan$grid$id} (using \code{#1}, \code{#2}, ... suffixes when
duplicate family/hypothesis configurations are appended). Specify at least
one positive weight. Zero disables a model.}
\item{prior_beta_null,prior_beta_alt,prior_factor_null,prior_factor_alt}{
Default scalar and factor laws under the two hypotheses.
A main effect owns its factor coding. In the absence of a main effect,
an explicit factor law for an interaction declares the coding for each
unassigned factor in that product. Both sides of an explicitly specified
comparison, and every explicit term using the same factor, must agree.
A zero spike places no restriction on the basis. Conflicting declarations
raise \code{RoBSA_contrast_error}.

The \code{prior_factor_alt} and \code{prior_factor_null} arguments are
templates for terms or hypotheses without their own laws. The alternative
template supplies the default factor coding when no other law declares
it. A zero-centered, untruncated Normal template, including a user-supplied
one, assigns the specified SD and prior weight to the resulting fitted
coordinates. For example, with an orthonormal main effect for g and a
treatment-coded main effect for h, the default interaction uses products
of those two bases. Its coefficients have the template's Normal law.
Changing coding can change the implied covariance of level effects.
For an explicit law on a mixed product, supply a scalar prior without
a contrast. Other incompatible templates raise a contrast error.}
\item{prior_intercept,prior_aux}{Family-specific defaults. Intercepts
measure log time scale. The auxiliary is shape, except for log-normal
models where it is the log-time SD. The exponential has none. When supplied
to \code{update.RoBSA()} alongside \code{distribution}, explicit
\code{prior_intercept}, \code{prior_aux}, \code{prior_beta_*}, and
\code{prior_factor_*} arguments override the ensemble's inherited defaults
for the added components without altering existing components.}
\item{chains,sample,burnin,adapt,thin}{JAGS chain count, retained draws
per chain (at least four), discarded initial draws, adaptation count and
thinning interval. Warm-up counts use the same thinning.}
\item{parallel}{Opt in to parallel model fitting using a PSOCK worker pool.
Set the maximum with \code{RoBSA.options(max_cores = 2L)}. The default budget
is \code{max(1L, parallel::detectCores() - 1L)} when \code{parallel = TRUE}.}
\item{autofit,autofit_control}{Automatically extend chains using the
limits from \code{set_autofit_control()}.}
\item{convergence_checks}{Settings from \code{set_convergence_checks()}.
Use \code{NULL} to disable the final warning check.}
\item{max_Rhat,min_ESS,max_error,max_SD_error}{Optional bounds on
between-chain scale reduction, effective sample size, Monte Carlo standard
error and error divided by posterior SD. R-hat is unavailable for one chain.
Use \code{NULL} to omit an individual bound.}
\item{check_indicators,balance_probability}{Validated compatibility flags
retained from earlier control constructors. Prior and effective model
probabilities remain reported separately.}
\item{remove_failed}{Explicitly exclude failed models, including those
failing the final diagnostics. This changes the model space. By default
numerical failures prevent averaging and diagnostic failures warn.}
\item{max_time}{A list with nonnegative \code{time} and \code{unit} in
\code{secs}, \code{mins}, \code{hours}, \code{days}, \code{weeks} or
\code{years}, or \code{NULL}. The limit is checked between model sampling attempts and extensions.}
\item{sample_extend,restarts,max_extend}{Draws per extension or \code{"auto"}, retries
on backend errors and maximum extensions per model.}
\item{save}{Use \code{"all"} to keep draws, diagnostics and bridge results.
Use \code{"min"} for a summary-only record.}
\item{seed}{Optional nonnegative integer for reproducible per-model sampling.
As with other sampling settings, changing the seed in \code{update} requires
a new component or a retry.}
\item{silent}{Suppress progress messages. Diagnostic warnings remain visible.}
\item{rescale_data}{Center continuous predictors and divide by their sample SD
before fitting. The same transformation is used for prediction.}
\item{only_priors,models}{Return the fit specification without sampling,
or request the compiled models in \code{check_setup}.}
\item{fit,object,x}{A fitted analysis, or any object for \code{is.RoBSA}.}
\item{refit_failed}{Retry failed components during update.}
\item{name}{An option name, \code{max_cores}, \code{check_scaling}, or
the read-only \code{distributions}.}
\item{...}{Optional \code{is_JASP} flag in \code{RoBSA}, \code{check_setup}
and \code{update}, or named options in \code{RoBSA.options}.}
}
\details{
The data and coefficient roles are compiled once for each component.
Rows with identical predictor values in that component share one linear
predictor. Terms fixed at zero do not distinguish rows. The likelihood
retains each event density in the original time units and each censoring
probability, including when observations are grouped.
For Gamma components with normal priors on the free coefficients and
shape, a joint slice sampler updates up to 32 free parameters together.
For \eqn{m} free parameters it requires at least \eqn{2m + 10}
adaptation updates (\code{adapt * thin}) to learn the sampling directions.
Chains start near the mean log positive observation time with shape near
one. The usual JAGS samplers apply for larger models or shorter adaptation,
when the intercept or shape is fixed, when a starting value lies outside
the prior support, or when no time is positive.
\code{update} accepts new models with the same response and compatible
predictor axes. A predictor not present in a nested model contributes zero.
Later additions without a formula use the union of the existing predictors.
Changing diagnostic limits in \code{update} reassesses the retained draws.
Sampling settings apply only to new components or retries. Use
\code{RoBSA()} to fit an existing successful ensemble with new budgets.
Term labels follow the order returned by R's formula terms. For example,
\code{~ x:g + z:g} yields labels \code{x:g} and \code{g:z}.
An addition must admit a consistent order of axes across all interactions.
Existing axes retain their fitted coding. A failed component is retried
when requested and still rejected under the new diagnostic thresholds.
The stored model table identifies \code{exact}, \code{sampled},
\code{excluded} and \code{failed} states. The latter preserves the stage
and reason for failure. Inspect them before excluding a model.
This version reads fits with schema 2 or 3. New and updated fits use
schema 3 so older readers cannot misinterpret grouped event times.
Incompatible fits require refitting (\code{RoBSA_refit_required}). Missing evidence
and unavailable compact operations raise \code{RoBSA_evidence_error} and
\code{RoBSA_storage_error}. Every warning inherits
\code{RoBSA_warning}. Input errors inherit \code{RoBSA_input_error}
or a BayesTools condition.
}
\value{
A locked \code{RoBSA} record or a model specification. Setup returns
the grid or model declarations invisibly and prints an overview unless
\code{silent = TRUE}. \code{check_RoBSA} emits and invisibly returns
recorded warning and error messages (or \code{NULL} when none exist).
Control constructors and options return named lists.
\code{is.RoBSA} returns a logical value.
}
\examples{
d <- data.frame(time = c(1,2,3,4), observed = c(1,0,1,1))
check_setup(Surv(time, observed) ~ 1, d)
fit <- RoBSA(Surv(time, observed) ~ 1, d, distributions = "exp-aft",
             prior_intercept = list("exp-aft" = prior("point", list(1))))
summary(fit)
predict(fit, time = c(1,3))
}
