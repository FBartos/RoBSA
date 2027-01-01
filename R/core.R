# All public operations on fitted analyses use these guards. Neither a
# serialized chain handle nor a caller's formula environment is retained.
.fail <- function(message, class = "RoBSA_input_error", ...) {
  stop(errorCondition(message, class = c(class, "RoBSA_error"), call = NULL, ...))
}

.warn <- function(message, class = "RoBSA_warning", ...) {
  warning(warningCondition(message, class = unique(c(class, "RoBSA_warning")), call = NULL, ...))
}

.flag <- function(x, name) {
  if (!isTRUE(x) && !isFALSE(x)) .fail(sprintf("Set '%s' to TRUE or FALSE.", name))
  x
}

.count <- function(x, name, min = 1L) {
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) != 1L || !is.finite(x) ||
      x != floor(x) || x < min || x > .Machine$integer.max) {
    .fail(sprintf("Supply an integer of at least %d for '%s'.", min, name))
  }
  as.integer(x)
}

.named <- function(x, name, allowed = NULL) {
  if (length(x) && (is.null(names(x)) || anyNA(names(x)) || any(!nzchar(names(x))) ||
      anyDuplicated(names(x)) || (!is.null(allowed) && any(!names(x) %in% allowed)))) {
    .fail(sprintf("Supply distinct known names in '%s'.", name))
  }
}

.families <- c("exp-aft","weibull-aft","lnorm-aft","llogis-aft","gamma-aft")

.check_families <- function(x) {
  if (!is.character(x) || !is.null(dim(x)) || !length(x) || anyDuplicated(x) ||
      !all(x %in% .families)) .fail("Specify each available AFT family at most once.")
  unname(x)
}

.default_max_cores <- function() {
  detected <- suppressWarnings(parallel::detectCores(logical = TRUE))
  if (!is.numeric(detected) || length(detected) != 1L || is.na(detected) || detected < 2L) {
    return(1L)
  }
  as.integer(detected - 1L)
}

.settings <- new.env(parent = emptyenv())
.settings$values <- list(check_scaling = TRUE, max_cores = NULL)

.current_options <- function() {
  if (is.null(.settings$values$max_cores)) {
    .settings$values$max_cores <- .default_max_cores()
  }
  .settings$values
}

#' Options for survival analysis
#'
#' Read or change session settings. Call `RoBSA.options()` without arguments
#' to inspect the writable options.
#'
#' @name RoBSA_options
#' @param ... Named options to change. Set `check_scaling` (default `TRUE`)
#'   to control warnings about unscaled continuous predictors. With
#'   `rescale_data = FALSE` a mean more than 0.01 from zero or a sample SD
#'   more than 0.01 from one triggers `RoBSA_scaling_warning`. Set
#'   `max_cores` to a positive integer to limit parallel fitting. It defaults
#'   to one fewer than the number of logical cores, with a minimum and
#'   fallback of one.
#' @param name A single option name, `"check_scaling"`, `"max_cores"` or
#'   the read-only `"distributions"` (the ordered character vector of
#'   available AFT families).
#' @returns `RoBSA.options()` invisibly returns the named list of writable
#'   options after any changes. `RoBSA.get_option()` returns the requested value.
#' @examples
#' old <- RoBSA.options()
#' RoBSA.options(max_cores = 2L)
#' RoBSA.get_option("distributions")
#' do.call(RoBSA.options, old)
RoBSA.options <- function(...) {
  .current_options()
  changes <- list(...)
  .named(changes, "options", names(.settings$values))
  if ("check_scaling" %in% names(changes)) .flag(changes$check_scaling, "check_scaling")
  if ("max_cores" %in% names(changes)) changes$max_cores <- .count(changes$max_cores, "max_cores")
  .settings$values[names(changes)] <- changes
  invisible(.settings$values)
}

#' @rdname RoBSA_options
RoBSA.get_option <- function(name) {
  if (identical(name,"distributions")) return(.families)
  opts <- .current_options()
  if (!is.character(name) || length(name)!=1L || !name %in% names(opts)) {
    .fail("Unknown RoBSA option.")
  }
  opts[[name]]
}

#' Identify a fitted survival ensemble
#'
#' Check the class, locked environment and schema version (2) used by
#' [RoBSA()]. A fit can pass this check even if some of its models failed.
#'
#' @param x Any R object.
#' @returns A single logical value.
is.RoBSA <- function(x) inherits(x,"RoBSA") && is.environment(x) &&
  environmentIsLocked(x) && (identical(x$schema, 2L) || identical(x$schema, 3L))

.require_fit <- function(x, capability = NULL) {
  if (!is.RoBSA(x)) .fail("Refit this analysis with the matched BayesTools and RoBSA packages.",
                          "RoBSA_refit_required")
  if (!is.null(capability) && !capability %in% x$capabilities) {
    .fail(sprintf("'%s' is unavailable for compact storage. Refit with 'save = \"all\"'.", capability),
          "RoBSA_storage_error")
  }
  invisible(x)
}

.check_evidence <- function(x) {
  if (is.null(x$inference)) {
    .fail("Model averaging is unavailable. Inspect the failed models and refit or explicitly set their prior weights to zero.",
          "RoBSA_evidence_error", models = x$table)
  }
}

# See `.term_plan()` for the model and estimand.
#' Specify a prior for a factor term
#'
#' Declare the coefficient prior and coding of a categorical predictor.
#' This wrapper uses \code{\link[BayesTools:prior_factor]{BayesTools::prior_factor()}} with an orthonormal default.
#' The default factor priors supplied by [RoBSA()] use treatment coding.
#'
#' @param distribution A distribution from [prior()] or a factor distribution
#'   such as `"mnormal"`, `"mt"` or `"mcauchy"`.
#' @param parameters List of parameters as in [prior()]. Use normal parameters
#'   for `"mnormal"`, Student parameters for `"mt"` and Cauchy parameters
#'   for `"mcauchy"`.
#' @inheritParams prior
#' @param contrast Use `"orthonormal"` for orthonormal contrasts, `"meandif"`
#'   for scaled differences from the grand mean, `"treatment"` (or `"dummy"`)
#'   for differences from the first level, or `"independent"` for one
#'   coefficient per level. With an intercept, independent coding gives a
#'   redundant design column.
#'
#' @details
#' The contrast decides which priors a factor can have. The two centered
#' codings need `"mnormal"`, `"mt"` or `"mcauchy"` with location zero and
#' without truncation, or a point at zero. Treatment and independent coding
#' need a univariate prior. Flat and regularized priors fit every coding.
#'
#' For a main effect with `k` levels these centered priors make the level
#' deviations exchangeable and constrain them to sum to zero. With
#' `"meandif"` the specified normal SD or Student scale applies to each
#' level's deviation from the grand mean, regardless of `k`. With
#' `"orthonormal"` that marginal SD or scale is the coefficient SD or
#' scale times `sqrt((k - 1) / k)`.
#' Use treatment coding for a prior on a specific difference from the
#' reference level. See [RoBSA()] for interactions and shared factor coding.
#'
#' @returns A `bt_law` with the requested contrast. Multivariate Student
#'   and Cauchy priors also inherit from `structured_law`.
#' @seealso [contr.orthonormal()], [get_default_prior_factor_alt()]
#' @examples
#' p1 <- prior_factor(distribution = "mnormal", contrast = "orthonormal",
#'                    parameters = list(mean = 0, sd = 1))
prior_factor <- function(distribution, parameters,
                         truncation = list(lower = -Inf, upper = Inf),
                         prior_weights = 1, contrast = "orthonormal") {
  BayesTools::prior_factor(distribution = distribution, parameters = parameters,
                           truncation = truncation, prior_weights = prior_weights,
                           contrast = contrast)
}

# See `.term_plan()` for the model and estimand.
#' Fix a predictor contribution at zero
#'
#' Use this prior for a predictor, for example as the null in a comparison.
#' It appears as `None` in the model overview. Intercepts and auxiliary
#' parameters require other priors. The position of this prior in a
#' `null` and `alt` pair determines which hypothesis it represents.
#'
#' @inheritParams prior
#' @returns A `bt_law` for a point mass at zero with a `prior_none` attribute.
#' @seealso [prior()], [RoBSA()]
#' @examples
#' p0 <- prior_none()
#' p1 <- prior(distribution = "normal", parameters = list(mean = 1, sd = 1))
#' p2 <- prior(distribution = "normal", parameters = list(mean = 1, sd = 1),
#'             truncation = list(lower = 0, upper = Inf))
#' plot(p1)
#' list(null = p0, alt = p2)
prior_none <- function(prior_weights = 1) {
  if (!is.numeric(prior_weights) || !is.null(dim(prior_weights)) ||
      length(prior_weights) != 1L || !is.finite(prior_weights) || prior_weights <= 0) {
    .fail("Supply a positive finite 'prior_weights' value.")
  }
  law <- prior("point", list(0), prior_weights = prior_weights)
  attr(law, "prior_none") <- TRUE
  law
}

# See `.term_plan()` for the model and estimand.
#' Default prior distributions for survival models
#'
#' Inspect the defaults used by [RoBSA()]. Check their scale against the
#' time units and predictors in your data.
#'
#' @name default_prior
#' @details
#' Continuous slopes and treatment-coded factor coefficients have a point
#' mass at zero under the null and a standard normal prior under the
#' alternative. Each log-scale intercept has a normal prior with mean zero
#' and SD five. Each auxiliary parameter has a standard half-normal prior.
#' All default prior weights are one.
#' @returns The beta and factor helpers return individual prior laws.
#'   The intercept and auxiliary helpers return lists named by family.
#'   The exponential auxiliary entry is `NULL`.
#' @seealso [prior()], [prior_factor()], [calibrate_quartiles()]
get_default_prior_beta_null <- function() prior("point", list(0))
# See `.term_plan()` for the model and estimand.
#' @rdname default_prior
get_default_prior_beta_alt <- function() prior("normal", list(0,1))
# See `.term_plan()` for the model and estimand.
#' @rdname default_prior
get_default_prior_factor_null <- function() prior_factor("point", list(0), contrast="treatment")
# See `.term_plan()` for the model and estimand.
#' @rdname default_prior
get_default_prior_factor_alt <- function() prior_factor("normal", list(0,1), contrast="treatment")
# See `.term_plan()` for the model and estimand.
#' @rdname default_prior
get_default_prior_intercept <- function() {
  setNames(rep(list(prior("normal",list(0,5))),length(.families)), .families)
}
# See `.term_plan()` for the model and estimand.
#' @rdname default_prior
get_default_prior_aux <- function() {
  setNames(c(list(NULL),rep(list(prior("normal",list(0,1),list(0,Inf))),4L)), .families)
}

#' Specify a prior distribution
#'
#' Use \code{\link[BayesTools:prior]{BayesTools::prior()}} to specify a scalar prior for a regression
#' coefficient, intercept or auxiliary parameter. Use [prior_factor()] to
#' specify a factor coding along with the prior. Use
#' [plot()][BayesTools::plot.bt_law] to visualize a scalar prior.
#'
#' @name prior
#' @aliases NULL prior
#' @usage prior(distribution, parameters,
#'   truncation = list(lower = -Inf, upper = Inf), prior_weights = 1)
#' @param distribution Distribution name. Common choices and their
#'   parameters are listed below.
#' @param parameters List of distribution parameters, fully named or in
#'   the order given below.
#' @param truncation List of `lower` and `upper` limits intersected with
#'   the natural support. A single named limit gives one-sided truncation.
#' @param prior_weights Positive finite relative weight. [RoBSA()] multiplies
#'   the selected predictor weights by the family weight for each model.
#'   Each term contributes its weight once, even with several coefficients.
#'   The weight does not change the prior density. Intercept and auxiliary
#'   weights do not enter the model probabilities.
#'
#' @details
#' Use `"point"` with `location`, `"normal"` with `mean, sd`, `"lognormal"`
#' with `meanlog, sdlog`, `"cauchy"` or `"laplace"` with `location, scale`,
#' and `"t"` with `location, scale, df`. The Cauchy is a Student distribution
#' with one degree of freedom.
#'
#' For positive parameters, `"gamma"` takes `shape, rate`, `"invgamma"` takes
#' `shape, scale` and `"exponential"` (also `"exp"`) takes `rate`. For gamma
#' and exponential priors a named `scale` can replace `rate` and is converted
#' by taking its reciprocal. An inverse-gamma prior uses the reciprocal of
#' an auxiliary gamma variable with rate equal to `scale` in JAGS. Use `"beta"`
#' with `alpha, beta` or `"uniform"` with `lower, upper` (also `a, b`).
#' See \code{\link[BayesTools:prior]{BayesTools::prior()}} for further distributions and constraints.
#'
#' @returns A `bt_law` containing the distribution, parameters, weight,
#'   support bounds and contrast information.
#' @seealso [prior_none()], [prior_informed()], [get_default_prior_beta_alt()],
#'   [stats::Normal], [stats::Lognormal], [stats::Cauchy], [stats::Beta],
#'   [stats::Exponential], [stats::dgamma()]
#' @examples
#' # Normal prior and its restriction to positive values
#' p1 <- prior(distribution = "normal", parameters = list(mean = 1, sd = 1))
#' p2 <- prior(distribution = "normal", parameters = list(mean = 1, sd = 1),
#'             truncation = list(lower = 0, upper = Inf))
#' plot(p1)
NULL

.check_law <- function(x, name) {
  if (!inherits(x,"bt_law")) .fail(sprintf("Supply a BayesTools prior for '%s'.", name))
  if (!is.null(attr(x, "multiply_by", exact=TRUE))) {
    .fail("Survival models require priors on the fitted predictor basis without separate multipliers.")
  }
  x
}

#' Choose an informed prior from previous research
#'
#' \code{\link[BayesTools:prior_informed]{BayesTools::prior_informed()}} supplies psychology and medical priors.
#' Check that the scale is appropriate for the coefficient of interest.
#' A prior on log hazard ratios is on a different scale from an AFT
#' coefficient.
#'
#' @name prior_informed
#' @aliases NULL prior_informed
#' @usage prior_informed(name, parameter = NULL, type = "smd")
#' @param name `"van Erp"` for heterogeneity in standardized mean differences
#'   or `"Oosterwijk"` for an elicited social psychology effect. For medicine,
#'   use `"Cochrane"` for the combined database or a name from
#'   [prior_informed_medicine_names].
#' @param parameter For medicine, specify `"effect"` or `"heterogeneity"`.
#' @param type Medical effect measure. Use `"smd"` for standardized mean
#'   differences, `"logOR"` for log odds ratios, `"logRR"` for log risk
#'   ratios, `"RD"` for risk differences or `"logHR"` for log hazard ratios.
#'   A missing calibration raises `BayesTools_informed_unavailable`.
#'   Psychology priors fix both the parameter and the measure.
#' @returns A `bt_law` with a `provenance` attribute identifying the source,
#'   field, name, measure, parameter and revision.
#' @details
#' The van Erp prior for between-study heterogeneity is inverse-gamma
#' with shape 1 and scale 0.15. The Oosterwijk prior for an effect is a
#' Student distribution with location 0.35, scale 0.102 and three degrees
#' of freedom, truncated below at zero. Medical priors use Cochrane
#' meta-analyses. They give a zero-centered Student distribution for the
#' effect and an inverse-gamma distribution for heterogeneity, except
#' for risk differences, where heterogeneity has a normal distribution
#' truncated below at zero.
#'
#' For the psychology priors see \insertCite{erp2017estimates;textual}{BayesTools}
#' and \insertCite{gronau2017bayesian;textual}{BayesTools}. For the medical
#' priors see \insertCite{bartos2021bayesian;textual}{BayesTools} and
#' \insertCite{bartos2023empirical;textual}{BayesTools}.
#' @references \insertAllCited{}
#' @seealso [prior()], [calibrate_meta_analytic()]
#' @examples
#' # Elicited effect size in social psychology
#' p1 <- prior_informed("Oosterwijk")
#' plot(p1)
#' # Empirical prior for standardized mean differences in oral health
#' p2 <- prior_informed("Oral Health", parameter = "effect", type = "smd")
#' print(p2)
NULL

# See `.term_plan()` for the model and estimand.
.prior_for <- function(terms, defaults, family, aux = FALSE) {
  x <- terms[[family]]
  if (is.null(x)) x <- defaults[[family]]
  .check_law(x, family)
  if (isTRUE(attr(x, "prior_none", exact = TRUE))) {
    .fail("Use a proper prior distribution for intercept and auxiliary parameters.")
  }
  if (inherits(x,"structured_law") || !is.null(x$contrast)) .fail("Use scalar intercept and auxiliary priors.")
  if (aux && (x$lower < 0 || x$upper <= 0)) .fail("An auxiliary prior must have positive support.")
  x
}

#' Create a survival response
#'
#' RoBSA re-exports [survival::Surv()]. Use a right, left or interval
#' censored response in a [RoBSA()] formula. For example, in
#' `Surv(time, status)` use 1 for an event and 0 for right censoring.
#'
#' @name Surv
#' @aliases NULL Surv
#' @usage Surv(time, time2, event,
#'   type = c("right", "left", "interval", "counting", "interval2"), origin = 0)
#' @param time Observation time or first endpoint.
#' @param time2 Second endpoint. In the two-argument form this position
#'   holds the event indicator for a right or left censored response.
#'   For `type = "interval2"` use two endpoints. Equal endpoints denote
#'   an event. Use `NA` for the open end of a one-sided observation.
#' @param event Event or censoring indicator. See [survival::Surv()] for codes.
#' @param type Response format. Counting process and multistate responses
#'   cannot be fitted with [RoBSA()].
#' @param origin Time origin for counting process data.
#' @returns A `Surv` object.
#' @details
#' [RoBSA()] requires positive event and left-censoring times. A right
#' censoring time or the lower bound of a finite interval can be zero.
#' Finite intervals must have increasing endpoints. The fitted outcomes
#' use codes 0 for right censoring, 1 for events, 2 for left censoring and
#' 3 for interval censoring.
NULL

# Surv codes are 0 right, 1 event, 2 left, 3 interval. Never permute the
# response independently of the model matrix. A time of zero can be a
# right censoring time or the lower endpoint of an interval.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Censoring events for the AFT likelihood
#'
#' Encodes the response for model construction and `.score()`.
#'
#' @section Model and estimand of the observed time and event:
#' For a continuous lifetime \eqn{T>0}, observe a right censor \eqn{T>t},
#' an event at \eqn{t}, a left censor \eqn{T\le t} or an interval
#' \eqn{t<T\le b}. These observations determine which likelihood to use
#' for the corresponding predictor row.
#'
#' @section Derivation:
#' 1. Read `time` and `status` from the first and last columns of the
#'    `Surv` response. A zero flag in a left-censored response means
#'    \eqn{T\le t}, so map it to code 2.
#' 2. Keep the remaining codes and copy the second column to `end` only
#'    for code 3. Other rows have a zero placeholder.
#'
#' @section What must not change:
#' Preserve row order and endpoint pairing. Only right censoring and
#' interval starts admit zero.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-survival.R`.
#'
#' @param formula Survival model formula.
#' @param data One row per observation.
#' @return Times, integer observation codes and interval ends.
#' @noRd
.outcomes <- function(formula, data) {
  if (!inherits(formula,"formula") || length(formula)!=3L || !is.data.frame(data) ||
      nrow(data)==0L) .fail("Use a two-sided survival formula and a nonempty data frame.")
  env <- new.env(parent = environment(formula))
  env$Surv <- survival::Surv
  response <- tryCatch(eval(formula[[2L]], data, env), error = function(e) .fail(conditionMessage(e)))
  if (!inherits(response,"Surv") || nrow(response)!=nrow(data) || anyNA(response)) {
    .fail("Supply one complete Surv response per data row.")
  }
  type <- attr(response,"type")
  if (!type %in% c("right","left","interval")) .fail("Use exact, right, left or interval censored Surv observations.")
  raw <- unclass(response)
  time <- as.numeric(raw[,1L])
  status <- as.integer(raw[,ncol(raw)])
  if (type=="left") status[status==0L] <- 2L
  end <- numeric(length(time))
  interval <- status==3L
  end[interval] <- raw[interval,2L]
  if (!all(status %in% 0:3) || any(!is.finite(time) | time<0) ||
      any(!is.finite(end)) || any(end[interval]<=time[interval]) ||
      any(time==0 & status %in% c(1L,2L))) {
    .fail("Use finite, nonnegative times, positive event and left-censor times, and strictly increasing intervals.")
  }
  data.frame(time=time, status=status, end=end)
}

#' BayesTools contrast matrices
#'
#' Construct factor coding matrices. `contr.orthonormal()` gives orthonormal
#' columns centered across levels. `contr.meandif()` rescales these columns
#' so each row has unit length. With independent normal coefficients of equal
#' SD, each level's deviation from the grand mean then has that SD.
#' Under orthonormal coding with `k` levels the corresponding SD is
#' multiplied by `sqrt((k - 1) / k)`. `contr.independent()` gives an
#' indicator for each level.
#'
#' For background on orthonormal contrasts see
#' \insertCite{rouder2012default;textual}{BayesTools}.
#'
#' @references \insertAllCited{}
#' @name contr.BayesTools
#' @aliases NULL contr.BayesTools contr.orthonormal contr.meandif contr.independent
#' @usage contr.orthonormal(n, contrasts = TRUE)
#' contr.meandif(n, contrasts = TRUE)
#' contr.independent(n, contrasts = TRUE)
#' @param n A vector of levels or their number. Centered contrasts require
#'   at least two levels.
#' @param contrasts Compute contrasts. Use `FALSE` for the identity matrix.
#' @returns A matrix with one row per level. Centered contrasts have one
#'   fewer column than rows when `contrasts = TRUE`. Independent coding
#'   always gives a square matrix.
#' @seealso [prior_factor()]
#' @examples
#' contr.orthonormal(c(1, 2))
#' contr.orthonormal(c(1, 2, 3))
#' contr.meandif(c(1, 2))
#' contr.meandif(c(1, 2, 3))
#' contr.independent(c(1, 2))
#' contr.independent(c(1, 2, 3))
NULL

# A contrast belongs to a factor axis, not to whichever coefficient is
# visited last. A point at zero has identical effect in every basis.
# See `.factor_choices()` for the model and estimand.
.contrast_law <- function(law) {
  if (is.null(law$contrast) || (law$distribution=="point" && law$lower==0)) return(NULL)
  law$contrast
}

#' Medical fields for informed priors
#'
#' Names from the Cochrane database of systematic reviews, re-exported
#' from BayesTools. Supply one of these names to [prior_informed()].
#'
#' @name prior_informed_medicine_names
#' @aliases NULL prior_informed_medicine_names
#' @docType data
#' @usage prior_informed_medicine_names
#' @format A character vector of medical field names plus `"Cochrane"` for
#'   the combined database. Availability depends on the measure and parameter.
#' @keywords datasets
#' @examples
#' utils::head(prior_informed_medicine_names)
NULL

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Factor bases and priors for interaction terms
#'
#' Resolves the coefficient coordinates used by `.term_plan()`.
#'
#' @section Model and estimand of a factor contribution:
#' For an AFT term with level matrix \eqn{C} and coefficient vector
#' \eqn{b}, level contributions to log time are \eqn{Cb}. A product term
#' uses products of contrast entries in fitted axis order. Under an
#' isotropic normal template \eqn{b\sim N(0,\sigma^2 I)}, its level law has
#' \deqn{E[Cb]=0,\qquad \mathrm{Cov}(Cb)=C(\sigma^2 I)C^\top.}
#'
#' @section Derivation:
#' 1. For each axis, combine inherited coding or its main effect declaration
#'    with explicit declarations from terms sharing that axis. `.contrast_law()`
#'    ignores a zero spike because \eqn{C0=0} for every basis.
#' 2. Require agreement. For an unconstrained axis use a unique explicit
#'    alternative preference when available, then the alternative template.
#' 3. For each `basis` compare both hypotheses with the resolved `coding`.
#'    The default standard normal takes the form of the fitted coding,
#'    multivariate for centered contrasts. A centered untruncated normal
#'    template also applies to a product of centered and other contrasts.
#'    A template with the contrast of one factor applies to a product of
#'    two factors with centered, or two without centered contrasts.
#'    The covariance above follows by pulling the fixed matrix outside
#'    the expectation of the outer product. Refuse other mismatches.
#'    `BayesTools::bt_regression()` refuses a law that does not fit the
#'    contrasts of its term.
#'
#' @section What must not change:
#' Keep one basis per axis. The same coefficient SD can imply different
#' level variances after a change of basis. Never convert a stated prior.
#'
#' @section Decisions:
#' `2027-01-01-contrasts-decide-the-prior-family`
#'
#' @section Checks:
#' `tests/testthat/test-axis-ownership.R` and `tests/testthat/test-compatibility.R`.
#'
#' @param initial Preliminary fitted design.
#' @param choices Candidate laws by term and hypothesis.
#' @param priors Explicit declarations.
#' @param defaults Factor templates. `standard` marks the default alternative.
#' @param inherited Existing factor coding.
#' @return Resolved coding and laws.
#' @noRd
.factor_choices <- function(initial, choices, priors, defaults, inherited) {
  coding <- initial$contrast
  if (!length(coding)) return(list(coding=coding,choices=choices))
  axes <- lapply(initial$term_contrast[names(choices)], names)
  main <- intersect(names(coding), names(choices))
  # A main effect fixes its axis. In its absence all explicit priors
  # sharing that factor must agree before the default is considered.
  for (axis in names(coding)) {
    terms <- names(axes)[vapply(axes,function(z) axis %in% z,TRUE)]
    declared <- intersect(terms,names(priors))
    direct <- unique(unlist(lapply(declared,function(term) {
      law <- priors[[term]]
      if (inherits(law,"bt_law")) {
        if (isTRUE(attr(law, "RoBSA_template", exact=TRUE))) NULL else .contrast_law(law)
      } else {
        lapply(law, function(x) if (isTRUE(attr(x, "RoBSA_template", exact=TRUE))) NULL else .contrast_law(x))
      }
    }),use.names=FALSE))
    if (axis %in% names(inherited)) {
      direct <- unique(c(inherited[[axis]],direct))
    } else if (axis %in% main) {
      owner <- choices[[axis]]
      basis <- .contrast_law(owner$alt)
      if (is.null(basis)) basis <- .contrast_law(owner$null)
      if (!is.null(basis)) direct <- unique(c(basis,direct))
    }
    if (length(direct)>1L) {
      .fail(sprintf("Conflicting contrast declarations for factor '%s'. Use a single basis across its terms and hypotheses.",axis),
            "RoBSA_contrast_error")
    }
    if (length(direct)) {
      coding[axis] <- direct
    } else {
      # A zero alternative can still specify the preferred layout when
      # no nonzero law constrains the axis. A default zero null cannot.
      preferred <- unique(unlist(lapply(choices[declared],function(x) x$alt$contrast),
                                 use.names=FALSE))
      if (length(preferred)==1L) coding[axis] <- preferred else if (!is.null(defaults$alt$contrast)) {
        coding[axis] <- defaults$alt$contrast
      }
    }
  }

  # The default prior takes the form of the fitted coding, which is the same
  # isotropic normal law. A centered normal template also applies to products of
  # centered and other contrasts. Refuse every other mismatch.
  for (term in names(choices)) {
    if (!length(axes[[term]])) next
    basis <- coding[axes[[term]]]
    for (side in names(choices[[term]])) {
      law <- choices[[term]][[side]]
      is_template <- isTRUE(attr(law, "RoBSA_template", exact=TRUE))
      if (is_template) {
        attr(law, "RoBSA_template") <- NULL
        choices[[term]][[side]] <- law
      }
      contrast <- .contrast_law(law)
      centered <- basis %in% c("meandif","orthonormal")
      mixed <- any(centered) && !all(centered)
      # The contrast of a prior is that of at least one of the factors.
      if (is.null(contrast) || all(contrast==basis) || !mixed && contrast %in% basis) next
      supplied <- priors[[term]]
      explicit <- !is_template && !is.null(supplied) && (side=="alt" || !inherits(supplied,"bt_law"))
      normal <- law$distribution=="normal" && law$parameters$mean==0 && law$lower == -Inf && law$upper == Inf
      if (!explicit && mixed && normal) {
        choices[[term]][[side]] <- prior("normal",law$parameters,prior_weights=law$weight)
      } else if (!explicit && side=="alt" && isTRUE(defaults$standard)) {
        choices[[term]][[side]] <- prior_factor(if (all(centered)) "mnormal" else "normal",law$parameters,contrast=basis[[1L]])
      } else {
        .fail(sprintf("The %s prior of '%s' has the contrast '%s', and the factor coding of this term is %s. State a prior of this term in 'priors', %s.",
                      side,term,contrast,paste0("'",unique(basis),"'",collapse=" and "),
                      if (mixed) "as prior(\"normal\", list(0, 1))" else "with prior_factor() and the contrast of its coding"),
              "RoBSA_contrast_error")
      }
    }
  }
  list(coding=coding,choices=choices)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' AFT predictor and hypothesis priors
#'
#' Defines the design and candidate term laws for the model grid.
#'
#' @section Model and estimand of the log time predictor:
#' In family \eqn{d}, write the lifetime as \eqn{T_i=e^{\eta_i}U_{id}},
#' where \eqn{U_{id}} has the unit-scale distribution in `.score()`.
#' For term blocks \eqn{X_j},
#' \deqn{\eta_i=\alpha_d+\sum_j X_{ij}b_j,\qquad b_j\mid H_j=h\sim\Pi_{jh}.}
#' Tested terms have two declared laws. Compulsory terms take the alternative.
#' Defaults are \eqn{\alpha_d\sim N(0,5^2)}, a point at zero versus
#' standard normal slope coordinates, and a standard half-normal auxiliary
#' with density \eqn{2\phi(a)} for \eqn{a>0}, where \eqn{\phi} is the
#' standard normal density. Exponential has no auxiliary.
#'
#' @section Derivation:
#' 1. Order `tests` by formula terms. Send the right-hand side, data,
#'    scaling flag and initial treatment contrasts to `BayesTools::bt_design()`.
#'    When scaled, numeric inputs enter as \eqn{(x-\bar x)/s_x} using
#'    the training sample SD, before forming products.
#' 2. Select factor templates for terms involving factors and scalar
#'    templates otherwise. An explicit pair supplies both laws. A single
#'    law replaces the alternative. `prior_none()` uses a weighted zero
#'    point via `BayesTools::prior()`. `.prior_for()` selects each family
#'    intercept and auxiliary from explicit laws before defaults.
#' 3. `RoBSA::prior_factor()` defaults to orthonormal coding and passes
#'    the contrast explicitly to `BayesTools::prior_factor()`, whose default
#'    is `meandif`. The fitting templates in `RoBSA()` use treatment coding.
#'    Rebuild `design` if `.factor_choices()` changes the contrasts.
#'
#' @section What must not change:
#' A term is one hypothesis even with multiple coefficients. Preserve
#' its fitted scale, template weights and any nonzero null.
#' `.check_law()` accepts flat priors. `.check_improper()` refuses them in
#' only some models, because the odds in `.bind_ensemble()` need the same
#' improper priors in all models.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-axis-ownership.R`, `tests/testthat/test-compatibility.R`
#' and `tests/testthat/test-ensemble.R`.
#'
#' @param formula,data Regression formula and training data.
#' @param priors,tests Supplied laws and terms to compare.
#' @param defaults Prior templates.
#' @param scale Whether to standardize numeric inputs.
#' @param inherited Existing factor axes.
#' @return Design, candidate priors, ordered tests and scaling warnings.
#' @noRd
.term_plan <- function(formula, data, priors, tests, defaults, scale, inherited) {
  frame <- tryCatch(stats::terms(formula, data=data), error=function(e) .fail(conditionMessage(e)))
  if (attr(frame,"intercept")!=1L) .fail("The AFT model requires an intercept.")
  rhs <- stats::formula(stats::delete.response(frame))
  environment(rhs) <- baseenv()
  terms <- attr(frame,"term.labels")
  if (any(terms %in% c("aux","intercept"))) .fail("Predictor names 'aux' and 'intercept' are reserved.")
  .named(priors, "priors", c(terms,"intercept","aux"))
  if (!is.null(priors) && !is.list(priors)) .fail("Use a named list for 'priors'.")
  for (field in c("intercept","aux")) {
    .named(priors[[field]],field,.families)
    .named(defaults[[field]],field,.families)
    for (declared in list(priors[[field]],defaults[[field]])) {
      if (!is.null(declared) && !is.list(declared)) .fail("Name the priors by family.")
      for (family in names(declared)) {
        if (is.null(declared[[family]])) next
        if (field=="aux" && family=="exp-aft") .fail("The exponential family has no auxiliary.")
        .prior_for(declared,NULL,family,aux=field=="aux")
      }
    }
  }
  if (is.null(tests) || isTRUE(tests)) tests <- terms
  if (isFALSE(tests) || identical(tests,"")) tests <- character()
  if (!is.character(tests) || !all(tests %in% terms) || anyDuplicated(tests)) {
    .fail("Specify each tested term once using its formula label.")
  }
  # Preserve formula order so model numbering and positional model_weights
  # do not depend on the order of names in 'test_predictors'.
  tests <- terms[terms %in% tests]
  initial <- BayesTools::bt_design(rhs,data,scale=scale,contrast="treatment")
  warnings <- character()
  if (!scale && RoBSA.get_option("check_scaling") &&
      (any(abs(initial$means)>.01) || any(abs(initial$sds-1)>.01, na.rm=TRUE))) {
    msg <- "Unscaled predictor priors refer to the supplied units. Set 'rescale_data = TRUE' for standardized predictors."
    warnings <- c(warnings, msg)
    .warn(msg, "RoBSA_scaling_warning")
  }
  choices <- setNames(vector("list",length(terms)),terms)
  for (term in terms) {
    template <- if (length(initial$term_contrast[[term]])) defaults$factor else defaults$beta
    entry <- priors[[term]]
    single <- is.null(entry) || inherits(entry,"bt_law")
    if (!single && (!is.list(entry) || length(entry)!=2L || !setequal(names(entry),c("alt","null")))) {
      .fail(sprintf("Use one prior or a named null and alt pair for '%s'.",term))
    }
    alt <- if (is.null(entry)) template$alt else if (single) entry else entry$alt
    .check_law(alt,term)
    choices[[term]] <- list(alt=alt)
    if (term %in% tests) {
      null <- if (single) template$null else entry$null
      choices[[term]]$null <- .check_law(null,term)
    } else if (!single) .fail(sprintf("The null prior for '%s' requires a tested term.",term))
  }
  resolved <- .factor_choices(initial,choices,priors,defaults$factor,inherited)
  design <- if (identical(resolved$coding,initial$contrast)) initial else
    BayesTools::bt_design(rhs,data,scale=scale,contrast=resolved$coding)
  list(design=design, choices=resolved$choices, tests=tests, warnings=warnings)
}
