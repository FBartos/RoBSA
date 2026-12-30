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

RoBSA.options <- function(...) {
  .current_options()
  changes <- list(...)
  .named(changes, "options", names(.settings$values))
  if ("check_scaling" %in% names(changes)) .flag(changes$check_scaling, "check_scaling")
  if ("max_cores" %in% names(changes)) changes$max_cores <- .count(changes$max_cores, "max_cores")
  .settings$values[names(changes)] <- changes
  invisible(.settings$values)
}

RoBSA.get_option <- function(name) {
  if (identical(name,"distributions")) return(.families)
  opts <- .current_options()
  if (!is.character(name) || length(name)!=1L || !name %in% names(opts)) {
    .fail("Unknown RoBSA option.")
  }
  opts[[name]]
}

is.RoBSA <- function(x) inherits(x,"RoBSA") && is.environment(x) &&
  environmentIsLocked(x) && identical(x$schema, 2L)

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

# RoBSA defaults factor contrasts to orthonormal while keeping the
# treatment-coded helper defaults explicit below.
# See `.term_plan()` for the model and estimand.
prior_factor <- function(distribution, parameters,
                         truncation = list(lower = -Inf, upper = Inf),
                         prior_weights = 1, contrast = "orthonormal") {
  BayesTools::prior_factor(distribution = distribution, parameters = parameters,
                           truncation = truncation, prior_weights = prior_weights,
                           contrast = contrast)
}

# See `.term_plan()` for the model and estimand.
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
get_default_prior_beta_null <- function() prior("point", list(0))
# See `.term_plan()` for the model and estimand.
get_default_prior_beta_alt <- function() prior("normal", list(0,1))
# See `.term_plan()` for the model and estimand.
get_default_prior_factor_null <- function() prior_factor("point", list(0), contrast="treatment")
# See `.term_plan()` for the model and estimand.
get_default_prior_factor_alt <- function() prior_factor("normal", list(0,1), contrast="treatment")
# See `.term_plan()` for the model and estimand.
get_default_prior_intercept <- function() {
  setNames(rep(list(prior("normal",list(0,5))),length(.families)), .families)
}
# See `.term_plan()` for the model and estimand.
get_default_prior_aux <- function() {
  setNames(c(list(NULL),rep(list(prior("normal",list(0,1),list(0,Inf))),4L)), .families)
}

.check_law <- function(x, name) {
  if (!inherits(x,"bt_law")) .fail(sprintf("Supply a BayesTools prior for '%s'.", name))
  if (!is.null(attr(x, "multiply_by", exact=TRUE))) {
    .fail("Survival models require priors on the fitted predictor basis without separate multipliers.")
  }
  x
}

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

# Surv codes are 0 right, 1 event, 2 left, 3 interval. Never permute the
# response independently of the model matrix. A time of zero can be a
# right censoring time or the lower endpoint of an interval.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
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

# A contrast belongs to a factor axis, not to whichever coefficient is
# visited last. A point at zero has identical effect in every basis.
# See `.factor_choices()` for the model and estimand.
.contrast_law <- function(law) {
  if (is.null(law$contrast) || (law$distribution=="point" && law$lower==0)) return(NULL)
  law$contrast
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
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
#'    An implicit untruncated centered normal can use the fitted product
#'    basis. Pass its parameters and weight to `BayesTools::prior()`.
#'    The covariance above follows by pulling the fixed matrix outside
#'    the expectation of the outer product.
#'
#' @section What must not change:
#' Keep one basis per axis. The same coefficient SD can imply different
#' level variances after a change of basis.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-axis-ownership.R` and `tests/testthat/test-compatibility.R`.
#'
#' @param initial Preliminary fitted design.
#' @param choices Candidate laws by term and hypothesis.
#' @param priors Explicit declarations.
#' @param defaults Factor templates.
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

  # An implicit isotropic Gaussian template applies to the already
  # declared coefficient axes, including products of different bases.
  # Do not silently reinterpret a supplied term law or a bounded prior.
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
      if (is.null(contrast) || all(contrast==basis)) next
      supplied <- priors[[term]]
      explicit <- !is_template && !is.null(supplied) && (side=="alt" || !inherits(supplied,"bt_law"))
      if (!explicit && law$distribution=="normal" && law$parameters$mean==0 &&
          law$lower == -Inf && law$upper == Inf) {
        choices[[term]][[side]] <- prior("normal",law$parameters,prior_weights=law$weight)
      } else {
        .fail(sprintf("The %s prior on '%s' conflicts with its factor coding.",side,term),
              "RoBSA_contrast_error")
      }
    }
  }
  list(coding=coding,choices=choices)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' AFT predictor and hypothesis priors
#'
#' Defines the design and candidate term laws for the model grid.
#'
#' @section Model and estimand of the log time predictor:
#' In family \eqn{d}, lifetime \eqn{T_i=e^{\eta_i}U_{id}} has the
#' unit-scale distribution in `.score()`. For term blocks \eqn{X_j},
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
#' 3. `prior_factor()` passes the law, parameters, truncation, weight and
#'    contrast to `BayesTools::prior_factor()`. This constructor defaults
#'    to orthonormal coding. The default fit templates request treatment
#'    coding. Use `.factor_choices()` and rebuild `design` with the
#'    resolved contrasts if needed.
#'
#' @section What must not change:
#' A term is one hypothesis even with multiple coefficients. Preserve
#' its fitted scale, template weights and any nonzero null.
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
