# Resolve names and hypothesis labels once, before compiling a model.
# The same grid indexes prior odds, evidence, samples and predictions.
.component_ids <- function(family, included) {
  n <- length(family)
  if (!ncol(included)) return(make.unique(family, sep = "#"))
  terms <- colnames(included)
  raw <- vapply(seq_len(n), function(i) {
    roles <- paste0(terms, "=", ifelse(included[i, ], "alt", "null"), collapse = ";")
    paste0(family[i], "|", roles)
  }, "")
  make.unique(raw, sep = "#")
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior mass of each survival model
#'
#' Enumerates the family and predictor hypotheses used by `.plan()`.
#'
#' @section Model and estimand of the model grid:
#' Given family weights \eqn{w_f} and one prior weight \eqn{w_{jh}} per
#' term and hypothesis, a component \eqn{(f,h)} has prior probability
#' proportional to \eqn{w_f\prod_j w_{j h_j}}. A compulsory term always
#' takes its alternative. A zero weight excludes the component.
#'
#' @section Derivation:
#' 1. With `k` tests there are \eqn{2^k} assignments per family. Cycle
#'    `family` fastest. The bits of `index` select the alternatives in
#'    `plan$tests` order and fill `included`.
#' 2. Start `log_weight` at the log family weight. Add the log alternative
#'    weight for each compulsory term, then the log weight of each selected
#'    hypothesis. `.weights()` normalizes the full grid.
#'
#' @section What must not change:
#' Keep compulsory terms in the product when comparing nested formulas.
#' A model label records the declared hypothesis, even at a nonzero null.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-compatibility.R` and `tests/testthat/test-maths.R`.
#' @noRd
.model_grid <- function(plan, families, weights) {
  if (!is.numeric(weights) || !is.null(dim(weights)) || length(weights)!=length(families) ||
      any(!is.finite(weights) | weights<0) || !any(weights>0)) {
    .fail("Supply one nonnegative finite weight per family, with positive total mass.")
  }
  if (!is.null(names(weights))) {
    .named(weights,"distributions_weights",families)
    weights <- weights[families]
  }
  size <- length(families)*2^length(plan$tests)
  if (size>100000) .fail("The grid exceeds 100000 models. Specify fewer 'test_predictors'.")
  warnings <- character()
  if (size>50) {
    msg <- sprintf("%d models were requested. Narrow 'test_predictors' to reduce the grid.",size)
    warnings <- c(warnings, msg)
    .warn(msg)
  }
  n <- as.integer(size)
  family <- rep(families, length.out=n)
  terms <- names(plan$choices)
  included <- matrix(TRUE,n,length(terms),dimnames=list(NULL,terms))
  log_weight <- log(rep(unname(weights), length.out=n))
  # Multiply every predictor term's prior weight, including compulsory
  # untested terms so nested formula extensions preserve component mass.
  for (key in setdiff(terms, plan$tests)) {
    log_weight <- log_weight + log(plan$choices[[key]]$alt$weight)
  }
  index <- (seq_len(n)-1L) %/% length(families)
  for (j in seq_along(plan$tests)) {
    key <- plan$tests[j]
    on <- (index %/% 2^(j-1L)) %% 2L == 1
    included[,key] <- on
    law <- plan$choices[[key]]
    log_weight <- log_weight + log(ifelse(on,law$alt$weight,law$null$weight))
  }
  list(id=.component_ids(family, included), family=family, included=included,
       log_weight=log_weight, warnings=warnings)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior laws of one component
#'
#' Selects the specification for `.model()`.
#'
#' @section Model and estimand of the conditional prior:
#' Given the family and hypothesis row `i` of `.model_grid()`, the prior
#' uses that family's intercept and auxiliary and each term's selected law
#' on its fitted basis. A term may have several dependent coefficients.
#'
#' @section Derivation:
#' 1. Select the intercept by `family`. Use `included` to choose `alt` or
#'    `null` for each term in `choices`.
#' 2. Add `aux` for each family except exponential, whose shape equals one.
#'
#' @section What must not change:
#' Keep the declared joint law and its contrast. A null can have a continuous
#' prior. Intercept and auxiliary prior weights do not enter the model odds.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-axis-ownership.R` and `tests/testthat/test-policy.R`.
#' @noRd
.priors_for <- function(plan, i) {
  family <- plan$grid$family[i]
  priors <- list(intercept=plan$intercept[[family]])
  for (term in names(plan$choices)) {
    side <- if (plan$grid$included[i,term]) "alt" else "null"
    priors[[term]] <- plan$choices[[term]][[side]]
  }
  if (family!="exp-aft") priors$aux <- plan$aux[[family]]
  priors
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Exact classes of equal rows
#'
#' Indexes shared predictors and repeated observations for `.cell_likelihood()`.
#'
#' @section Model and estimand of the row partition:
#' Given the supplied `columns`, rows belong to one class exactly when
#' their entries agree in every column.
#'
#' @section Derivation:
#' 1. Match each value to its first distinct value within a column. This
#'    replaces each finite numeric value by an integer with the same equality
#'    relation.
#' 2. Join the integers with separators and match the resulting `key` in
#'    order of first appearance. Equal keys have identical integer tuples.
#'
#' @section What must not change:
#' Formatting doubles directly can merge distinct predictor values or times.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-cells.R`.
#' @noRd
.row_ids <- function(columns) {
  key <- do.call(paste, unname(lapply(columns, function(x) match(x, unique(x)))))
  match(key, unique(key))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' An AFT likelihood on repeated design rows
#'
#' Builds the JAGS observation and data for `Cells::logDensity()`.
#'
#' @section Model and estimand of the partition of survival observations:
#' Given the final design `design$matrix` \eqn{X}, term priors and family,
#' the observed likelihood is the product of `.score()` contributions on
#' the probability scale with \eqn{\eta_i=X_i\beta}. The response `y`
#' has exact events and right, left or interval censoring. The partition
#' must preserve this product at every allowed parameter vector.
#'
#' @section Derivation:
#' 1. Delete only columns whose term is fixed at zero when forming `active`.
#'    Identical remaining rows give the same predictor for all coefficients.
#'    `.row_ids()` assigns `cell` in first occurrence order. `first` selects
#'    the representative predictors in the original design. With no active
#'    columns all predictors equal zero.
#' 2. Positive events and right censors share a cumulative hazard sum for
#'    exponential and Weibull. For log-normal and Gamma only events enter
#'    `group`. Log-logistic rows stay in `raw`. Collapse repeated raw rows
#'    only if cell, time, status and upper endpoint all match. Their `count`
#'    is the power of that likelihood contribution.
#' 3. Put one grouped row per occupied group before the raw rows. Its
#'    `count` is the number of events \eqn{n}. With `top` \eqn{h} the maximum
#'    log time in the group, let `shift` \eqn{u_i=\log t_i-h}. For Weibull
#'    and log-normal, store `logTime` \eqn{=h} and, in the unused `end` field,
#'    `distance` \eqn{=-\sum_{\rm events}u_i/n}. Their difference is the mean
#'    event log time. With no events set the unused distance to zero.
#' 4. For log-normal, `moment` is the sum of \eqn{(u_i+\mathrm{distance})^2}.
#'    For Weibull, store \eqn{h} and let `PowerSum::evaluate()` sum powers
#'    for the current shape. Its `group` indices refer to the packed rows.
#' 5. For exponential and Gamma, `moment` stores
#'    \eqn{\log\sum_i t_i=h+\log\sum_i e^{u_i}}. Gamma also needs the
#'    mean log event time. Pass `M` packed rows and `K` predictors to
#'    the same observation node for sampling and replay.
#'
#' @section What must not change:
#' Keep fixed nonzero effects, transformed columns and fitted contrasts.
#' A censored maximum can exceed every event. Never use an interval endpoint
#' as a distance or interchange predictor and packed row indices.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-cells.R` and `maths/checks/cells.py`.
#' @noRd
.cell_likelihood <- function(design, priors, y, family) {
  active <- vapply(design$terms, function(term) {
    law <- priors[[term]]
    !(identical(law$distribution, "point") && law$lower == 0)
  }, TRUE)
  cell <- if (any(active)) {
    .row_ids(as.data.frame(design$matrix[, active, drop=FALSE]))
  } else rep.int(1L, nrow(y))
  first <- which(!duplicated(cell))
  lt <- numeric(nrow(y))
  positive <- y$time > 0
  lt[positive] <- log(y$time[positive])

  # Right censoring adds to the cumulative hazard for the exponential
  # and Weibull families. Elsewhere only events have sufficient statistics.
  group <- switch(family,
    "exp-aft"=, "weibull-aft"=positive & y$status <= 1L,
    "lnorm-aft"=, "gamma-aft"=y$status == 1L,
    rep(FALSE, nrow(y)))
  raw <- which(!group)
  rows <- data.frame(y, cell=cell, count=1L, logTime=lt, moment=0)
  extra <- list()
  power <- "0"
  if (length(raw)) {
    # Other rows may still be identical, including both interval endpoints.
    id <- .row_ids(rows[raw, c("cell","time","status","end")])
    raw <- raw[!duplicated(id)]
    rows$count[raw] <- tabulate(id)
  }
  keep <- raw
  if (any(group)) {
    index <- which(group)
    id <- match(cell[index], unique(cell[index]))
    totals <- function(x) as.vector(rowsum(x, id, reorder=FALSE))
    representative <- index[!duplicated(id)]
    keep <- c(representative, raw)
    observed <- as.numeric(y$status[index] == 1L)
    count <- totals(observed)
    times <- lt[index]
    rows$status[representative] <- 4L
    rows$count[representative] <- count
    top <- vapply(split(times, id), max, 0)
    shift <- times - top[id]
    if (family %in% c("lnorm-aft","weibull-aft")) {
      # Subtract an anchor before summing nearly equal log times. Grouped
      # rows have no interval endpoint. Store the distance from the anchor
      # to the event mean there, keeping both parts separate for scoring.
      distance <- -totals(observed * shift) / pmax(1, count)
      rows$logTime[representative] <- top
      rows$end[representative] <- distance
    } else {
      rows$logTime[representative] <- totals(observed * times) / pmax(1, count)
    }
    if (family == "lnorm-aft") {
      rows$moment[representative] <- totals((shift + distance[id])^2)
    } else {
      # Normalize by the largest log time to keep sums representable.
      if (family == "weibull-aft") {
        rows$moment[representative] <- top
        extra <- list(shift=unname(shift), group=id)
        power <- "robsapower(aux, shift, group, moment)"
      } else {
        rows$moment[representative] <- top + log(totals(exp(shift)))
      }
    }
  }
  rows <- rows[keep, , drop=FALSE]
  aux <- if (family == "exp-aft") "1" else "aux"
  observation <- sprintf(paste0("time[1:M] ~ drobsa_cells(eta[first[1:K]], %s, family, ",
    "status, end, cell, count, logTime, moment, %s)"), aux, power)
  data <- c(as.list(rows), list(first=first, K=length(first), M=nrow(rows),
                                 family=match(family, .families)), extra)
  list(observation=observation, data=data)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Regression declaration for one survival model
#'
#' Combines the chosen priors and observed likelihood.
#'
#' @section Model and estimand of the component posterior:
#' For grid row `i` with parameters \eqn{\theta=(\beta,a)} (omitting
#' \eqn{a} for exponential), the posterior measure is proportional to
#' \eqn{L(y\mid X,\theta)\,dP_i(\theta)}.
#'
#' @section Derivation:
#' 1. `.priors_for()` selects \eqn{P_i} and `.cell_likelihood()` compiles
#'    the observed data factor \eqn{L}.
#' 2. `BayesTools::bt_regression()` expands the term laws on the full design.
#'    Register the RoBSA module for the observation node and its deterministic
#'    parents.
#'
#' @section What must not change:
#' Reducing the likelihood rows must preserve the design used for prior
#' expansion, exact scores, evidence and prediction.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-cells.R` and `tests/testthat/test-ensemble.R`.
#' @noRd
.model <- function(plan, i) {
  family <- plan$grid$family[i]
  priors <- .priors_for(plan, i)
  likelihood <- .cell_likelihood(plan$design, priors, plan$outcomes, family)
  model <- BayesTools::bt_regression(plan$design, likelihood$observation, likelihood$data, priors)
  BayesTools::bt_model_modules(model, "RoBSA")
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Normalized discrete weights
#'
#' Converts log masses to probabilities.
#'
#' @section Model and estimand of the normalized model masses:
#' Given log weights \eqn{l_i} with a finite maximum, return
#' \eqn{p_i=e^{l_i}/\sum_j e^{l_j}}.
#'
#' @section Derivation:
#' 1. Divide numerator and denominator by \eqn{\exp(\max_j l_j)}.
#' 2. Normalize the resulting `x` by its sum. A log weight of negative
#'    infinity gives zero mass.
#'
#' @section What must not change:
#' A finite log mass that underflows is an error. Only declared zero masses
#' may disappear.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ensemble.R` and `tests/testthat/test-maths.R`.
#' @noRd
.weights <- function(log_weights) {
  x <- exp(log_weights-max(log_weights))
  if (any(is.finite(log_weights) & x==0)) .fail("The range of model prior weights exceeds numerical precision.")
  x/sum(x)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Common observations and declarations for an ensemble
#'
#' Constructs the component space before estimation.
#'
#' @section Model and estimand of the ensemble specification:
#' All components condition on the same observations and design. Given a
#' formula, priors and possible families, each component consists of its
#' hypotheses, conditional prior, likelihood and unnormalized model weight.
#'
#' @section Derivation:
#' 1. `.outcomes()` fixes the response and `.term_plan()` resolves transformations,
#'    contrasts and term hypotheses. `.model_grid()` enumerates their weights.
#' 2. Resolve family laws with explicit priors taking precedence over defaults.
#'    Retain laws declared for later additions.
#' 3. Store `.model()` and `.priors_for()` for every row, including zero-weight
#'    rows that a later update can activate.
#'
#' @section What must not change:
#' Resolve the final design before grouping. Preserve prior provenance for
#' `.check_improper()` and additions to an existing fit.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-axis-ownership.R` and `tests/testthat/test-improper-priors.R`.
#' @noRd
.plan <- function(formula, data, priors, tests, families, weights, defaults, scale, inherited=NULL) {
  families <- .check_families(families)
  outcomes <- .outcomes(formula,data)
  plan <- .term_plan(formula,data,priors,tests,defaults,.flag(scale,"rescale_data"),inherited)
  plan$outcomes <- outcomes
  plan$grid <- .model_grid(plan,families,weights)
  plan$warnings <- c(plan$warnings, plan$grid$warnings)
  plan$grid$warnings <- NULL
  # Keep explicitly supplied future family laws when adding to an
  # ensemble. Resolving the current families must not erase them.
  plan$intercept <- priors[["intercept"]]
  plan$aux <- priors[["aux"]]
  if (is.null(plan$intercept)) plan$intercept <- list()
  if (is.null(plan$aux)) plan$aux <- list()
  for (family in families) {
    plan$intercept[[family]] <- .prior_for(priors[["intercept"]],defaults$intercept,family)
    if (family!="exp-aft") {
      plan$aux[[family]] <- .prior_for(priors[["aux"]],defaults$aux,family,TRUE)
    }
  }
  # Validate both sides of each term's declarations even if its family
  # has zero mass. A misspelled or structurally invalid prior is an input
  # error and must never be treated as a failed numerical fit.
  plan$models <- lapply(seq_along(plan$grid$family),function(i) .model(plan,i))
  plan$component_priors <- lapply(seq_along(plan$grid$family),function(i) .priors_for(plan,i))
  environment(formula) <- baseenv()
  plan$formula <- formula
  plan$data <- data
  plan$defaults <- defaults
  plan$scale <- scale
  plan
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Improper priors in a comparison of survival models
#'
#' Refuses ensembles whose model odds depend on an arbitrary constant.
#'
#' @section Model and estimand of comparable models:
#' An improper prior of a parameter is \eqn{c_j k_j(\theta)} with a
#' known kernel \eqn{k_j}, such as 1 for `prior("flat", list())`, and an arbitrary
#' constant \eqn{c_j>0}. The index \eqn{j} stands for the parameter together
#' with its kernel. For model \eqn{i} with the improper priors \eqn{J_i}, the
#' marginal likelihood is
#' \deqn{Z_i=Z_i^k\prod_{j\in J_i}c_j,}
#' where \eqn{Z_i^k} uses the kernels and is finite when the posterior is
#' proper. The model odds in `.bind_ensemble()`
#' exist only if the constants cancel for all models with prior mass.
#'
#' @section Derivation:
#' 1. \eqn{Z_i/Z_k} is free of the constants for all their values exactly
#'    when \eqn{J_i=J_k}. With \eqn{ax} instead of \eqn{x} and the kernel 1
#'    for the new coefficient, \eqn{Z_i^k} is divided by \eqn{|a|}, so
#'    unmatched flat priors also make the odds depend on the units.
#' 2. Models share the design columns of a term and its coding, and an
#'    intercept that shifts log time in every family. These parameters are
#'    the same in all models. The auxiliary is a different parameter in each
#'    family, so its label includes the family.
#' 3. Compare the labels and kernel names in `component_priors` among the
#'    models with positive prior weight. One such model needs no comparison.
#'
#' @section What must not change:
#' Check the declared priors before fitting. The bridge estimates use
#' \eqn{c_j=1} and carry no sign of the arbitrary constant.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-improper-priors.R`.
#'
#' @param plan Model grid and component priors.
#' @return The plan, or an error of class `RoBSA_improper_prior`.
#' @noRd
.check_improper <- function(plan) {
  active <- which(is.finite(plan$grid$log_weight))
  improper <- lapply(active, function(i) {
    laws <- plan$component_priors[[i]]
    names(laws)[names(laws)=="aux"] <- paste0("aux (",plan$grid$family[i],")")
    kernels <- vapply(laws, function(law) if (.improper_law(law)) law$distribution else "", "")
    kernels[nzchar(kernels)]
  })
  parameters <- unique(unlist(lapply(improper,names)))
  shared <- vapply(parameters, function(id) length(unique(vapply(improper, function(z) z[id], "")))==1L, TRUE)
  if (!all(shared)) {
    .fail(sprintf(paste("The models do not share the same improper prior of %s, so they cannot be compared or averaged.",
                        "Use a proper prior, or fit one model with a single distribution and 'test_predictors = FALSE'."),
                  paste0("'",parameters[!shared],"'",collapse=", ")), "RoBSA_improper_prior")
  }
  plan
}

# See `.check_improper()` for the kernels whose constants must cancel.
.improper_law <- function(law) law$distribution %in% c("flat","reciprocal","gammashape")

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Membership of model-level inclusion events
#'
#' Defines the events used in `.bind_ensemble()`.
#'
#' @section Model and estimand of the component indicators:
#' For each model, a term indicator equals one for the declared alternative.
#' A family indicator equals one for membership in that family. The posterior
#' probability of an event is the sum of the probabilities of its member models.
#'
#' @section Derivation:
#' 1. Compare `grid$family` with each distinct family to form `by_family`.
#' 2. Append these columns to `grid$included` in unchanged component order.
#'
#' @section What must not change:
#' Preserve the distinction between an alternative and a realized nonzero
#' coefficient. A point null need not equal zero.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-event-targets.R` and `tests/testthat/test-maths.R`.
#' @noRd
.events <- function(grid) {
  families <- unique(grid$family)
  by_family <- outer(grid$family,families,"==")
  colnames(by_family) <- paste0("family:",families)
  cbind(grid$included,by_family)
}

# See `.model_grid()` for the order of the displayed hypotheses.
.grid_table <- function(grid) {
  tab <- data.frame(model=seq_along(grid$family), family=grid$family,
                    prior_prob=.weights(grid$log_weight))
  labels <- grid$included
  if (ncol(labels)) {
    colnames(labels) <- paste0("include:",colnames(labels))
    tab <- cbind(tab,as.data.frame(labels,check.names=FALSE))
  }
  tab
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Common coefficient basis for nested formulas
#'
#' Finds a design for pooling the rows of `.append_plan()`.
#'
#' @section Model and estimand of the common predictor:
#' A component on its original coordinates \eqn{J} must retain
#' \eqn{X_J\beta_J} in a common design. Added coordinates have coefficient
#' zero in that component.
#'
#' @section Derivation:
#' 1. Check common factor contrasts and reuse either design if it contains
#'    all `keys`.
#' 2. Otherwise, each ordered interaction requires its first remaining
#'    variable to precede the others. Repeatedly emit unblocked variables
#'    into `order`. A cycle prevents a common ordering.
#' 3. Construct the formula with that order, remove absent main effects
#'    and rebuild on the original data and scaling with the combined contrasts.
#'
#' @section What must not change:
#' Reordering an interaction can change the coordinate labels of fitted
#' coefficients. The caller checks the resulting columns against both designs.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-axis-ownership.R` and `tests/testthat/test-compatibility.R`.
#' @noRd
.union_design <- function(old, extra, keys) {
  current <- old$design
  added <- extra$design
  overlap <- intersect(names(current$contrast),names(added$contrast))
  if (any(current$contrast[overlap]!=added$contrast[overlap])) {
    .fail("Additional models must use the same factor coding.", "RoBSA_contrast_error")
  }
  if (all(keys %in% current$terms)) return(current)
  if (all(keys %in% added$terms)) return(added)
  contrast <- c(current$contrast,added$contrast[setdiff(names(added$contrast),overlap)])
  variables <- union(current$variables,added$variables)

  # Each term is an ordered list of named variables in the checked
  # formula language. An axis can enter when no term needs another first.
  interaction <- setdiff(keys,variables)
  products <- strsplit(interaction,":",fixed=TRUE)
  order <- character()
  while (length(variables)) {
    blocked <- unlist(lapply(products,function(x) x[-1L]),use.names=FALSE)
    first <- setdiff(variables,blocked)
    if (!length(first)) {
      .fail("Interaction axes have contradictory orders. Use a consistent variable order across formulas.")
    }
    order <- c(order,first)
    variables <- setdiff(variables,first)
    products <- lapply(products,setdiff,y=first)
  }
  # Declare the order, then remove any main effects that are absent.
  rhs <- stats::reformulate(c(order,interaction))
  absent <- setdiff(order,keys)
  if (length(absent)) rhs[[2L]] <- call("-",rhs[[2L]],stats::reformulate(absent)[[2L]])
  BayesTools::bt_design(rhs,old$data,scale=old$scale,
                        contrast=if (length(contrast)) contrast else "treatment")
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Combining previously fitted and additional models
#'
#' Extends the component grid without refitting earlier successful models.
#'
#' @section Model and estimand of the expanded model space:
#' For identical observed outcomes, the new space is the concatenation of
#' the original and added components. Their unnormalized weights and conditional
#' parameters retain their original meanings on the shared predictor basis.
#'
#' @section Derivation:
#' 1. Form `keys` and obtain `.union_design()`. Check each original set of
#'    columns by ID and value before extending its inclusion matrix.
#' 2. Assign absent terms zero effect and false inclusion. Stack the two
#'    matrices, families and log weights. Preserve both sets of models and
#'    component priors.
#' 3. A term is tested when any model omits its alternative. Keep the latest
#'    declarations for future additions, inheriting a previous null when the
#'    added model specifies only the alternative.
#'
#' @section What must not change:
#' Keep each component's own observation graph and cell partition. Normalize
#' the combined weights together and check improper priors across the union.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-compatibility.R` and `tests/testthat/test-improper-priors.R`.
#' @noRd
.append_plan <- function(old, extra) {
  if (!identical(old$outcomes,extra$outcomes)) .fail("Additional models must use the same observed outcomes.")
  keys <- union(names(old$choices),names(extra$choices))
  design <- .union_design(old,extra,keys)
  for (part in list(old,extra)) {
    ids <- part$design$ids
    if (!all(ids %in% design$ids) || !isTRUE(all.equal(unname(design$matrix[,ids,drop=FALSE]),
      unname(part$design$matrix),tolerance=16*.Machine$double.eps))) {
      .fail("Additional models must use the same predictor scaling and factor coding.")
    }
  }
  expand <- function(grid) {
    out <- matrix(FALSE,nrow(grid$included),length(keys),dimnames=list(NULL,keys))
    out[,colnames(grid$included)] <- grid$included
    out
  }
  family <- c(old$grid$family, extra$grid$family)
  included <- rbind(expand(old$grid), expand(extra$grid))
  old$grid <- list(id=.component_ids(family, included), family=family,
                   included=included,
                   log_weight=c(old$grid$log_weight,extra$grid$log_weight))
  old$warnings <- unique(c(old$warnings, extra$warnings))
  old$design <- design
  old$models <- c(old$models,extra$models)
  old$component_priors <- c(old$component_priors, extra$component_priors)
  old$tests <- keys[vapply(keys,function(id) !all(old$grid$included[,id]),logical(1))]
  for (term in names(extra$choices)) {
    choice <- extra$choices[[term]]
    if (is.null(choice$null)) choice$null <- old$choices[[term]]$null
    old$choices[[term]] <- choice
  }
  old$intercept[names(extra$intercept)] <- extra$intercept
  old$aux[names(extra$aux)] <- extra$aux
  # Subsequent additions without a formula use the ensemble's union
  # of predictors. Individual fits keep their original designs.
  old$formula[[3L]] <- design$formula[[2L]]
  old
}
