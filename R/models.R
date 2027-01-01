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

# Return one ID per exactly equal tuple, including when numeric values
# differ in a digit that printing would discard.
.row_ids <- function(columns) {
  key <- do.call(paste, unname(lapply(columns, function(x) match(x, unique(x)))))
  match(key, unique(key))
}

# A component uses only the first predictor of each occupied design cell.
# Keep the original design for prior construction, prediction and exact fits.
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
      # Prevent readers that ignore the offset from using the anchor as a mean.
      rows$status[representative[distance > 0]] <- 5L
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

.model <- function(plan, i) {
  family <- plan$grid$family[i]
  priors <- .priors_for(plan, i)
  likelihood <- .cell_likelihood(plan$design, priors, plan$outcomes, family)
  model <- BayesTools::bt_regression(plan$design, likelihood$observation, likelihood$data, priors)
  BayesTools::bt_model_modules(model, "RoBSA")
}

.weights <- function(log_weights) {
  x <- exp(log_weights-max(log_weights))
  if (any(is.finite(log_weights) & x==0)) .fail("The range of model prior weights exceeds numerical precision.")
  x/sum(x)
}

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

.improper_law <- function(law) law$distribution %in% c("flat","reciprocal","gammashape")

# Whole-model events are separate from atom membership. A nonzero
# point null is still the declared null, never an included coefficient.
.events <- function(grid) {
  families <- unique(grid$family)
  by_family <- outer(grid$family,families,"==")
  colnames(by_family) <- paste0("family:",families)
  cbind(grid$included,by_family)
}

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

# R orders the axes of a product by first appearance in the formula.
# Rebuilding the formula from main effects first can rename h:g as g:h
# and permute the coefficients of an already fitted term. Retain the
# existing design whenever it covers the new terms. Otherwise construct
# a union respecting the declared axis order of every interaction.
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

# Existing components retain their original likelihood declarations.
# A new predictor is absent from earlier components, so its contribution
# is the structural zero. Different coordinate systems cannot be joined.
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
