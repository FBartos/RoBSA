# The names of the fitted coefficients, as with `coefficient_coding = "raw"`
# See `.coefficient_map()` for the model and estimand.
.fitted_labels <- function(design) {
  c(stats::setNames(BayesTools::bt_coefficients(design, "raw")$labels, design$ids), aux = "aux")
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Reported coefficients as sums of fitted ones
#'
#' Gives the rows of `summary.RoBSA()`, `coef.RoBSA()` and the posterior plots.
#'
#' @section Model and estimand of the reported coefficients:
#' The fitted predictor is \eqn{\eta=X b}, where numeric predictors have been centered and scaled
#' with `rescale_data = TRUE`. In original units \eqn{\eta=X_0 b_0} for the design \eqn{X_0} of the
#' supplied data, with \eqn{b_0=Tb}. The reported values are \eqn{v=CTb}, where \eqn{C} gives the
#' effect of each factor level for `"effects"` and is the identity for `"raw"`. In fitted
#' units \eqn{T} is the identity.
#'
#' @section Derivation:
#' 1. `BayesTools::bt_original_design()` supplies \eqn{X_0} and `basis` \eqn{T} with \eqn{X=X_0T}.
#'    A formula without a lower-order term, such as `~ x:z`, gets this term in \eqn{X_0}, because
#'    centering moves a part of the interaction into it.
#' 2. `BayesTools::bt_coefficients()` multiplies the level effects of each term with \eqn{T}.
#'    Rows of reference levels, which are zero in every model, are left out.
#' 3. `sources` are the fitted terms with a nonzero weight in the rows of a term. The `event` of a conditional
#'    result is the alternative of the term itself or, for a term that the formula leaves out, of one of its sources.
#'
#' @section What must not change:
#' The map applies to joint draws, before any summary. The fitted parameters and
#' their priors do not depend on it.
#'
#' @section Decisions:
#' `2027-01-01-two-modes-of-factor-summaries`,
#' `2027-01-01-formula-parsing-changes-treatment-factors-only`
#'
#' @section Checks:
#' `tests/testthat/test-coefficient-coding.R`.
#'
#' @param x Fitted ensemble.
#' @param standardized Whether to keep the units of the fitted predictors.
#' @param coding Effects of the levels or coefficients of the design columns.
#' @return Weights of the fitted coefficients with the term, cells and source terms of each row, and notes.
#' @noRd
.coefficient_map <- function(x, standardized = FALSE, coding = "effects") {
  design <- x$plan$design
  original <- if (standardized) list(design = design) else BayesTools::bt_original_design(design, x$plan$data)
  map <- BayesTools::bt_coefficients(original$design, coding, basis = original$basis)
  colnames(map$matrix) <- design$ids
  sources <- lapply(stats::setNames(nm = unique(map$terms)), function(term) {
    unique(design$terms[colSums(map$matrix[map$terms == term, , drop = FALSE] != 0) > 0])
  })
  event <- lapply(stats::setNames(nm = names(sources)), function(term) if (term %in% design$terms) term else sources[[term]])
  c(map[c("matrix", "labels", "terms", "cells")],
    list(sources = sources, event = event, notes = if (standardized) character() else .unit_notes(x, original, sources)))
}

# Notes on the terms that only original units have, and on those that have a part of an
# interaction in models without the term
# See `.coefficient_map()` for the model and estimand.
.unit_notes <- function(x, original, sources) {
  included <- x$plan$grid$included[x$rows, , drop = FALSE]
  possible <- colnames(included)[colSums(included) > 0]
  optional <- possible[colSums(included[, possible, drop = FALSE]) < nrow(included)]
  mixed <- Filter(function(term) length(intersect(setdiff(sources[[term]], term), possible)), intersect(names(sources), optional))
  c(BayesTools::bt_added_terms(original, x$plan$design)$note, if (length(mixed)) paste0(
    "The inclusion of ", paste(mixed, collapse = ", "), " refers to the means of the other predictors. In original units ",
    if (length(mixed) > 1L) "these coefficients have parts of their interactions" else "this coefficient has a part of its interactions",
    ", also in models without ", if (length(mixed) > 1L) "these terms." else "this term."))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Moments and quantiles of a weighted posterior column
#'
#' Summarizes finite draws for survival parameters, predictions and model plots.
#'
#' @section Model and estimand of the empirical posterior summary:
#' For values \eqn{v_j} of a quantity in one selected AFT population, let
#' \eqn{q_j} denote normalized occurrence weights. Its empirical CDF,
#' mean and population SD are
#' \deqn{F(v)=\sum_j q_j 1[v_j\le v],\qquad m=\sum_j q_j v_j,\qquad d=\sqrt{\sum_j q_j(v_j-m)^2}.}
#' The quantile is the smallest observed value at which \eqn{F} reaches
#' the requested probability, with the minimum at zero.
#'
#' @section Derivation:
#' 1. Give the `values` matrix and `log_weight` to `BayesTools::bt_draws()`
#'    for masses proportional to \eqn{\exp(\mathrm{log\_weight}_j)}.
#' 2. Request the median and `probs` from `BayesTools::bt_summary()` on
#'    this population. Each column has its own marginal summary.
#'
#' @section What must not change:
#' Keep discrete jumps in the CDF and use population SD even when rows
#' have equal weights. Undefined predictions go through `.predict_population()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths.R` and `tests/testthat/test-ensemble.R`.
#'
#' @param values One row per occurrence.
#' @param log_weight Log masses in occurrence order.
#' @param probs Additional quantile probabilities.
#' @return One row per column with moments and quantiles.
#' @noRd
.estimate_table <- function(values, log_weight, probs = c(.025, .975)) {
  if (any(!is.finite(values))) .fail("Summary requires finite values for every draw.", "RoBSA_undefined")
  table <- BayesTools::bt_summary(BayesTools::bt_draws(values, log_weights = log_weight), c(.5, probs))
  names(table) <- c("parameter", "Mean", "SD", "Median", sub("^q", "CI_", names(table)[-(1:4)]))
  table
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior contributions of predictor terms
#'
#' Supplies term summaries and the means returned by `coef.RoBSA()`.
#'
#' @section Model and estimand of the contribution of a term:
#' For the rows \eqn{v=Mb} of a term in `.coefficient_map()`, report the marginal posterior of
#' each \eqn{v_j}, in the full ensemble or given
#' \eqn{\bigcup_{k\in S}\{H_k=1\}}. For a term of the formula \eqn{S} is the term itself, in both units.
#' For one that only original units have, \eqn{S} are the fitted terms with a weight in its rows.
#'
#' @section Derivation:
#' 1. `.quantity_draws()` multiplies the joint draws by \eqn{M^\top}. Absent terms
#'    contribute zero to the full average.
#' 2. For conditional rows it keeps the models with a term of \eqn{S} under its alternative.
#'    Terms without such a model are left out.
#' 3. `.estimate_table()` summarizes each column with the log weights of the draws.
#'    `coef.RoBSA()` takes the unconditional means without the intercept.
#'
#' @section What must not change:
#' Transform joint draws before computing quantiles. Conditional rows
#' for different terms need not describe the same population.
#'
#' @section Decisions:
#' `2027-01-01-two-modes-of-factor-summaries`,
#' `2027-01-01-formula-parsing-changes-treatment-factors-only`
#'
#' @section Checks:
#' `tests/testthat/test-event-targets.R`, `tests/testthat/test-ensemble.R`
#' and `tests/testthat/test-coefficient-coding.R`.
#'
#' @param x Fitted ensemble.
#' @param map Result of `.coefficient_map()`.
#' @param conditional Whether to select each alternative in turn.
#' @param probs Additional quantile probabilities.
#' @return The table by term and displayed coordinate, its cells and its notes, or `NULL`.
#' @noRd
.term_estimates <- function(x, map, conditional = FALSE, probs = c(.025, .975)) {
  terms <- setdiff(unique(map$terms), "intercept")
  if (conditional) terms <- terms[vapply(terms, function(term) any(.term_event(x, map$event[[term]])), NA)]
  if (!length(terms)) return(NULL)
  table <- do.call(rbind, lapply(terms, function(term) {
    draws <- .quantity_draws(x, map$matrix[map$terms == term, , drop = FALSE], if (conditional) map$event[[term]])
    data.frame(component = if (conditional) paste0("conditional/", term) else "ensemble",
               .estimate_table(draws$values, draws$log_weight, probs), check.names = FALSE)
  }))
  list(table = table, axes = .map_cells(map, map$terms %in% terms), notes = map$notes)
}

# The cells of the selected rows of a map
# See `.coefficient_map()` for the model and estimand.
.map_cells <- function(map, rows) {
  cells <- map$cells[map$cells$row %in% which(rows), , drop = FALSE]
  cells$row <- cumsum(rows)[cells$row]
  rownames(cells) <- NULL
  cells
}

# The active models in which one of the terms has its alternative
# See `.term_estimates()` for the model and estimand.
.term_event <- function(x, terms) {
  included <- x$plan$grid$included[x$rows, , drop = FALSE]
  rowSums(included[, intersect(terms, colnames(included)), drop = FALSE]) > 0
}

# The intercept and auxiliary have a separate meaning in each family.
# See `summary.RoBSA()` for the model and estimand.
.family_estimates <- function(x, map, probs = c(.025, .975)) {
  weights <- rbind(cbind(map$matrix[map$terms == "intercept", , drop = FALSE], aux = 0), aux = 0)
  weights["aux", "aux"] <- 1
  do.call(rbind, lapply(unique(x$table$family[x$rows]), function(family) {
    own <- weights[if (family == "exp-aft") "intercept" else c("intercept", "aux"), , drop = FALSE]
    draws <- .quantity_draws(x, own, family = family)
    data.frame(component = paste0("family/", family),
               .estimate_table(draws$values, draws$log_weight, probs), check.names = FALSE)
  }))
}

# The terms of a model are those that it declares, and the rows with a part of them.
# See `summary.RoBSA()` for the model and estimand.
.model_estimates <- function(x, map, probs = c(.025, .975)) {
  do.call(rbind, lapply(x$rows, function(i) {
    component <- x$components[[i]]
    ids <- names(x$plan$models[[i]]$priors)
    values <- if (component$status == "exact") t(component$values[ids]) else as.matrix(component$fit$population)[, ids, drop = FALSE]
    fitted <- intersect(colnames(map$matrix), ids)
    terms <- x$plan$design$terms[match(fitted, x$plan$design$ids)]
    rows <- map$terms %in% names(Filter(function(own) any(own %in% terms), map$sources))
    reported <- values[, fitted, drop = FALSE] %*% t(map$matrix[rows, fitted, drop = FALSE])
    table <- .estimate_table(cbind(reported, values[, setdiff(ids, fitted), drop = FALSE]), numeric(nrow(values)), probs)
    data.frame(component = paste0("model/", i), parameter = table$parameter, family = x$table$family[i],
               table[-1L], check.names = FALSE)
  }))
}

.model_overview <- function(object, parameters, short_name, remove_spike_0) {
  table <- object$table
  label <- function(i, id) .format_law_label(object$component_priors[[i]][[id]], short_name, remove_spike_0)
  rows <- seq_len(nrow(table))
  priors <- list()
  if (parameters) {
    priors$Intercept <- vapply(rows, label, "", "intercept")
    priors$Auxiliary <- vapply(rows, function(i) if (table$family[i] == "exp-aft") "None" else label(i, "aux"), "")
  }
  for (term in object$term_names) priors[[paste0("prior:", term)]] <- vapply(rows, label, "", term)
  out <- data.frame(component = "model", parameter = as.character(table$model), table[-1L], check.names = FALSE)
  if (length(priors)) out <- cbind(out, data.frame(priors, check.names = FALSE))
  out
}

# See `summary.RoBSA()` for the model and estimand.
.add_exp_columns <- function(table) {
  if (is.null(table)) return(NULL)
  auxiliary <- table$parameter == "aux" & grepl("^(family|model)/", table$component)
  for (id in grep("^(Mean|Median|CI_)", names(table), value = TRUE)) {
    table[[paste0("exp(", id, ")")]] <- ifelse(auxiliary, NA_real_, base::exp(table[[id]]))
  }
  table
}

# The coding of the reported coefficients
.coefficient_coding <- function(x) {
  if (!is.character(x) || length(x) != 1L || !x %in% c("effects", "raw")) {
    .fail("Use 'coefficient_coding = \"effects\"' for the effect of each factor level or '\"raw\"' for the coefficients of the design.")
  }
  x
}

# The estimate tables of a fit, which compact fits keep for the default settings
# See `.term_estimates()` for the model and estimand.
.estimate_tables <- function(x, tables, standardized = FALSE, coding = "effects", probs = c(.025, .975)) {
  if (!is.null(x$retained)) {
    if (standardized || coding != "effects" || !setequal(probs, c(.025, .975))) {
      .fail("Compact storage only retains the default estimate summaries.", "RoBSA_storage_error")
    }
    return(x$retained[tables])
  }
  map <- .coefficient_map(x, standardized, coding)
  lapply(stats::setNames(nm = tables), function(table) switch(table,
    estimates = .term_estimates(x, map, FALSE, probs),
    conditional = .term_estimates(x, map, TRUE, probs),
    family = .family_estimates(x, map, probs),
    individual = .model_estimates(x, map, probs)))
}

# See `.term_estimates()` for the model and estimand.
#' @rdname survival_samples
coef.RoBSA <- function(object, standardized_coefficients = FALSE, coefficient_coding = "effects", ...) {
  .require_fit(object)
  .no_dots(...)
  .flag(standardized_coefficients, "standardized_coefficients")
  .coefficient_coding(coefficient_coding)
  .check_evidence(object)
  table <- .estimate_tables(object, "estimates", standardized_coefficients, coefficient_coding)$estimates$table
  if (is.null(table)) return(setNames(numeric(), character()))
  setNames(table$Mean, table$parameter)
}

.summary_titles <- c(
  components_distributions = "Distributions summary", components = "Components summary",
  estimates = "Model-averaged estimates", estimates_conditional = "Conditional estimates",
  estimates_intercept = "Distribution estimates (intercept)", estimates_aux = "Distribution estimates (auxiliary)",
  models = "Models overview", diagnostics = "Diagnostics overview", individual = "Individual model estimates")

.robsa_bt_table <- function(df, id, title, axes = NULL, notes = character()) {
  if (is.null(df) || !is.data.frame(df)) return(NULL)
  n <- nrow(df)
  comp_vec <- if ("component" %in% names(df)) as.character(df$component) else rep(id, n)
  param_vec <- if ("parameter" %in% names(df)) as.character(df$parameter) else as.character(seq_len(n))
  show_comp <- any(grepl("/", comp_vec, fixed = TRUE))
  data_cols <- setdiff(names(df), "component")
  if (show_comp) data_cols <- c("component", data_cols)
  clean <- as.data.frame(lapply(data_cols, function(nm) {
    v <- df[[nm]]
    if (is.logical(v)) { attributes(v) <- NULL; v }
    else if (is.factor(v)) as.character(v)
    else if (is.integer(v)) { attributes(v) <- NULL; v }
    else if (is.numeric(v)) { attributes(v) <- NULL; v }
    else as.character(v)
  }), stringsAsFactors = FALSE, check.names = FALSE, optional = TRUE)
  names(clean) <- data_cols
  rownames(clean) <- NULL

  col_specs <- lapply(data_cols, function(nm) {
    v <- clean[[nm]]
    if (grepl("BF(10|01)$", nm)) {
      is_log <- startsWith(nm, "log_")
      is_01 <- endsWith(nm, "01")
      lbl <- if (is_log) paste0("log(", if (is_01) "BF01" else "BF10", ")") else nm
      return(BayesTools::bt_column_spec(
        nm, lbl, type = "bf",
        bf = list(kind = "inclusion", direction = if (is_01) "01" else "10",
                  scale = if (is_log) "log" else "linear"),
        export_name = nm
      ))
    }
    if (startsWith(nm, "CI_")) {
      p_val <- suppressWarnings(as.numeric(sub("^CI_", "", nm)))
      iv <- if (is.finite(p_val) && p_val >= 0 && p_val <= 1) list(kind = "CI", probability = p_val) else NULL
      return(BayesTools::bt_column_spec(nm, nm, type = "number", interval = iv, export_name = nm))
    }
    tp <- if (nm %in% c("prior_prob", "post_prob")) "prob"
      else if (nm == "ESS") "ess"
      else if (nm %in% c("R_hat", "Rhat")) "rhat"
      else if (nm == "MCMC_error") "mcse"
      else if (is.logical(v)) "logical"
      else if (is.integer(v)) "integer"
      else if (is.numeric(v)) "number"
      else "string"
    BayesTools::bt_column_spec(nm, nm, type = tp, export_name = nm)
  })

  rows_df <- data.frame(
    id = if (n) paste0(id, ":", seq_len(n)) else character(0),
    component = comp_vec,
    parameter = param_vec,
    label = param_vec,
    role = rep(if (id %in% c("components", "components_distributions")) "inclusion"
               else if (id == "models") "model" else "estimate", n),
    stringsAsFactors = FALSE
  )
  BayesTools::bt_table(
    id = id, data = clean, columns = col_specs, rows = rows_df,
    title = title, component = if (n) comp_vec[1L] else id,
    axes = axes, footnotes = as.list(notes),
    metadata = list(show_row_names = FALSE)
  )
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Family, model and ensemble summaries
#'
#' Combines the parameter estimates and model comparisons of a survival fit.
#'
#' @section Model and estimand of the reported posterior populations:
#' In the AFT mixture, terms share the units of `.coefficient_map()`.
#' For each family \eqn{d}, summarize its log scale and, where defined,
#' auxiliary under \eqn{P(\theta\mid y,D=d)}. Individual estimates use
#' \eqn{P(\theta\mid y,M=i)} for one model at a time. Report comparisons
#' of families and tested alternatives using `.inference()`.
#'
#' @section Derivation:
#' 1. `.family_estimates()` requests the intercept of the map and any `aux` from
#'    `.quantity_draws()` under the family event. Thus each model
#'    receives \eqn{w_i/\sum_{k:D_k=d}w_k} within its family. In original units the
#'    intercept is the log scale at zero of the numeric predictors.
#' 2. `.model_estimates()` applies the map to the draws of one model, with
#'    one exact row or equal log weights for its chain rows. Both paths
#'    use `.estimate_table()`. Compact records supply stored default tables.
#' 3. For `BF01`, negate the log Bayes factor. Unless `logBF` is set,
#'    exponentiate the result. The event probabilities keep their orientation.
#' 4. For `exp`, `.add_exp_columns()` maps each reported mean, median
#'    and interval endpoint \eqn{v} to \eqn{e^v}. Auxiliary rows receive
#'    missing values in these columns.
#'
#' Separately, `check_RoBSA()` counts every `failed` status as a convergence
#' failure, even when the recorded stage is likelihood, sampling or evidence.
#'
#' @section What must not change:
#' The exponential family contributes no auxiliary estimate.
#' Exponentiating a posterior mean gives \eqn{\exp(E[b\mid y])},
#' which generally differs from \eqn{E[\exp b\mid y]}.
#'
#' @section Decisions:
#' `2027-01-01-two-modes-of-factor-summaries`,
#' `2027-01-01-formula-parsing-changes-treatment-factors-only`
#'
#' @section Checks:
#' `tests/testthat/test-event-targets.R`, `tests/testthat/test-compatibility.R`
#' and `tests/testthat/test-maths.R`.
#'
#' @param object A survival fit.
#' @param type Table group.
#' @param conditional Whether to include term-specific alternatives.
#' @param exp Whether to add exponentiated estimates.
#' @param parameters Whether to include family parameters.
#' @param probs Quantile probabilities.
#' @param logBF,BF01 Scale and orientation of the Bayes factors.
#' @param standardized_coefficients,coefficient_coding Units and coding of `.coefficient_map()`.
#' @param short_name,remove_spike_0 Prior label settings.
#' @param ... Reserved.
#' @return A set of summary tables.
#' @name summary.RoBSA
#' @noRd
NULL

#' Summarize a survival ensemble
#'
#' Compare families and predictor hypotheses, inspect individual models
#' and review the numerical diagnostics of sampled coefficients.
#'
#' @param object A fitted [RoBSA()] object.
#' @param type Use `"ensemble"` for model-averaged results, `"models"`
#'   for a model overview, `"diagnostics"` for Monte Carlo errors, ESS and
#'   R-hat by model and free coefficient, or `"individual"` for estimates
#'   by active model. Unambiguous abbreviations are accepted.
#' @param conditional Add ensemble estimates for each term conditional on
#'   its own alternative, where available. Always included terms retain
#'   their full population. Terms with no active alternative are omitted.
#'   This option has no effect on model or diagnostic tables. Do not combine
#'   with `type = "individual"`.
#' @param exp Append `exp(Mean)`, `exp(Median)` and `exp(CI_...)` to
#'   ensemble and individual estimates. Auxiliary entries receive `NA`
#'   in these columns. The transformation comes after summarizing. Thus
#'   `exp(Mean)` exponentiates the posterior mean on the log scale.
#' @param parameters Add intercept and auxiliary estimates by family to the
#'   ensemble summary or their priors to the model overview.
#' @param probs Quantile probabilities in the range from zero to one for
#'   the weighted empirical distribution. The median always has its own
#'   column. Use `NULL` for no additional quantiles.
#' @param logBF Report natural logarithms of ensemble Bayes factors.
#' @param BF01 Report evidence against inclusion or family membership
#'   instead of evidence in favor.
#' @param standardized_coefficients Report coefficients of the predictors as they were
#'   fitted. This matters for fits with `rescale_data = TRUE`. The default
#'   converts the coefficients to the units of the supplied data, and the intercept to
#'   predictors of zero. `TRUE` gives coefficients per sample SD
#'   and the intercept at the means of the predictors, which are the
#'   parameters that have the stated priors.
#' @param coefficient_coding Coefficients of factors. `"effects"` reports the effect of each level, as
#'   `g[dif: a]` for the deviation of a level from the average of the levels under meandif and orthonormal
#'   contrasts, `g[b]` for the difference from the first level under treatment
#'   contrasts and `g[a]` for every level under independent contrasts.
#'   `"raw"` reports the coefficients of the design columns, as `g{1}`.
#' @param short_name Use short prior labels in the model overview.
#' @param remove_spike_0 Suppress zero point labels in the model overview.
#' @param ... Reserved. Additional arguments are rejected.
#'
#' @details
#' For each family or tested term, `n_models` counts active models in
#' that family or using the term's alternative. `prior_prob` sums their
#' effective prior probabilities and `post_prob` sums their posterior
#' probabilities. `BF10` divides posterior odds by prior odds against all
#' other active models. A declared nonzero null belongs to the comparison
#' group. A one-sided model space gives `NA` for the Bayes factor.
#' `BF01` reverses the odds comparison and `logBF` prefixes the column
#' name with `log_`. Neither changes the reported probabilities.
#'
#' Estimates give the posterior `Mean`, `SD`, `Median` and `CI_<probability>`
#' quantiles. Ensemble estimates weight models by posterior probability
#' and include the null contributions. Conditional estimates renormalize
#' the weights separately for each term. Intercept and auxiliary summaries
#' condition on family, regardless of `conditional`. The exponential family
#' has no auxiliary. Within each model the draws have equal weight.
#'
#' Predictor contributions and intercepts are on the log time scale, in the units of the
#' supplied predictors unless `standardized_coefficients = TRUE`. With `rescale_data = TRUE` the
#' predictors were centered for the fit. In original units a coefficient then
#' contains parts of its interactions, and a formula without a lower-order term,
#' such as `~ x:z`, has rows for `x` and `z`, too. Notes below the table say so. Conditional rows use
#' the models with the alternative of their own term, in both units. Those of a term that the formula leaves
#' out use the models with one of the interactions behind it.
#' The tests and the priors in the model overview refer to the predictors as fitted.
#' An interaction row gives only that term's contribution. For example,
#' under treatment coding, add the main slope to the interaction slope
#' to obtain a level-specific slope. Use [predict.RoBSA()] to combine
#' terms within each draw. Auxiliary parameters are on their original
#' shape or log-time SD scale.
#'
#' The model overview identifies models by number in `parameter`. It
#' distinguishes specified and effective prior probabilities and reports
#' log marginal likelihoods and posterior probabilities. See [RoBSA()]
#' for the model fields. The diagnostic table reports `MCMC_error`,
#' its ratio to posterior SD (`MCMC_SD_error`), `ESS` and `R_hat` for
#' retained free coefficients, including those from excluded models
#' with diagnostics. The model and diagnostic tables remain available
#' when averaging fails. Compact fits require the default quantiles,
#' units and coding for estimate summaries. Use [check_RoBSA()]
#' to retrieve fit warnings. The summary tables omit these messages.
#'
#' @returns A `summary.RoBSA` object inheriting from `bt_table_set`.
#'   The ensemble includes `components_distributions` and, where applicable,
#'   `components` and `estimates`. Optional tables are `estimates_conditional`,
#'   `estimates_intercept` and `estimates_aux`. Other types return a table
#'   named `models`, `diagnostics` or `individual`. Access tables by name
#'   or use `as.data.frame()` to stack them at full precision. The
#'   `component` column of the stacked result identifies the population,
#'   for example `conditional/treatment`, `family/weibull-aft` or `model/2`.
#' @seealso [diagnostics()], [check_RoBSA()], [survival_samples()],
#'   \link[=summary-extract]{Extracting summary tables}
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
#' summary(fit)
#' # Condition each term on its own alternative.
#' summary(fit, conditional = TRUE)
#' # Compare model probabilities and log marginal likelihoods.
#' summary(fit, type = "models")
#' # Inspect free coefficients by model. See diagnostics() for plots.
#' summary(fit, type = "diagnostics")
#' summary(fit, type = "individual")
#' }
summary.RoBSA <- function(object, type="ensemble", conditional=FALSE, exp=FALSE,
                          parameters=FALSE, probs=c(.025,.975), logBF=FALSE, BF01=FALSE,
                          standardized_coefficients=FALSE, coefficient_coding="effects", short_name=FALSE, remove_spike_0=FALSE, ...) {
  .require_fit(object)
  .no_dots(...)
  choices <- c("ensemble", "models", "diagnostics", "individual")
  if (!is.character(type) || length(type) != 1L || is.na(pmatch(type, choices))) {
    .fail("Use 'ensemble', 'individual', 'models' or 'diagnostics' as the summary type.")
  }
  type <- choices[pmatch(type, choices)]
  for (id in c("conditional", "exp", "parameters", "logBF", "BF01", "standardized_coefficients",
               "short_name", "remove_spike_0")) .flag(get(id), id)
  .coefficient_coding(coefficient_coding)
  if (is.null(probs)) probs <- numeric()
  if (!is.numeric(probs) || !is.null(dim(probs)) || any(!is.finite(probs) | probs < 0 | probs > 1)) {
    .fail("Use finite quantile probabilities between zero and one.")
  }
  # The median has its own column.
  probs <- setdiff(probs, .5)
  build_set <- function(raw_tables, details = list()) {
    tbls <- list()
    for (nm in names(raw_tables)) {
      if (!is.null(raw_tables[[nm]])) {
        tbls[[nm]] <- .robsa_bt_table(raw_tables[[nm]], nm, .summary_titles[[nm]], details[[nm]]$axes, details[[nm]]$notes)
      }
    }
    call_txt <- if (!is.null(object$call)) paste(deparse(object$call), collapse = "\n") else NULL
    res <- BayesTools::bt_table_set(
      tables = tbls, id = "summary.RoBSA",
      title = "Robust Bayesian survival analysis",
      metadata = list(call_text = call_txt)
    )
    class(res) <- c("summary.RoBSA", class(res))
    res
  }
  if (type == "models") return(build_set(list(models = .model_overview(object, parameters, short_name, remove_spike_0))))
  if (type == "diagnostics") return(build_set(list(diagnostics = object$diagnostics)))
  .check_evidence(object)
  finish <- if (exp) .add_exp_columns else identity
  estimates <- function(tables) .estimate_tables(object, tables, standardized_coefficients, coefficient_coding, probs)
  if (type == "individual") {
    if (conditional) .fail("Use 'type = \"ensemble\"' for conditioning.")
    return(build_set(list(individual = finish(estimates("individual")$individual))))
  }
  inference <- object$inference
  if (BF01) inference$log_BF <- -inference$log_BF
  if (!logBF) inference$log_BF <- base::exp(inference$log_BF)
  names(inference)[names(inference) == "log_BF"] <- paste0(if (logBF) "log_", if (BF01) "BF01" else "BF10")
  tested <- inference$component == "inclusion" & inference$parameter %in% object$tested_terms
  own <- estimates(c("estimates", if (conditional) "conditional", if (parameters) "family"))
  raw_tables <- list(
    components_distributions = inference[inference$component == "distribution", ],
    components = if (any(tested)) inference[tested, ],
    estimates = finish(own$estimates$table),
    estimates_conditional = finish(own$conditional$table)
  )
  if (parameters) {
    family <- finish(own$family)
    raw_tables$estimates_intercept <- family[family$parameter == "intercept", ]
    raw_tables$estimates_aux <- family[family$parameter == "aux", ]
  }
  build_set(raw_tables, list(estimates = own$estimates, estimates_conditional = own$conditional))
}

#' Extract the call or a table from a survival summary
#'
#' Use `x$call` or `x[["call"]]` to recover the stored call. Other lookups
#' use the BayesTools table set. For example, `x$estimates` selects the
#' model-averaged estimates and `x[[1]]` selects the first table.
#'
#' @param x A [summary.RoBSA()] result.
#' @param name Name of a field or table.
#' @param i A field name, table name or numeric table position.
#' @param ... Additional indexing arguments passed to the table set method.
#' @returns The parsed call (`NULL` if unavailable), the selected field
#'   or the requested `bt_table`. An unknown name returns `NULL`.
#' @name summary-extract
`$.summary.RoBSA` <- function(x, name) {
  if (identical(name, "call")) {
    txt <- .subset2(x, "metadata")$call_text
    return(if (is.character(txt) && length(txt) == 1L && nzchar(txt)) tryCatch(str2lang(txt), error = function(e) NULL) else NULL)
  }
  NextMethod("$")
}

#' @rdname summary-extract
`[[.summary.RoBSA` <- function(x, i, ...) {
  if (...length() == 0L && identical(i, "call")) {
    txt <- .subset2(x, "metadata")$call_text
    return(if (is.character(txt) && length(txt) == 1L && nzchar(txt)) tryCatch(str2lang(txt), error = function(e) NULL) else NULL)
  }
  NextMethod("[[")
}

#' @rdname survival_samples
as.data.frame.summary.RoBSA <- function(x, row.names=NULL, optional=FALSE, stringsAsFactors=FALSE, ...) {
  .no_dots(...)
  NextMethod("as.data.frame")
}

#' @rdname survival_samples
as.data.frame.RoBSA <- function(x, row.names=NULL, optional=FALSE, stringsAsFactors=FALSE, ...) {
  .no_dots(...)
  as.data.frame(summary(x, type = "models"), row.names = row.names)
}

#' Print survival summary tables
#'
#' Print the original fit call, when available, and nonempty result tables.
#' Missing values appear as dashes. The call does not record later updates.
#'
#' @param x A [summary.RoBSA()] object.
#' @param digits Integer from 0 to 50 giving the number of decimal places.
#'   By default tables use three places and adapt Bayes factor precision
#'   to magnitude. A linear Bayes factor below one can appear as a
#'   reciprocal. ESS is printed as an integer and `MCMC_error` uses two
#'   extra decimal places.
#' @param ... Reserved. Additional arguments are rejected.
#' @returns `x` invisibly. Printing leaves the full-precision tables intact.
print.summary.RoBSA <- function(x, digits = NULL, ...) {
  .no_dots(...)
  if (!is.null(digits)) digits <- .count(digits, "digits", 0L)
  cl <- x$call
  if (!is.null(cl)) {
    cat("Call:\n")
    print(cl)
    cat("\n")
  }
  printer <- utils::getS3method("print", "bt_table_set")
  printer(x, digits = digits, na.print = "-")
  invisible(x)
}

#' Print a fitted survival ensemble
#'
#' Print the original fit call and the model overview from
#' `summary(x, type = "models")`. Use `coef(x)` for predictor estimates.
#'
#' @param x A fitted [RoBSA()] object.
#' @param ... Arguments to [print.summary.RoBSA()], such as `digits`.
#' @returns `x` invisibly.
print.RoBSA <- function(x, ...) {
  print(summary(x, type = "models"), ...)
  invisible(x)
}

#' Report warnings and errors from a survival analysis
#'
#' Emit the recorded warnings and model issues, with a count of failed
#' models. Check `fit$table$issue` for the failure stage. The count labelled
#' as failure to converge includes failures at other stages. Each distinct
#' message produces a `RoBSA_check_warning`. The count uses the current
#' `failed` status, but recorded messages can also concern excluded models.
#'
#' @param fit A fitted [RoBSA()] object.
#' @returns Invisibly, a character vector of distinct messages or `NULL`
#'   when there are none.
#' @seealso [summary.RoBSA()], [update.RoBSA()]
check_RoBSA <- function(fit) {
  .require_fit(fit)
  failed <- sum(fit$table$status=="failed")
  conv <- if (failed > 0L) {
    sprintf("%d %s failed to converge.", failed, if (failed==1L) "model" else "models")
  }
  issues <- fit$table$issue[!is.na(fit$table$issue) & nzchar(fit$table$issue)]
  msgs <- unique(c(fit$warnings, issues, conv))
  for (msg in msgs) {
    .warn(msg, "RoBSA_check_warning")
  }
  invisible(if (length(msgs)) msgs else NULL)
}
