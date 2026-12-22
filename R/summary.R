# Coefficients drop the sampler's location prefix in every table and plot.
.coefficient_label <- function(id) BayesTools::bt_term_label(sub("^mu_", "", id))

# Rows map the coefficients of a term to its displayed quantities: one row per
# cell of a term with factors, and the coefficient itself otherwise.
.term_basis <- function(design, term) {
  ids <- design$ids[design$terms == term]
  used <- design$variables[design$columns[match(term, design$terms), ] > 0]
  if (!any(used %in% names(design$levels))) {
    return(matrix(1, 1L, 1L, dimnames = list(term, ids)))
  }
  grid <- BayesTools::bt_grid(design, term)
  # A numeric-by-factor interaction is the slope per design unit. Use the
  # value one on numeric axes, retaining only factor levels.
  for (axis in intersect(design$variables, names(design$scale))) {
    grid[[axis]] <- design$center[[axis]] + design$scale[[axis]]
  }
  grid <- unique(grid)
  basis <- BayesTools::bt_design_at(design, grid)[, ids, drop = FALSE]
  # The term's contrast axes carry the declared interaction order, which can
  # differ from the global grid's column order.
  axes <- names(design$term_contrast[[term]])
  cells <- do.call(paste, c(lapply(grid[axes], as.character), list(sep = ":")))
  rownames(basis) <- paste0(term, "[", cells, "]")
  basis
}

.estimate_table <- function(values, log_weight, probs = c(.025, .975)) {
  if (any(!is.finite(values))) .fail("Summary requires finite values for every draw.", "RoBSA_undefined")
  table <- BayesTools::bt_summary(BayesTools::bt_draws(values, log_weights = log_weight), c(.5, probs))
  names(table) <- c("parameter", "Mean", "SD", "Median", sub("^q", "CI_", names(table)[-(1:4)]))
  table
}

.term_estimates <- function(x, conditional, probs = c(.025, .975), transform = TRUE) {
  design <- x$plan$design
  terms <- setdiff(unique(design$terms), "intercept")
  if (conditional) terms <- terms[vapply(terms, function(term) any(x$plan$grid$included[x$rows, term]), NA)]
  do.call(rbind, lapply(terms, function(term) {
    ids <- design$ids[design$terms == term]
    draws <- BayesTools::bt_samples(x$population, ids, if (conditional) term)
    values <- as.matrix(draws)
    if (transform) values <- values %*% t(.term_basis(design, term))
    else colnames(values) <- .coefficient_label(ids)
    data.frame(component = if (conditional) paste0("conditional/", term) else "ensemble",
               .estimate_table(values, BayesTools::bt_sample_info(draws)$log_weight, probs), check.names = FALSE)
  }))
}

# The intercept and auxiliary have a separate meaning in each family.
.family_estimates <- function(x, probs = c(.025, .975)) {
  do.call(rbind, lapply(unique(x$table$family[x$rows]), function(family) {
    ids <- c("mu_intercept", if (family != "exp-aft") "aux")
    draws <- BayesTools::bt_samples(x$population, ids, paste0("family:", family))
    values <- as.matrix(draws)
    colnames(values) <- .coefficient_label(ids)
    data.frame(component = paste0("family/", family),
               .estimate_table(values, BayesTools::bt_sample_info(draws)$log_weight, probs), check.names = FALSE)
  }))
}

.model_estimates <- function(x, probs = c(.025, .975)) {
  do.call(rbind, lapply(x$rows, function(i) {
    component <- x$components[[i]]
    ids <- names(x$plan$models[[i]]$priors)
    values <- if (component$status == "exact") t(component$values[ids]) else as.matrix(component$fit$population)[, ids, drop = FALSE]
    colnames(values) <- .coefficient_label(ids)
    table <- .estimate_table(values, numeric(nrow(values)), probs)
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

.add_exp_columns <- function(table) {
  if (is.null(table)) return(NULL)
  auxiliary <- table$parameter == "aux" & grepl("^(family|model)/", table$component)
  for (id in grep("^(Mean|Median|CI_)", names(table), value = TRUE)) {
    table[[paste0("exp(", id, ")")]] <- ifelse(auxiliary, NA_real_, base::exp(table[[id]]))
  }
  table
}

coef.RoBSA <- function(object, ...) {
  .require_fit(object)
  .no_dots(...)
  .check_evidence(object)
  table <- if (object$controls$save == "min") object$retained$estimates else .term_estimates(object, FALSE)
  if (is.null(table)) return(setNames(numeric(), character()))
  setNames(table$Mean, table$parameter)
}

summary.RoBSA <- function(object, type="ensemble", conditional=FALSE, exp=FALSE,
                          parameters=FALSE, probs=c(.025,.975), logBF=FALSE, BF01=FALSE,
                          transform_factors=TRUE, short_name=FALSE, remove_spike_0=FALSE, ...) {
  .require_fit(object)
  .no_dots(...)
  choices <- c("ensemble", "models", "diagnostics", "individual")
  if (!is.character(type) || length(type) != 1L || is.na(pmatch(type, choices))) {
    .fail("Use 'ensemble', 'individual', 'models' or 'diagnostics' as the summary type.")
  }
  type <- choices[pmatch(type, choices)]
  for (id in c("conditional", "exp", "parameters", "logBF", "BF01", "transform_factors",
               "short_name", "remove_spike_0")) .flag(get(id), id)
  if (is.null(probs)) probs <- numeric()
  if (!is.numeric(probs) || !is.null(dim(probs)) || any(!is.finite(probs) | probs < 0 | probs > 1)) {
    .fail("Use finite quantile probabilities between zero and one.")
  }
  # The median has its own column.
  probs <- setdiff(probs, .5)
  record <- function(...) {
    structure(list(call = object$call, title = "Robust Bayesian survival analysis", ...), class = "summary.RoBSA")
  }
  if (type == "models") return(record(models = .model_overview(object, parameters, short_name, remove_spike_0)))
  if (type == "diagnostics") return(record(diagnostics = object$diagnostics))
  .check_evidence(object)
  retained <- object$retained
  if (!is.null(retained) && (!transform_factors || !setequal(probs, c(.025, .975)))) {
    .fail("Compact storage only retains the default estimate summaries.", "RoBSA_storage_error")
  }
  finish <- if (exp) .add_exp_columns else identity
  if (type == "individual") {
    if (conditional) .fail("Use 'type = \"ensemble\"' for conditioning.")
    return(record(individual = finish(if (is.null(retained)) .model_estimates(object, probs) else retained$individual)))
  }
  inference <- object$inference
  if (BF01) inference$log_BF <- -inference$log_BF
  if (!logBF) inference$log_BF <- base::exp(inference$log_BF)
  names(inference)[names(inference) == "log_BF"] <- paste0(if (logBF) "log_", if (BF01) "BF01" else "BF10")
  tested <- inference$component == "inclusion" & inference$parameter %in% object$tested_terms
  out <- record(components_distributions = inference[inference$component == "distribution", ],
                components = if (any(tested)) inference[tested, ])
  out$estimates <- finish(if (is.null(retained)) .term_estimates(object, FALSE, probs, transform_factors) else retained$estimates)
  if (conditional) {
    out$estimates_conditional <- finish(
      if (is.null(retained)) .term_estimates(object, TRUE, probs, transform_factors) else retained$conditional)
  }
  if (parameters) {
    family <- finish(if (is.null(retained)) .family_estimates(object, probs) else retained$family)
    out$estimates_intercept <- family[family$parameter == "intercept", ]
    out$estimates_aux <- family[family$parameter == "aux", ]
  }
  out
}

.summary_titles <- c(
  components_distributions = "Distributions summary:", components = "Components summary:",
  estimates = "Model-averaged estimates:", estimates_conditional = "Conditional estimates:",
  estimates_intercept = "Distribution estimates (intercept):", estimates_aux = "Distribution estimates (auxiliary):",
  models = "Models overview:", diagnostics = "Diagnostics overview:", individual = "Individual model estimates:")

as.data.frame.summary.RoBSA <- function(x, row.names=NULL, optional=FALSE, stringsAsFactors=FALSE, ...) {
  .no_dots(...)
  tables <- Filter(is.data.frame, x[intersect(names(.summary_titles), names(x))])
  fields <- unique(unlist(lapply(tables, names)))
  out <- do.call(rbind, unname(lapply(tables, function(table) {
    for (id in setdiff(fields, names(table))) table[[id]] <- rep(NA, nrow(table))
    table[fields]
  })))
  rownames(out) <- row.names
  out
}

as.data.frame.RoBSA <- function(x, row.names=NULL, optional=FALSE, stringsAsFactors=FALSE, ...) {
  .no_dots(...)
  as.data.frame(summary(x, type = "models"), row.names = row.names)
}

.print_table <- function(table, title, digits) {
  shown <- lapply(names(table), function(id) {
    value <- table[[id]]
    if (grepl("BF(10|01)$", id)) return(BayesTools::bt_format_bf(value, digits, log = startsWith(id, "log_")))
    text <- if (is.double(value)) formatC(value, digits = digits, format = "f") else as.character(value)
    ifelse(is.na(value), "", text)
  })
  names(shown) <- names(table)
  # A plain component repeats the title. A path also names a model or a term.
  if (!any(grepl("/", table$component))) shown$component <- NULL
  cat("\n", title, "\n", sep = "")
  print(data.frame(shown, check.names = FALSE), row.names = FALSE)
}

print.summary.RoBSA <- function(x, digits=3L, ...) {
  .no_dots(...)
  digits <- .count(digits, "digits", 0L)
  cat("Call:\n")
  print(x$call)
  cat("\n", x$title, "\n", sep = "")
  for (id in intersect(names(.summary_titles), names(x))) {
    if (NROW(x[[id]])) .print_table(x[[id]], .summary_titles[[id]], digits)
  }
  invisible(x)
}

print.RoBSA <- function(x, ...) {
  print(summary(x, type = "models"), ...)
  invisible(x)
}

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
