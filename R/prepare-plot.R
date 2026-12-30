# Every plot is a BayesTools plot specification, or a collection with one per
# panel. Both hold plain data, so drawing needs neither the fit nor a sampler.
.plot_types <- c("posterior", "models", "trace", "density", "autocorrelation",
                 "survival", "hazard", "event_density")

# Rows of the basis map coefficients to the displayed quantities.
.resolve_plot <- function(x, parameter) {
  design <- x$plan$design
  if (is.null(parameter)) parameter <- c(names(x$plan$choices), "intercept")[1L]
  if (!is.character(parameter) || length(parameter) != 1L || is.na(parameter)) .fail("Specify one parameter.")
  if (parameter == "aux") {
    return(list(basis = matrix(1, 1L, 1L, dimnames = list("aux", "aux")), per_family = TRUE))
  }
  if (parameter %in% design$terms) {
    term <- parameter
    basis <- .term_basis(design, term)
    # A reference level is fixed at zero in every model.
    basis <- basis[rowSums(basis != 0) > 0, , drop = FALSE]
  } else if (parameter %in% design$ids) {
    term <- design$terms[match(parameter, design$ids)]
    basis <- matrix(1, 1L, 1L, dimnames = list(.coefficient_label(parameter), parameter))
  } else {
    # One level of a factor term, as summary() prints it: g[B]
    blocks <- lapply(stats::setNames(nm = unique(design$terms)), function(term) .term_basis(design, term))
    term <- names(blocks)[vapply(blocks, function(block) parameter %in% rownames(block), NA)]
    if (length(term) != 1L) {
      .fail(paste0("Unknown parameter '", parameter, "'. Use a term or a coefficient that summary() prints, 'intercept' or 'aux'."))
    }
    basis <- blocks[[term]][parameter, , drop = FALSE]
    if (!any(basis != 0)) .fail(paste0("'", parameter, "' is the reference level and is fixed at zero."))
  }
  list(basis = basis, event = term, per_family = term == "intercept")
}

# A quantity is a point mass in the rows where all its coefficients are fixed.
.quantity_draws <- function(x, target, conditional) {
  if (conditional && target$per_family) .fail("Condition on a predictor term.")
  joint <- survival_samples(x, if (conditional) target$event)
  info <- BayesTools::bt_sample_info(joint)
  ids <- colnames(target$basis)
  model <- x$rows[info$model]
  keep <- !identical(ids, "aux") | x$table$family[model] != "exp-aft"
  if (!any(keep)) .fail("No defined sampled quantities are available for this plot.")
  free <- !BayesTools::bt_sample_masks(joint)$atom[keep, ids, drop = FALSE]
  list(model = model[keep], log_weight = info$log_weight[keep],
       values = as.matrix(joint)[keep, ids, drop = FALSE] %*% t(target$basis),
       atom = free %*% t(target$basis != 0) == 0)
}

# The intercept and auxiliary have a separate meaning in each family.
.panel_rows <- function(x, target, draws) {
  if (!target$per_family) return(list(ensemble = seq_along(draws$model)))
  family <- x$table$family[draws$model]
  split(seq_along(family), factor(family, unique(family)))
}

.normalize <- function(log_weight) {
  weight <- exp(log_weight - max(log_weight))
  weight / sum(weight)
}

.point_masses <- function(location, mass) {
  at <- unique(location)
  data.frame(x = at, mass = vapply(at, function(v) sum(mass[location == v]), 0))
}

# Range of a weighted sum whose terms have the lower and upper ends in 'ends'.
.sum_range <- function(weights, ends) {
  ends <- ends * rep(weights, each = 2L)
  c(sum(pmin(ends[1L, ], ends[2L, ])), sum(pmax(ends[1L, ], ends[2L, ])))
}

.quantity_support <- function(laws, weights) {
  ranges <- vapply(laws, function(law) {
    .sum_range(weights, vapply(law, function(z) c(z$lower, z$upper), numeric(2)))
  }, numeric(2))
  c(min(ranges[1L, ]), max(ranges[2L, ]))
}

# Weighted kernel density reflected at the support. The bandwidth uses the
# weighted spread and the Kish sample size.
.kernel_density <- function(values, weight, support) {
  if (length(values) < 2L || diff(range(values)) == 0) .fail("A continuous density requires varying posterior draws.")
  mass <- sum(weight)
  weight <- weight / mass
  bw <- 1.06 * sqrt(sum(weight * (values - sum(weight * values))^2)) * sum(weight^2)^.2
  window <- BayesTools::bt_distribution_range(draws = values, weights = weight, support = support)
  width <- diff(window$limits)
  images <- list(values)
  if (min(values) - support[1L] < 8 * bw) images <- c(images, list(2 * support[1L] - values))
  if (support[2L] - max(values) < 8 * bw) images <- c(images, list(2 * support[2L] - values))
  copies <- length(images)
  curve <- stats::density(unlist(images), weights = rep(weight, copies) / copies, bw = bw, n = 1024L,
                          from = max(support[1L], window$limits[1L] - width),
                          to = min(support[2L], window$limits[2L] + width))
  list(data = data.frame(x = curve$x, y = curve$y * copies * mass), support = support,
       quantiles = unname(window$quantiles), range_window = window$limits)
}

# Mix the declared priors of the models by their prior probabilities. A model
# without the term fixes its coefficients at zero.
.prior_layers <- function(x, models, laws, weights, window, layer) {
  mass <- x$table$effective_prior[models]
  mass <- mass / sum(mass)
  location <- vapply(laws, function(law) sum(weights * vapply(law, function(z) {
    if (is.null(z)) 0 else if (z$distribution == "point") z$lower else NA_real_
  }, 0)), 0)
  layers <- list()
  free <- which(is.na(location))
  if (length(free)) {
    support <- .quantity_support(laws[free], weights)
    ranges <- lapply(laws[free], function(law) {
      .sum_range(weights, vapply(law, function(z) BayesTools::bt_law_range(z)$limits, numeric(2)))
    })
    ends <- range(unlist(ranges), window)
    grid <- c(seq(ends[1L], ends[2L], length.out = 256L), seq(window[1L], window[2L], length.out = 512L))
    grid <- sort(unique(pmin(pmax(grid, support[1L]), support[2L])))
    y <- numeric(length(grid))
    first <- vapply(free, function(j) Position(function(i) identical(laws[[i]], laws[[j]]), free), 0L)
    for (j in unique(first)) {
      density <- tryCatch(
        BayesTools::bt_linear_density(x$plan$models[[models[free[j]]]], weights, grid)$density,
        BayesTools_linear_target_unavailable = function(e) {
          .fail(sprintf("The prior density of '%s' is unavailable. Use 'prior = FALSE'.", layer$group),
                "RoBSA_prior_unavailable")
        })
      y <- y + sum(mass[free[first == j]]) * density
    }
    poles <- if (identical(unname(weights), 1)) {
      unique(do.call(rbind, lapply(laws[free], function(law) BayesTools::bt_law_info(law[[1L]])$poles)))
    }
    layers <- list(c(layer, list(type = "line", data = data.frame(x = grid, y = y), support = support, poles = poles)))
  }
  point <- !is.na(location)
  if (any(point)) {
    layers <- c(layers, list(c(layer, list(type = "spike", data = .point_masses(location[point], mass[point])))))
  }
  layers
}

.posterior_panels <- function(x, parameter, conditional, prior, title) {
  target <- .resolve_plot(x, parameter)
  draws <- .quantity_draws(x, target, conditional)
  labels <- rownames(target$basis)
  colours <- BayesTools::bt_palette(length(labels))
  panels <- .panel_rows(x, target, draws)
  Map(function(rows, name) {
    model <- draws$model[rows]
    models <- unique(model)
    weight <- .normalize(draws$log_weight[rows])
    priors <- posteriors <- list()
    for (k in seq_along(labels)) {
      weights <- setNames(target$basis[k, ], colnames(target$basis))
      weights <- weights[weights != 0]
      laws <- lapply(models, function(i) x$plan$models[[i]]$priors[names(weights)])
      values <- draws$values[rows, k]
      atom <- draws$atom[rows, k]
      window <- range(values)
      layer <- list(role = "posterior", group = labels[k], style = list(col = colours[k]))
      if (any(!atom)) {
        curve <- .kernel_density(values[!atom], weight[!atom],
                                 .quantity_support(laws[models %in% model[!atom]], weights))
        window <- range(curve$data$x)
        posteriors <- c(posteriors, list(c(layer, list(type = "line"), curve)))
      }
      if (any(atom)) {
        posteriors <- c(posteriors, list(c(layer, list(type = "spike", data = .point_masses(values[atom], weight[atom])))))
      }
      if (prior) {
        layer$role <- "prior"
        layer$style <- if (length(labels) == 1L) list(col = "grey55") else list(col = colours[k], lty = 2L)
        priors <- c(priors, .prior_layers(x, models, laws, weights, window, layer))
      }
    }
    BayesTools::bt_plot_spec("distribution", c(priors, posteriors), id = paste0("RoBSA:posterior:", name),
      title = if (title && target$per_family) name,
      axes = list(x = list(title = if (length(labels) == 1L) labels else target$event),
                  y = list(title = "Density")))
  }, panels, names(panels))
}

# Rows are models in the requested order, followed by the averaged estimate.
.model_panels <- function(x, parameter, conditional, order, order_by, title) {
  if (!order_by %in% c("model", "estimate", "probability", "BF") ||
      !order %in% c("increasing", "decreasing")) .fail("Unknown model order or sorting key.")
  target <- .resolve_plot(x, parameter)
  draws <- .quantity_draws(x, target, conditional)
  labels <- rownames(target$basis)
  panels <- .panel_rows(x, target, draws)
  specs <- lapply(names(panels), function(name) lapply(seq_along(labels), function(k) {
    rows <- panels[[name]]
    models <- unique(draws$model[rows])
    summarize <- function(i) {
      .estimate_table(draws$values[i, k, drop = FALSE], draws$log_weight[i], c(.025, .975))
    }
    data <- do.call(rbind, c(lapply(models, function(i) summarize(rows[draws$model[rows] == i])),
                             list(summarize(rows))))
    # A rare family can round to zero in the model table. Normalize its log
    # masses within the displayed models.
    logml <- x$table$logml[models]
    probability <- .normalize(log(x$table$effective_prior[models]) + logml)
    key <- switch(order_by, model = models, estimate = data$Mean[seq_along(models)],
                  probability = probability, BF = logml)
    rank <- base::order(key, decreasing = order == "decreasing")
    size <- length(models)
    data <- data.frame(model = c(models, NA), probability = c(probability, 1),
                       x = data$Mean, lower = data$CI_0.025, upper = data$CI_0.975)[c(rank, size + 1L), ]
    data$y <- (size + 1L):1
    title <- if (title && target$per_family) name
    BayesTools::bt_plot_spec("interval", list(
      list(type = "segment", role = "posterior", group = "interval",
           data = data.frame(x = data$lower, y = data$y, xend = data$upper, yend = data$y)),
      list(type = "point", role = "posterior", group = "estimate", data = data,
           style = list(pch = c(rep(22, size), 23), bg = c(rep("grey70", size), "black"),
                        cex = .5 + 1.5 * sqrt(data$probability)))
    ), id = paste0("RoBSA:models:", labels[k]), title = title, legend = list(show = FALSE),
    axes = list(x = list(title = labels[k]),
                y = list(title = "Model", limits = c(.5, size + 1.5), categorical = TRUE, ticks = data$y,
                         labels = c(as.character(data$model[seq_len(size)]), "Average"))))
  }))
  specs <- unlist(specs, recursive = FALSE)
  setNames(specs, if (target$per_family) names(panels) else labels)
}

.diagnostic_panels <- function(x, parameter, type, show_models, lags, title) {
  basis <- .resolve_plot(x, parameter)$basis
  # one level of a factor needs only the coefficients that it consists of
  ids <- colnames(basis)[colSums(basis != 0) > 0]
  models <- if (is.null(show_models)) seq_len(nrow(x$table)) else show_models
  if (!is.numeric(models) || !length(models) || anyDuplicated(models) ||
      !all(models %in% seq_along(x$components))) .fail("Select valid model indices.")
  if (type == "autocorrelation") lags <- .count(lags, "lags")
  specs <- list()
  for (i in models) {
    fit <- x$components[[i]]$fit
    if (is.null(fit)) next
    draws <- as.matrix(fit$population)
    info <- BayesTools::bt_sample_info(fit$population)
    chains <- split(seq_len(nrow(draws)), info$chain)
    colours <- BayesTools::bt_palette(length(chains))
    for (id in intersect(ids, colnames(draws))) {
      if (fit$model$priors[[id]]$distribution == "point") next
      support <- .quantity_support(list(fit$model$priors[id]), 1)
      layers <- Map(function(rows, chain, colour) {
        y <- draws[rows, id]
        curve <- switch(type,
          trace = list(data = data.frame(x = info$iteration[rows], y = y)),
          density = .kernel_density(y, rep(1 / length(y), length(y)), support),
          autocorrelation = {
            if (stats::var(y) == 0) .fail("Autocorrelation is undefined for a constant chain.")
            a <- stats::acf(y, lag.max = lags, plot = FALSE)
            list(data = data.frame(x = as.vector(a$lag), y = as.vector(a$acf)))
          })
        c(list(type = "line", role = if (type == "density") "posterior" else "series",
               group = paste("Chain", chain), style = list(col = colour)), curve)
      }, chains, names(chains), colours)
      label <- .coefficient_label(id)
      name <- if (length(ids) == 1L) paste("Model", i) else paste("Model", i, label)
      specs[[name]] <- BayesTools::bt_plot_spec(if (type == "density") "distribution" else "series",
        unname(layers), id = paste("RoBSA", type, name, sep = ":"), title = if (title) name,
        axes = switch(type,
          trace = list(x = list(title = "Iteration"), y = list(title = label)),
          density = list(x = list(title = label), y = list(title = "Density")),
          autocorrelation = list(x = list(title = "Lag"), y = list(title = "Autocorrelation"))))
    }
  }
  specs
}

# Name each curve by the predictors that differ between the rows of the grid.
.curve_labels <- function(grid) {
  varying <- names(grid)[vapply(grid, function(v) length(unique(v)) > 1L, NA)]
  values <- lapply(grid[varying], function(v) if (is.numeric(v)) format(v, digits = 4L, trim = TRUE) else as.character(v))
  if (length(varying) > 1L) values <- Map(function(name, v) paste(name, "=", v), varying, values)
  labels <- if (length(varying)) do.call(paste, c(unname(values), sep = ", ")) else character()
  if (length(labels) != nrow(grid) || anyDuplicated(labels)) labels <- paste("Row", seq_len(nrow(grid)))
  list(labels = labels, title = if (length(varying) == 1L) varying)
}

.prediction_panel <- function(x, type, time_range, new_data, predictor, covariates_data, conditional, samples) {
  if (is.null(time_range)) time_range <- c(0, max(x$plan$outcomes$time, x$plan$outcomes$end))
  if (!is.numeric(time_range) || length(time_range) != 2L || any(!is.finite(time_range)) ||
      time_range[1L] < 0 || diff(time_range) <= 0) .fail("Use two increasing, nonnegative time limits.")
  time <- seq(time_range[1L], time_range[2L], length.out = 101L)
  # Densities and hazards can be infinite at zero.
  if (time[1L] == 0 && type != "survival") time <- time[-1L]
  z <- predict(x, time, new_data, predictor, covariates_data, type = type, conditional = conditional, samples = samples)
  if (any(!is.finite(z$Mean))) .fail("Plot unavailable for nonfinite coordinates.")
  grid <- attr(z, "grid")
  curves <- .curve_labels(grid)
  colours <- BayesTools::bt_palette(nrow(grid))
  layers <- lapply(c("ribbon", "line"), function(shape) lapply(seq_len(nrow(grid)), function(i) {
    row <- z[z$row == i, ]
    list(type = shape, role = "posterior", group = curves$labels[i],
         style = list(col = colours[i], alpha = .16),
         data = if (shape == "line") data.frame(x = row$time, y = row$Mean) else
           data.frame(x = row$time, ymin = row$CI_0.025, ymax = row$CI_0.975))
  }))
  BayesTools::bt_plot_spec("band", unlist(layers, recursive = FALSE), id = paste0("RoBSA:", type),
    axes = list(x = list(title = "Time"),
                y = switch(type,
                  survival = list(title = "Survival", limits = c(0, 1)),
                  hazard = list(title = "Hazard", support = c(0, Inf)),
                  density = list(title = "Density", support = c(0, Inf)))),
    legend = list(show = NULL, position = "bottom", title = curves$title, entries = list()),
    metadata = list(grid = grid))
}

#' Prepare and draw survival or diagnostic plots
#'
#' Separate the calculation of plot data from drawing. A prepared plot can
#' be saved with `saveRDS()` and drawn in another session without the fit.
#' [BayesTools::bt_prepare_plot()] accepts the fit and [BayesTools::bt_draw_plot()]
#' accepts the resulting specification.
#'
#' @order 1
#' @param x A [RoBSA()] fit saved with `save = "all"`.
#' @param type Use `"posterior"` for a distribution, `"models"` for model
#'   estimates, `"survival"`, `"hazard"` or `"event_density"` for predictions,
#'   and `"trace"`, `"density"` or `"autocorrelation"` for chain diagnostics.
#'   Use the full names here. The `"density"` option in [plot_prediction()]
#'   corresponds to `"event_density"` here.
#' @param parameter A formula term, coefficient ID, displayed level such as
#'   `"g[B]"`, `"intercept"` or `"aux"`. Defaults to the first predictor
#'   term or, without predictors, the intercept. Factor terms omit reference
#'   levels fixed at zero. Posterior and model plots split intercepts and
#'   auxiliaries by family and omit the undefined exponential auxiliary.
#'   See `x$plan$design$ids` for coefficient IDs and [summary.RoBSA()]
#'   for level labels. Specify a nonreference level when selecting one.
#' @param conditional For posterior and model plots, select models using
#'   the predictor term's alternative. For prediction plots, use `TRUE`
#'   with `predictor` or give a term label as in [predict.RoBSA()].
#'   Diagnostics always use individual models.
#' @param prior Overlay the priors of the displayed models on a posterior
#'   plot, weighted by effective prior probabilities. Point masses use the
#'   probability axis. An unavailable prior density can raise
#'   `RoBSA_prior_unavailable`.
#' @param show_models Distinct model numbers for diagnostics. The default
#'   considers all models with retained chains, even if they failed final
#'   checks or have zero weight.
#' @param lags Positive integer maximum autocorrelation lag in retained
#'   draws. Lag zero is included.
#' @param order `"decreasing"` or `"increasing"` for model plots.
#' @param order_by Sort by model number (`"model"`), posterior mean
#'   (`"estimate"`), posterior model probability (`"probability"`) or log
#'   marginal likelihood (`"BF"`). The last gives the same order as Bayes
#'   factors against a common reference. Ranking by each model's
#'   inclusion Bayes factor against all remaining models can differ.
#' @param time_range Two increasing finite nonnegative limits. The default
#'   runs from zero to the largest observed time or interval endpoint.
#'   The initial grid has 101 equally spaced times in response units.
#'   Density and hazard curves omit zero because the limit can be infinite.
#' @inheritParams predict.RoBSA
#' @param samples Number of joint posterior rows to resample for prediction
#'   curves. The default resamples 10,000 rows with replacement and uses
#'   the fit seed when available. Use `NULL` for all weighted draws.
#' @param title Show titles for family and diagnostic panels.
#' @param panel A specification or collection from `prepare_survival_plot()`.
#' @param plot_type Use `"base"` for base graphics, `"ggplot"` for ggplot2
#'   or `"data"` to return the prepared specification without drawing.
#' @param dots_prior Named list of prior styling arguments. Use `col`,
#'   `lty`, `lwd` and `col.fill` for line color, type, width and fill color.
#' @param object A fit as for `x`.
#' @param ... For `bt_prepare_plot()`, arguments to `prepare_survival_plot()`.
#'   For drawing, graphical options passed to [BayesTools::bt_draw_plot()],
#'   such as `main`, `xlab`, `ylab`, `xlim`, `ylim`, `col`, `col.fill`,
#'   `lty`, `lwd` and `legend`.
#'
#' @returns Preparation returns a `bt_plot_spec`, or a named
#'   `bt_plot_collection` for several panels. Prediction plots store the
#'   grid in `metadata$grid`. Each layer stores its coordinates in `data`.
#'   With `plot_type = "data"` drawing returns the input unchanged.
#'   Drawing returns a ggplot object or collection
#'   for `"ggplot"`. Base graphics return the drawn specification or a list
#'   of specifications invisibly.
#' @seealso [plot.RoBSA()], [plot_models()], [plot_prediction()], [diagnostics()]
prepare_survival_plot <- function(x, type = "posterior", parameter = NULL, conditional = FALSE, prior = FALSE,
                                  show_models = NULL, lags = 30L, order = "decreasing", order_by = "model",
                                  time_range = NULL, new_data = NULL, predictor = NULL, covariates_data = NULL,
                                  samples = 10000L, title = TRUE) {
  .require_fit(x, "plots")
  if (!is.character(type) || length(type) != 1L || !type %in% .plot_types) .fail("Unknown survival or diagnostic plot.")
  if (!type %in% c("survival", "hazard", "event_density")) .flag(conditional, "conditional")
  .flag(prior, "prior")
  .flag(title, "title")
  if (!type %in% c("trace", "density", "autocorrelation")) .check_evidence(x)
  panels <- switch(type,
    posterior = .posterior_panels(x, parameter, conditional, prior, title),
    models = .model_panels(x, parameter, conditional, order, order_by, title),
    survival = , hazard = , event_density = list(.prediction_panel(
      x, if (type == "event_density") "density" else type,
      time_range, new_data, predictor, covariates_data, conditional, samples)),
    .diagnostic_panels(x, parameter, type, show_models, lags, title))
  if (!length(panels)) .fail("No defined sampled quantities are available for this plot.")
  if (length(panels) == 1L) panels[[1L]] else BayesTools::bt_plot_collection(panels)
}

#' @rdname prepare_survival_plot
bt_prepare_plot.RoBSA <- function(object, ...) prepare_survival_plot(object, ...)
