# Every plot is a BayesTools plot specification, or a collection with one per
# panel. Both hold plain data, so drawing needs neither the fit nor a sampler.
.plot_types <- c("posterior", "models", "trace", "density", "autocorrelation",
                 "survival", "hazard", "event_density")

# Rows of the basis map coefficients to the displayed quantities.
# See `.quantity_draws()` for the model and estimand.
.resolve_plot <- function(x, parameter, standardized, units = TRUE) {
  design <- x$plan$design
  if (is.null(parameter)) parameter <- c(names(x$plan$choices), "intercept")[1L]
  if (!is.character(parameter) || length(parameter) != 1L || is.na(parameter)) .fail("Specify one parameter.")
  if (parameter == "aux") {
    return(list(basis = matrix(1, 1L, 1L, dimnames = list("aux", "aux")), per_family = TRUE))
  }
  map <- .coefficient_map(x, standardized)
  # A term, or else one coefficient as summary() prints it: g[B], g{1} or its ID
  rows <- map$terms == parameter
  if (!any(rows)) rows <- map$labels == parameter
  if (!any(rows)) {
    map <- .coefficient_map(x, standardized, "raw")
    label <- if (parameter %in% design$ids) .fitted_labels(design)[[parameter]] else parameter
    rows <- map$labels == label
  }
  term <- unique(map$terms[rows])
  if (length(term) != 1L) {
    added <- standardized && parameter %in% .coefficient_map(x)$terms
    if (added && !units) {
      .fail(paste0("The formula does not have '", parameter, "', so that it has no chains of its own. Use a term of the formula, 'intercept' or 'aux'."))
    }
    .fail(paste0("Unknown parameter '", parameter, "'. Use ", if (added) "'standardized_coefficients = FALSE' for this term, ",
                 "a term or a coefficient that summary() prints, 'intercept' or 'aux'."))
  }
  list(basis = map$matrix[rows, , drop = FALSE], term = term, event = setdiff(map$event[[term]], "intercept"),
       per_family = term == "intercept")
}

# A quantity is a point mass in the rows where all its coefficients are fixed.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior coordinates and atoms for a survival plot
#'
#' Selects joint rows for `.posterior_panels()` and `.model_panels()`.
#'
#' @section Model and estimand of the plotted contribution:
#' For coefficients \eqn{b} of a fitted AFT term, a displayed value is
#' \eqn{v=c^\top b} under the ensemble or its term alternative. The vector
#' \eqn{c} picks a coordinate or a level contribution from `.term_estimates()`.
#' An intercept or auxiliary uses its own family population. A displayed
#' point mass occurs when every contributing coordinate is fixed in that row.
#'
#' @section Derivation:
#' 1. `.coefficient_map()` supplies `basis` with rows \eqn{c^\top}. Omit exponential rows for `aux`.
#'    With `event` keep the models in which one of these terms has its alternative.
#' 2. Multiply joint draws by the transpose of `basis`. From
#'    `BayesTools::bt_sample_masks()`, `free` marks non-atomic coordinates.
#'    An `atom` is present exactly when
#'    \deqn{\sum_j 1[c_j\ne0]\,1[b_j\ \mathrm{free}]=0.}
#' 3. `.panel_rows()` groups rows by family when required. For each panel,
#'    `.normalize()` converts log weights \eqn{\ell_i} to
#'    \eqn{q_i=e^{\ell_i-m}/\sum_j e^{\ell_j-m}} with \eqn{m=\max_j\ell_j}.
#'    `.posterior_panels()` sends continuous values to `.kernel_density()`
#'    and `.point_masses()` sums \eqn{q_i} at each distinct fixed value.
#'
#' @section What must not change:
#' Use the atom mask even if sampled values repeat. A zero coefficient
#' in the basis makes its coordinate irrelevant to atom membership.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ensemble.R` and `tests/testthat/test-event-targets.R`.
#'
#' @param x Fitted ensemble.
#' @param basis Weights of the fitted coefficients, one row for each quantity.
#' @param event Terms of which one has its alternative, or `NULL` for all models.
#' @param family One family, or `NULL` for all.
#' @return Model indices, log weights, values and atom indicators.
#' @noRd
.quantity_draws <- function(x, basis, event = NULL, family = NULL) {
  joint <- survival_samples(x)
  info <- BayesTools::bt_sample_info(joint)
  ids <- colnames(basis)[colSums(basis != 0) > 0]
  basis <- basis[, ids, drop = FALSE]
  model <- x$rows[info$model]
  keep <- if (!is.null(family)) x$table$family[model] == family else !"aux" %in% ids | x$table$family[model] != "exp-aft"
  if (!is.null(event)) keep <- keep & .term_event(x, event)[info$model]
  if (!any(keep)) .fail("No active model has the selected quantity.")
  free <- !BayesTools::bt_sample_masks(joint)$atom[keep, ids, drop = FALSE]
  list(model = model[keep], log_weight = info$log_weight[keep],
       values = as.matrix(joint)[keep, ids, drop = FALSE] %*% t(basis),
       atom = free %*% t(basis != 0) == 0)
}

# The intercept and auxiliary have a separate meaning in each family.
# See `.quantity_draws()` for the model and estimand.
.panel_rows <- function(x, target, draws) {
  if (!target$per_family) return(list(ensemble = seq_along(draws$model)))
  family <- x$table$family[draws$model]
  split(seq_along(family), factor(family, unique(family)))
}

# See `.quantity_draws()` for the model and estimand.
.normalize <- function(log_weight) {
  weight <- exp(log_weight - max(log_weight))
  weight / sum(weight)
}

# See `.quantity_draws()` for the model and estimand.
.point_masses <- function(location, mass) {
  at <- unique(location)
  data.frame(x = at, mass = vapply(at, function(v) sum(mass[location == v]), 0))
}

# Range of a weighted sum whose terms have the lower and upper ends in 'ends'.
# See `.prior_layers()` for the model and estimand.
.sum_range <- function(weights, ends) {
  ends <- ends * rep(weights, each = 2L)
  c(sum(pmin(ends[1L, ], ends[2L, ])), sum(pmax(ends[1L, ], ends[2L, ])))
}

# See `.prior_layers()` for the model and estimand.
.quantity_support <- function(laws, weights) {
  ranges <- vapply(laws, function(law) {
    .sum_range(weights[names(law)], vapply(law, function(z) c(z$lower, z$upper), numeric(2)))
  }, numeric(2))
  c(min(ranges[1L, ]), max(ranges[2L, ]))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Continuous posterior density within a panel
#'
#' Smooths the continuous part of `.quantity_draws()` or one chain in
#' `.diagnostic_panels()`.
#'
#' @section Model and estimand of the continuous density:
#' For a survival parameter with posterior law \eqn{P}, the continuous
#' density on its support integrates to the continuous mass \eqn{m},
#' with atoms displayed separately. For chain diagnostics \eqn{m=1}.
#' Pooling continuous draws and reflecting only at the two outer bounds
#' from `.quantity_support()` can put density in gaps between model supports.
#'
#' @section Derivation:
#' 1. For continuous `values` \eqn{v_i}, save `mass` as the sum of incoming
#'    weights and divide by it for \eqn{q_i}. Define
#'    \deqn{\bar v=\sum q_i v_i,\qquad d^2=\sum q_i(v_i-\bar v)^2,\qquad n_{\rm eff}=1/\sum q_i^2.}
#'    Substitution in the normal reference rule gives `bw`
#'    \eqn{h=1.06d(\sum q_i^2)^{1/5}}.
#' 2. Start `images` with the original centers. For each outer bound
#'    \eqn{b} less than eight bandwidths from the nearest value, add centers
#'    \eqn{2b-v_i}. With \eqn{I_i} the resulting centers for observation
#'    \eqn{i}, approximate the density between the bounds by
#'    \deqn{\hat f(x)=\frac{m}{h\sqrt{2\pi}}\sum_i q_i\sum_{u\in I_i}\exp[-(x-u)^2/(2h^2)].}
#' 3. `stats::density()` receives weights divided by `copies`. Multiplying
#'    its output by `copies` and `mass` restores the scale above. Evaluate
#'    on 1024 points over the expanded window from `BayesTools::bt_distribution_range()`
#'    for these values, normalized weights and support, clipped to support.
#'
#' @section What must not change:
#' Keep the mass outside the bandwidth calculation. Reflection and a
#' finite plotting window approximate the target integral.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ensemble.R`, `tests/testthat/test-maths.R`
#' and `tests/testthat/test-maths-grid.R`.
#'
#' @param values Continuous draws.
#' @param weight Their panel masses.
#' @param support Lower and upper bounds.
#' @return Grid and density with support and display range information.
#' @noRd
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior law of a displayed linear combination
#'
#' Supplies optional prior overlays for `.posterior_panels()`.
#'
#' @section Model and estimand of the panel prior:
#' For a panel displaying \eqn{V=c^\top b} in AFT models \eqn{A}, let
#' \eqn{\Pi_i} be the coefficient prior and \eqn{p_i} the effective model
#' prior. The displayed probability of a set \eqn{B} is
#' \deqn{\sum_{i\in A} r_i\Pi_i(c^\top b\in B),\qquad r_i=p_i/\sum_{j\in A}p_j.}
#'
#' @section Derivation:
#' 1. `mass` holds \eqn{r_i} for displayed `models`. The nonzero entries
#'    of \eqn{c} are `weights`. For fixed coordinates compute `location`
#'    by the dot product, taking absent coefficients as zero. Combine
#'    coincident atoms with `.point_masses()`.
#' 2. For continuous components, `.sum_range()` bounds the linear form
#'    on coordinate intervals \eqn{[l_j,u_j]} by
#'    \deqn{[\sum_j\min(c_j l_j,c_j u_j),\ \sum_j\max(c_j l_j,c_j u_j)].}
#'    `.quantity_support()` takes outer limits across models. Build `grid`
#'    from the posterior window and projected `BayesTools::bt_law_range()`
#'    limits, clipped to those bounds.
#' 3. Group identical `laws`. Give `BayesTools::bt_linear_density()` the
#'    corresponding model, named weights and grid for the density of
#'    \eqn{c^\top b}. Sum densities multiplied by group mass into `y`.
#'    For a single unit coefficient retain poles from `BayesTools::bt_law_info()`.
#'
#' @section What must not change:
#' Use prior probabilities within the displayed set. The continuous curve
#' and the spikes share one total mass.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ensemble.R`.
#'
#' @param x Fitted ensemble.
#' @param models Displayed model indices.
#' @param laws Priors of the contributing coefficients by model.
#' @param weights Nonzero basis entries.
#' @param window Posterior display interval.
#' @param layer Plot metadata.
#' @return Density and point mass layers as applicable.
#' @noRd
.prior_layers <- function(x, models, laws, weights, window, layer) {
  mass <- x$table$effective_prior[models]
  mass <- mass / sum(mass)
  location <- vapply(laws, function(law) sum(weights[names(law)] * vapply(law, function(z) {
    if (z$distribution == "point") z$lower else NA_real_
  }, 0)), 0)
  layers <- list()
  free <- which(is.na(location))
  if (length(free)) {
    support <- .quantity_support(laws[free], weights)
    ranges <- lapply(laws[free], function(law) {
      .sum_range(weights[names(law)], vapply(law, function(z) BayesTools::bt_law_range(z)$limits, numeric(2)))
    })
    ends <- range(unlist(ranges), window)
    grid <- c(seq(ends[1L], ends[2L], length.out = 256L), seq(window[1L], window[2L], length.out = 512L))
    grid <- sort(unique(pmin(pmax(grid, support[1L]), support[2L])))
    y <- numeric(length(grid))
    first <- vapply(free, function(j) Position(function(i) identical(laws[[i]], laws[[j]]), free), 0L)
    for (j in unique(first)) {
      density <- tryCatch(
        BayesTools::bt_linear_density(x$plan$models[[models[free[j]]]], weights[names(laws[[free[j]]])], grid)$density,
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

# See `.quantity_draws()` for the model and estimand.
.posterior_panels <- function(x, parameter, conditional, prior, title, standardized) {
  target <- .resolve_plot(x, parameter, standardized)
  if (conditional && target$per_family) .fail("Condition on a predictor term.")
  draws <- .quantity_draws(x, target$basis, if (conditional) target$event)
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
      laws <- lapply(models, function(i) {
        priors <- x$plan$models[[i]]$priors
        priors[intersect(names(weights), names(priors))]
      })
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
      axes = list(x = list(title = if (length(labels) == 1L) labels else target$term),
                  y = list(title = "Density")))
  }, panels, names(panels))
}

# Rows are models in the requested order, followed by the averaged estimate.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Model and average intervals for a displayed contribution
#'
#' Constructs interval data for `prepare_survival_plot()`.
#'
#' @section Model and estimand of the model comparison plot:
#' For each linear AFT quantity in `.quantity_draws()`, show its posterior
#' mean and central interval within each displayed model and in their mixture.
#' Conditional on the panel set \eqn{A}, model probability is
#' \deqn{P(i\mid y,A)=\frac{p_i Z_i}{\sum_{k\in A}p_k Z_k},\quad i\in A,}
#' with effective prior \eqn{p_i} and evidence \eqn{Z_i}.
#'
#' @section Derivation:
#' 1. Pass each model's rows, then all panel rows, to `.estimate_table()`
#'    with log weights and quantile probabilities 0.025 and 0.975.
#' 2. Normalize log prior plus `logml` over `models` for `probability`.
#'    Sorting by Bayes factor against a fixed reference uses `logml`
#'    since \eqn{\log B_{ir}=\log Z_i-\log Z_r}.
#'
#' @section What must not change:
#' Compute mixture quantiles from all selected occurrences. Keep the
#' mixture row last, with total probability one.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-event-targets.R` and `tests/testthat/test-ensemble.R`.
#'
#' @param x Fitted ensemble.
#' @param parameter,conditional Displayed quantity and event selection.
#' @param order,order_by Direction and model sorting key.
#' @param title Whether to label family panels.
#' @param standardized Whether to keep the units of the fitted predictors.
#' @return Interval plot specifications.
#' @noRd
.model_panels <- function(x, parameter, conditional, order, order_by, title, standardized) {
  if (!order_by %in% c("model", "estimate", "probability", "BF") ||
      !order %in% c("increasing", "decreasing")) .fail("Unknown model order or sorting key.")
  target <- .resolve_plot(x, parameter, standardized)
  if (conditional && target$per_family) .fail("Condition on a predictor term.")
  draws <- .quantity_draws(x, target$basis, if (conditional) target$event)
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Trace, density and autocorrelation of a retained chain
#'
#' Prepares diagnostics for `prepare_survival_plot()`.
#'
#' @section Model and estimand of the chain diagnostic:
#' For a free fitted AFT coordinate in one chain, display the sequence
#' \eqn{y_1,\ldots,y_n}, its density or its serial correlation at lag \eqn{k}.
#' Diagnostics ignore `conditional` and use all retained fits selected by
#' `show_models` (by default all), even for failed or excluded models.
#' Selecting a factor level diagnoses each free coefficient with a
#' nonzero loading for that level.
#'
#' @section Derivation:
#' 1. Select the nonzero basis columns, omit point priors and use
#'    `BayesTools::bt_sample_info()` to split the fitted population into
#'    `chains`. Each coordinate is evaluated separately.
#' 2. Pair `y` with original iterations for a trace. Use `.kernel_density()`
#'    with equal weights \eqn{1/n} and the coordinate support for a density.
#' 3. For autocorrelation, `stats::acf()` divides the centered lag product
#'    by the lag-zero sum, cancelling the common divisor \eqn{n}.
#'    \deqn{\hat\rho_k=\frac{\sum_{i=1}^{n-k}(y_i-\bar y)(y_{i+k}-\bar y)}{\sum_{i=1}^n(y_i-\bar y)^2}.}
#'
#' @section What must not change:
#' Count lags in retained draws. Keep model and chain boundaries and
#' reject autocorrelation for a constant sequence.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ensemble.R` and `tests/testthat/test-compatibility.R`.
#'
#' @param x Fitted ensemble.
#' @param parameter,type Target and diagnostic.
#' @param show_models Optional model indices.
#' @param lags Maximum lag.
#' @param title Whether to add titles.
#' @return Diagnostic specifications by model and coordinate.
#' @noRd
.diagnostic_panels <- function(x, parameter, type, show_models, lags, title) {
  basis <- .resolve_plot(x, parameter, TRUE, units = FALSE)$basis
  labels <- .fitted_labels(x$plan$design)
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
      support <- .quantity_support(list(fit$model$priors[id]), stats::setNames(1, id))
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
      label <- labels[[id]]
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Pointwise survival, density and hazard bands
#'
#' Supplies fitted curves for `prepare_survival_plot()`.
#'
#' @section Model and estimand of the prediction ribbon:
#' At fixed covariates and each time \eqn{t}, take the posterior mean
#' and marginal quantiles \eqn{Q_{.025}(t),Q_{.975}(t)} of the conditional
#' AFT function defined in `.predict_population()`.
#'
#' @section Derivation:
#' 1. Space 101 times evenly over `time_range`, by default from zero to
#'    the largest observed endpoint. Omit zero for hazard and density.
#' 2. Call `predict.RoBSA()` once for all times and grid rows. Split `z`
#'    by row and use `Mean` for the line and the two CI columns for the band.
#'
#' @section What must not change:
#' The interval is pointwise. Keep the same joint sample across times.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-ensemble.R` and `tests/testthat/test-event-targets.R`.
#'
#' @param x Fitted ensemble.
#' @param type,time_range Function and time limits.
#' @param new_data,predictor,covariates_data Prediction grid settings.
#' @param conditional,samples Event and sample size.
#' @return A band specification with the covariate grid.
#' @noRd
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
#'   term or, without predictors, the intercept. Factor terms show the effects of the levels. Posterior and model plots split intercepts and
#'   auxiliaries by family and omit the undefined exponential auxiliary.
#'   See `x$plan$design$ids` for coefficient IDs and [summary.RoBSA()]
#'   for level labels. Specify a nonreference level when selecting one.
#' @param conditional For posterior and model plots, select models using
#'   the predictor term's alternative. For prediction plots, use `TRUE`
#'   only when `predictor` names a formula term, or supply a term label
#'   as in [predict.RoBSA()].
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
#' @param standardized_coefficients For posterior and model plots, show coefficients of
#'   the predictors as they were fitted with `rescale_data = TRUE`. The default uses
#'   the units of the supplied data, as [summary.RoBSA()]. Chain diagnostics always show the
#'   fitted coefficients.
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
                                  samples = 10000L, title = TRUE, standardized_coefficients = FALSE) {
  .require_fit(x, "plots")
  if (!is.character(type) || length(type) != 1L || !type %in% .plot_types) .fail("Unknown survival or diagnostic plot.")
  if (!type %in% c("survival", "hazard", "event_density")) .flag(conditional, "conditional")
  .flag(prior, "prior")
  .flag(title, "title")
  .flag(standardized_coefficients, "standardized_coefficients")
  if (!type %in% c("trace", "density", "autocorrelation")) .check_evidence(x)
  panels <- switch(type,
    posterior = .posterior_panels(x, parameter, conditional, prior, title, standardized_coefficients),
    models = .model_panels(x, parameter, conditional, order, order_by, title, standardized_coefficients),
    survival = , hazard = , event_density = list(.prediction_panel(
      x, if (type == "event_density") "density" else type,
      time_range, new_data, predictor, covariates_data, conditional, samples)),
    .diagnostic_panels(x, parameter, type, show_models, lags, title))
  if (!length(panels)) .fail("No defined sampled quantities are available for this plot.")
  if (length(panels) == 1L) panels[[1L]] else BayesTools::bt_plot_collection(panels)
}

#' @rdname prepare_survival_plot
bt_prepare_plot.RoBSA <- function(object, ...) prepare_survival_plot(object, ...)
