# The event selects a population. Grid settings choose predictors to
# evaluate and never determine which components belong to that event.
# See `predict.RoBSA()` for the model and estimand.
.prediction_event <- function(plan, predictor, conditional) {
  if (isFALSE(conditional)) return(NULL)
  event <- if (isTRUE(conditional)) predictor else conditional
  if (!is.character(event) || length(event)!=1L || !event %in% names(plan$choices)) {
    .fail("Specify an inclusion term with 'conditional' or name a tested predictor.")
  }
  event
}

# See `predict.RoBSA()` for the model and estimand.
.prediction_grid <- function(design,new_data,predictor,covariates_data,data) {
  # The data columns, such as x for log(x)
  variables <- design$inputs
  terms <- setdiff(unique(design$terms),"intercept")
  if (!is.null(predictor) && (!is.character(predictor) || length(predictor)!=1L ||
      !predictor %in% c(variables,design$variables,terms))) .fail("Specify an observed predictor or formula term.")
  if (!is.null(new_data)) {
    if (!is.null(covariates_data) || !is.data.frame(new_data) ||
        nrow(new_data)==0L || !all(variables %in% names(new_data))) {
      .fail("Supply a complete 'new_data' frame or specify 'covariates_data'.")
    }
    return(new_data[variables])
  }
  grid <- covariates_data
  if (is.null(grid)) grid <- data.frame(row.names=1L)
  if (!is.data.frame(grid) || !nrow(grid) || any(!names(grid) %in% variables) ||
      anyDuplicated(names(grid))) .fail("Specify a nonempty frame of known covariates.")
  # A factor such as factor(k) varies with the columns that it reads.
  factors <- if (!is.null(predictor)) intersect(names(design$levels),
    if (predictor %in% terms) design$variables[design$columns[match(predictor,design$terms),]>0] else predictor)
  reads <- function(name) if (is.null(design$transforms[[name]])) name else design$transforms[[name]]$sources
  vary <- unique(unlist(lapply(factors,reads)))
  # A factor such as cut(age - onset, b) takes both columns from one observed row for each level.
  rest <- factors[lengths(lapply(factors,reads))>1L]
  while (length(rest)) {
    together <- rest[1L]
    repeat {
      columns <- unique(unlist(lapply(together,reads)))
      joined <- factors[vapply(factors,function(name) any(reads(name) %in% columns),NA)]
      if (length(joined)==length(together)) break
      together <- joined
    }
    rest <- setdiff(rest,together)
    given <- intersect(columns,names(grid))
    labels <- BayesTools::bt_design_levels(design,data)[together]
    open <- together[!vapply(together,function(name) all(reads(name) %in% given),NA)]
    for (name in given) {
      value <- grid[[name]]
      if (anyNA(value) || is.numeric(value)!=is.numeric(data[[name]]) || is.numeric(value) && any(!is.finite(value))) {
        .fail(paste0("Supply complete ",if (is.numeric(data[[name]])) "finite numeric" else "categorical"," values of ",name," in 'covariates_data'."))
      }
    }
    if (length(given)==length(columns)) next
    # .3 is also the third step of seq(0,1,.1), which is another number.
    equal <- function(x,value) {
      if (!is.numeric(x) || !is.numeric(value)) return(as.character(x)==as.character(value))
      if (any(x==value)) x==value else abs(x-value)<=1e-8*abs(value)
    }
    rows <- lapply(seq_len(nrow(grid)),function(i) {
      same <- Reduce(`&`,lapply(given,function(name) equal(data[[name]],grid[[name]][i])),rep(TRUE,nrow(data)))
      rows <- which(same)[!duplicated(labels[same,,drop=FALSE])]
      if (any(vapply(open,function(name) !all(labels[[name]] %in% labels[[name]][rows]),NA))) {
        .fail(paste0("The data have no row with these values of ",paste(given,collapse=", ")," for each level of ",
                     paste(open,collapse=", "),". Supply all of ",paste(columns,collapse=", ")," in 'covariates_data' or none of them."))
      }
      rows[do.call(order,unname(as.list(labels[rows,,drop=FALSE])))]
    })
    grid <- grid[rep(seq_len(nrow(grid)),lengths(rows)),,drop=FALSE]
    grid[columns] <- data[unlist(rows),columns,drop=FALSE]
  }
  if (length(predictor) && !is.null(design$references[[predictor]]$values)) vary <- union(vary,predictor)
  settings <- function(name) {
    reference <- design$references[[name]]
    if (is.null(reference)) return(design$levels[[name]])
    if (!is.null(reference$values)) return(reference$values)
    sort(unique(unlist(reference$examples[intersect(factors,names(reference$examples))],use.names=FALSE)))
  }
  for (axis in setdiff(vary,names(grid))) {
    values <- settings(axis)
    size <- nrow(grid)
    grid <- grid[rep(seq_len(size),each=length(values)),,drop=FALSE]
    grid[[axis]] <- rep(values,size)
  }
  for (name in setdiff(variables,names(grid))) {
    reference <- design$references[[name]]
    levels <- if (is.null(reference)) design$levels[[name]] else reference$values
    grid[[name]] <- if (!is.null(levels)) levels[1L] else if (is.null(reference)) design$means[[name]] else reference$mean
  }
  # The means of several columns need not give a level of a factor of them.
  for (name in setdiff(names(design$levels),factors)) {
    columns <- reads(name)
    if (length(columns)<2L || any(columns %in% c(vary,names(covariates_data)))) next
    if (!is.na(BayesTools::bt_design_levels(design,grid[1L,,drop=FALSE])[[name]])) next
    grid[columns] <- data[rep(order(BayesTools::bt_design_levels(design,data)[[name]])[1L],nrow(grid)),columns]
  }
  rownames(grid) <- NULL
  grid[variables]
}

# See `.predict_population()` for the model and estimand.
.predict_one <- function(values, weights, type, time, row) {
  bad <- !is.finite(values)
  # Never discard undefined log-logistic means or SDs and renormalize
  # implicitly. The unavailable share is part of the prediction.
  if (any(bad)) {
    tab <- data.frame(Mean=NA_real_,SD=NA_real_,Median=NA_real_,CI_0.025=NA_real_,CI_0.975=NA_real_)
  } else {
    tab <- .estimate_table(matrix(values,ncol=1L,dimnames=list(NULL,type)),weights)[-1L]
  }
  data.frame(row=row,time=time,outcome=type,tab,undefined_mass=sum(exp(weights[bad])),
             row.names=NULL,check.names=FALSE)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior predictions for one selected population
#'
#' Evaluates the time or moment columns of `predict.RoBSA()`.
#'
#' @section Model and estimand of the predicted survival quantity:
#' Given a design row \eqn{x_r} and one model and parameter draw \eqn{j},
#' let \eqn{T_{jr}=\exp(x_r^\top\beta_j)U_j}, with the unit lifetime law
#' of `.score()` for that draw's family and auxiliary. Let \eqn{g_{jr}(t)}
#' be its survival, density, hazard, mean or SD. The last two omit time.
#' The target at each row and time is the posterior distribution of this
#' conditional function under the selected event \eqn{A}.
#' \deqn{P(g_r(t)\le z\mid y,A)\ \simeq\ \sum_j q_j\,1[g_{jr}(t)\le z].}
#' With `samples = NULL`, \eqn{q_j} are the full conditional weights
#' of `survival_samples()`. With `samples = n`, resample whole rows with
#' replacement and give each occurrence weight \eqn{1/n}.
#'
#' @section Derivation:
#' 1. Pass the population, `event`, `samples` and `seed` to
#'    `BayesTools::bt_samples()` once. `BayesTools::bt_sample_info()`
#'    supplies log weights and model indices. Map indices through `x$rows`.
#' 2. With selected coefficients in `draws` and grid matrix `design`,
#'    `eta` is \eqn{B X^\top}. Split row indices by family. Evaluate
#'    `.aft()` at each `eta` with `aux` from the same row, using one
#'    as a placeholder for exponential. Restore occurrence order in `value`.
#' 3. For each column, `.predict_one()` computes the unavailable mass
#'    \deqn{u=\sum_{j:\,g_{jr}(t)\ \mathrm{nonfinite}} \exp(\mathrm{weights}_j).}
#'    After resampling, `undefined_mass` is the nonfinite fraction in that
#'    sample and can be zero despite positive mass in the full population.
#'    Any nonfinite occurrence leaves all summary statistics unavailable.
#'    Otherwise `.estimate_table()` gives the weighted mean, SD and quantiles.
#'    Raw `values` keep every occurrence with time varying fastest.
#'
#' @section What must not change:
#' Average the conditional hazards and SDs themselves. The hazard of the
#' predictive mixture would be \eqn{\sum q_j f_j/\sum q_j S_j}.
#' Its variance would include dispersion of conditional means. Neither
#' operation gives the requested posterior mean of the corresponding function.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-maths.R` and `tests/testthat/test-ensemble.R`.
#'
#' @param x Fitted ensemble.
#' @param grid,design Covariate rows and their fitted design matrix.
#' @param time Evaluation times or a missing placeholder for moments.
#' @param type Conditional function.
#' @param summarize Whether to return posterior summaries.
#' @param event Optional inclusion event or model mask.
#' @param samples,seed Optional resampling size and seed.
#' @return A summary table or aligned draws with grid and row metadata.
#' @noRd
.predict_population <- function(x, grid, design, time, type, summarize, event, samples, seed) {
  sample <- BayesTools::bt_samples(x$population,event=event,n=samples,seed=seed)
  info <- BayesTools::bt_sample_info(sample)
  info$model <- x$rows[info$model]
  info$family <- x$table$family[info$model]
  draws <- as.matrix(sample)
  eta <- draws[,x$plan$design$ids,drop=FALSE] %*% t(design)
  families <- split(seq_len(nrow(draws)),info$family)
  values <- if (!summarize) matrix(NA_real_,nrow(draws),nrow(grid)*length(time))
  result <- vector("list",nrow(grid)*length(time))
  j <- 0L
  for (row in seq_len(nrow(grid))) for (t in time) {
    j <- j+1L
    value <- numeric(nrow(draws))
    for (family in names(families)) {
      index <- families[[family]]
      aux <- if (family=="exp-aft") 1 else draws[index,"aux"]
      value[index] <- .aft(family,type,eta[index,row],aux,t)
    }
    if (summarize) {
      result[[j]] <- .predict_one(value,info$log_weight,type,t,row)
    } else {
      values[,j] <- value
    }
  }
  if (!summarize) {
    out <- list(values=values, rows=info, grid=grid, time=time, outcome=type)
    attr(out,"grid") <- grid
    attr(out,"data") <- grid
    attr(out,"time") <- time
    attr(out,"outcome") <- type
    return(out)
  }
  out <- do.call(rbind,result)
  if (any(out$undefined_mass>0)) {
    .warn("Some survival moments or scores are undefined. Inspect 'undefined_mass' or request the individual predictions.",
          "RoBSA_prediction_warning")
  }
  attr(out,"grid") <- grid
  attr(out,"data") <- grid
  attr(out,"time") <- time
  attr(out,"outcome") <- type
  out
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prediction grid and conditioning population
#'
#' Selects rows and models for `.predict_population()` and prediction plots.
#'
#' @section Model and estimand of prediction at specified covariates:
#' For an AFT regression with fitted predictor map \eqn{x(c)}, evaluate
#' the posterior law of a conditional lifetime function at fixed covariates
#' \eqn{c}. Condition on the requested term alternative \eqn{A} or use
#' all models. Separate predictions further condition on each model in
#' \eqn{A}. Missing grid settings use observed numeric means and first
#' factor levels.
#'
#' @section Derivation:
#' 1. `.prediction_event()` takes `predictor` when `conditional` is true
#'    or uses the explicit term label. `.prediction_grid()` takes complete
#'    `new_data` or crosses supplied covariate rows with every unspecified
#'    factor of the requested predictor, then fills remaining defaults.
#' 2. Pass the fitted design and grid to `BayesTools::bt_design_at()`
#'    for `X`. This reuses the fitted levels, contrasts and scaling.
#'    The grid has the data columns `design$inputs`, from which terms such as
#'    `log(x)` are evaluated.
#' 3. Call `.predict_population()` for the event, or restrict `models` by
#'    inclusion and use one mask \eqn{1[M=i]} per eligible model. With
#'    resampling, pass the saved fit seed.
#'
#' @section What must not change:
#' A grid specifies where to predict. It does not reweight models or
#' average over the empirical distribution of covariates.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-event-targets.R` and `tests/testthat/test-maths.R`.
#'
#' @param object A fitted survival ensemble.
#' @param time Times for curves.
#' @param new_data Complete covariate rows.
#' @param predictor,covariates_data Term and partial grid settings.
#' @param type Survival, hazard, density, mean or SD.
#' @param summarize,averaged Whether to summarize and whether to pool models.
#' @param conditional Inclusion flag or explicit event term.
#' @param samples Optional resampling size for draws or summaries.
#' @param ... Reserved.
#' @return Posterior predictions pooled or split by model.
#' @name predict.RoBSA
#' @noRd
NULL

#' Predict survival quantities for new observations
#'
#' Evaluate each row of `new_data` or construct a prediction grid from
#' `predictor` and `covariates_data`. Within a prediction, each selected
#' posterior row supplies every quantity at all times and grid points.
#'
#' @param object A [RoBSA()] fit saved with `save = "all"`.
#' @param time Vector of finite nonnegative times for survival, hazard
#'   or density, in the units of the fitted response. Omit for a mean or
#'   standard deviation.
#' @param new_data Nonempty data frame supplying every predictor in the
#'   original units. These rows replace automatic grid construction, even
#'   when conditioning. Use known factor levels. Do not combine with
#'   `covariates_data`.
#' @param predictor Predictor name or formula term. Vary its factors over
#'   all fitted levels unless specified in `covariates_data`. A factor such as
#'   `cut(x, c(0, 1, 5))` varies over one observed `x` for each level.
#'   A factor of several columns takes them from the same observed row, one
#'   that also matches the columns given in `covariates_data`. A number
#'   matches an equal one, or else those that differ by rounding, and the
#'   prediction uses the value of the data.
#' @param covariates_data Data frame of covariate settings. Supply numeric
#'   predictor values here to vary a continuous predictor. Unspecified
#'   covariates default to the first factor level or observed numeric mean.
#'   If these means give no level of a factor of several columns, these columns
#'   come from an observed row.
#'   Each supplied row is crossed with the unspecified levels of the
#'   selected factors. With no settings or predictor, the grid has one row.
#' @param type One of `"survival"` (default), `"hazard"`, `"density"`,
#'   `"mean"` or `"sd"`. Survival is the probability of surviving beyond
#'   `time`. Hazard and density are per unit time. The last two describe
#'   survival time in the original response units.
#' @param summarize Return weighted summaries or, if `FALSE`, individual draws.
#' @param averaged Combine models using posterior probabilities. Set to
#'   `FALSE` for separate results by active model. `conditional` restricts
#'   both.
#' @param conditional Use `FALSE` for all active models. Use `TRUE` only when
#'   `predictor` names a formula term, to condition on the alternative of that
#'   term. Alternatively, supply a term label. With `~ g:x` and a factor `g`,
#'   `predictor = "g"` and `conditional = "g:x"` vary `g` and condition on the
#'   interaction. An always included term keeps all active models. The selected
#'   event must have positive mass.
#' @param samples Optional positive integer number of joint rows to resample with
#'   replacement, per model if `averaged = FALSE`. Resampling uses the fit
#'   seed when set and gives each selected occurrence equal weight.
#'   By default evaluate all rows with their posterior weights.
#' @param ... Reserved. Additional arguments are rejected.
#'
#' @details
#' Predictions describe a new observation at the specified covariates.
#' Supply unscaled inputs even when the fit standardized predictors, and the
#' original variable for a transformed predictor, such as `x` for `log(x)`.
#'
#' Each draw gives the requested function of its fitted survival distribution.
#' For example, with `type = "sd"`, `Mean` averages the within-draw survival
#' time SDs and `SD` measures posterior uncertainty in those SDs. Likewise,
#' the mean hazard averages the draw-specific hazards. It can differ from
#' the ratio of the averaged density to the averaged survival probability.
#'
#' Model weights are proportional to effective prior probability times
#' marginal likelihood within the selected population. A nonfinite value,
#' including an undefined log-logistic moment, makes all five summary
#' statistics unavailable for that row and time. `undefined_mass` sums
#' the affected weights among the evaluated draws. A positive value
#' triggers a `RoBSA_prediction_warning`. Very small weights can round to
#' zero. If the statistics are missing with zero reported mass, inspect
#' `values` and `rows$log_weight` with `summarize = FALSE`.
#'
#' Conditioning on a term with no active alternative raises `bt_empty_event`
#' for averaged predictions and `RoBSA_input_error` for separate results.
#'
#' @returns A data frame with `row`, `time`, `outcome`, `Mean`, `SD`, `Median`,
#'   `CI_0.025`, `CI_0.975` and `undefined_mass`. Each `row` indexes the grid.
#'   The intervals use the pointwise 2.5 and 97.5 percent posterior quantiles.
#'   For survival time moments, `time` is `NA`.
#'
#'   With `summarize = FALSE`, a list with `values`, `rows`, `grid`, `time`
#'   and `outcome`. The matrix has one row per draw and one column per
#'   prediction, with time varying fastest. The `rows` data frame records
#'   `chain`, `iteration`, `source`, `occurrence`, original `model` number,
#'   `log_weight` and `family`.
#'
#'   With `averaged = FALSE`, the result is a list of these tables or draw
#'   lists named by model number. Each element also has `model` and
#'   `distribution` attributes. All forms carry the prediction settings
#'   as attributes `grid` (also `data`), `time` and `outcome`.
#' @seealso [plot_prediction()], [survival_samples()]
predict.RoBSA <- function(object,time=NULL,new_data=NULL,predictor=NULL,covariates_data=NULL,
                          type=c("survival","hazard","density","mean","sd"),
                          summarize=TRUE,averaged=TRUE,conditional=FALSE,
                          samples=NULL,...) {
  .require_fit(object,"prediction")
  .check_evidence(object)
  .no_dots(...)
  .flag(summarize,"summarize")
  .flag(averaged,"averaged")
  event <- .prediction_event(object$plan,predictor,conditional)
  if (identical(type, c("survival","hazard","density","mean","sd"))) type <- "survival"
  if (!is.character(type) || length(type)!=1L || !type %in% c("survival","hazard","density","mean","sd")) {
    .fail("Choose survival, hazard, density, mean or sd.")
  }
  if (type %in% c("mean","sd")) {
    if (!is.null(time)) .fail("Omit 'time' for a survival moment.")
    time <- NA_real_
  } else if (!is.numeric(time) || !length(time) || !is.null(dim(time)) || any(!is.finite(time) | time<0)) {
    .fail("Specify one or more finite nonnegative times.")
  }
  if (!is.null(samples)) samples <- .count(samples,"samples")
  spec <- object$plan
  grid <- .prediction_grid(spec$design,new_data,predictor,covariates_data,spec$data)
  X <- BayesTools::bt_design_at(spec$design,grid)
  seed <- if (!is.null(samples)) object$controls$seed
  evaluate <- function(event) .predict_population(object,grid,X,time,type,summarize,event,samples,seed)
  if (averaged) return(evaluate(event))
  models <- object$rows
  if (!is.null(event)) models <- models[spec$grid$included[models,event]]
  if (!length(models)) .fail("No model is active under the requested inclusion event.")
  index <- object$rows[BayesTools::bt_sample_info(object$population)$model]
  parts <- setNames(lapply(models,function(i) {
    el <- evaluate(index==i)
    attr(el,"model") <- i
    attr(el,"distribution") <- object$table$family[i]
    el
  }), models)
  attr(parts,"grid") <- grid
  attr(parts,"data") <- grid
  attr(parts,"time") <- time
  attr(parts,"outcome") <- type
  parts
}
