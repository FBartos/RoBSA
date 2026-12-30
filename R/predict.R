# The event selects a population. Grid settings choose predictors to
# evaluate and never determine which components belong to that event.
.prediction_event <- function(plan, predictor, conditional) {
  if (isFALSE(conditional)) return(NULL)
  event <- if (isTRUE(conditional)) predictor else conditional
  if (!is.character(event) || length(event)!=1L || !event %in% names(plan$choices)) {
    .fail("Specify an inclusion term with 'conditional' or name a tested predictor.")
  }
  event
}

.prediction_grid <- function(design,new_data,predictor,covariates_data) {
  variables <- design$variables
  terms <- setdiff(unique(design$terms),"intercept")
  if (!is.null(predictor) && (!is.character(predictor) || length(predictor)!=1L ||
      !predictor %in% c(variables,terms))) .fail("Specify an observed predictor or formula term.")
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
  vary <- if (is.null(predictor)) character() else if (predictor %in% variables) {
    intersect(predictor,names(design$levels))
  } else names(design$term_contrast[[predictor]])
  for (axis in setdiff(vary,names(grid))) {
    values <- design$levels[[axis]]
    size <- nrow(grid)
    grid <- grid[rep(seq_len(size),each=length(values)),,drop=FALSE]
    grid[[axis]] <- rep(values,size)
  }
  for (name in setdiff(variables,names(grid))) {
    levels <- design$levels[[name]]
    grid[[name]] <- if (is.null(levels)) design$means[[name]] else levels[1L]
  }
  rownames(grid) <- NULL
  grid[variables]
}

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
#'   all fitted levels unless specified in `covariates_data`.
#' @param covariates_data Data frame of covariate settings. Supply numeric
#'   predictor values here to vary a continuous predictor. Unspecified
#'   covariates default to the first factor level or observed numeric mean.
#'   Each supplied row is crossed with the unspecified levels of the
#'   selected factors. With no settings or predictor, the grid has one row.
#' @param type One of `"survival"` (default), `"hazard"`, `"density"`,
#'   `"mean"` or `"sd"`. Survival is the probability of surviving beyond
#'   `time`. Hazard and density are per unit time. The last two describe
#'   survival time in the original response units.
#' @param summarize Return weighted summaries or, if `FALSE`, individual draws.
#' @param averaged Combine models using posterior probabilities. Set to
#'   `FALSE` for separate results by active model.
#' @param conditional Use `TRUE` to condition on the alternative for
#'   `predictor`, or supply a term label such as `"x:g"` to condition
#'   independently of the prediction grid. This restricts both averaged and
#'   separate results. An always included term keeps all active models,
#'   as does the default `FALSE`. The selected event must have positive mass.
#' @param samples Optional positive integer number of joint rows to resample with
#'   replacement, per model if `averaged = FALSE`. Resampling uses the fit
#'   seed when set and gives each selected occurrence equal weight.
#'   By default evaluate all rows with their posterior weights.
#' @param ... Reserved. Additional arguments are rejected.
#'
#' @details
#' Predictions describe a new observation at the specified covariates.
#' Supply unscaled inputs even when the fit standardized predictors.
#' For prediction, create transformed predictors as named columns before
#' fitting. Inline transformations such as `log(x)` can fit successfully
#' but leave the prediction grid without the original variable.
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
  grid <- .prediction_grid(spec$design,new_data,predictor,covariates_data)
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
