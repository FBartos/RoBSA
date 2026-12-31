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
#' `tests/testthat/test-maths-s1.R` and `tests/testthat/test-ensemble.R`.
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
#'    The grid uses `design$variables`, so a term such as `log(x)` can
#'    cause rejection of raw `x` or leave the design without that input.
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
#' `tests/testthat/test-event-targets.R` and `tests/testthat/test-maths-s1.R`.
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
#' @noRd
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
