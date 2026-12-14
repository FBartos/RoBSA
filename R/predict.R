.prediction_grid <- function(design,new_data,predictor,covariates_data) {
  variables <- design$variables
  if (!is.null(predictor) && (!is.character(predictor) || length(predictor)!=1L ||
      !predictor %in% variables)) .fail("Specify an observed predictor name.")
  if (!is.null(new_data)) {
    if (!is.null(covariates_data) || !is.null(predictor) || !is.data.frame(new_data) ||
        nrow(new_data)==0L || !all(variables %in% names(new_data))) {
      .fail("Supply a complete 'new_data' frame alone or specify 'predictor' and 'covariates_data'.")
    }
    return(new_data[variables])
  }
  grid <- covariates_data
  if (is.null(grid)) grid <- data.frame(row.names=1L)
  if (!is.data.frame(grid) || !nrow(grid) || any(!names(grid) %in% variables) ||
      any(names(grid) %in% predictor)) .fail("Specify a nonempty frame of known covariates.")
  if (!is.null(predictor) && !is.null(design$levels[[predictor]])) {
    values <- design$levels[[predictor]]
    size <- nrow(grid)
    grid <- grid[rep(seq_len(size),each=length(values)),,drop=FALSE]
    grid[[predictor]] <- rep(values,size)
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
    tab <- data.frame(mean=NA_real_,sd=NA_real_,q0.025=NA_real_,q0.5=NA_real_,q0.975=NA_real_)
  } else {
    tab <- .summarize_values(matrix(values,ncol=1L,dimnames=list(NULL,type)),weights,c(.025,.5,.975))
    tab$parameter <- NULL
  }
  data.frame(row=row,time=time,outcome=type,tab,undefined_mass=sum(exp(weights[bad])),row.names=NULL)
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
    return(list(values=values, rows=info, grid=grid, time=time, outcome=type))
  }
  out <- do.call(rbind,result)
  if (any(out$undefined_mass>0)) {
    .warn("Some survival moments or scores are undefined. Inspect 'undefined_mass' or request the individual predictions.",
          "RoBSA_prediction_warning")
  }
  attr(out,"grid") <- grid
  out
}

predict.RoBSA <- function(object,time=NULL,new_data=NULL,predictor=NULL,covariates_data=NULL,
                          type="survival",summarize=TRUE,averaged=TRUE,conditional=FALSE,
                          samples=NULL,...) {
  .require_fit(object,"prediction")
  .check_evidence(object)
  .no_dots(...)
  .flag(summarize,"summarize")
  .flag(averaged,"averaged")
  .flag(conditional,"conditional")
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
  if (conditional && (is.null(predictor) || !predictor %in% names(spec$choices))) {
    .fail("Name the predictor to condition on.")
  }
  seed <- if (!is.null(samples)) object$controls$seed
  evaluate <- function(event) .predict_population(object,grid,X,time,type,summarize,event,samples,seed)
  if (averaged) return(evaluate(if (conditional) predictor))
  models <- object$rows
  if (conditional) models <- models[spec$grid$included[models,predictor]]
  if (!length(models)) .fail("No model is active under the requested inclusion event.")
  index <- object$rows[BayesTools::bt_sample_info(object$population)$model]
  setNames(lapply(models,function(i) evaluate(index==i)),models)
}
