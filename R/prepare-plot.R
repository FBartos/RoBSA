# All renderers consume only this table and its labels. Preparation may
# use an installed model. Drawing never touches a sampler or draw object.
.panel <- function(panel,series,x,y,kind="line",lower=NA_real_,upper=NA_real_) {
  data.frame(panel=panel,series=as.character(series),x=x,y=y,kind=kind,
             lower=lower,upper=upper,row.names=NULL,stringsAsFactors=FALSE)
}

.resolve_plot <- function(x,parameter) {
  design <- x$plan$design
  if (is.null(parameter)) parameter <- c(names(x$plan$choices),"intercept")[1L]
  if (!is.character(parameter) || length(parameter)!=1L || is.na(parameter)) .fail("Specify one parameter.")
  if (parameter=="aux") return(list(ids="aux",per_family=TRUE))
  if (parameter %in% design$ids) {
    index <- match(parameter,design$ids)
  } else index <- which(design$terms==parameter)
  if (!length(index)) .fail("Select a declared coefficient, term, intercept or auxiliary.")
  term <- design$terms[index[1L]]
  list(ids=design$ids[index],event=term,per_family=term=="intercept")
}

.density_data <- function(panel, series, values, mass, atoms) {
  if (anyNA(values) || anyNA(atoms)) .fail("An undefined quantity cannot be drawn as a density.")
  if (sum(mass)<=0) .fail("The requested population has no probability mass.")
  w <- mass/sum(mass)
  result <- list()
  if (any(atoms)) {
    locations <- unique(values[atoms])
    probability <- vapply(locations,function(v) sum(w[atoms & values==v]),0)
    result$spikes <- .panel(paste(panel,"mass"),series,locations,probability,"spike")
  }
  continuous <- !atoms & w>0
  if (any(continuous)) {
    v <- values[continuous]
    weight <- w[continuous]
    if (length(v)<2L || diff(range(v))==0) .fail("A continuous density requires varying posterior draws.")
    # Bandwidth uses the weighted population spread and Kish sample size.
    w <- weight/sum(weight)
    spread <- sqrt(sum(w*(v-sum(w*v))^2))
    curve <- stats::density(v,weights=w,bw=1.06*spread*sum(w^2)^.2)
    result$density <- .panel(paste(panel,"density"),series,curve$x,curve$y*sum(weight))
  }
  do.call(rbind,unname(result))
}

.prior_draws <- function(x,models,id,n) {
  saved <- get0(".Random.seed",envir=globalenv(),inherits=FALSE)
  on.exit(if (is.null(saved)) {
    if (exists(".Random.seed",envir=globalenv(),inherits=FALSE)) rm(".Random.seed",envir=globalenv())
  } else assign(".Random.seed",saved,envir=globalenv()))
  set.seed(if (is.null(x$controls$seed)) 1L else x$controls$seed)
  pieces <- lapply(models,function(i) {
    model <- x$plan$models[[i]]
    law <- model$priors[[id]]
    point <- is.null(law) || law$distribution=="point"
    draws <- if (is.null(law)) 0 else if (point) law$parameters$location else if (inherits(law,"structured_law")) {
      full <- BayesTools::bt_structured_rng(model$design,model$priors[model$design$ids],n)
      as.matrix(full)[,id]
    } else BayesTools::bt_rng(law,n)
    data.frame(value=draws,atom=point,weight=x$table$effective_prior[i]/length(draws))
  })
  do.call(rbind,pieces)
}

.posterior_data <- function(x,parameter,conditional,prior) {
  target <- .resolve_plot(x,parameter)
  if (conditional && target$per_family) .fail("Condition on a predictor term.")
  event <- if (conditional) target$event
  joint <- survival_samples(x,event)
  rows <- BayesTools::bt_sample_info(joint)
  models <- x$rows[rows$model]
  draws <- as.matrix(joint)
  atoms <- BayesTools::bt_sample_masks(joint)$atom
  groups <- if (target$per_family) x$table$family[models] else rep("ensemble",length(models))
  result <- list()
  for (group in unique(groups)) {
    if (group=="exp-aft" && identical(target$ids,"aux")) next
    index <- which(groups==group)
    mass <- rows$log_weight[index]
    for (id in target$ids) {
      key <- paste(group,id)
      result[[key]] <- .density_data(key,"posterior",draws[index,id],exp(mass-max(mass)),atoms[index,id])
      if (prior) {
        sample <- .prior_draws(x,unique(models[index]),id,2000L)
        result[[paste(key,"prior")]] <- .density_data(key,"prior",sample$value,sample$weight,sample$atom)
      }
    }
  }
  do.call(rbind,unname(result))
}

.model_plot_data <- function(x,parameter,conditional,order,order_by) {
  target <- .resolve_plot(x,parameter)
  if (conditional && target$per_family) .fail("Condition on a predictor term.")
  if (!order_by %in% c("model","estimate","probability","BF") ||
      !order %in% c("increasing","decreasing")) .fail("Unknown model order or sorting key.")
  rows <- x$rows
  if (conditional) rows <- rows[x$plan$grid$included[rows,target$event]]
  values <- .individual(x)
  result <- list()
  for (id in target$ids) {
    index <- rows
    if (id=="aux") index <- index[x$table$family[index]!="exp-aft"]
    if (!length(index)) next
    records <- values[values$parameter==id,,drop=FALSE]
    data <- records[match(index,records$model),,drop=FALSE]
    # The term may have been added to an ensemble by update().
    missing <- is.na(data$model)
    data[missing,c("mean","q0.025","q0.975")] <- 0
    # A rare family's probability can round to zero in the full model
    # table. Normalize the original log masses on the selected set.
    mass <- log(x$table$effective_prior[index]) + x$table$logml[index]
    weight <- exp(mass - max(mass))
    weight <- weight/sum(weight)
    key <- switch(order_by, model=index,estimate=data$mean,probability=weight,BF=x$table$logml[index])
    rank <- base::order(key,decreasing=order=="decreasing")
    panel <- if (target$per_family) paste(x$table$family[index],id) else id
    tab <- .panel(panel,"model",match(seq_along(index),rank),data$mean,"interval",data$q0.025,data$q0.975)
    tab$model <- index
    tab$probability <- weight
    result[[id]] <- tab[rank,,drop=FALSE]
  }
  do.call(rbind,unname(result))
}

.diagnostic_data <- function(x,parameter,kind,show_models,lags) {
  target <- .resolve_plot(x,parameter)
  models <- if (is.null(show_models)) seq_len(nrow(x$table)) else show_models
  if (!is.numeric(models) || !length(models) || anyDuplicated(models) ||
      !all(models %in% seq_along(x$components))) .fail("Select valid model indices.")
  result <- list()
  for (i in models) {
    fit <- x$components[[i]]$fit
    if (is.null(fit)) next
    draws <- as.matrix(fit$population)
    info <- BayesTools::bt_sample_info(fit$population)
    for (id in intersect(target$ids,colnames(draws))) {
      if (fit$model$priors[[id]]$distribution=="point") next
      for (index in split(seq_len(nrow(draws)),info$chain)) {
        y <- draws[index,id]
        panel <- paste("Model",i,id)
        label <- paste("Chain",info$chain[index[1L]])
        line <- switch(kind,
          trace=.panel(panel,label,info$iteration[index],y),
          density=.density_data(panel,label,y,rep(1,length(y)),rep(FALSE,length(y))),
          autocorrelation={
            if (stats::var(y)==0) .fail("Autocorrelation is undefined for a constant chain.")
            a <- stats::acf(y,lag.max=.count(lags,"lags"),plot=FALSE)
            .panel(panel,label,as.vector(a$lag),as.vector(a$acf))
          })
        result[[length(result)+1L]] <- line
      }
    }
  }
  do.call(rbind,result)
}

prepare_survival_plot <- function(x, type="posterior", parameter=NULL, conditional=FALSE, prior=FALSE,
                                  show_models=NULL,lags=30L,order="decreasing",order_by="model",
                                  time_range=NULL,new_data=NULL,predictor=NULL,covariates_data=NULL,
                                  samples=10000L,title=TRUE) {
  .require_fit(x,"plots")
  if (!is.character(type) || length(type)!=1L || !type %in%
      c("posterior","models","trace","density","autocorrelation","survival","hazard","event_density")) {
    .fail("Unknown survival or diagnostic plot.")
  }
  if (!type %in% c("survival","hazard","event_density")) .flag(conditional,"conditional")
  .flag(prior,"prior")
  title <- .flag(title,"title")
  grid <- NULL
  if (type %in% c("trace","density","autocorrelation")) {
    data <- .diagnostic_data(x,parameter,type,show_models,lags)
  } else {
    .check_evidence(x)
    data <- switch(type,
      posterior=.posterior_data(x,parameter,conditional,prior),
      models=.model_plot_data(x,parameter,conditional,order,order_by),
      {
        if (is.null(time_range)) time_range <- c(0,max(x$plan$outcomes$time,x$plan$outcomes$end))
        if (!is.numeric(time_range) || length(time_range)!=2L || any(!is.finite(time_range)) ||
            time_range[1L]<0 || diff(time_range)<=0) .fail("Use two increasing, nonnegative time limits.")
        curve <- if (type=="event_density") "density" else type
        time <- seq(time_range[1L],time_range[2L],length.out=101L)
        if (time[1L]==0 && curve!="survival") time <- time[-1L]
        z <- predict(x,time,new_data,predictor,covariates_data,type=curve,conditional=conditional,samples=samples)
        grid <- attr(z,"grid")
        .panel(curve,paste("Row",z$row),z$time,z$mean,"band",z$q0.025,z$q0.975)
      })
  }
  if (is.null(data) || !nrow(data)) .fail("No defined sampled quantities are available for this plot.")
  if (any(!is.finite(data$x) | !is.finite(data$y))) .fail("Plot unavailable for nonfinite coordinates.")
  structure(list(type=type,data=data,grid=grid,title=title),class="RoBSA_plot")
}
