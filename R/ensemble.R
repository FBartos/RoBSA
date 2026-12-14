# Bind every selected occurrence to one complete joint row. The columns
# omitted by a nested model are fixed zero effects. An exponential model
# has no shape coordinate, represented by an explicit undefined mask.
.source <- function(component, model, plan, i, events) {
  ids <- c(plan$design$ids, "aux")
  if (component$status=="exact") {
    value <- matrix(component$values,1L,dimnames=list(NULL,names(component$values)))
    atoms <- matrix(TRUE,1L,ncol(value),dimnames=dimnames(value))
    by_chain <- list(1L)
    generation <- 0L
  } else {
    x <- component$fit$population
    value <- as.matrix(x)
    atoms <- BayesTools::bt_sample_masks(x)$atom
    info <- BayesTools::bt_sample_info(x)
    by_chain <- split(seq_len(nrow(value)),info$chain)
    generation <- component$fit$generation
  }
  keep <- intersect(ids,colnames(value))
  values <- matrix(0,nrow(value),length(ids),dimnames=list(NULL,ids))
  fixed <- matrix(TRUE,nrow(values),ncol(values),dimnames=dimnames(values))
  values[,keep] <- value[,keep,drop=FALSE]
  fixed[,keep] <- atoms[,keep,drop=FALSE]
  if (plan$grid$family[i]=="exp-aft") {
    values[,"aux"] <- NA_real_
    fixed[,"aux"] <- NA
  }
  columns <- events[rep(i,nrow(value)),,drop=FALSE]
  chains <- lapply(by_chain,function(index) {
    z <- values[index,,drop=FALSE]
    if (component$status=="sampled") {
      iteration <- info$iteration[index]
      attr(z,"mcpar") <- c(iteration[1L],iteration[length(index)],component$fit$execution$thin)
    }
    z
  })
  BayesTools::bt_draws(chains, events=columns, atoms=fixed, defined=!is.na(values), generation=generation)
}

.inference <- function(grid,prior,logml) {
  events <- .events(grid)
  active <- which(prior>0)
  logsum <- function(x) max(x)+log(sum(exp(x-max(x))))
  report <- function(label) {
    on <- active[events[active,label]]
    off <- setdiff(active,on)
    p <- sum(prior[on])
    if (!length(on) || !length(off)) {
      post <- p
      bf <- NA_real_
    } else {
      # Evaluate both odds in log space even when a displayed probability
      # rounds to one. Unselected models contribute no spurious evidence.
      weighted <- log(prior) + logml
      log_odds <- logsum(weighted[on]) - logsum(weighted[off])
      post <- stats::plogis(log_odds)
      bf <- log_odds - log(p) + log(sum(prior[off]))
    }
    data.frame(component=if (startsWith(label,"family:")) "family" else "predictor",
               parameter=sub("^family:","",label), prior_prob=p, post_prob=post, log_BF=bf)
  }
  do.call(rbind,lapply(colnames(events),report))
}

.model_diagnostics <- function(components) {
  output <- lapply(seq_along(components), function(i) {
    table <- components[[i]]$diagnostics
    if (is.null(table)) return(NULL)
    data.frame(model=i,table,row.names=NULL)
  })
  if (!any(lengths(output))) return(data.frame(model=integer(),parameter=character(),
    R_hat=numeric(),ESS=numeric(),error=numeric(),SD_error=numeric()))
  do.call(rbind,output)
}

.bind_ensemble <- function(plan, components, control) {
  table <- .grid_table(plan$grid)
  table$status <- vapply(components,"[[","","status")
  table$logml <- vapply(components,"[[",0,"logml")
  table$mcse_logml <- vapply(components,function(z) {
    if (z$status=="exact") 0 else if (z$status=="sampled") z$evidence$bridge$mcse_logml else NA_real_
  },0)
  table$status[table$prior_prob==0] <- "excluded"
  table$issue <- vapply(components,function(z) if (is.null(z$issue)) NA_character_ else z$issue,"")
  prior <- table$prior_prob
  failed <- table$status=="failed"
  if (any(failed) && isTRUE(control$convergence_checks$remove_failed)) {
    prior[failed] <- 0
    if (sum(prior)>0) prior <- prior/sum(prior)
  }
  table$effective_prior <- prior
  inference <- population <- NULL
  table$post_prob <- ifelse(prior==0,0,NA_real_)
  rows <- which(prior>0)
  if (length(rows) && !any(failed[rows])) {
    table$post_prob <- BayesTools::bt_model_weights(table$logml,prior,table$status)
    inference <- .inference(plan$grid,prior,table$logml)
    events <- .events(plan$grid)
    blocks <- lapply(rows,function(i) .source(components[[i]],plan$models[[i]],plan,i,events))
    names(blocks) <- as.character(rows)
    population <- BayesTools::bt_ensemble(blocks,log(prior[rows])+table$logml[rows])
  }
  diagnostics <- .model_diagnostics(components)
  details <- list(schema=2L,table=table,inference=inference,diagnostics=diagnostics,
                  controls=control, rows=rows)
  full <- c(details,list(components=components,plan=plan,population=population,
                 capabilities=c("prediction","samples","update","plots")))
  fit <- BayesTools::bt_record("RoBSA",full)
  if (control$save=="all") return(fit)

  # The compact contract retains precomputed summaries and diagnostics,
  # with neither model chains nor bridge arrays held via closures.
  retained <- if (!is.null(inference)) list(
    estimates=.estimates(fit,FALSE), conditional=.estimates(fit,TRUE),
    individual=.individual(fit))
  BayesTools::bt_record("RoBSA", c(details,list(retained=retained,capabilities=character())))
}

# A character condition names a tested term, or one family prefixed by
# 'family:'. The occurrence model column refers to rows in x$rows.
survival_samples <- function(x, event=NULL, n=NULL, seed=NULL) {
  .require_fit(x,"samples")
  .check_evidence(x)
  if (!is.null(event) && (!is.character(event) || length(event)!=1L ||
      !event %in% colnames(.events(x$plan$grid)))) .fail("Specify an inclusion event or a 'family:' event.")
  BayesTools::bt_samples(x$population, event=event,n=n,seed=seed)
}

.summarize_values <- function(values, weights, probs) {
  if (any(!is.finite(values))) .fail("Summary requires finite values for every draw.", "RoBSA_undefined")
  BayesTools::bt_summary(BayesTools::bt_draws(values,log_weights=weights),probs)
}

.estimates <- function(x, conditional, probs=c(.025,.5,.975), exponentiate=FALSE, transform=TRUE) {
  design <- x$plan$design
  result <- list()
  one <- function(ids, component, event=NULL, term=NULL) {
    v <- BayesTools::bt_samples(x$population, ids, event)
    block <- as.matrix(v)
    if (!is.null(term) && transform && any(design$variables[design$columns[match(term,design$terms),]>0] %in%
                                             names(design$levels))) {
      grid <- BayesTools::bt_grid(design,term)
      # A numeric-by-factor interaction is the slope per design unit.
      # Use the value one on numeric axes, retaining only factor levels.
      for (axis in intersect(design$variables,names(design$scale))) {
        grid[[axis]] <- design$center[[axis]]+design$scale[[axis]]
      }
      grid <- unique(grid)
      basis <- BayesTools::bt_design_at(design,grid)[,ids,drop=FALSE]
      block <- block %*% t(basis)
      # The term's contrast axes carry the declared interaction order,
      # which can differ from the global grid's column order.
      axes <- names(design$term_contrast[[term]])
      labels <- do.call(paste,c(lapply(grid[axes],as.character),list(sep=":")))
      colnames(block) <- paste0(term,"[",labels,"]")
    }
    if (exponentiate) {
      change <- colnames(block)!="aux"
      block[,change] <- exp(block[,change,drop=FALSE])
    }
    tab <- .summarize_values(block,BayesTools::bt_sample_info(v)$log_weight,probs)
    data.frame(component=component,tab,row.names=NULL)
  }
  terms <- setdiff(unique(design$terms),"intercept")
  for (term in terms) {
    event <- if (conditional) term
    if (conditional && !any(x$plan$grid$included[x$rows,term])) next
    result[[term]] <- one(design$ids[design$terms==term],"predictor",event,term)
  }
  for (family in unique(x$table$family[x$rows])) {
    ids <- c("mu_intercept",if (family!="exp-aft") "aux")
    result[[paste0("family:",family)]] <- one(ids,family,paste0("family:",family))
  }
  do.call(rbind,unname(result))
}

.individual <- function(x, probs=c(.025,.5,.975)) {
  do.call(rbind,lapply(x$rows,function(i) {
    component <- x$components[[i]]
    sample <- if (component$status=="exact") {
      BayesTools::bt_draws(matrix(numeric(),1L,0L),constants=component$values)
    } else component$fit$population
    values <- BayesTools::bt_samples(sample,names(x$plan$models[[i]]$priors))
    data.frame(model=i,family=x$table$family[i],BayesTools::bt_summary(values,probs),row.names=NULL)
  }))
}

summary.RoBSA <- function(object, type="ensemble", conditional=FALSE, exp=FALSE,
                          probs=c(.025,.5,.975), logBF=FALSE, BF01=FALSE,
                          transform_factors=TRUE, ...) {
  .require_fit(object)
  .no_dots(...)
  if (identical(type,"models")) return(object$table)
  if (identical(type,"diagnostics")) return(object$diagnostics)
  if (!is.character(type) || length(type)!=1L || !type %in% c("ensemble","individual")) {
    .fail("Use 'ensemble', 'individual', 'models' or 'diagnostics' as the summary type.")
  }
  .check_evidence(object)
  conditional <- .flag(conditional,"conditional")
  exp <- .flag(exp,"exp")
  transform_factors <- .flag(transform_factors,"transform_factors")
  compact <- object$controls$save=="min"
  if (compact && (exp || !transform_factors || !identical(probs,c(.025,.5,.975)))) {
    .fail("Compact storage only retains the default estimate summaries.", "RoBSA_storage_error")
  }
  if (type=="individual") {
    if (exp || conditional) .fail("Use 'type = \"ensemble\"' for transformations or conditioning.")
    return(if (compact) object$retained$individual else .individual(object,probs))
  }
  estimates <- if (compact) object$retained$estimates else .estimates(object,FALSE,probs,exp,transform_factors)
  given <- if (conditional) {
    if (compact) object$retained$conditional else .estimates(object,TRUE,probs,exp,transform_factors)
  }
  inference <- object$inference
  if (.flag(BF01,"BF01")) inference$log_BF <- -inference$log_BF
  key <- if (BF01) "BF01" else "BF10"
  if (.flag(logBF,"logBF")) {
    names(inference)[names(inference)=="log_BF"] <- paste0("log_",key)
  } else {
    inference[[key]] <- base::exp(inference$log_BF)
    inference$log_BF <- NULL
  }
  structure(list(inference=inference, estimates=estimates, conditional=given), class="summary.RoBSA")
}

as.data.frame.summary.RoBSA <- function(x, row.names=NULL, optional=FALSE, stringsAsFactors=FALSE, ...) {
  .no_dots(...)
  fields <- unique(unlist(lapply(x,names)))
  tables <- lapply(names(x),function(key) {
    z <- x[[key]]
    if (is.null(z)) return(NULL)
    z[setdiff(fields,names(z))] <- NA_real_
    data.frame(section=key,z[fields],row.names=NULL)
  })
  do.call(rbind,tables)
}

as.data.frame.RoBSA <- function(x, row.names=NULL, optional=FALSE, stringsAsFactors=FALSE, ...) {
  .require_fit(x)
  .no_dots(...)
  x$table
}

print.summary.RoBSA <- function(x, ...) {
  for (key in names(x)) if (!is.null(x[[key]])) {
    cat(key,"\n")
    print(x[[key]],row.names=FALSE,...)
  }
  invisible(x)
}

print.RoBSA <- function(x, ...) {
  .require_fit(x)
  cat("Robust Bayesian survival analysis\n")
  print(x$table,row.names=FALSE,...)
  invisible(x)
}

check_RoBSA <- function(fit) {
  .require_fit(fit)
  list(models=fit$table,diagnostics=fit$diagnostics,capabilities=fit$capabilities)
}
