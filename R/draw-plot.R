.normalize_lty <- function(x) {
  valid <- c("blank","solid","dashed","dotted","dotdash","longdash","twodash")
  if (is.numeric(x) && length(x)==1L && is.finite(x) && x==floor(x) && x>=0 && x<=.Machine$integer.max) {
    k <- as.integer(x)
    return(if (k==0L) "blank" else valid[((k - 1L) %% 6L) + 2L])
  }
  if (is.character(x) && length(x)==1L && !is.na(x) &&
      (x %in% valid || grepl("^[1-9A-Fa-f]{2}([1-9A-Fa-f]{2}){0,3}$", x))) {
    return(x)
  }
  .fail("Use a valid line type (nonnegative integer, named line type, or 2-8 digit hex dash pattern).")
}

.check_dots_prior <- function(dots_prior) {
  if (is.null(dots_prior)) return(list())
  if (!is.list(dots_prior)) .fail("Supply 'dots_prior' as a named list.")
  .named(dots_prior, "dots_prior", c("col","lty","lwd","col.fill"))
  if (!is.null(dots_prior$lty)) dots_prior$lty <- .normalize_lty(dots_prior$lty)
  if (!is.null(dots_prior$lwd) && (!is.numeric(dots_prior$lwd) || length(dots_prior$lwd)!=1L ||
      !is.finite(dots_prior$lwd) || dots_prior$lwd<=0)) {
    .fail("Supply a positive finite 'lwd' in 'dots_prior'.")
  }
  dots_prior
}

.diagnostic_type <- function(type) {
  choices <- c("trace","density","autocorrelation")
  if (!is.character(type) || length(type)!=1L || is.na(type)) {
    .fail("Specify a trace, density or autocorrelation diagnostic.")
  }
  if (identical(type, "densities")) type <- "density"
  hit <- pmatch(type, choices)
  if (is.na(hit)) .fail("Specify a trace, density or autocorrelation diagnostic.")
  choices[hit]
}

draw_survival_plot <- function(panel,plot_type="base",dots_prior=NULL,...) {
  if (!inherits(panel,"RoBSA_plot")) .fail("Prepare a survival plot before drawing.")
  dots_prior <- .check_dots_prior(dots_prior)
  if (identical(plot_type,"data")) return(panel)
  tab <- panel$data
  show_title <- !isFALSE(panel$title)
  if (identical(plot_type,"ggplot")) {
    if (!requireNamespace("ggplot2",quietly=TRUE)) .fail("Install ggplot2 or use base graphics.")
    series_levels <- unique(tab$series)
    colors <- setNames(grDevices::hcl.colors(length(series_levels),palette="Dark 3"), series_levels)
    linetypes <- setNames(rep("solid", length(series_levels)), series_levels)
    linewidths <- setNames(rep(0.5, length(series_levels)), series_levels)
    if ("prior" %in% series_levels) {
      if (!is.null(dots_prior$col)) colors["prior"] <- dots_prior$col
      if (!is.null(dots_prior$lty)) linetypes["prior"] <- dots_prior$lty
      if (!is.null(dots_prior$lwd)) linewidths["prior"] <- as.numeric(dots_prior$lwd)
    }
    plot <- ggplot2::ggplot(tab,ggplot2::aes(x=.data$x,y=.data$y,colour=.data$series,
                                             linetype=.data$series,linewidth=.data$series)) +
      ggplot2::facet_wrap(~panel,scales="free") + ggplot2::theme_classic() +
      ggplot2::scale_colour_manual(values=colors) +
      ggplot2::scale_linetype_manual(values=linetypes) +
      ggplot2::scale_linewidth_manual(values=linewidths) +
      ggplot2::labs(colour=NULL,fill=NULL,linetype=NULL,linewidth=NULL,...)
    if (!show_title) plot <- plot + ggplot2::theme(strip.text=ggplot2::element_blank())
    select <- function(kind) tab[tab$kind==kind,,drop=FALSE]
    if (any(tab$kind=="band")) {
      plot <- plot + ggplot2::geom_ribbon(data=select("band"),
        ggplot2::aes(ymin=.data$lower,ymax=.data$upper,fill=.data$series),colour=NA,alpha=.16)
    }
    if (any(tab$kind %in% c("line","band"))) {
      plot <- plot + ggplot2::geom_line(data=tab[tab$kind %in% c("line","band"),,drop=FALSE])
    }
    if (any(tab$kind=="spike")) {
      plot <- plot + ggplot2::geom_segment(data=select("spike"),
        ggplot2::aes(xend=.data$x,yend=.data$y,y=0))
    }
    if (any(tab$kind=="interval")) {
      plot <- plot + ggplot2::geom_pointrange(data=select("interval"),
        ggplot2::aes(ymin=.data$lower,ymax=.data$upper))
    }
    return(plot)
  }
  if (!identical(plot_type,"base")) .fail("Use 'base', 'ggplot' or 'data' for 'plot_type'.")
  for (name in unique(tab$panel)) {
    z <- tab[tab$panel==name,,drop=FALSE]
    yr <- range(c(z$y,z$lower,z$upper,if (any(z$kind=="spike")) 0),finite=TRUE)
    defaults <- list(x=range(z$x),y=yr,type="n",main=if (show_title) name else "",
                     xlab="x",ylab=panel$type,bty="l")
    args <- list(...)
    defaults[names(args)] <- args
    do.call(graphics::plot,defaults)
    groups <- split(z,z$series)
    colors <- setNames(grDevices::hcl.colors(length(groups),palette="Dark 3"), names(groups))
    ltys <- setNames(rep("solid", length(groups)), names(groups))
    lwds <- setNames(rep(2, length(groups)), names(groups))
    if ("prior" %in% names(groups)) {
      if (!is.null(dots_prior$col)) colors["prior"] <- dots_prior$col
      if (!is.null(dots_prior$lty)) ltys["prior"] <- dots_prior$lty
      if (!is.null(dots_prior$lwd)) lwds["prior"] <- as.numeric(dots_prior$lwd)
    }
    for (j in seq_along(groups)) {
      key <- names(groups)[j]
      d <- groups[[j]]
      color <- colors[key]
      lty_j <- ltys[key]
      lwd_j <- lwds[key]
      if (all(d$kind=="band")) {
        fill <- if (key=="prior" && !is.null(dots_prior$col.fill)) dots_prior$col.fill else
          grDevices::adjustcolor(color,alpha.f=.18)
        graphics::polygon(c(d$x,rev(d$x)),c(d$lower,rev(d$upper)),border=NA,col=fill)
      }
      switch(d$kind[1L],
        spike=graphics::segments(d$x,0,d$x,d$y,col=color,lty=lty_j,lwd=lwd_j),
        interval={
          graphics::segments(d$x,d$lower,d$x,d$upper,col=color,lty=lty_j)
          graphics::points(d$x,d$y,pch=19,col=color)
        },
        graphics::lines(d$x,d$y,col=color,lty=lty_j,lwd=lwd_j))
    }
    if (length(groups)>1L) {
      graphics::legend("topright",names(groups),col=colors,lty=ltys,lwd=lwds,bty="n")
    }
  }
  invisible(panel)
}

plot.RoBSA <- function(x,parameter=NULL,conditional=FALSE,plot_type="base",prior=FALSE,dots_prior=NULL,...) {
  panel <- prepare_survival_plot(x,"posterior",parameter,conditional,prior)
  draw_survival_plot(panel,plot_type,dots_prior=dots_prior,...)
}

plot_models.RoBSA <- function(x,parameter=NULL,conditional=FALSE,plot_type="base",
                        order="decreasing",order_by="model",...) {
  panel <- prepare_survival_plot(x,"models",parameter,conditional,order=order,order_by=order_by)
  draw_survival_plot(panel,plot_type,...)
}

plot_prediction <- function(x,type="survival",time_range=NULL,new_data=NULL,predictor=NULL,
                            covariates_data=NULL,conditional=FALSE,plot_type="base",samples=10000L,...) {
  if (!is.character(type) || length(type)!=1L || !type %in% c("survival","density","hazard")) {
    .fail("Specify a survival, density or hazard curve.")
  }
  panel <- prepare_survival_plot(x,if (type=="density") "event_density" else type,
    time_range=time_range,new_data=new_data,predictor=predictor,covariates_data=covariates_data,
    conditional=conditional,samples=samples)
  draw_survival_plot(panel,plot_type,...)
}

plot_survival <- function(x,time_range=NULL,new_data=NULL,predictor=NULL,covariates_data=NULL,
                          conditional=FALSE,plot_type="base",samples=10000L,...) {
  plot_prediction(x,type="survival",time_range=time_range,new_data=new_data,predictor=predictor,
                  covariates_data=covariates_data,conditional=conditional,plot_type=plot_type,
                  samples=samples,...)
}

plot_density <- function(x,time_range=NULL,new_data=NULL,predictor=NULL,covariates_data=NULL,
                         conditional=FALSE,plot_type="base",samples=10000L,...) {
  plot_prediction(x,type="density",time_range=time_range,new_data=new_data,predictor=predictor,
                  covariates_data=covariates_data,conditional=conditional,plot_type=plot_type,
                  samples=samples,...)
}

plot_hazard <- function(x,time_range=NULL,new_data=NULL,predictor=NULL,covariates_data=NULL,
                        conditional=FALSE,plot_type="base",samples=10000L,...) {
  plot_prediction(x,type="hazard",time_range=time_range,new_data=new_data,predictor=predictor,
                  covariates_data=covariates_data,conditional=conditional,plot_type=plot_type,
                  samples=samples,...)
}

diagnostics.RoBSA <- function(fit,parameter=NULL,type="trace",plot_type="base",show_models=NULL,
                              lags=30L,title=is.null(show_models) || length(show_models)>1L,...) {
  type <- .diagnostic_type(type)
  panel <- prepare_survival_plot(fit,type,parameter,show_models=show_models,lags=lags,title=title)
  draw_survival_plot(panel,plot_type,...)
}

diagnostics_trace.RoBSA <- function(fit,parameter=NULL,plot_type="base",show_models=NULL,
                                    title=is.null(show_models) || length(show_models)>1L,...) {
  diagnostics(fit,parameter,"trace",plot_type=plot_type,show_models=show_models,title=title,...)
}

diagnostics_density.RoBSA <- function(fit,parameter=NULL,plot_type="base",show_models=NULL,
                                      title=is.null(show_models) || length(show_models)>1L,...) {
  diagnostics(fit,parameter,"density",plot_type=plot_type,show_models=show_models,title=title,...)
}

diagnostics_autocorrelation.RoBSA <- function(fit,parameter=NULL,plot_type="base",show_models=NULL,
                                              lags=30L,title=is.null(show_models) || length(show_models)>1L,...) {
  diagnostics(fit,parameter,"autocorrelation",plot_type=plot_type,show_models=show_models,
              lags=lags,title=title,...)
}
