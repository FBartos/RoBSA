draw_survival_plot <- function(panel,plot_type="base",...) {
  if (!inherits(panel,"RoBSA_plot")) .fail("Prepare a survival plot before drawing.")
  if (identical(plot_type,"data")) return(panel)
  tab <- panel$data
  if (identical(plot_type,"ggplot")) {
    if (!requireNamespace("ggplot2",quietly=TRUE)) .fail("Install ggplot2 or use base graphics.")
    plot <- ggplot2::ggplot(tab,ggplot2::aes(x=.data$x,y=.data$y,colour=.data$series)) +
      ggplot2::facet_wrap(~panel,scales="free") + ggplot2::theme_classic() +
      ggplot2::labs(colour=NULL,fill=NULL,...)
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
    defaults <- list(x=range(z$x),y=yr,type="n",main=name,xlab="x",ylab=panel$type,bty="l")
    args <- list(...)
    defaults[names(args)] <- args
    do.call(graphics::plot,defaults)
    groups <- split(z,z$series)
    colors <- grDevices::hcl.colors(length(groups),palette="Dark 3")
    for (j in seq_along(groups)) {
      d <- groups[[j]]
      color <- colors[j]
      if (all(d$kind=="band")) {
        graphics::polygon(c(d$x,rev(d$x)),c(d$lower,rev(d$upper)),border=NA,
                          col=grDevices::adjustcolor(color,alpha.f=.18))
      }
      switch(d$kind[1L],
        spike=graphics::segments(d$x,0,d$x,d$y,col=color,lwd=2),
        interval={
          graphics::segments(d$x,d$lower,d$x,d$upper,col=color)
          graphics::points(d$x,d$y,pch=19,col=color)
        },
        graphics::lines(d$x,d$y,col=color,lwd=2))
    }
    if (length(groups)>1L) graphics::legend("topright",names(groups),col=colors,lwd=2,bty="n")
  }
  invisible(panel)
}

plot.RoBSA <- function(x,parameter=NULL,conditional=FALSE,plot_type="base",prior=FALSE,...) {
  panel <- prepare_survival_plot(x,"posterior",parameter,conditional,prior)
  draw_survival_plot(panel,plot_type,...)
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

plot_survival <- function(x,...) plot_prediction(x,"survival",...)
plot_density <- function(x,...) plot_prediction(x,"density",...)
plot_hazard <- function(x,...) plot_prediction(x,"hazard",...)

diagnostics.RoBSA <- function(fit,parameter=NULL,type="trace",plot_type="base",show_models=NULL,lags=30L,...) {
  if (!is.character(type) || length(type)!=1L || !type %in% c("trace","density","autocorrelation")) {
    .fail("Specify a trace, density or autocorrelation diagnostic.")
  }
  panel <- prepare_survival_plot(fit,type,parameter,show_models=show_models,lags=lags)
  draw_survival_plot(panel,plot_type,...)
}

diagnostics_trace.RoBSA <- function(fit,parameter=NULL,...) diagnostics(fit,parameter,"trace",...)
diagnostics_density.RoBSA <- function(fit,parameter=NULL,...) diagnostics(fit,parameter,"density",...)
diagnostics_autocorrelation.RoBSA <- function(fit,parameter=NULL,...) diagnostics(fit,parameter,"autocorrelation",...)
