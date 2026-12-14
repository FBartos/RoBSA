bt_prepare_plot.RoBSA <- function(object, ...) prepare_survival_plot(object, ...)
bt_draw_plot.RoBSA_plot <- function(data, plot_type = "base", ...) {
  draw_survival_plot(data, plot_type = plot_type, ...)
}
