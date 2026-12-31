.module_build <- rjags::pkg.compile.flags("ALL")

#' Robust Bayesian survival analysis
#'
#' Fit and compare accelerated failure time models with informed priors.
#' Average estimates and predictions using posterior model probabilities.
#' Use [check_setup()] to inspect the proposed models, [RoBSA()] to fit
#' them and [summary.RoBSA()] to examine model-averaged estimates and
#' inclusion Bayes factors. See \insertCite{bartos2021informed;textual}{RoBSA}
#' for the methodology.
#'
#' Use [calibrate_quartiles()] or [calibrate_meta_analytic()] to set
#' family-specific priors. Check the fit with [check_RoBSA()] and
#' [diagnostics()]. Use [predict.RoBSA()] for numerical predictions
#' and [plot_prediction()] to compare survival curves.
#'
#' @name RoBSA-package
#' @aliases NULL RoBSA-package RoBSA_package RoBSA.package
#' @rawRd \docType{package}
#' @usage NULL
#' @keywords package
#' @author František Bartoš \email{f.bartos96@@gmail.com}
#' @references \insertAllCited{}
#' @seealso [Package website](https://fbartos.github.io/RoBSA/),
#'   [report an issue](https://github.com/FBartos/RoBSA/issues)
NULL

.onLoad <- function(libname, pkgname) {
  .settings$values$max_cores <- .default_max_cores()
  rjags::load.pkg.module(pkgname, libname, .module_build, quiet = TRUE)
}

.onUnload <- function(libpath) {
  gc()
  if ("RoBSA" %in% rjags::list.modules()) rjags::unload.module("RoBSA", quiet = TRUE)
}
