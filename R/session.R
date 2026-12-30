.module_build <- rjags::pkg.compile.flags("ALL")

#' Robust Bayesian survival analysis
#'
#' Fit and compare parametric survival models with informed priors.
#' Use [check_setup()] to inspect the proposed models, [RoBSA()] to fit
#' them and [summary.RoBSA()] to examine model-averaged estimates and
#' inclusion Bayes factors. See \insertCite{bartos2021informed;textual}{RoBSA}
#' for the methodology.
#'
#' @name RoBSA-package
#' @aliases NULL RoBSA-package RoBSA_package RoBSA.package
#' @rawRd \docType{package}
#' @usage NULL
#' @keywords package
#' @author František Bartoš \email{f.bartos96@@gmail.com}
#' @references \insertAllCited{}

.onLoad <- function(libname, pkgname) {
  .settings$values$max_cores <- .default_max_cores()
  rjags::load.pkg.module(pkgname, libname, .module_build, quiet = TRUE)
}

.onUnload <- function(libpath) {
  gc()
  if ("RoBSA" %in% rjags::list.modules()) rjags::unload.module("RoBSA", quiet = TRUE)
}
