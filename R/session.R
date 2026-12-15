.module_build <- rjags::pkg.compile.flags("ALL")

.onLoad <- function(libname, pkgname) {
  .settings$values$max_cores <- .default_max_cores()
  rjags::load.pkg.module(pkgname, libname, .module_build, quiet = TRUE)
}

.onUnload <- function(libpath) {
  gc()
  if ("RoBSA" %in% rjags::list.modules()) rjags::unload.module("RoBSA", quiet = TRUE)
}
