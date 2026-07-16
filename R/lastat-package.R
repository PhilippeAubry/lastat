#' lastat: Statistical Toolbox for Finite and Infinite Population Sampling
#'
#' @description
#' Statistical functions for sampling theory, probability distributions,
#' and moment calculations.
#'
#' @useDynLib lastat, .registration = TRUE
#' @keywords internal
"_PACKAGE"

#' @noRd
.onLoad <- function(libname, pkgname) {
  # Populates the constants declared as NULL with the values currently
  # defined in the C kernel, rather than hardcoding them in R, so that
  # they can never go stale if the kernel's internal numbering changes.
  consts <- .Call("R_GetConstants")
  ns <- asNamespace(pkgname)
  for (nm in names(consts)) {
    assign(nm, as.integer(consts[[nm]]), envir = ns)
  }
}
