
# ---------------------------------------------------------------------------
# Stopping criteria
# ---------------------------------------------------------------------------

#' Stopping criterion for iterative convergence checks
#'
#' @description
#' Identifiers for the stopping criterion used by iterative procedures
#' such as \code{\link{compute.uip.cps}}. \code{criterion.sae} (sum of
#' absolute errors) is used by default where applicable.
#'
#' The values are not hardcoded here: they are queried from the C kernel
#' when the package is loaded (see \code{.onLoad} in lastat-package.R),
#' so that they always match the kernel's current numbering, even if it
#' changes.
#'
#' @references
#' Aubry, P., 2026. On the implementation of maximum entropy sampling with
#' unequal probabilities and without replacement. MethodsX 16, 103780.
#' @name criteria
#' @export
criterion.sae <- NULL

#' @rdname criteria
#' @export
criterion.jm <- NULL

#' @rdname criteria
#' @export
criterion.max <- NULL
