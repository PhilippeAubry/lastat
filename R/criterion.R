
# ---------------------------------------------------------------------------
# Stopping criteria
# ---------------------------------------------------------------------------

#' Stopping criteria for iterative convergence checks
#'
#' @description
#' Identifiers for the stopping criterion used by iterative procedures
#' such as \code{\link{compute.uip.cps}}. \code{criterion.sae} (sum of
#' absolute errors) is used by default where applicable.
#'
#' @name criteria
#' @export
criterion.sae <- 1L

#' @rdname criteria
#' @export
criterion.jm <- 2L

#' @rdname criteria
#' @export
criterion.max <- 3L
