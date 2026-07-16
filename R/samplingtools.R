
# ---------------------------------------------------------------------------
# Inclusion probabilities from a size variable
# ---------------------------------------------------------------------------

#' Inclusion probabilities from a size variable
#'
#' @description
#' Computes proportional-to-size inclusion probabilities from a size
#' variable \code{z}, with the usual rescaling for units whose naive
#' proportional probability would exceed 1 (such units are set to certain
#' inclusion, and the remaining probabilities are recomputed for the
#' reduced sample size and reduced population).
#'
#' @param z Size variable, sorted in non-decreasing order, with all values
#'   strictly positive (Numeric vector)
#' @param n Sample size (Integer/Numeric)
#'
#' @return A list with elements \code{lowerBound}, \code{upperBound},
#'   \code{actualPopulationSize}, \code{actualSampleSize}, \code{pi}
#'   (Numeric vector of inclusion probabilities), and \code{isAborted}
#'   (Logical, \code{TRUE} if fewer than \code{n} units have a positive
#'   size).
#' @export
compute.inclusionprobabilities.from.sizevariable <- function(z, n) {

  func_name <- deparse(sys.call()[[1]])

  if (!is.numeric(z)) {
    stop(sprintf("[%s] 'z' must be a numeric vector.", func_name),
         call. = FALSE)
  }

  if (is.unsorted(z)) {
    stop(sprintf("[%s] 'z' must be sorted in non-decreasing order.", func_name),
         call. = FALSE)
  }

  if (any(z <= 0)) {
    stop(sprintf("[%s] all values of 'z' must be strictly positive.", func_name),
         call. = FALSE)
  }

  if (n <= 0 || n > length(z)) {
    stop(sprintf("[%s] 'n' must be between 1 and length(z).", func_name),
         call. = FALSE)
  }

  .Call("R_ComputeInclusionProbabilitiesFromSizeVariable", as.double(z), as.integer(n))
}
