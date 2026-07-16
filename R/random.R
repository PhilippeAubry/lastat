
# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

#' Pseudo-random number generator types
#'
#' @description
#' Identifiers for the generator used by a given stream, to be passed to
#' \code{\link{rng.initialize.type}}.
#'
#' The values are not hardcoded here: they are queried from the C kernel
#' when the package is loaded (see \code{.onLoad} in lastat-package.R),
#' so that they always match the kernel's current numbering, even if it
#' changes.
#'
#' @name rng-types
#' @export
rng.default <- NULL

#' @rdname rng-types
#' @export
rng.mrg32k3a <- NULL


# ---------------------------------------------------------------------------
# Stream initialization
# ---------------------------------------------------------------------------

#' Set the generator type of a random stream
#'
#' @description
#' Sets the pseudo-random number generator used by a given stream,
#' without touching its state. Call before
#' \code{\link{rng.initialize.stream}} if a generator other than the
#' default one is wanted.
#'
#' @param stream.index Index of the stream, between 1 and 10
#'   (Integer)
#' @param type Generator type, one of \code{\link{rng.default}} or
#'   \code{\link{rng.mrg32k3a}} (Integer)
#'
#' @return Invisibly, \code{NULL}. Called for its side effect.
#' @export
rng.initialize.type <- function(stream.index, type) {

  func_name <- deparse(sys.call()[[1]])

  if (stream.index < 1 || stream.index > 10) {
    stop(sprintf("[%s] 'stream.index' must be between 1 and 10.", func_name),
         call. = FALSE)
  }

  if (!(type %in% c(rng.default, rng.mrg32k3a))) {
    stop(sprintf("[%s] 'type' is not a valid generator type identifier.", func_name),
         call. = FALSE)
  }

  invisible(.Call("R_InitializeRNGType", as.integer(stream.index), as.integer(type)))
}

#' Initialize a random stream with a seed
#'
#' @description
#' Initializes random stream \code{stream.index} with seed \code{seed},
#' using the generator type currently selected for that stream (see
#' \code{\link{rng.initialize.type}}).
#'
#' @param stream.index Index of the stream, between 1 and 10
#'   (Integer)
#' @param seed Seed value (Double)
#'
#' @return Invisibly, \code{NULL}. Called for its side effect.
#' @export
rng.initialize.stream <- function(stream.index, seed) {

  func_name <- deparse(sys.call()[[1]])

  if (stream.index < 1 || stream.index > 10) {
    stop(sprintf("[%s] 'stream.index' must be between 1 and 10.", func_name),
         call. = FALSE)
  }

  if (seed < 0) {
    stop(sprintf("[%s] 'seed' cannot be negative.", func_name),
         call. = FALSE)
  }

  invisible(.Call("R_InitializeRNGStream", as.integer(stream.index), as.double(seed)))
}
