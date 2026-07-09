
# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

#' Pseudo-random number generator types
#'
#' @description
#' Identifiers for the generator used by a given stream, to be passed to
#' \code{\link{rng.initialize.type}}.
#'
#' @name rng-types
#' @export
rng.default <- 1L

#' @rdname rng-types
#' @export
rng.mrg32k3a <- 2L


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

  invisible(.Call("R_InitializeRNGStream", as.integer(stream.index), as.double(seed)))
}
