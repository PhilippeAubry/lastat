# ---------------------------------------------------------------------------
# Drawing probabilities
# ---------------------------------------------------------------------------

#' Drawing probabilities for the sequential CPS algorithm
#'
#' @description
#' Computes the table of column bounds and drawing probabilities used by
#' the sequential conditional Poisson sampling algorithm, from a vector
#' of odds. Numerically robust version.
#'
#' @param n Sample size (Integer/Numeric)
#' @param w Vector of odds; its length gives the population size
#'   (Numeric vector, all values strictly positive)
#'
#' @return A list with elements \code{b} (Integer vector of column bounds)
#'   and \code{p} (Numeric vector of drawing probabilities).
#'
#' @references
#' Aubry, P., 2026. On the implementation of maximum entropy sampling with
#' unequal probabilities and without replacement. MethodsX 16, 103780.
#' Algorithm 22.
#' @export
compute.drawingprobabilities.cps <- function(n, w) {

  func_name <- deparse(sys.call()[[1]])

  if (!is.numeric(w)) {
    stop(sprintf("[%s] 'w' must be a numeric vector.", func_name),
         call. = FALSE)
  }

  if (any(w <= 0)) {
    stop(sprintf("[%s] all values of 'w' must be strictly positive.", func_name),
         call. = FALSE)
  }

  if (n <= 0 || n > length(w)) {
    stop(sprintf("[%s] 'n' must be between 1 and length(w).", func_name),
         call. = FALSE)
  }

  .Call("R_ComputeDrawingProbabilitiesRobust_CPS", as.integer(n), as.double(w))
}


# ---------------------------------------------------------------------------
# CIP from drawing probabilities
# ---------------------------------------------------------------------------

#' Conditional inclusion probabilities from drawing probabilities computed for
#' the sequential CPS algorithm
#'
#' @description
#' Computes the conditional inclusion probability (CIP) of each
#' population unit from the table of column bounds and drawing
#' probabilities produced by \code{\link{compute.drawingprobabilities.cps}}.
#'
#' @param n Sample size (Integer/Numeric)
#' @param N Population size (Integer/Numeric)
#' @param b Column bounds (Integer vector, as returned by
#'   \code{\link{compute.drawingprobabilities.cps}})
#' @param p Drawing probabilities (Numeric vector, as returned by
#'   \code{\link{compute.drawingprobabilities.cps}})
#'
#' @return A numeric vector of length \code{N}: the conditional inclusion
#'   probability of each population unit.
#'
#' @references
#' Aubry, P., 2026. On the implementation of maximum entropy sampling with
#' unequal probabilities and without replacement. MethodsX 16, 103780.
#' Algorithm 24.
#' @export
compute.cip.from.drawingprobabilities.cps <- function(n, N, b, p) {

  func_name <- deparse(sys.call()[[1]])

  if (!is.numeric(p)) {
    stop(sprintf("[%s] 'p' must be a numeric vector.", func_name),
         call. = FALSE)
  }

  if (n <= 0 || N <= 0 || n > N) {
    stop(sprintf("[%s] 'n' and 'N' must be positive, with n <= N.", func_name),
         call. = FALSE)
  }

  .Call("R_ComputeCIPFromDrawingProbabilities_CPS",
        as.integer(n), as.integer(N), as.integer(b), as.double(p))
}


# ---------------------------------------------------------------------------
# Conditional inclusion probabilities (CIP) from odds
# ---------------------------------------------------------------------------

#' Conditional inclusion probabilities (CIP) from odds under conditional
#' Poisson sampling
#'
#' @description
#' Computes the conditional inclusion probability (CIP) of each
#' population unit from the vector of odds (chains
#' \code{\link{compute.drawingprobabilities.cps}} and
#' \code{\link{compute.cip.from.drawingprobabilities.cps}} internally).
#'
#' @param w Vector of odds; its length gives the population size
#'   (Numeric vector, all values strictly positive)
#' @param n Sample size (Integer/Numeric)
#' @param epsilon Tolerance used for internal consistency checks. If
#'   \code{0} (the default), the package's default tolerance is used
#'   (Double)
#'
#' @return A list with elements \code{cip} (Numeric vector of conditional
#'   inclusion probabilities) and \code{isAborted} (Logical).
#' @export
compute.cip.cps <- function(w, n, epsilon = 0) {

  func_name <- deparse(sys.call()[[1]])

  if (!is.numeric(w)) {
    stop(sprintf("[%s] 'w' must be a numeric vector.", func_name),
         call. = FALSE)
  }

  if (any(w <= 0)) {
    stop(sprintf("[%s] all values of 'w' must be strictly positive.", func_name),
         call. = FALSE)
  }

  if (n <= 0 || n > length(w)) {
    stop(sprintf("[%s] 'n' must be between 1 and length(w).", func_name),
         call. = FALSE)
  }

  if (epsilon < 0) {
    stop(sprintf("[%s] 'epsilon' cannot be negative.", func_name),
         call. = FALSE)
  }

  .Call("R_ComputeCIP_CPS", as.double(w), as.integer(n), as.double(epsilon))
}


# ---------------------------------------------------------------------------
# Unconditional inclusion probabilities (UIP)
# ---------------------------------------------------------------------------

#' Unconditional inclusion probabilities (UIP) for a given target CIP-vector
#' under conditional Poisson sampling
#'
#' @description
#' Computes, by fixed-point iteration, the unconditional inclusion probabilities
#' (\eqn{\tilde\pi}, "UIP") corresponding to the target conditional inclusion
#'  probabilities (\eqn{\pi}, "CIP").
#'
#' @param pi Target conditional inclusion probabilities, summing to
#'   \code{n} (Numeric vector)
#' @param n Sample size (Integer/Numeric)
#' @param criterion Stopping criterion identifier, one of
#'   \code{\link{criterion.sae}} (default), \code{\link{criterion.jm}}, or
#'   \code{\link{criterion.max}} (Integer)
#' @param epsilon Convergence tolerance. If \code{0} (the default), the
#'   package's default tolerance is used (Double)
#'
#' @return A list with elements \code{tildePi} (Numeric vector),
#'   \code{numberOfIterations} (Integer), and \code{isAborted} (Logical).
#'
#' @references
#' Aubry, P., 2026. On the implementation of maximum entropy sampling with
#' unequal probabilities and without replacement. MethodsX 16, 103780.
#' Algorithm 16.
#' @export
compute.uip.cps <- function(pi, n, criterion = criterion.sae, epsilon = 0) {

  func_name <- deparse(sys.call()[[1]])

  if (!is.numeric(pi)) {
    stop(sprintf("[%s] 'pi' must be a numeric vector.", func_name),
         call. = FALSE)
  }

  if (any(pi <= 0 | pi >= 1)) {
    stop(sprintf("[%s] all values of 'pi' must lie strictly between 0 and 1.", func_name),
         call. = FALSE)
  }

  if (n <= 0 || n > length(pi)) {
    stop(sprintf("[%s] 'n' must be between 1 and length(pi).", func_name),
         call. = FALSE)
  }

  if (!(criterion %in% c(criterion.sae, criterion.jm, criterion.max))) {
    stop(sprintf("[%s] 'criterion' is not a valid criterion identifier.", func_name),
         call. = FALSE)
  }

  if (epsilon < 0) {
    stop(sprintf("[%s] 'epsilon' cannot be negative.", func_name),
         call. = FALSE)
  }

  .Call("R_ComputeUIP_CPS", as.double(pi), as.integer(n), as.integer(criterion), as.double(epsilon))
}


# ---------------------------------------------------------------------------
# Joint inclusion probabilities
# ---------------------------------------------------------------------------

#' Joint inclusion probabilities under conditional Poisson sampling
#'
#' @description
#' Computes the matrix of joint inclusion probabilities from the
#' conditional inclusion probabilities and the odds
#' under conditional Poisson sampling
#'
#' @param pi Conditional inclusion probabilities, consistent with \code{w}
#'   (Numeric vector)
#' @param w Vector of odds (Numeric vector, same length as \code{pi})
#' @param n Sample size (Integer/Numeric)
#'
#' @return An \code{N x N} numeric matrix, where \code{N = length(pi)}.
#'   The diagonal holds the conditional inclusion probabilities.
#'
#' @references
#' Aubry, P., 2026. On the implementation of maximum entropy sampling with
#' unequal probabilities and without replacement. MethodsX 16, 103780.
#' Algorithm 14.
#' @export
compute.inclusionmatrix.cps <- function(pi, w, n) {

  func_name <- deparse(sys.call()[[1]])

  if (!is.numeric(pi) || !is.numeric(w)) {
    stop(sprintf("[%s] 'pi' and 'w' must be numeric vectors.", func_name),
         call. = FALSE)
  }

  if (length(pi) != length(w)) {
    stop(sprintf("[%s] 'pi' and 'w' must have the same length.", func_name),
         call. = FALSE)
  }

  if (n <= 0 || n > length(pi)) {
    stop(sprintf("[%s] 'n' must be between 1 and length(pi).", func_name),
         call. = FALSE)
  }

  .Call("R_ComputeJointCIP_CPS", as.double(pi), as.double(w), as.integer(n))
}


# ---------------------------------------------------------------------------
# Drawing one sample
# ---------------------------------------------------------------------------

#' Draw one sample under the sequential CPS algorithm
#'
#' @description
#' Draws one sample indicator vector using the sequential conditional
#' Poisson sampling algorithm, from the drawing probabilities
#' produced by \code{\link{compute.drawingprobabilities.cps}}.
#'
#' @param n Sample size (Integer/Numeric)
#' @param N Population size (Integer/Numeric)
#' @param b Column bounds (Integer vector)
#' @param p Drawing probabilities (Numeric vector)
#' @param stream.index Index of the random stream to draw from, between 1
#'   and 10 (Integer). The stream must have been initialized beforehand
#'   with \code{\link{rng.initialize.type}} and
#'   \code{\link{rng.initialize.stream}}.
#'
#' @return A list with elements \code{sampleIndicator} (Logical vector of
#'   length \code{N}) and \code{count} (Integer, the number of iterations
#'   required to obtain the sample).
#'
#' @references
#' Aubry, P., 2026. On the implementation of maximum entropy sampling with
#' unequal probabilities and without replacement. MethodsX 16, 103780.
#' Algorithm 23.
#' @export
generate.sampleindicator.cps <- function(n, N, b, p, stream.index) {

  func_name <- deparse(sys.call()[[1]])

  if (!is.numeric(p)) {
    stop(sprintf("[%s] 'p' must be a numeric vector.", func_name),
         call. = FALSE)
  }

  if (n <= 0 || N <= 0 || n > N) {
    stop(sprintf("[%s] 'n' and 'N' must be positive, with n <= N.", func_name),
         call. = FALSE)
  }

  if (stream.index < 1 || stream.index > 10) {
    stop(sprintf("[%s] 'stream.index' must be between 1 and 10.", func_name),
         call. = FALSE)
  }

  .Call("R_GenerateSampleIndicatorSequential_CPS",
        as.integer(n), as.integer(N), as.integer(b), as.double(p), as.integer(stream.index))
}


# ---------------------------------------------------------------------------
# Monte Carlo approximation of the joint inclusion probability matrix
# ---------------------------------------------------------------------------

#' Monte Carlo approximation of the joint inclusion probability matrix
#'
#' @description
#' Approximates the matrix of joint inclusion probabilities by repeatedly
#' drawing a sample under the sequential CPS algorithm and accumulating
#' pairwise inclusion counts. The full replication loop runs in C for
#' efficiency; only the final matrix is returned.
#'
#' @param n Sample size (Integer/Numeric)
#' @param N Population size (Integer/Numeric)
#' @param b Column bounds (Integer vector)
#' @param p Drawing probabilities (Numeric vector)
#' @param stream.index Index of the random stream to draw from, between 1
#'   and 10 (Integer). The stream must have been initialized beforehand
#'   (use \code{\link{rng.initialize.type}} and \code{\link{rng.initialize.stream}}).
#' @param number.of.replications Number of Monte Carlo replications
#'   (Integer/Numeric)
#'
#' @return An \code{N x N} numeric matrix of estimated joint inclusion
#'   probabilities.
#' @export
montecarlo.inclusionmatrix.cps <- function(n, N, b, p, stream.index, number.of.replications) {

  func_name <- deparse(sys.call()[[1]])

  if (!is.numeric(p)) {
    stop(sprintf("[%s] 'p' must be a numeric vector.", func_name),
         call. = FALSE)
  }

  if (n <= 0 || N <= 0 || n > N) {
    stop(sprintf("[%s] 'n' and 'N' must be positive, with n <= N.", func_name),
         call. = FALSE)
  }

  if (stream.index < 1 || stream.index > 10) {
    stop(sprintf("[%s] 'stream.index' must be between 1 and 10.", func_name),
         call. = FALSE)
  }

  if (number.of.replications <= 0) {
    stop(sprintf("[%s] 'number.of.replications' must be strictly positive.", func_name),
         call. = FALSE)
  }

  .Call("R_MonteCarloJointInclusionMatrix",
        as.integer(n), as.integer(N), as.integer(b), as.double(p),
        as.integer(stream.index), as.integer(number.of.replications))
}


# ---------------------------------------------------------------------------
# Monte Carlo sampling distribution of R_Iy
# ---------------------------------------------------------------------------

#' Monte Carlo approximation of the sampling distribution of \eqn{R_{Iy}}
#'
#' @description
#' Approximates the sampling distribution of \eqn{R_{Iy}}, the
#' point-biserial correlation between the sample indicator and a
#' population variable \code{y}, under the sequential CPS algorithm. The
#' full replication loop runs in C for efficiency; only the vector of
#' \eqn{R_{Iy}} values is returned.
#'
#' @param n Sample size (Integer/Numeric)
#' @param N Population size (Integer/Numeric)
#' @param b Column bounds (Integer vector)
#' @param p Drawing probabilities (Numeric vector)
#' @param y Population variable of interest, of length \code{N} (Numeric
#'   vector, non-constant)
#' @param stream.index Index of the random stream to draw from, between 1
#'   and 10 (Integer). The stream must have been initialized beforehand
#'   (use \code{\link{rng.initialize.type}} and \code{\link{rng.initialize.stream}}).
#' @param number.of.replications Number of Monte Carlo replications
#'   (Integer/Numeric)
#'
#' @return A numeric vector of length \code{number.of.replications}: one
#'   \eqn{R_{Iy}} value per replication.
#' @export
montecarlo.samplingdistribution.riy.cps <- function(n, N, b, p, y, stream.index, number.of.replications) {

  func_name <- deparse(sys.call()[[1]])

  if (!is.numeric(p) || !is.numeric(y)) {
    stop(sprintf("[%s] 'p' and 'y' must be numeric vectors.", func_name),
         call. = FALSE)
  }

  if (length(y) != N) {
    stop(sprintf("[%s] 'y' must have length N.", func_name),
         call. = FALSE)
  }

  if (n <= 0 || N <= 0 || n > N) {
    stop(sprintf("[%s] 'n' and 'N' must be positive, with n <= N.", func_name),
         call. = FALSE)
  }

  if (stream.index < 1 || stream.index > 10) {
    stop(sprintf("[%s] 'stream.index' must be between 1 and 10.", func_name),
         call. = FALSE)
  }

  if (number.of.replications <= 0) {
    stop(sprintf("[%s] 'number.of.replications' must be strictly positive.", func_name),
         call. = FALSE)
  }

  .Call("R_MonteCarloRIyDistribution_CPS",
        as.integer(n), as.integer(N), as.integer(b), as.double(p), as.double(y),
        as.integer(stream.index), as.integer(number.of.replications))
}
