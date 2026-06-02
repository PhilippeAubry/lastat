
#' Expected design-variance of the sample variance under a superpopulation model (SRSWR)
#'
#' @description
#' Calculates the \eqn{\xi}-expectation of the \eqn{p}-variance of the sample variance \eqn{S^2_n}
#' in the case of a finite population sampled by simple random sampling with replacement (SRSWR).
#'
#' @param N Population size (Integer/Numeric)
#' @param n Sample size (Integer/Numeric)
#' @param mu2 Second central moment (Double)
#' @param mu4 Fourth central moment (Double)
#'
#' @return A numeric value representing the \eqn{\xi}-expectation.
#' @export
expect.superpop.var.s2.srswr <- function(N, n, mu2, mu4) {


  func_name <- deparse(sys.call()[[1]])

  if (N < 8) {
    stop(sprintf("[%s] Population size 'N' must be at least 8.", func_name),
         call. = FALSE)
  }

  if (n < 3) {
    stop(sprintf("[%s] Sample size 'n' must be at least 3.", func_name),
         call. = FALSE)
  }

  if (n > N) {
    stop(sprintf("[%s] Sample size 'n' cannot be larger than population size 'N'.", func_name),
         call. = FALSE)
  }

  if (mu2 <= 0) {
    stop(sprintf("[%s] Variance (mu2) must be strictly positive.", func_name),
         call. = FALSE)
  }

  # Cauchy-Schwarz / Jensen's inequality check
  if (mu4 < mu2^2) {
    stop(sprintf("[%s] Consistency error: 'mu4' cannot be less than 'mu2^2'. This violates basic probability theory.", func_name),
         call. = FALSE)
  }

  c1 <- N^2 * (n - 1) + (N - 1) * (6 - 4 * n)
  c2 <- N * (3 * (N - 4) - n * (N - 8)) - 6 * (2 * n - 3)

  num  <- (N - 1) * (c1 * mu4 + c2 * mu2^2)
  deno <- n * (n - 1) * N^3

  num / deno
}


#' Expected design-variance of the sample variance under a superpopulation model (SRSWOR)
#'
#' @description
#' Calculates the \eqn{\xi}-expectation of the \eqn{p}-variance of the sample variance \eqn{S^2_n}
#' in the case of a finite population sampled by simple random sampling without replacement (SRSWOR).
#'
#' @param N Population size (Integer/Numeric)
#' @param n Sample size (Integer/Numeric)
#' @param mu2 Second central moment (Double)
#' @param mu4 Fourth central moment (Double)
#'
#' @return A numeric value representing the \eqn{\xi}-expectation.
#' @export
expect.superpop.var.s2.srswor <- function(N, n, mu2, mu4) {


  func_name <- deparse(sys.call()[[1]])


  if (N < 8) {
    stop(sprintf("[%s] Population size 'N' must be at least 8.", func_name),
         call. = FALSE)
  }

  if (n < 3) {
    stop(sprintf("[%s] Sample size 'n' must be at least 3.", func_name),
         call. = FALSE)
  }

  if (n > N) {
    stop(sprintf("[%s] Sample size 'n' cannot be larger than population size 'N'.", func_name),
         call. = FALSE)
  }

  if (mu2 <= 0) {
    stop(sprintf("[%s] Variance (mu2) must be strictly positive.", func_name),
         call. = FALSE)
  }

  # Cauchy-Schwarz / Jensen's inequality check
  if (mu4 < mu2^2) {
    stop(sprintf("[%s] Consistency error: 'mu4' cannot be less than 'mu2^2'. This violates basic probability theory.", func_name),
         call. = FALSE)
  }


  c3 <- N * (n - 1) - (n - 1)
  c4 <- N * (n - 3) - 3 * (n - 1)

  num  <- (N - n) * (c3 * mu4 - c4 * mu2^2)
  deno <- n * (n - 1) * N * (N - 1)

  num / deno
}


#' Expected finite population kurtosis under a superpopulation model (approximation)
#'
#' @description
#' Calculates an approximation of the \eqn{\xi}-expectation of the finite population kurtosis \eqn{B_2}
#'
#' @param N Population size (Integer/Numeric)
#' @param mu2 Second central moment (Double)
#' @param mu4 Fourth central moment (Double)
#'
#' @return A numeric value representing the \eqn{\xi}-expectation approximation.
#' @export
expect.superpop.b2.approx <- function(N, mu2, mu4) {


  func_name <- deparse(sys.call()[[1]])


  if (N < 4) {
    stop(sprintf("[%s] Population size 'N' must be at least 4.", func_name),
         call. = FALSE)
  }

  if (mu2 <= 0) {
    stop(sprintf("[%s] Variance (mu2) must be strictly positive.", func_name),
         call. = FALSE)
  }

  # Cauchy-Schwarz / Jensen's inequality check
  if (mu4 < mu2^2) {
    stop(sprintf("[%s] Consistency error: 'mu4' cannot be less than 'mu2^2'. This violates basic probability theory.", func_name),
         call. = FALSE)
  }

  mu22 <- mu2^2

  num  <- (N*(N-3)+3)*mu4 + 3*(2*N-3)*mu22
  deno <- (N-1)*mu4+ (N*(N-2)+3)*mu22

  num / deno
}






