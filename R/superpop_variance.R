
#' Variance of the sample variance under a superpopulation model (SRSWR)
#'
#' @description
#' Calculates the \eqn{\xi}-variance of the sample variance \eqn{S^2_n}
#' in the case of a finite population sampled by simple random sampling with replacement (SRSWR).
#'
#' @param N Population size (Integer/Numeric)
#' @param n Sample size (Integer/Numeric)
#' @param mu2 Second central moment (Double)
#' @param mu4 Fourth central moment (Double)
#'
#' @return A numeric value representing the \eqn{\xi}-variance.
#' @export
var.superpop.s2.srswr <- function(N,n, mu2, mu4) {


  func_name <- deparse(sys.call()[[1]])


  if (N < 3) {
    stop(sprintf("[%s] Population size 'N' must be at least 3.", func_name),
         call. = FALSE)
  }

  if (n < 2) {
    stop(sprintf("[%s] Sample size 'n' must be at least 2.", func_name),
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
  beta2 <- mu4/mu22

  num  <- (N-1)*mu22*(N^2 *( (n-1)*(beta2-1)+2 ) + N* ((n-2)*(n-3)*(beta2-1) + 2*(2*n-3)) - (n-2)*(n-3)*(beta2-3)  )
  deno <- N^3*n*(n-1)

  num / deno
}



#' Variance of the sample variance under a superpopulation model (SRSWOR)
#'
#' @description
#' Calculates the \eqn{\xi}-variance of the sample variance \eqn{S^2_n}
#' in the case of a finite population sampled by simple random sampling without replacement (SRSWOR).
#'
#' @param n Sample size (Integer/Numeric)
#' @param mu2 Second central moment (Double)
#' @param mu4 Fourth central moment (Double)
#'
#' @return A numeric value representing the \eqn{\xi}-variance.
#' @export
var.superpop.s2.srswor <- function(n, mu2, mu4) {


  func_name <- deparse(sys.call()[[1]])


  if (n < 2) {
    stop(sprintf("[%s] Sample size 'n' must be at least 2.", func_name),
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

  1/n*(mu4-(n-3)/(n-1)*mu22)
}
