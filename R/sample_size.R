


#' Sample size for estimating the variance of an infinite population
#'
#' @description
#' Calculates the sample size required for estimating \eqn{\sigma^2}
#' based on a target coefficient of variation (e.g., \code{cv0 = 0.1} for 10%).
#'
#' @param beta2 Value of the kurtosis (Double)
#' @param cv0 Target coefficient of variation (Double)
#'
#' @return A numeric value representing the required sample size.
#' @export
sample.size.var.infinite <- function(beta2, cv0) {

  func_name <- deparse(sys.call()[[1]])

  if (beta2 < 1) {
    stop(sprintf("[%s] Kurtosis 'beta2' cannot be lower than 1.", func_name),
         call. = FALSE)
  }

  if (cv0 <= 0) {
    stop(sprintf("[%s] Target coefficient of variation 'cv0' must be strictly positive.", func_name),
         call. = FALSE)
  }

  cv0_2 <- cv0^2
  a1    <- cv0_2 + beta2 - 1

  inner_sqrt <- a1^2 - 4 * cv0_2 * (beta2 - 3)

  # ---------------------------------------------------------------------------
  # Numerical Safety Assertion
  # ---------------------------------------------------------------------------

  if (inner_sqrt < 0) {
    stop(sprintf("[%s] The combination of parameters leads to a negative discriminant (no real solution).", func_name),
         call. = FALSE)
  }

  num  <- a1 + sqrt(inner_sqrt)
  deno <- 2 * cv0_2

  num / deno
}


#' Sample size for estimating a finite population variance under SRSWR
#'
#' @description
#' In the case of simple random sampling with replacement (SRSWR),
#' calculates the sample size required for estimating the population variance \eqn{S^2_N}
#' based on a target coefficient of variation (e.g., \code{cv0 = 0.1} for 10%).
#'
#' @param N Population size (Integer/Numeric)
#' @param b2 Value of the finite population kurtosis (Double)
#' @param cv0 Target coefficient of variation (Double)
#'
#' @return A numeric value representing the required sample size.
#' @export
sample.size.var.srswr <- function(N, b2, cv0) {

  func_name <- deparse(sys.call()[[1]])

  if (N < 4) {
    stop(sprintf("[%s] Population size 'N' must be at least 4.", func_name),
         call. = FALSE)
  }

  if (b2 < 1) {
    stop(sprintf("[%s] Finite population kurtosis 'b2' cannot be lower than 1.", func_name),
         call. = FALSE)
  }

  if (b2 > (N^2 - 3 * N + 3) / (N - 1)) {
    stop(sprintf("[%s] Finite population kurtosis 'b2' cannot exceed (N^2 - 3*N + 3)/(N-1).", func_name),
         call. = FALSE)
  }

  if (cv0 <= 0) {
    stop(sprintf("[%s] Target coefficient of variation 'cv0' must be strictly positive.", func_name),
         call. = FALSE)
  }


  a1 <- N * (N - 2)
  a2 <- (N - 1)^2
  a3 <- N^2 * cv0^2
  a4 <- a2 * b2

  a5 <- a1 * (a1 + 2)
  a6 <- a3 * (a3 + 10 * a2)
  a7 <- a4 * (a4 - 2 * (a2 + a3))

  inner_sqrt <- a5 + a6 + a7 + 1

  # ---------------------------------------------------------------------------
  # Numerical Safety Assertion
  # ---------------------------------------------------------------------------

  if (inner_sqrt < 0) {
    stop(sprintf("[%s] The combination of parameters leads to a negative discriminant (no real solution).", func_name),
         call. = FALSE)
  }

  num  <- a4 - a2 + sqrt(inner_sqrt)
  deno <- 2 * a3

  # Returns the final calculation directly
  0.5 + (num / deno)
}


#' Sample size for estimating a finite population variance under SRSWOR
#'
#' @description
#' In the case of simple random sampling without replacement (SRSWOR),
#' calculates the sample size required for estimating the population variance \eqn{S^2_N}
#' based on a target coefficient of variation (e.g., \code{cv0 = 0.1} for 10%).
#'
#' @param N Population size (Double/Numeric)
#' @param b2 Value of the finite population kurtosis (Double)
#' @param cv0 Target coefficient of variation (Double)
#'
#' @return A numeric value representing the required sample size.
#' @export
sample.size.var.srswor <- function(N, b2, cv0) {

  func_name <- deparse(sys.call()[[1]])

  if (N < 4) {
    stop(sprintf("[%s] Population size 'N' must be at least 4.", func_name),
         call. = FALSE)
  }

  if (b2 < 1) {
    stop(sprintf("[%s] Finite population kurtosis 'b2' cannot be lower than 1.", func_name),
         call. = FALSE)
  }

  if (b2 > (N^2 - 3 * N + 3) / (N - 1)) {
    stop(sprintf("[%s] Finite population kurtosis 'b2' cannot exceed (N^2 - 3*N + 3)/(N-1).", func_name),
         call. = FALSE)
  }

  if (cv0 <= 0) {
    stop(sprintf("[%s] Target coefficient of variation 'cv0' must be strictly positive.", func_name),
         call. = FALSE)
  }


  a1  <- N * (N - 2)
  a2  <- N * (N + 2) - 1
  a3  <- N * (N * (N + 3) - 9)
  a4  <- N * (N * (N - 3) + 3)
  a5  <- (N - 1) * b2
  a6  <- (N - 3) * a1 * cv0^2
  a7  <- a5 * (a1 - 1)
  a8  <- a4 * (a4 - 6)
  a9  <- a6 + (N^2 + 1) * a5 - a3 - 3
  a10 <- a7 * (a7 - 2 * a4 + 6)
  a11 <- a6 * (10 * a4 - 2 * a2 * a5 + a6 - 6)


  inner_sqrt <- a8 + a10 + a11 + 9

  # ---------------------------------------------------------------------------
  # Numerical Safety Assertion
  # ---------------------------------------------------------------------------

  if (inner_sqrt < 0) {
    stop(sprintf("[%s] The combination of parameters leads to a negative discriminant (no real solution).", func_name),
         call. = FALSE)
  }

  num  <- a9 + sqrt(inner_sqrt)
  deno <- 2 * ((N - 1) * a5 + a6 - N^2 + 3)

  # Return the final result
  num / deno
}



#' Sample size for estimating a finite population variance under SRSWR (superpopulation approach)
#'
#' @description
#' In the case of simple random sampling with replacement (SRSWR),
#' calculates the sample size required for estimating the population variance \eqn{S^2_N}
#' based on a target coefficient of  variation defined under a
#' superpopulation model (e.g., \code{cv0 = 0.1} for 10%).
#'
#' @param N Population size (Integer/Numeric)
#' @param beta2 Value of the superpopulation kurtosis (Double)
#' @param cv0 Target coefficient of variation (Double)
#'
#' @return A numeric value representing the required sample size.
#' @export
sample.size.var.srswr.superpop <- function(N, beta2, cv0) {

  func_name <- deparse(sys.call()[[1]])

  if (N < 8) {
    stop(sprintf("[%s] Population size 'N' must be at least 8.", func_name),
         call. = FALSE)
  }

  if (beta2 < 1) {
    stop(sprintf("[%s] Kurtosis 'beta2' cannot be lower than 1.", func_name),
         call. = FALSE)
  }

  if (cv0 <= 0) {
    stop(sprintf("[%s] Target coefficient of variation 'cv0' must be strictly positive.", func_name),
         call. = FALSE)
  }

  # Terms with N only
  a1 <- N * (N - 5)

  a2 <- N * (N - 8) + 8
  a2 <- (N - 1) * a2

  a3 <- N * (N - 10) + 41
  a3 <- N * a3 - 88

  a4 <- N * (N - 14) + 73
  a4 <- N * a4 - 188

  a5 <- N * (N - 18) + 121
  a5 <- N * a5 - 384

  # Terms with N and CV0
  a6 <- N^3 * cv0^2
  a7 <- N * (N * (N * (cv0^2 + 10) - 42) + 80) - 48

  # Terms with N and beta2
  a8 <- N * beta2
  a9 <- 16 * beta2 * (beta2 - 6)

  # Compound terms
  a10 <- N * (N * a4 + 256)
  a11 <- N * (N * (N * a5 + 616) - 480)
  a12 <- a8 * (N * a3 + 104)
  a13 <- (N * (a1 + 8) - 4) * beta2
  a14 <- 2 * a2 * a6 * beta2
  a15 <- a6 + a13 - (N - 4) * a1 + 12
  a16 <- a8 * (a12 - 2 * a10 - 64 * beta2 + 352)


  inner_sqrt <- a6 * a7 + a9 + a11 - a14 + a16 + 144

  # ---------------------------------------------------------------------------
  # Numerical Safety Assertion
  # ---------------------------------------------------------------------------

  if (inner_sqrt < 0) {
    stop(sprintf("[%s] The combination of parameters leads to a negative discriminant (no real solution).", func_name),
         call. = FALSE)
  }

  num  <- a15 + sqrt(inner_sqrt)
  deno <- 2 * a6

  num / deno
}



#' Sample size for estimating a finite population variance under SRSWOR (superpopulation approach)
#'
#' @description
#' In the case of simple random sampling with replacement (SRSWOR),
#' calculates the sample size required for estimating the population variance \eqn{S^2_N}
#' based on a target coefficient of  variation defined under a
#' superpopulation model (e.g., \code{cv0 = 0.1} for 10%).
#'
#' @param N Population size (Integer/Numeric)
#' @param beta2 Value of the superpopulation kurtosis (Double)
#' @param cv0 Target coefficient of variation (Double)
#'
#' @return A numeric value representing the required sample size.
#' @export
sample.size.var.srswor.superpop <- function(N, beta2, cv0) {

  func_name <- deparse(sys.call()[[1]])

  if (N < 8) {
    stop(sprintf("[%s] Population size 'N' must be at least 8.", func_name),
         call. = FALSE)
  }

  if (beta2 < 1) {
    stop(sprintf("[%s] Kurtosis 'beta2' cannot be lower than 1.", func_name),
         call. = FALSE)
  }

  if (cv0 <= 0) {
    stop(sprintf("[%s] Target coefficient of variation 'cv0' must be strictly positive.", func_name),
         call. = FALSE)
  }

  a1  <- N * (N - 4)
  a2  <- N * (N - 6)
  a3  <- (N - 1) * cv0^2
  a4  <- N * beta2
  a5  <- (N - 1) * beta2
  a6  <- beta2 - 6
  a7  <- 2 * N * (N - 1)^3 * beta2 * cv0^2
  a8  <- N * a3
  a9  <- beta2 * a6
  a10 <- a2 * (a2 + 6)
  a11 <- (N + 1) * a5 - N * (N - a3) + 3
  a12 <- a8 * (a8 + 2 * N * (5 * N - 6) + 6)
  a13 <- a4 * (a4 * (a1 + 6) - 2 * (N - 4) * a1 - 4 * a6)
  a14 <- 2 * (a5 + a8 - N + 3)

  inner_sqrt <- a9 - a7 + a10 + a12 + a13 + 9

  # ---------------------------------------------------------------------------
  # Numerical Safety Assertion
  # ---------------------------------------------------------------------------

  if (inner_sqrt < 0) {
    stop(sprintf("[%s] The combination of parameters leads to a negative discriminant (no real solution).", func_name),
         call. = FALSE)
  }

  num <- a11 + sqrt(inner_sqrt)

  num / a14
}


