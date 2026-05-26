

#' Sample size for infinite population variance estimation
#'
#' Calculates the sample size required based on a target coefficient 
#' of variation.
#'
#' @param beta2 Value of the kurtosis (Double)
#' @param cv0 Target coefficient of variation (Double)
#'
#' @export
sample_size_cv_infinite <- function(beta2, cv0) {

  if (cv0 <= 0) {
    stop("Target coefficient of variation 'cv0' must be strictly positive.")
  }

  cv0_2 <- cv0^2
  a1    <- cv0_2 + beta2 - 1
  
  num  <- a1 + sqrt(a1^2 - 4 * cv0_2 * (beta2 - 3))
  deno <- 2 * cv0_2
  
  # R automatically returns the result of the last evaluated line
  num / deno
}


#' Sample size determination for estimating the variance of a finite population in the case of simple random sampling with replacement (SRSWR), calculated from a target coefficient of variation
#'
#' @param N Population size (Integer/Numeric)
#' @param b2 Value of the finite population kurtosis (Double)
#' @param cv0 Target coefficient of variation (Double)
#'
#' @export
sample_size_cv_srswr <- function(N, b2, cv0) {

  if (cv0 <= 0) {
    stop("Target coefficient of variation 'cv0' must be strictly positive.")
  }
  
  a1 <- N * (N - 2)
  a2 <- (N - 1)^2
  a3 <- N^2 * cv0^2
  a4 <- a2 * b2
  
  a5 <- a1 * (a1 + 2)
  a6 <- a3 * (a3 + 10 * a2)
  a7 <- a4 * (a4 - 2 * (a2 + a3))
  
  num  <- a4 - a2 + sqrt(a5 + a6 + a7 + 1)
  deno <- 2 * a3
  
  # Returns the final calculation directly
  0.5 + (num / deno)
}


#' Sample size determination for estimating the variance of a finite population in the case of simple random sampling with replacement (SRSWOR), calculated from a target coefficient of variation
#'
#' @param gN Population size (Double/Numeric)
#' @param b2 Value of the finite population kurtosis (Double)
#' @param cv0 Target coefficient of variation (Double)
#'
#' @export
sample_size_cv_srswor <- function(N, b2, cv0) {

  if (cv0 <= 0) {
    stop("Target coefficient of variation 'cv0' must be strictly positive.")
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
  
  num  <- a9 + sqrt(a8 + a10 + a11 + 9)
  deno <- 2 * ((N - 1) * a5 + a6 - N^2 + 3)
  
  # Return the final result
  num / deno
}


#' xi-expectation of the p-variance of the sample variance : finite population, simple random sampling without replacement (SRSWOR)
#'
#' @param N Population size (Integer/Numeric)
#' @param n Sample size (Integer/Numeric)
#' @param mu2 Value of the finite-population second central moment (Double)
#' @param mu4 Value of the finite-population fourth central moment (Double)
#'
#' @export
expected_var_variance_srswor <- function(N, n, mu2, mu4) {
  
  # Error Handling
  if (n < 4) {
    stop("Sample size 'n' must be greater than 3.")
  }
  if (n > N) {
    stop("Sample size 'n' cannot be larger than population size 'N'.")
  }


  c3 <- N * (n - 1) - (n - 1)
  c4 <- N * (n - 3) - 3 * (n - 1)
  
  num  <- (N - n) * (c3 * mu4 - c4 * mu2^2)
  deno <- n * (n - 1) * N * (N - 1)
  
  # Return the final result
  num / deno
}


#' xi-expectation of the p-variance of the sample variance : finite population, simple random sampling with replacement (SRSWR)
#'
#' @param N Population size (Integer/Numeric)
#' @param n Sample size (Integer/Numeric)
#' @param mu2 Finite-population second central moment (Double)
#' @param mu4 Finite-population fourth central moment (Double)
#'
#' @export
expected_var_variance_srswr <- function(N, n, mu2, mu4) {
  if (n < 4) {
    stop("Sample size 'n' must be greater than 3.")
  }

  # Calculation (Replacing gN with N and pn with n)
  c1 <- N^2 * (n - 1) + (N - 1) * (6 - 4 * n)
  c2 <- N * (3 * (N - 4) - n * (N - 8)) - 6 * (2 * n - 3)
  
  num  <- (N - 1) * (c1 * mu4 + c2 * mu2^2)
  deno <- n * (n - 1) * N^3
  
  num / deno
}


#' Sample Size Calculation based on CV of Variance (SRSWR)
#'
#' @param N Population size (Integer/Numeric)
#' @param beta2 Value of the kurtosis (Double)
#' @param cv0 Target coefficient of variation (Double)
#'
#' @export
sample_size_cv_srswr_superpop <- function(N, beta2, cv0) {
  # Error Handling

  if (cv0 <= 0) {
    stop("Target coefficient of variation 'cv0' must be strictly positive.")
  }
  
  # Terms with N only
  a1 <- N * (N - 5)
  a2 <- (N - 1) * (N * (N - 8) + 8)
  a3 <- N * (N * (N - 10) + 41) - 88
  a4 <- N * (N * (N - 14) + 73) - 188
  a5 <- N * (N * (N - 18) + 121) - 384
  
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
  
  # Core calculation
  num  <- a15 + sqrt(a6 * a7 + a9 + a11 - a14 + a16 + 144)
  deno <- 2 * a6
  
  num / deno
}


