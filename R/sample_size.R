#' Expected finite population kurtosis under a superpopulation model (approximation)
#'
#' @description
#' Calculates an approximation of the superpopulation expectation of the finite population kurtosis \eqn{B_2}
#'
#' @param N Population size (Integer/Numeric)
#' @param kurtosis Superpopulation kurtosis \eqn{\beta_2} (Double)
#'
#' @return A numeric value representing the superpopulation expectation approximation.
#'
#' @references
#' Aubry, P., 2026. On the sample size determination for population
#' variance estimation. Communications in Statistics - Simulation and
#' Computation. Eq. 13.
#'
#' @export
superpop.expect.b2.approx <- function(N, kurtosis) {
  func_name <- deparse(sys.call()[[1]])
  if (!is.numeric(N) || length(N) != 1) {
    stop(sprintf("[%s] Population size 'N' must be a numeric scalar.", func_name),
         call. = FALSE)
  }
  if (!is.numeric(kurtosis) || length(kurtosis) != 1) {
    stop(sprintf("[%s] 'kurtosis' must be a numeric scalar.", func_name),
         call. = FALSE)
  }
  if (N != floor(N)) {
    stop(sprintf("[%s] Population size 'N' must be an integer value.", func_name),
         call. = FALSE)
  }
  if (N < 4) {
    stop(sprintf("[%s] Population size 'N' must be at least 4.", func_name),
         call. = FALSE)
  }
  if (kurtosis < 1) {
    stop(sprintf("[%s] Kurtosis must be at least 1.", func_name),
         call. = FALSE)
  }
  .Call("R_SuperpopExpB2_Approx", N, kurtosis)

}
#' Sample size determination for population variance estimation
#'
#' @description
#' Computes the theoretical (real-valued) sample size \eqn{n_0} required to
#' estimate the population variance, subject to a target threshold on the
#' coefficient of variation, together with the rounded integer sample
#' size \eqn{n^\ast} and the coefficient of variation achieved for that integer
#' size. Covers the infinite-population (\code{pop.size = Inf}) and the
#' finite-population cases (finite-population kurtosis, or either of the
#' two superpopulation approaches).
#'
#' @param kurtosis Kurtosis (Double), kurtosis >= 1. Under
#'   \code{framework = "finite"}, this is the finite-population kurtosis and
#'   is further bounded above by \eqn{(N^2-3N+3)/(N-1)}; under any other
#'   value of \code{framework} (or when \code{pop.size = Inf}), this is a
#'   superpopulation kurtosis, unbounded above.
#' @param CV.max Target (maximum) threshold on the coefficient of variation
#'   (Double), > 0
#' @param pop.size Population size (Double), either \code{Inf} for the
#'   infinite-population case, or an integer value >= 4. Defaults to
#'   \code{Inf}.
#' @param method Sampling method, one of \code{"srswr"} or \code{"srswor"}
#'   (String). Ignored (with a warning if explicitly supplied) when
#'   \code{pop.size = Inf}. Defaults to \code{"srswor"}.
#' @param framework One of \code{"finite"}, \code{"superpop_approx"}, or
#'   \code{"superpop_exact"} (String):
#'   \describe{
#'     \item{\code{"finite"}}{\code{kurtosis} is used as the
#'       finite-population kurtosis directly.}
#'     \item{\code{"superpop_approx"}}{\code{kurtosis} is a superpopulation
#'       kurtosis, used to approximate the superpopulation expectation of
#'       the (unknown) finite-population kurtosis (the "first approach");
#'       this approximated expectation is then substituted for the
#'       finite-population kurtosis in the finite-population formulas used
#'       in the \code{"finite"} case.}
#'     \item{\code{"superpop_exact"}}{\code{kurtosis} is a superpopulation
#'       kurtosis, used directly in the superpopulation-framework formulas
#'       (the "second approach").}
#'   }
#'   Ignored (with a warning if explicitly supplied) when
#'   \code{pop.size = Inf}. Defaults to \code{"finite"}.
#' @param epsilon Numerical tolerance for equality (Double); a value <= 0
#'   requests the kernel's default tolerance
#' @param computation Method used to compute \eqn{n_0} (String). Currently
#'   only \code{"quadratic_solver"} is implemented; this argument is kept
#'   for forward compatibility with future computation methods.
#' @param decimals Number of decimal places used when printing the result
#'   (Integer, >= 0). Defaults to \code{4}.
#'
#' @return An object of class \code{"lastat.sample.size"}, a list with components:
#' \item{n0}{Theoretical (real-valued) sample size}
#' \item{n.star}{Rounded integer sample size \eqn{n^\ast}, \code{max(2, ceiling(n0))}}
#' \item{CV.max}{The target threshold, as supplied}
#' \item{cv.achieved}{Coefficient of variation achieved at \code{n.star}}
#' \item{pop.size}{As supplied (or defaulted)}
#' \item{method, framework}{As supplied (or defaulted); \code{NA} when
#'   \code{pop.size = Inf}, since they are not applicable to the
#'   infinite-population case}
#' \item{computation}{As supplied (or defaulted)}
#'
#' @references
#' Aubry, P., 2026. On the sample size determination for population
#' variance estimation. Communications in Statistics - Simulation and
#' Computation.
#'
#' @export
sample.size.var <- function(kurtosis, CV.max, pop.size = Inf,
                            method = "srswor", framework = "finite",
                            epsilon = 0, computation = "quadratic_solver",
                            decimals = 4) {
  func_name <- deparse(sys.call()[[1]])

  if (!is.numeric(kurtosis) || length(kurtosis) != 1) {
    stop(sprintf("[%s] 'kurtosis' must be a numeric scalar.", func_name),
         call. = FALSE)
  }
  if (!is.numeric(CV.max) || length(CV.max) != 1) {
    stop(sprintf("[%s] 'CV.max' must be a numeric scalar.", func_name),
         call. = FALSE)
  }
  if (length(pop.size) != 1 || !is.numeric(pop.size)) {
    stop(sprintf("[%s] 'pop.size' must be a numeric scalar, or Inf.", func_name),
         call. = FALSE)
  }
  if (!is.numeric(epsilon) || length(epsilon) != 1) {
    stop(sprintf("[%s] 'epsilon' must be a numeric scalar.", func_name),
         call. = FALSE)
  }
  if (!(computation %in% c("quadratic_solver"))) {
    stop(sprintf("[%s] 'computation' must be \"quadratic_solver\" (no other method is currently implemented).", func_name),
         call. = FALSE)
  }
  if (!is.numeric(decimals) || length(decimals) != 1 || decimals != floor(decimals) || decimals < 0) {
    stop(sprintf("[%s] 'decimals' must be a non-negative integer.", func_name),
         call. = FALSE)
  }
  computation.code <- computation.quadratic_solver

  is.infinite.pop <- is.infinite(pop.size)
  if (!is.infinite.pop) {
    if (pop.size != floor(pop.size)) {
      stop(sprintf("[%s] 'pop.size' must be an integer value, or Inf.", func_name),
           call. = FALSE)
    }
    if (pop.size < 4) {
      stop(sprintf("[%s] 'pop.size' must be at least 4, or Inf.", func_name),
           call. = FALSE)
    }
  }

  if (CV.max <= 0) {
    stop(sprintf("[%s] 'CV.max' must be strictly positive.", func_name),
         call. = FALSE)
  }

  if (is.infinite.pop) {
    if (!missing(method)) {
      warning(sprintf("[%s] 'method' is ignored when pop.size = Inf.", func_name),
              call. = FALSE)
    }
    if (!missing(framework)) {
      warning(sprintf("[%s] 'framework' is ignored when pop.size = Inf.", func_name),
              call. = FALSE)
    }
  } else {
    if (!(method %in% c("srswr", "srswor"))) {
      stop(sprintf("[%s] 'method' must be \"srswr\" or \"srswor\".", func_name),
           call. = FALSE)
    }
    if (!(framework %in% c("finite", "superpop_approx", "superpop_exact"))) {
      stop(sprintf("[%s] 'framework' must be \"finite\", \"superpop.approx\", or \"superpop.exact\".", func_name),
           call. = FALSE)
    }
  }

  if (!is.infinite.pop && framework == "finite") {
    b2.max <- (pop.size^2 - 3 * pop.size + 3) / (pop.size - 1)
    if (kurtosis < 1 || kurtosis > b2.max) {
      stop(sprintf("[%s] 'kurtosis' must be between 1 and %.6g for pop.size = %g.",
                   func_name, b2.max, pop.size),
           call. = FALSE)
    }
  } else {
    if (kurtosis < 1) {
      stop(sprintf("[%s] 'kurtosis' must be at least 1.", func_name),
           call. = FALSE)
    }
  }

  eff.kurtosis <- kurtosis

  if (is.infinite.pop) {
    n0 <- .Call("R_SampleSizeVar_IID", kurtosis, CV.max, epsilon, computation.code)
  } else {
    method.code <- if (method == "srswr") sampling.method.srswr else sampling.method.srswor

    if (framework == "finite") {
      n0 <- .Call("R_SampleSizeVar", pop.size, kurtosis, CV.max, epsilon,
                  computation.code, method.code, sampling.framework.finite)
    } else if (framework == "superpop_approx") {
      eff.kurtosis <- .Call("R_SuperpopExpB2_Approx", pop.size, kurtosis)
      n0 <- .Call("R_SampleSizeVar", pop.size, eff.kurtosis, CV.max, epsilon,
                  computation.code, method.code, sampling.framework.finite)
    } else { # "superpop_exact"
      n0 <- .Call("R_SampleSizeVar", pop.size, kurtosis, CV.max, epsilon,
                  computation.code, method.code, sampling.framework.superpop)
    }
  }

  n.star <- max(2, ceiling(n0))

  if (is.infinite.pop) {
    cv.achieved <- .Call("R_CV_S2_IID", n.star, kurtosis)
  } else if (framework %in% c("finite", "superpop_approx")) {
    cv.achieved <- if (method == "srswr") {
      .Call("R_CV_S2_SRSWR", pop.size, n.star, eff.kurtosis)
    } else {
      .Call("R_CV_S2_SRSWOR", pop.size, n.star, eff.kurtosis)
    }
  } else { # "superpop_exact"
    cv.achieved <- if (method == "srswr") {
      .Call("R_CV_SuperpopExpDesignVar_SRSWR", pop.size, n.star, kurtosis)
    } else {
      .Call("R_CV_SuperpopExpDesignVar_SRSWOR", pop.size, n.star, kurtosis)
    }
  }

  result <- list(n0 = n0, n.star = n.star, CV.max = CV.max, cv.achieved = cv.achieved,
                 pop.size = pop.size,
                 method = if (is.infinite.pop) NA_character_ else method,
                 framework = if (is.infinite.pop) NA_character_ else framework,
                 computation = computation)
  class(result) <- "lastat.sample.size"
  result
}

#' @export
print.lastat.sample.size <- function(x, decimals = x$decimals, ...) {
  cat(sprintf("Theoretical sample size (n0):  %s\n", formatC(x$n0, digits = decimals, format = "f")))
  cat(sprintf("Recommended sample size (n*):  %d\n", x$n.star))
  cat(sprintf("Target CV.max:                 %s\n", formatC(x$CV.max, digits = decimals, format = "f")))
  cat(sprintf("CV achieved at n*:             %s\n", formatC(x$cv.achieved, digits = decimals, format = "f")))
  invisible(x)
}

#' Coefficient of variation of the sample variance
#'
#' @description
#' Computes the theoretical coefficient of variation of the sample variance
#' \eqn{S^2_n} achieved by a sample of a given size, for the
#' infinite-population case (\code{pop.size = Inf}) or the finite-population
#' case (finite-population kurtosis, or either of the two superpopulation
#' approaches).
#'
#' @param kurtosis Kurtosis (Double), kurtosis >= 1. Under
#'   \code{framework = "finite"}, this is the finite-population kurtosis and
#'   is further bounded above by \eqn{(N^2-3N+3)/(N-1)}; under any other
#'   value of \code{framework} (or when \code{pop.size = Inf}), this is a
#'   superpopulation kurtosis, unbounded above.
#' @param sample.size Sample size (Double), >= 2. Under
#'   \code{pop.size} finite and \code{method = "srswor"}, further bounded
#'   above by \code{pop.size}; no such bound applies under
#'   \code{method = "srswr"}, since sampling is with replacement.
#' @param pop.size Population size (Double), either \code{Inf} for the
#'   infinite-population case, or an integer value >= 4. Defaults to
#'   \code{Inf}.
#' @param method Sampling method, one of \code{"srswr"} or \code{"srswor"}
#'   (String). Ignored (with a warning if explicitly supplied) when
#'   \code{pop.size = Inf}. Defaults to \code{"srswor"}.
#' @param framework One of \code{"finite"}, \code{"superpop_approx"}, or
#'   \code{"superpop_exact"} (String), with the same meaning as in
#'   \code{\link{sample.size.var}}. Ignored (with a warning if explicitly
#'   supplied) when \code{pop.size = Inf}. Defaults to \code{"finite"}.
#'
#' @return A numeric value: the coefficient of variation of the sample
#'   variance \eqn{S^2_n}.
#'
#' @references
#' Aubry, P., 2026. On the sample size determination for population
#' variance estimation. Communications in Statistics - Simulation and
#' Computation.
#'
#' @export
cv.s2 <- function(kurtosis, sample.size, pop.size = Inf,
                   method = "srswor", framework = "finite") {
  func_name <- deparse(sys.call()[[1]])

  if (!is.numeric(kurtosis) || length(kurtosis) != 1) {
    stop(sprintf("[%s] 'kurtosis' must be a numeric scalar.", func_name),
         call. = FALSE)
  }
  if (!is.numeric(sample.size) || length(sample.size) != 1) {
    stop(sprintf("[%s] 'sample.size' must be a numeric scalar.", func_name),
         call. = FALSE)
  }
  if (sample.size < 2) {
    stop(sprintf("[%s] 'sample.size' must be at least 2.", func_name),
         call. = FALSE)
  }
  if (length(pop.size) != 1 || !is.numeric(pop.size)) {
    stop(sprintf("[%s] 'pop.size' must be a numeric scalar, or Inf.", func_name),
         call. = FALSE)
  }

  is.infinite.pop <- is.infinite(pop.size)
  if (!is.infinite.pop) {
    if (pop.size != floor(pop.size)) {
      stop(sprintf("[%s] 'pop.size' must be an integer value, or Inf.", func_name),
           call. = FALSE)
    }
    if (pop.size < 4) {
      stop(sprintf("[%s] 'pop.size' must be at least 4, or Inf.", func_name),
           call. = FALSE)
    }
  }

  if (is.infinite.pop) {
    if (!missing(method)) {
      warning(sprintf("[%s] 'method' is ignored when pop.size = Inf.", func_name),
              call. = FALSE)
    }
    if (!missing(framework)) {
      warning(sprintf("[%s] 'framework' is ignored when pop.size = Inf.", func_name),
              call. = FALSE)
    }
  } else {
    if (!(method %in% c("srswr", "srswor"))) {
      stop(sprintf("[%s] 'method' must be \"srswr\" or \"srswor\".", func_name),
           call. = FALSE)
    }
    if (!(framework %in% c("finite", "superpop_approx", "superpop_exact"))) {
      stop(sprintf("[%s] 'framework' must be \"finite\", \"superpop.approx\", or \"superpop.exact\".", func_name),
           call. = FALSE)
    }
    if (method == "srswor" && sample.size > pop.size) {
      stop(sprintf("[%s] 'sample.size' must be at most 'pop.size' under method = \"srswor\".", func_name),
           call. = FALSE)
    }
  }

  if (!is.infinite.pop && framework == "finite") {
    b2.max <- (pop.size^2 - 3 * pop.size + 3) / (pop.size - 1)
    if (kurtosis < 1 || kurtosis > b2.max) {
      stop(sprintf("[%s] 'kurtosis' must be between 1 and %.6g for pop.size = %g.",
                   func_name, b2.max, pop.size),
           call. = FALSE)
    }
  } else {
    if (kurtosis < 1) {
      stop(sprintf("[%s] 'kurtosis' must be at least 1.", func_name),
           call. = FALSE)
    }
  }

  if (is.infinite.pop) {
    return(.Call("R_CV_S2_IID", sample.size, kurtosis))
  }

  if (framework %in% c("finite", "superpop_approx")) {
    eff.kurtosis <- kurtosis
    if (framework == "superpop_approx") {
      eff.kurtosis <- .Call("R_SuperpopExpB2_Approx", pop.size, kurtosis)
    }
    if (method == "srswr") {
      .Call("R_CV_S2_SRSWR", pop.size, sample.size, eff.kurtosis)
    } else {
      .Call("R_CV_S2_SRSWOR", pop.size, sample.size, eff.kurtosis)
    }
  } else { # "superpop_exact"
    if (method == "srswr") {
      .Call("R_CV_SuperpopExpDesignVar_SRSWR", pop.size, sample.size, kurtosis)
    } else {
      .Call("R_CV_SuperpopExpDesignVar_SRSWOR", pop.size, sample.size, kurtosis)
    }
  }
}




#' Variance of the sample variance
#'
#' @description
#' Computes the variance of the sample variance \eqn{S^2_n} for a sample of
#' a given size, for the infinite-population case (\code{pop.size = Inf})
#' or the finite-population case -- either the design variance (\code{framework = "finite"}), or 
#' under a superpopulation distribution, the superpopulation variance
#' (\code{framework = "superpop_var"}), or the superpopulation expectation of the design
#' variance (\code{framework = "superpop_exp_design_var"}).
#'
#' @param kurtosis Kurtosis (Double), kurtosis >= 1. Under
#'   \code{framework = "finite"}, this is the finite-population kurtosis and
#'   is further bounded above by \eqn{(N^2-3N+3)/(N-1)}; under
#'   \code{framework = "superpop_var"} or \code{"superpop_exp_design_var"}
#'   (or when \code{pop.size = Inf}), this is a superpopulation kurtosis,
#'   unbounded above.
#' @param second.central.moment Second central moment (Double), > 0.
#' @param sample.size Sample size (Double), >= 2. Under
#'   \code{pop.size} finite and \code{method = "srswor"}, further bounded
#'   above by \code{pop.size}; no such bound applies under
#'   \code{method = "srswr"}, since sampling is with replacement.
#' @param pop.size Population size (Double), either \code{Inf} for the
#'   infinite-population case, or an integer value >= 4. Defaults to
#'   \code{Inf}.
#' @param method Sampling method, one of \code{"srswr"} or \code{"srswor"}
#'   (String). Ignored (with a warning if explicitly supplied) when
#'   \code{pop.size = Inf}. Defaults to \code{"srswor"}.
#' @param framework One of \code{"finite"}, \code{"superpop_var"}, or
#'   \code{"superpop_exp_design_var"} (String). Ignored (with a warning if
#'   explicitly supplied) when \code{pop.size = Inf}. Defaults to
#'   \code{"finite"}.
#'
#' @return A numeric value: the variance of \eqn{S^2_n}.
#'
#' @references
#' Aubry, P., 2026. On the sample size determination for population
#' variance estimation. Communications in Statistics - Simulation and
#' Computation.
#'
#' @export
var.s2 <- function(kurtosis, second.central.moment, sample.size, pop.size = Inf,
                   method = "srswor", framework = "finite") {
  func_name <- deparse(sys.call()[[1]])

  if (!is.numeric(kurtosis) || length(kurtosis) != 1) {
    stop(sprintf("[%s] 'kurtosis' must be a numeric scalar.", func_name),
         call. = FALSE)
  }
  if (!is.numeric(second.central.moment) || length(second.central.moment) != 1) {
    stop(sprintf("[%s] 'second.central.moment' must be a numeric scalar.", func_name),
         call. = FALSE)
  }
  if (second.central.moment <= 0) {
    stop(sprintf("[%s] 'second.central.moment' must be strictly positive.", func_name),
         call. = FALSE)
  }
  if (!is.numeric(sample.size) || length(sample.size) != 1) {
    stop(sprintf("[%s] 'sample.size' must be a numeric scalar.", func_name),
         call. = FALSE)
  }
  if (sample.size < 2) {
    stop(sprintf("[%s] 'sample.size' must be at least 2.", func_name),
         call. = FALSE)
  }
  if (length(pop.size) != 1 || !is.numeric(pop.size)) {
    stop(sprintf("[%s] 'pop.size' must be a numeric scalar, or Inf.", func_name),
         call. = FALSE)
  }

  is.infinite.pop <- is.infinite(pop.size)
  if (!is.infinite.pop) {
    if (pop.size != floor(pop.size)) {
      stop(sprintf("[%s] 'pop.size' must be an integer value, or Inf.", func_name),
           call. = FALSE)
    }
    if (pop.size < 4) {
      stop(sprintf("[%s] 'pop.size' must be at least 4, or Inf.", func_name),
           call. = FALSE)
    }
  }

  if (is.infinite.pop) {
    if (!missing(method)) {
      warning(sprintf("[%s] 'method' is ignored when pop.size = Inf.", func_name),
              call. = FALSE)
    }
    if (!missing(framework)) {
      warning(sprintf("[%s] 'framework' is ignored when pop.size = Inf.", func_name),
              call. = FALSE)
    }
  } else {
    if (!(method %in% c("srswr", "srswor"))) {
      stop(sprintf("[%s] 'method' must be \"srswr\" or \"srswor\".", func_name),
           call. = FALSE)
    }
    if (!(framework %in% c("finite", "superpop_var", "superpop_exp_design_var"))) {
      stop(sprintf("[%s] 'framework' must be \"finite\", \"superpop_var\", or \"superpop_exp_design_var\".", func_name),
           call. = FALSE)
    }
    if (method == "srswor" && sample.size > pop.size) {
      stop(sprintf("[%s] 'sample.size' must be at most 'pop.size' under method = \"srswor\".", func_name),
           call. = FALSE)
    }
  }

  if (!is.infinite.pop && framework == "finite") {
    b2.max <- (pop.size^2 - 3 * pop.size + 3) / (pop.size - 1)
    if (kurtosis < 1 || kurtosis > b2.max) {
      stop(sprintf("[%s] 'kurtosis' must be between 1 and %.6g for pop.size = %g.",
                   func_name, b2.max, pop.size),
           call. = FALSE)
    }
  } else {
    if (kurtosis < 1) {
      stop(sprintf("[%s] 'kurtosis' must be at least 1.", func_name),
           call. = FALSE)
    }
  }

  if (is.infinite.pop) {
    return(.Call("R_VarS2_IID", sample.size, kurtosis, second.central.moment))
  }

  if (framework == "finite") {
    if (method == "srswr") {
      .Call("R_VarS2_SRSWR", pop.size, sample.size, kurtosis, second.central.moment)
    } else {
      .Call("R_VarS2_SRSWOR", pop.size, sample.size, kurtosis, second.central.moment)
    }
  } else if (framework == "superpop_var") {
    if (method == "srswr") {
      .Call("R_SuperpopVarS2_SRSWR", pop.size, sample.size, kurtosis, second.central.moment)
    } else {
      .Call("R_SuperpopVarS2_SRSWOR", pop.size, sample.size, kurtosis, second.central.moment)
    }
  } else { # "superpop_exp_design_var"
    if (method == "srswr") {
      .Call("R_SuperpopExpDesignVarS2_SRSWR", pop.size, sample.size, kurtosis, second.central.moment)
    } else {
      .Call("R_SuperpopExpDesignVarS2_SRSWOR", pop.size, sample.size, kurtosis, second.central.moment)
    }
  }
}