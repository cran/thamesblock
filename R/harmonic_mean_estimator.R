#' Computes the harmonic mean estimator
#'
#' @param logliks     the log-likelihood values
#'
#' @returns the estimated logarithm of the reciprocal marginal likelihood
#' @export
#' @references Newton, M. A., & Raftery, A. E. (1994). Approximate Bayesian
#' inference with the weighted likelihood bootstrap. Journal of the Royal
#' Statistical Society Series B: Statistical Methodology, 56(1), 3-26.
#'
#' @examples
#' logliks <- log(c(0.20, 0.35, 0.50, 0.25))
#' harmonic_mean_estimator(logliks)
harmonic_mean_estimator = function(logliks){
  return(log(mean(exp(-logliks - max(logliks)))) + max(logliks))
}
