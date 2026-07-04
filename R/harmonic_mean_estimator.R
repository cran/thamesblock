#' Computes the harmonic mean estimator
#'
#' @param logliks     the log-likelihood values
#'
#' @returns an estimator of the reciprocal log marginal likelihood
#' @export
#' @references Newton, M. A., & Raftery, A. E. (1994). Approximate Bayesian
#' inference with the weighted likelihood bootstrap. Journal of the Royal
#' Statistical Society Series B: Statistical Methodology, 56(1), 3-26.
#'
#' @examples num_clusters = 2 # number of clusters
#' iterations = 6 # size of the MCMC sample
#' size_dataset = 10 # size of the data
#' # the MCMC sample (usually it is much larger than this)
#' clustermat = rbind(c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
#' c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
#' c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
#' c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
#' c(0, 0, 0, 0, 1, 0, 0, 0, 0, 0),
#' c(1, 0, 0, 0, 1, 0, 0, 1, 0, 0))
#'
#' # an example dataset with one edge between nodes 1 and 2, no edge otherwise
#' dataset = matrix(0, nrow=size_dataset, ncol=size_dataset)
#' dataset[1,2] = 1
#' dataset[2,1] = 1
#'
#' # should be implemented in Rcpp for optimal performance
#'
#' loglik = function(clustermat){
#' alpha_hyperparameters = matrix(1, nrow=num_clusters, ncol=num_clusters)
#' beta_hyperparameters = matrix(1, nrow=num_clusters, ncol=num_clusters)
#' loglik_values = numeric(iterations)
#' for(iter in iterations){
#' updated_alpha_hyperparameters = matrix(nrow=num_clusters, ncol=num_clusters)
#' updated_beta_hyperparameters = matrix(nrow=num_clusters, ncol=num_clusters)
#' for(cluster_index_1 in 0:(num_clusters-1)){
#'  for(cluster_index_2 in 0:(num_clusters-1)){
#'    updated_alpha_hyperparameters[cluster_index_1 + 1,
#'                                  cluster_index_2 + 1] =
#'    alpha_hyperparameters[cluster_index_1 + 1,
#'                            cluster_index_2 + 1] +
#'    sum(dataset[which(clustermat[iter,] == cluster_index_1),
#'                which(clustermat[iter,] == cluster_index_2)])
#'    updated_beta_hyperparameters[cluster_index_1 + 1,
#'                                  cluster_index_2 + 1] =
#'        beta_hyperparameters[cluster_index_1 + 1,
#'                              cluster_index_2 + 1] +
#'          sum(1 - dataset[which(clustermat[iter,] == cluster_index_1),
#'          which(clustermat[iter,] == cluster_index_2)])
#'    loglik_values[iter] = loglik_values[iter] +
#'         lgamma(alpha_hyperparameters[cluster_index_1 + 1,
#'                                      cluster_index_2 + 1] +
#'                   beta_hyperparameters[cluster_index_1 + 1,
#'                                        cluster_index_2 + 1]) +
#'        lgamma(updated_alpha_hyperparameters[cluster_index_1 + 1,
#'                                            cluster_index_2 + 1]) +
#'        lgamma(updated_beta_hyperparameters[cluster_index_1 + 1,
#'                                            cluster_index_2 + 1]) -
#'        lgamma(updated_alpha_hyperparameters[cluster_index_1 + 1,
#'                                              cluster_index_2 + 1] +
#'              updated_beta_hyperparameters[cluster_index_1 + 1,
#'                                          cluster_index_2 + 1]) -
#'        lgamma(alpha_hyperparameters[cluster_index_1 + 1,
#'                                    cluster_index_2 + 1]) -
#'        lgamma(beta_hyperparameters[cluster_index_1 + 1,
#'                                    cluster_index_2 + 1])
#'      }
#'    }
#'  }
#' return(loglik_values)
#'}
#'logliks = loglik(clustermat)
#'harmonic_mean_estimator(logliks=logliks)
harmonic_mean_estimator = function(logliks){
  return(log(mean(exp(-logliks - max(logliks)))) + max(logliks))
}
