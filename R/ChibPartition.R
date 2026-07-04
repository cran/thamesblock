#' Computes the ChibPartition estimator
#'
#' @param lps           log-prior + log-likelihood values (collapsed sample)
#' @param clusterList   the posterior sample of cluster allocations
#' @param num_clusters  the number of clusters
#'
#' @importFrom mclust adjustedRandIndex
#'
#' @returns an estimator of the reciprocal log marginal likelihood
#' @export
#'
#' @references Hairault, A., Robert, C. P., Rousseau, J. (2022). Evidence
#' estimation in finite and infinite mixture models and applications.
#' arXiv preprint arXiv:2205.05416.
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
#' clusterList = list(c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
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
#' logprior = function(clustermat){
#' dirichlet_hyperparameter_vector = rep(1, num_clusters)
#' logprior_values = numeric(iterations)
#'
#' for(iter in (1:iterations)){
#' update_dirichlet_hyperparameter_vector = numeric(num_clusters)
#' for(cluster_index in 0:(num_clusters-1)){
#'  update_dirichlet_hyperparameter_vector[cluster_index + 1] =
#'    dirichlet_hyperparameter_vector[cluster_index + 1] +
#'    sum(clustermat[iter,] == cluster_index)
#'  }
#'  logprior_values[iter] = lgamma(sum(dirichlet_hyperparameter_vector)) +
#'  sum(lgamma(dirichlet_hyperparameter_vector)) -
#'  lgamma(sum(update_dirichlet_hyperparameter_vector)) -
#'  sum(lgamma(update_dirichlet_hyperparameter_vector))
#'  }
#'    return(logprior_values)
#'    }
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
#'logpost = function(clustermat) logprior(clustermat) + loglik(clustermat)
#'lps = logpost(clustermat)
#'ChibPartition(lps=lps, clusterList=clusterList, num_clusters=num_clusters)
ChibPartition = function(lps, clusterList, num_clusters){

  clustermap = clusterList[[which.max(lps)]]
  nsamples = length(clusterList)

  num_inA = numeric(nsamples)
  num_inA =
    sapply(clusterList,
           function(cluster) mclust::adjustedRandIndex(cluster,clustermap)==1)
  series_without_truncation = exp(-(lps-max(lps)))
  series_with_truncation = series_without_truncation
  series_with_truncation[!num_inA] = 0
  log_zhat_inv  = log(mean(series_with_truncation))-max(lps)-
    lfactorial(num_clusters)
  #browser()
  return(log_zhat_inv)
}
