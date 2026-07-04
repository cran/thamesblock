#' Computes the THAMES for the stochastic block model
#'
#' @param num_clusters  the number of clusters
#' @param logpost       log-prior + log-likelihood values (collapsed sample)
#' @param clustermat    the posterior sample of cluster allocations
#' @param split         splits the sample in two parts if true
#' @param seed          the seed
#'
#' @export
#' @returns an estimator of the reciprocal log marginal likelihood
#'
#' @references Martin Metodiev, Marie Perrot-Dockès, Guilhem Fouetilou, Pierre
#' Latouche, Adrian E. Raftery. "Simulation-consistent Estimation of the
#' Marginal Likelihood for Block Models."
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
#'thamesblock(num_clusters=num_clusters, logpost=logpost, clustermat=clustermat)
thamesblock = function(num_clusters, logpost, clustermat, split=TRUE, seed=1){
  # relabel the clustermat so that it is possible to compute ergodic estimators
  lps = logpost(clustermat)
  clustermap = clustermat[which.max(lps),]
  clustermat = relabel_with_ECR(num_clusters,
                                clustermat,
                                clustermap)

  p0 = 1 - mean(sapply(1:num_clusters,
                       function(g) mean(rowSums((clustermat+1)==g)>0)))
  if((p0>0)&(num_clusters>2)){
    stop("There are empty clusters. Please lower num_clusters or use
         compute_nobile_identity",
         call. = FALSE)
  }

  # compute thames for different values of alpha;
  # take the value with the smallest standard deviation
  alpha_grid = (0:10)/10
  thamesblock_fixed_alpha_list = list()
  for(alpha in alpha_grid){
    thamesblock_fixed_alpha_list[[length(thamesblock_fixed_alpha_list) + 1]] =
      thamesblock_fixed_alpha(num_clusters, logpost, clustermat, alpha, split,
                              seed)
  }
  #browser()
  optim_alpha_pos =
    which.min(sapply(thamesblock_fixed_alpha_list[
      sapply(thamesblock_fixed_alpha_list,
             function(estim) !is.infinite(estim$log_zhat_inv))],
      function(estim) estim$standard_error))
  return(list(log_zhat_inv=sapply(thamesblock_fixed_alpha_list[
    sapply(thamesblock_fixed_alpha_list,
           function(estim) !is.infinite(estim$log_zhat_inv))],
    function(estim) estim$log_zhat_inv)[optim_alpha_pos]))
}
