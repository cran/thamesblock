#' Nobile's identity for the marginal likelihood
#'
#' This function, partially copied from the thamesmix package, uses the identity
#' from Nobile (2004, 2007) to compute an estimate of the marginal likelihood
#' of a stochastic block model with G clusters given an estimate of the marginal
#' likelihood of a stochastic block model with G-1 clusters and an estimate of
#' the proportion of empty components.
#'
#' The identity uses log marginal likelihoods. The posterior empty-label
#' probability is pooled across labels, which assumes exchangeability.
#'
#' @param logZhatGminus1  log marginal likelihood estimate with one fewer component
#' @param clustermat      the posterior sample of cluster allocations
#' @param dirichlet_vec   Dirichlet shapes for the exchangeable cluster labels
#' @param size_dataset    size of the data
#'
#' @return estimated log marginal likelihood for G
#'
#' @references Nobile, A. (2004).  On the posterior distribution of the number
#' of components in a finite mixture. The Annals of Statistics 32(5), 2044–2073.
#'
#' Nobile, A. (2007). Bayesian finite mixtures: a note on prior specification
#' and posterior computation.arXiv preprint arXiv:0711.0458.
#'
#' Martin Metodiev, Marie Perrot-Dockès, Guilhem Fouetillou, Pierre Latouche,
#' Adrian E. Raftery. "Simulation-consistent Estimation of the Marginal
#' Likelihood for Block Models."
#'
#' @export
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
#' compute_nobile_identity(logZhatGminus1 = -909.49,
#' clustermat = clustermat,
#' dirichlet_vec = rep(1,num_clusters),
#' size_dataset=size_dataset)
#'
compute_nobile_identity =
  function(logZhatGminus1,
           clustermat,
           dirichlet_vec,
           size_dataset){
    G = length(dirichlet_vec)

    p0hat_value = 1 - mean(sapply(1:G,
                         function(g) mean(rowSums((clustermat+1)==g)>0)))

    return(lgamma(sum(dirichlet_vec))+
             lgamma(size_dataset+sum(dirichlet_vec[-length(dirichlet_vec)]))-
             lgamma(sum(dirichlet_vec[-length(dirichlet_vec)]))-
             lgamma(size_dataset+sum(dirichlet_vec))+
             logZhatGminus1-
             log(p0hat_value))
  }
