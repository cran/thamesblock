#' Computes a variational approximation of the log-variance of the THAMES
#'
#' @param clustermat    the posterior sample of cluster allocations
#' @param cluster_probs posterior cluster probabilities
#'
#' @keywords internal
#' @returns a variational approximation of the log-variance of the THAMES
variational_approximation_of_variance_clustermat = function(clustermat,
                                                            cluster_probs){

  truncated_inverse_cluster_probs =
    matrix(0,ncol=ncol(cluster_probs),
           nrow=nrow(cluster_probs))
  # if conditional probabilities are not in the set they will be excluded

  #browser()
  if(!is.null(nrow(clustermat))){
    for(g in 1:ncol(cluster_probs)){
      truncated_inverse_cluster_probs[,g][colSums((clustermat+1)==g) > 0] =
        (1/cluster_probs[,g])[colSums((clustermat+1)==g) > 0]
    }
  } else{
    for(g in 1:ncol(cluster_probs)){
      truncated_inverse_cluster_probs[,g][((clustermat+1)==g) > 0] =
        (1/cluster_probs[,g])[((clustermat+1)==g) > 0]
    }
    #browser()
  }
  #browser()
  log_numerator = sum(log(rowSums(truncated_inverse_cluster_probs)))
  log_size = sum(log(rowSums(truncated_inverse_cluster_probs>0)))
  log_var = log_numerator - 2*log_size
  return(log_var)
}
