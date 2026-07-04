#' Computes the variational posterior probability of a allocation vector matrix
#'
#' @param clustermat    matrix of allocation vectors with values from 0 to G-1
#' @param cluster_probs posterior cluster probabilities
#'
#' @returns the variational posterior probability of a allocation vector matrix
#' @keywords internal
log_prob_clustermat = function(clustermat, cluster_probs){

  truncated_cluster_probs =
    matrix(0,ncol=ncol(cluster_probs),
           nrow=nrow(cluster_probs))
  # if conditional probabilities are not in the set they will be excluded

  if(!is.null(nrow(clustermat))){
    for(g in 1:ncol(cluster_probs)){
      truncated_cluster_probs[,g][colSums((clustermat+1)==g) > 0] =
        cluster_probs[,g][colSums((clustermat+1)==g) > 0]
    }
  } else{
    for(g in 1:ncol(cluster_probs)){
      truncated_cluster_probs[,g][((clustermat+1)==g) > 0] =
        cluster_probs[,g][((clustermat+1)==g) > 0]
    }
  }
  log_prob = sum(log(rowSums(truncated_cluster_probs)))
  return(log_prob)
}
