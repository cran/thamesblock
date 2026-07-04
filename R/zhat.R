#' Computes the conditional probabilities of each data point
#'
#' @param num_clusters  number of clusters
#' @param clustermat    the posterior sample of cluster allocations
#'
#' @keywords internal
#' @returns an (n x G) matrix of probabilities, where n is the data size,
#' G the number of clusters
zhat = function(num_clusters, clustermat){
  # Create a matrix of relative frequencies
  freq_mat <- sapply(as.data.frame(clustermat),
                     function(col) table(factor(col,
                                                levels = 0:(num_clusters-1)))) /
    nrow(clustermat)
  return(t(freq_mat))
}
