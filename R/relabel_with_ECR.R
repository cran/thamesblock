#' Relabels a sample of allocation vectors via the ECR algorithm
#'
#' @param num_clusters  the number of clusters
#' @param clustermat    the posterior sample of cluster allocations
#' @param clustermap    the MAP of the cluster allocations
#'
#' @keywords internal
#' @returns the relabelled posterior sample
relabel_with_ECR = function(num_clusters, clustermat, clustermap){
  # compute the label switching (it is 1-based)
  clustermat_plus_one = clustermat + 1
  clustermap_plus_one = c(clustermap) + 1
  #browser()
  ecr_results = label.switching::ecr(clustermap_plus_one,
                                     clustermat_plus_one,
                                     num_clusters)

  # apply the element-wise permutations
  clustermat_relabelled = matrix(ncol=ncol(clustermat),nrow=nrow(clustermat))
  for(iter in 1:nrow(clustermat)){
    clustermat_relabelled[iter,] =
      permute_clustermat(clustermat[iter,],
                         ecr_results$permutations[iter,])
  }
  return(clustermat_relabelled)
}
