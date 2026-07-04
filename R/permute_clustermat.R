#' Permutes the allocation vectors according to a given permutation
#'
#' @param clustermat  matrix of allocation vectors
#' @param perm        a vector with values from 1 to the number of clusters
#'
#' @keywords internal
#' @returns the permuted matrix of allocation vectors
permute_clustermat = function(clustermat, perm){
  # Important! 1-based
  clustermat_plus_one = clustermat + 1

  # so that we are able to differentiate between "old' and "new" integers
  clustermat_plus_one = -clustermat_plus_one
  G = max(perm)

  # treat permutation as "look up table"; permute per each value of g
  for(g in (1:G)){
    clustermat_plus_one[clustermat_plus_one==(-g)] = perm[g]
  }
  return(clustermat_plus_one - 1)
}
