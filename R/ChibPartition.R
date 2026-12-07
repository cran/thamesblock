#' Computes the ChibPartition estimator
#'
#' @param lps           log-prior + log-likelihood values (collapsed sample)
#' @param clusterList   the posterior sample of cluster allocations
#' @param num_clusters  the number of clusters
#'
#' @importFrom mclust adjustedRandIndex
#'
#' @returns the estimated logarithm of the reciprocal marginal likelihood
#' @export
#'
#' @references Hairault, A., Robert, C. P., Rousseau, J. (2022). Evidence
#' estimation in finite and infinite mixture models and applications.
#' arXiv preprint arXiv:2205.05416.
#'
#' @examples
#' # Undirected graph with one edge (1, 2), independent uniform block
#' # probabilities, and Dirichlet(1, 1) cluster proportions.
#' states <- as.matrix(expand.grid(rep(list(0:1), 4)))
#' log_joint <- function(draws) {
#'   apply(as.matrix(draws), 1, function(z) {
#'     sizes <- tabulate(z + 1L, 2L)
#'     log_prior <- lbeta(1 + sizes[1], 1 + sizes[2])
#'     dyads <- c(choose(sizes[1], 2), prod(sizes), choose(sizes[2], 2))
#'     edges <- as.integer(0:2 == sum(z[1:2]))
#'     log_prior + sum(lbeta(1 + edges, 1 + dyads - edges))
#'   })
#' }
#' set.seed(37)
#' draws <- states[sample.int(nrow(states), 80, replace = TRUE,
#'                            prob = exp(log_joint(states))), , drop = FALSE]
#' ChibPartition(log_joint(draws), asplit(draws, 1), 2)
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
