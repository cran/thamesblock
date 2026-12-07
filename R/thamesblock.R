#' Computes the THAMES for the stochastic block model
#'
#' @param num_clusters  the number of clusters
#' @param logpost Function taking an allocation matrix and returning one
#'   collapsed log prior plus log likelihood per row.
#' @param clustermat    the posterior sample of cluster allocations
#' @param split         splits the sample in two parts if true
#' @param seed          the seed
#'
#' @export
#' @returns A list containing the estimated log reciprocal marginal likelihood
#'   (\code{log_zhat_inv}) and its lower and upper 95 percent confidence
#'   limits (\code{log_zhat_inv_L} and \code{log_zhat_inv_U}).
#'
#' @references Martin Metodiev, Marie Perrot-Dockès, Guilhem Fouetillou, Pierre
#' Latouche, Adrian E. Raftery. "Simulation-consistent Estimation of the
#' Marginal Likelihood for Block Models."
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
#' thamesblock(2, log_joint, draws)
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

  prepared = prepare_thames_sample(num_clusters, logpost, clustermat, split, seed)
  thames_threshold_grid(prepared)
}

thames_threshold_grid = function(prepared){
  supported_scores = prepared$lps[prepared$num_inA > 0]
  if (!length(supported_scores)) {
    stop("The truncation set contains no posterior draws.", call. = FALSE)
  }

  alpha_grid = (10:0)/10
  limits = stats::quantile(prepared$lps_first_half, 1-alpha_grid, names=FALSE) - 1e-10
  # Beyond the largest supported score the inverse estimate is log(0)
  # for this cutoff and every stricter cutoff.
  limits = limits[limits <= max(supported_scores)]
  estimates = lapply(limits, function(limit) estimate_thames_cutoff(prepared, limit))

  # Keep the original preference for the strictest cutoff on tied errors.
  eligible = Filter(function(x) !is.infinite(x$log_zhat_inv), rev(estimates))
  best = which.min(vapply(eligible, function(x) x$standard_error, numeric(1)))
  list(log_zhat_inv   = sapply(eligible, function(x) x$log_zhat_inv)[best],
       log_zhat_inv_U = sapply(eligible, function(x) x$log_zhat_inv_U)[best],
       log_zhat_inv_L = sapply(eligible, function(x) x$log_zhat_inv_L)[best])
}
