#' Computes the RISVB estimator for block models
#'
#' @param num_clusters  the number of clusters
#' @param lps           log-prior + log-likelihood values (collapsed sample)
#' @param clustermat    the posterior sample of cluster allocations
#' @param split         splits the sample in two parts if true
#'
#' Literature:
#'"Simulation-consistent Estimation of the Marginal Likelihood for Block Models"
#' by Martin Metodiev, Marie Perrot-Dockès, Guilhem Fouetillou, Pierre Latouche,
#' and Adrian E. Raftery
#' "Accurate Computation of Marginal Data Densities Using Variational Bayes"
#' by Gholamreza Hajargasht and Tomasz Wozniak
#'
#' @export
#' @returns A list containing the estimated log reciprocal marginal likelihood
#'   (\code{log_zhat_inv}) and its lower and upper 95 percent confidence
#'   limits (\code{log_zhat_inv_L} and \code{log_zhat_inv_U}).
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
#' risvb(2, log_joint(draws), draws)
risvb = function(num_clusters, lps, clustermat, split=TRUE){

  if(num_clusters>10){
    stop("G is too large. For loop length extends 3628800.", call. = FALSE)
  }

  p0 = 1 - mean(sapply(1:num_clusters,
                       function(g) mean(rowSums((clustermat+1)==g)>0)))
  if((p0>0)&(num_clusters>2)){
    stop("There are empty clusters. Please lower num_clusters or use
         compute_nobile_identity",
         call. = FALSE)
  }

  # relabel the clustermat so that it is possible to compute ergodic estimators
  clustermap = clustermat[which.max(lps),]
  clustermat = relabel_with_ECR(num_clusters,
                                clustermat,
                                clustermap)

  if(split){
    clustermat_first_half = clustermat[1:floor(nrow(clustermat)/2),]
    lps_first_half = lps[1:floor(length(lps)/2)]
  } else{
    clustermat_first_half = clustermat
    lps_first_half = lps
  }

  # compute conditional probabilities and split in first and second half
  n = ncol(clustermat)
  conditional_probabilities = zhat(num_clusters, clustermat_first_half)

  # stabilize numerically and renormalize
  conditional_probabilities[conditional_probabilities==0] =
    1/(nrow(clustermat_first_half)+2)
  conditional_probabilities =
    conditional_probabilities/rowSums(conditional_probabilities)

  # only use the second half for computation
  if(split){
    lps_second_half = lps[(floor(length(lps)/2)+1):length(lps)]
    clustermat_second_half =
      clustermat[(floor(nrow(clustermat)/2)+1):nrow(clustermat),]
    lps = lps_second_half
    clustermat = clustermat_second_half
  }

  maxcut <- log(.Machine$double.xmax) - log(num_clusters)
  mincut <- log(.Machine$double.xmin)

  # compute the VB estim over all permutations
  log_multinom_density = matrix(nrow=length(combinat::permn(num_clusters)),
                                ncol=length(lps))
  for(k in seq_along(combinat::permn(num_clusters))){
    perm = combinat::permn(num_clusters)[[k]]
    clustermat_permuted = permute_clustermat(clustermat,perm) + 1
    multinom_density = matrix(0, ncol=ncol(clustermat),
                              nrow=nrow(clustermat))
    for(g in 1:num_clusters){
      multinom_density = multinom_density +
        (clustermat_permuted==g) *
        t(matrix(rep(conditional_probabilities[,g],length(lps)),
                 ncol=length(lps)))
    }
    log_multinom_density[k,] = rowSums(log(multinom_density))
  }
  log_multinom_density = log(colSums(exp(log_multinom_density)))-
    lfactorial(num_clusters)

  log_zhat_inv  = log(mean(exp(log_multinom_density-lps-
                                 max(log_multinom_density-lps)))) +
    max(log_multinom_density-lps)

  if(var(lps)<1e-10){
    # no standard error if sampler is constant
    standard_error <- 0
    # calculate 95% lower bound
    log_zhat_inv_L <- log_zhat_inv
    # calculate 95% upper bound
    log_zhat_inv_U <- log_zhat_inv
  } else{
    # estimate ar(1) model for lps
    lp_ar <- ar(exp(log_multinom_density-lps-max(log_multinom_density-lps)),
                order.max=1)
    phi <- lp_ar$partialacf[1]

    # correct standard error for autocorrelation
    standard_error <- sd(exp(log_multinom_density-
                               lps-max(log_multinom_density-lps)))/
      ((1-phi)*sqrt(nrow(clustermat))*
         mean(exp(log_multinom_density-lps-max(log_multinom_density-lps))))

    # calculate 95% lower bound
    log_zhat_inv_L <- log_zhat_inv + log(trunc_quantile(0.025,standard_error))

    # calculate 95% upper bound
    log_zhat_inv_U <- log_zhat_inv + log(trunc_quantile(0.975,standard_error))
  }

  return(list(log_zhat_inv=log_zhat_inv,
              log_zhat_inv_U=log_zhat_inv_U,
              log_zhat_inv_L=log_zhat_inv_L))
}
