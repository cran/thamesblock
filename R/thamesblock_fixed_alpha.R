#' Computes the THAMES for block models for a given value of alpha
#'
#' @param num_clusters  the number of clusters
#' @param logpost       log-prior + log-likelihood function (collapsed sample)
#' @param clustermat    the posterior sample of cluster allocations
#' @param alpha         the size of the HPD region onto which we truncate
#' @param split         splits the sample in two parts if true
#' @param seed          the seed
#'
#' @keywords internal
#' @importFrom stats quantile
#' @importFrom withr with_seed
#' @returns an estimate of the log reciprocal marginal likelihood and its uncertainty
thamesblock_fixed_alpha = function(num_clusters, logpost, clustermat, alpha,
                                   split=TRUE, seed=1){
  prepared = prepare_thames_sample(num_clusters, logpost, clustermat, split, seed)
  limit = stats::quantile(prepared$lps_first_half, 1-alpha) - 1e-10
  estimate_thames_cutoff(prepared, limit)
}

# Construct the proposal and score the same uniform allocations once per fit.
prepare_thames_sample = function(num_clusters, logpost, clustermat, split, seed){
  # compute conditional probabilities and split in first and second half
  n = ncol(clustermat)
  lps = logpost(clustermat)

  if(split){
    clustermat_first_half = clustermat[1:floor(nrow(clustermat)/2),]
    lps_first_half = lps[1:floor(nrow(clustermat)/2)]
  } else{
    clustermat_first_half = clustermat
    lps_first_half = lps
  }

  conditional_probabilities = zhat(num_clusters, clustermat_first_half)

  num_inE = 1
  log_prob_clustermat_i =
    log_prob_clustermat(clustermat_first_half[which.max(lps_first_half),],
                                              conditional_probabilities)

  # order based on approximate posterior probability
  clustermat_first_half_ordered = clustermat_first_half[order(-lps_first_half),]
  log_var_approximations = rep(Inf,length(lps_first_half))

  num_inE = length(lps_first_half)
  while((num_inE>=1)&(log_prob_clustermat_i > log(20/nrow(clustermat)))){
    log_var_approximations[num_inE] =
      variational_approximation_of_variance_clustermat(
        clustermat_first_half_ordered[1:num_inE,], conditional_probabilities)
    log_prob_clustermat_i =
      log_prob_clustermat(clustermat_first_half_ordered[1:num_inE,],
                          conditional_probabilities)
    num_inE = num_inE - 1
  }

  if(sum(!is.infinite(log_var_approximations))>0){
    num_inE = which.min(log_var_approximations)
  }

  if(num_inE==1){
    E_optim_set = matrix(0,ncol=ncol(conditional_probabilities),
                         nrow=nrow(conditional_probabilities))
    E_optim_set[,1] = clustermat_first_half[which.max(lps_first_half),] + 1
  } else{
    E_optim_set =
      t(apply(clustermat_first_half_ordered[1:num_inE,],2,
              function(cluster.row) c(unique(cluster.row)+1,
                                      rep(0,num_clusters-
                                            length(unique(cluster.row))))))
  }

  rm(clustermat_first_half, clustermat_first_half_ordered)
  radii = rowSums(E_optim_set > 0)

  num_unif_sim = length(lps)

  unif_sample = matrix(nrow=n,ncol=num_unif_sim)
  for(i in 1:n){
    if(sum(E_optim_set[i,]!=0)==1){
      unif_sample[i,] = rep(E_optim_set[i,][E_optim_set[i,]!=0],num_unif_sim)
    }else{
      unif_sample[i,] = with_seed(seed=seed+i,
                                  sample(E_optim_set[i,][E_optim_set[i,]!=0],
                                         size=num_unif_sim,replace=TRUE))
    }
  }

  # simulate uniform sample on the optimal set and compute the correction
  unif_sample_lps = logpost(Matrix::t(unif_sample-1))
  rm(unif_sample)

  # only use the second half for computation
  if(split){
    lps_second_half = lps[(floor(length(lps)/2)+1):length(lps)]
    clustermat_second_half =
      clustermat[(floor(nrow(clustermat)/2)+1):nrow(clustermat),]
    lps = lps_second_half
    clustermat = clustermat_second_half
  }

  ### BEGIN MINIMIZE THE NUMBER OF PERMUTATIONS ###
  points_positions = numeric(num_clusters)
  if(sum(rowSums(E_optim_set>0)==1)>0){# only works if there are fixed points
    E_optim_set_fixed_points = E_optim_set[,1] * (rowSums(E_optim_set>0)==1)
    for(g in 1:num_clusters){
      if(sum(E_optim_set_fixed_points==g)>0){
        points_positions[g] = which(E_optim_set_fixed_points==g)[1]
      }
    }
  }
  fixed_points = which(points_positions>0)
  fixed_points_positions = points_positions[points_positions>0]
  fixed_points_ordering = sort(points_positions,index.return=TRUE)$ix

  unfixed_points = which(points_positions==0)
  num_fixed_points = num_clusters - sum(points_positions==0)
  num_unfixed_points = sum(points_positions==0)
  num_inA = numeric(length(lps))
  node_order = c(fixed_points_positions, setdiff(seq_len(n), fixed_points_positions))
  clustermat_sorted = clustermat[, node_order, drop=FALSE]
  E_optim_set = E_optim_set[node_order, , drop=FALSE]

  for(iter in 1:nrow(clustermat)){
    if(num_fixed_points>0){
      clustermat_sorted_iter_order =
        unique(clustermat_sorted[iter,1:num_fixed_points]) + 1
      # add empty entries
      clustermat_sorted_iter_order =
        c(clustermat_sorted_iter_order,
          (1:num_clusters)[-clustermat_sorted_iter_order])
    } else{
      clustermat_sorted_iter_order = 1:num_clusters
    }

    ordering = 1:num_clusters
    ordering[clustermat_sorted_iter_order] = 1:num_clusters
    clustermat_sorted[iter,] = permute_clustermat(clustermat_sorted[iter,],
                                                  ordering)
  }
  for(perm in combinat::permn(num_unfixed_points)){
    clustermat_permuted =
      permute_clustermat(clustermat_sorted,
                         c(fixed_points,unfixed_points[perm])) + 1

    num_inA = num_inA +
      sapply(seq_along(lps),
             function(s) prod(rowSums(clustermat_permuted[s,] -
                                        E_optim_set == 0) == 1))
  }

  list(lps = lps, lps_first_half = lps_first_half, unif_sample_lps = unif_sample_lps,
       num_inA = num_inA, log_volume = sum(log(radii)), num_clusters = num_clusters,
       n_eval = nrow(clustermat))
}

estimate_thames_cutoff = function(prepared, limit){
  lps = prepared$lps
  unif_sample_lps = prepared$unif_sample_lps
  num_inA = prepared$num_inA
  unif_size_adjustment = log((sum(unif_sample_lps>=limit)+1) /
                               (length(unif_sample_lps)+2))
  log_size = unif_size_adjustment + prepared$log_volume

  if(sum(num_inA)==0){
    return("error: sample is too small, truncation set contains zero points.")
  }

  # can't compute this without an estimate for the size
  if(is.infinite(log_size)){
    return(list(log_zhat_inv=0,standard_error=Inf))
  }
  log_zhat_inv  =
    log(mean(exp(-(lps-max(lps[num_inA>0]))*
                   (num_inA > 0))*num_inA*(lps>=limit)))-
    max(lps[num_inA>0])-lfactorial(prepared$num_clusters)-log_size
  thames_estimate = log_zhat_inv

  #browser()
  if(var(lps)<1e-10){
    # no standard error if sampler is constant
    standard_error <- 0
    # calculate 95% lower bound
    log_zhat_inv_L <- log_zhat_inv
    # calculate 95% upper bound
    log_zhat_inv_U <- log_zhat_inv
  } else{
    if((sum(is.infinite(exp(-(lps-max(lps))*(num_inA>0))*num_inA*(lps>=limit))+
            is.na(exp(-(lps-max(lps))*(num_inA>0))*num_inA*(lps>=limit)))>0)|
       is.infinite(var(exp(-(lps-max(lps))*(num_inA>0))*num_inA*(lps>=limit)))){
      standard_error = Inf # infinite standard error for empty thames
      log_zhat_inv_L = -Inf
      log_zhat_inv_U = Inf
      return(list(log_zhat_inv=thames_estimate,standard_error=standard_error,
                  log_zhat_inv_L=log_zhat_inv_L,log_zhat_inv_U=log_zhat_inv_U))
    }
    if(var(exp(-(lps-max(lps))*(num_inA>0))*num_inA*(lps>=limit))==0){
      standard_error = Inf # infinite standard error for empty thames
      log_zhat_inv_L = -Inf
      log_zhat_inv_U = Inf
      return(list(log_zhat_inv=thames_estimate,standard_error=standard_error,
                  log_zhat_inv_L=log_zhat_inv_L,log_zhat_inv_U=log_zhat_inv_U))
    } else{
      # estimate ar(1) model for lps
      lp_ar <- ar(exp(-(lps-max(lps))*(num_inA>0))*num_inA*(lps>=limit),
                  order.max=1)
      phi <- lp_ar$partialacf[1]

      # correct standard error for autocorrelation
      standard_error <- sd(exp((-lps+max(lps))*(num_inA>0))*num_inA*
                             (lps>=limit))/
        ((1-phi)*sqrt(prepared$n_eval)*
           mean(exp((-lps+max(lps))*(num_inA>0))*num_inA*(lps>=limit)))

      # calculate 95% lower bound
      log_zhat_inv_L <- log_zhat_inv + log(trunc_quantile(0.025,standard_error))

      # calculate 95% upper bound
      log_zhat_inv_U <- log_zhat_inv + log(trunc_quantile(0.975,standard_error))
    }
  }
  return(list(log_zhat_inv=thames_estimate,
              standard_error=standard_error,
              log_zhat_inv_U=log_zhat_inv_U,
              log_zhat_inv_L=log_zhat_inv_L))
}
