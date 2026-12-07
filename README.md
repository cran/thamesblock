
<!-- README.md is generated from README.Rmd. Please edit that file -->

# thamesblock

<!-- badges: start -->

<!-- badges: end -->

The goal of thamesblock is to compute the logarithm of the reciprocal
marginal likelihood for block models. For example, it can be used on the
parametric or nonparametric stochastic block model (SBM).

The reciprocal marginal likelihood is an essential component of Bayesian
model choice or model averaging, and one of the core components of
Bayes’ rule. In the context of the SBM, for example, it can be used to
determine the optimal number of clusters. If the prior on the number of
clusters is uniform, this optimal number of components is the number
that maximises the marginal likelihood (i.e., minimises the logarithm of
the reciprocal marginal likelihood).

## Installation

You can install the development version of thamesblock from
[GitHub](https://github.com/) with:

``` r
# install.packages("pak")
pak::pak("m-metodiev/thamesblock")
```

## Example

We estimate the log reciprocal marginal likelihood for a two-cluster SBM
on an undirected graph with 10 nodes and one edge.

``` r
library(thamesblock)
size_dataset = 10
dataset = matrix(0, nrow=size_dataset, ncol=size_dataset)
dataset[1,2] = 1
dataset[2,1] = 1
print("dataset")
#> [1] "dataset"
dataset
#>       [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10]
#>  [1,]    0    1    0    0    0    0    0    0    0     0
#>  [2,]    1    0    0    0    0    0    0    0    0     0
#>  [3,]    0    0    0    0    0    0    0    0    0     0
#>  [4,]    0    0    0    0    0    0    0    0    0     0
#>  [5,]    0    0    0    0    0    0    0    0    0     0
#>  [6,]    0    0    0    0    0    0    0    0    0     0
#>  [7,]    0    0    0    0    0    0    0    0    0     0
#>  [8,]    0    0    0    0    0    0    0    0    0     0
#>  [9,]    0    0    0    0    0    0    0    0    0     0
#> [10,]    0    0    0    0    0    0    0    0    0     0
```

THAMES takes a matrix of posterior allocations. Each row is a draw, each
column is a node, and the two cluster labels are 0 and 1. We use six
illustrative draws here.

``` r
num_clusters = 2 # number of clusters
clustermat = rbind(c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
c(0, 0, 0, 0, 1, 0, 0, 0, 0, 0),
c(1, 0, 0, 0, 1, 0, 0, 1, 0, 0))
clustermat
#>      [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10]
#> [1,]    0    0    0    0    0    0    0    0    0     0
#> [2,]    0    0    0    0    0    0    0    0    0     0
#> [3,]    0    0    0    0    0    0    0    0    0     0
#> [4,]    0    0    0    0    0    0    0    0    0     0
#> [5,]    0    0    0    0    1    0    0    0    0     0
#> [6,]    1    0    0    0    1    0    0    1    0     0
```

For each allocation `z`, `logpost()` returns the collapsed log joint
probability of the graph and `z`. We integrate out the cluster
proportions under a Dirichlet(1, 1) prior and the probability of an edge
in each unordered cluster pair under an independent Beta(1, 1) prior.

``` r
logpost <- function(clustermat) {
  alpha <- rep(1, num_clusters)
  apply(as.matrix(clustermat), 1L, function(z) {
    cluster <- as.integer(z) + 1L
    sizes <- tabulate(cluster, nbins = num_clusters)
    log_prior <- lgamma(sum(alpha)) - lgamma(sum(alpha) + length(z)) +
      sum(lgamma(alpha + sizes) - lgamma(alpha))

    log_lik <- 0
    for (r in seq_len(num_clusters)) {
      for (s in seq.int(r, num_clusters)) {
        block <- dataset[cluster == r, cluster == s, drop = FALSE]
        # Within a cluster, each possible edge appears once above the diagonal.
        dyads <- if (r == s) block[upper.tri(block)] else block
        edges <- sum(dyads)
        nonedges <- length(dyads) - edges
        log_lik <- log_lik + lbeta(1 + edges, 1 + nonedges) - lbeta(1, 1)
      }
    }
    log_prior + log_lik
  })
}

logpost(clustermat)
#> [1] -10.03320 -10.03320 -10.03320 -10.03320 -14.19750 -17.79829
```

The THAMES can now be used. As a default, the logarithm of the
reciprocal marginal likelihood is given. It can be transformed to the
logarithm of the marginal likelihood by multiplication with minus one.

``` r
thamesblock(num_clusters=num_clusters, logpost=logpost, clustermat=clustermat)
#> $log_zhat_inv
#> [1] 8.374971
#> 
#> $log_zhat_inv_U
#> [1] 9.37819
#> 
#> $log_zhat_inv_L
#> [1] 5.943104
```
