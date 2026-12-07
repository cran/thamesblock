library(thamesblock)

# Record evaluations without replacing the estimator or modifying its namespace.
grid <- thamesblock:::thames_threshold_grid
evaluate <- thamesblock:::estimate_thames_cutoff
calls <- numeric()
environment(grid) <- environment()
estimate_thames_cutoff <- function(prepared, limit) {
  calls <<- c(calls, limit)
  evaluate(prepared, limit)
}
p <- list(lps_first_half=0:10, lps=rep(c(0:4,10), 4), num_inA=rep(c(rep(1,5),0),4),
          unif_sample_lps=0:10, log_volume=log(11), num_clusters=2L, n_eval=24L)
out <- grid(p)
limits <- quantile(p$lps_first_half,1-(10:0)/10,names=FALSE)-1e-10
stopifnot(identical(calls, limits[limits<=4]))
all_est <- lapply(rev(limits), function(limit) evaluate(p, limit))
finite <- Filter(function(x) is.finite(x$log_zhat_inv), all_est)
best <- finite[[which.min(vapply(finite, function(x) x$standard_error, numeric(1)))]]
stopifnot(length(finite)==5L, identical(best$log_zhat_inv,out$log_zhat_inv))

# At the loosest limit all multiplicity-weighted terms are constant. Its
# standard error is infinite, although the stricter estimates have finite errors.
p$lps <- rep(c(0, log(2), 0, 0, log(2), log(2)),4)
p$num_inA <- rep(c(1,2,1,1,2,2),4)
p$lps_first_half <- seq(0,log(2),length.out=11)
calls <- numeric()
out <- grid(p)
stopifnot(is.infinite(evaluate(p,-1e-10)$standard_error),
          is.finite(evaluate(p,.1)$standard_error),length(calls)==11L,
          is.finite(out$log_zhat_inv))

# Tied zero standard errors retain the strictest eligible threshold.
p$lps[] <- 1
p$num_inA[] <- 1
p$lps_first_half <- 0:10
strict <- evaluate(p,1-1e-10)
loose <- evaluate(p,-1e-10)
stopifnot(strict$log_zhat_inv != loose$log_zhat_inv,
          identical(grid(p)$log_zhat_inv,strict$log_zhat_inv))
p$lps[] <- -2
calls <- numeric()
stopifnot(!length(grid(p)$log_zhat_inv),!length(calls))
