library(thamesblock)

# Fixed anchor nodes keep all clusters occupied. The remaining nodes give
# the uniform proposal several possible allocations.
set.seed(37)
G <- 3L
draws <- cbind(matrix(rep(rep(0:2, each = 3), each = 61), nrow = 61),
               matrix(sample.int(G, 61 * 4, replace = TRUE) - 1L, nrow = 61))
score <- function(z) {
  0.3 * (z[, 10] == z[, 1]) + 0.5 * (z[, 11] == z[, 4]) +
    0.7 * (z[, 12] == z[, 7]) + 0.9 * (z[, 13] == z[, 10])
}
for (split in c(TRUE, FALSE)) {
  inputs <- list()
  record_score <- function(z) {
    inputs[[length(inputs) + 1L]] <<- z
    score(z)
  }
  fit <- thamesblock(G, record_score, draws, split = split, seed = 41)
  stopifnot(length(inputs) == 3L, identical(inputs[[1L]], draws))
  relabelled <- thamesblock:::relabel_with_ECR(G, draws, draws[which.max(score(draws)), ])
  stopifnot(identical(inputs[[2L]], relabelled))
  uniform <- inputs[[3L]]
  stopifnot(nrow(unique(uniform)) > 1L)

  # Evaluating each threshold separately must use exactly the same proposal
  # draws and recover the same selected estimate and confidence limits.
  estimates <- lapply((0:10)/10, function(alpha) {
    inputs <- list()
    logpost <- function(z) {
      inputs[[length(inputs) + 1L]] <<- z
      score(z)
    }
    out <- thamesblock:::thamesblock_fixed_alpha(G, logpost, relabelled, alpha,
                                                 split = split, seed = 41)
    stopifnot(length(inputs) == 2L, identical(inputs[[2L]], uniform))
    out
  })
  eligible <- Filter(function(x) is.finite(x$log_zhat_inv), estimates)
  best <- eligible[[which.min(vapply(eligible, function(x) x$standard_error, numeric(1)))]]
  stopifnot(identical(fit$log_zhat_inv, best$log_zhat_inv),
            identical(unlist(fit$log_zhat_inv_U), best$log_zhat_inv_U),
            identical(unlist(fit$log_zhat_inv_L), best$log_zhat_inv_L))
}
