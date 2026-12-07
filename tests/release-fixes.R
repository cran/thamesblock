library(thamesblock)

# Under the prior alone, the expected empty-label fraction is the prior
# probability of that event and the adjacent-model log evidence ratio is zero.
# For two nodes and Dirichlet(1,1,1), half the mass has both nodes together.
z <- rbind(c(0,0),c(1,1),c(2,2),c(0,1),c(1,2),c(2,0))
stopifnot(abs(compute_nobile_identity(-7,z,rep(1,3),2)+7)<1e-12)

draws <- cbind(matrix(rep(rep(0:2,each=2L),each=32L),32L),rep(0:1,16))
lps <- as.numeric(draws[,7]==0)
stopifnot(is.finite(risvb(3,lps,draws)$log_zhat_inv))
draws[1,] <- 0L
stopifnot(inherits(try(risvb(3,lps,draws),silent=TRUE),"try-error"))

# No node is fixed in the training box. Both permutations of each binary
# allocation must still be counted on the held-out half.
z <- rbind(c(0,0),c(1,1),c(0,1),c(1,0),c(1,1),c(0,0))
prep <- thamesblock:::prepare_thames_sample(2,function(x) numeric(nrow(x)),z,TRUE,1)
stopifnot(all(prep$num_inA==2),abs(prep$log_volume-log(4))<1e-14)
