# thamesblock 0.1.1

* Correct the Dirichlet normalizing factor in Nobile's adjacent-model identity.
  With equal prior shapes the correction affects models with three or more
  clusters.
* Reuse the uniform sample, log posterior scores and permutation counts over
  all eleven THAMES cutoffs. Skip cutoffs with zero held-out support and
  handle truncation sets without fixed nodes.
* Return lower and upper 95 percent confidence limits alongside the existing
  `log_zhat_inv` in `thamesblock()`.
* Allow `risvb()` to evaluate fully occupied models with more than two clusters.
* Correct the collapsed log joint in the undirected block model examples and
  document the sign of the log marginal likelihood returned by each estimator.

# thamesblock 0.1.0

* Initial CRAN submission.
