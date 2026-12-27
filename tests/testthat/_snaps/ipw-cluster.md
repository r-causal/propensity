# a cluster vector of the wrong length errors

    Code
      expr
    Condition <propensity_ipw_cluster_length_error>
      Error in `ipw()`:
      ! `.cluster` must have one value per unit the models were fit to.
      x `.cluster` has length 319.
      i The models were fit to 320 units.

# a cluster with missing values errors

    Code
      expr
    Condition <propensity_ipw_cluster_missing_error>
      Error in `ipw()`:
      ! `.cluster` must have no missing values on the units the models were fit to.
      x 2 units have no cluster.
      i Every unit has to belong to a cluster for its contribution to be summed into one. Give a unit that shares a cluster with no other unit a cluster of its own.

# a cluster column that is not there errors

    Code
      expr
    Condition <propensity_ipw_cluster_arg_error>
      Error in `ipw()`:
      ! `.cluster` must name a column or supply one cluster per unit.
      x There is no column "hospital_id" in `.data`.
      i Name a column of `.data`, or supply the cluster of each unit as a vector.

---

    Code
      expr
    Condition <propensity_ipw_cluster_arg_error>
      Error in `ipw()`:
      ! `.cluster` must name a column or supply one cluster per unit.
      x There is no column "cl" in the outcome model's frame, which holds only the columns its formula reads.
      i Supply `.data` holding the column, or supply the cluster of each unit as a vector.

# a single cluster errors

    Code
      expr
    Condition <propensity_ipw_cluster_arg_error>
      Error in `ipw()`:
      ! `.cluster` must name at least two clusters.
      x Every unit the models were fit to belongs to the same cluster.
      i A cluster-robust variance sums each cluster's contributions before squaring them, and the contributions of the whole sample sum to zero, so a single cluster leaves no variance to estimate.
      i Omit `.cluster` if the units are independent.

