# Nested logit trees, and the trees in Figures 1 and 2

# A tree is described by three vectors. The root and the nests share one index: the root is 1, and every nest comes after the node above it.
#   parent  for the root and each nest, the index of the node above it (NA for the root)
#   nest    for each alternative, the index of the node above it
#   lambda  for the root and each nest, its parameter (1 for the root)
nl_tree <- function(parent, nest, lambda) {
    Lambda <- lambda
    for (k in seq_along(parent)[-1]) Lambda[k] <- Lambda[parent[k]] * lambda[k]
    list(parent = parent, nest = nest, lambda = lambda, Lambda = Lambda)
}

# Figure 1, Panel A: two nests of two alternatives
two_level_tree <- function(lambda) nl_tree(
    parent = c(NA, 1, 1),
    nest = c(2, 2, 3, 3),
    lambda = c(1, lambda, lambda)
)

# Figure 1, Panel B: two nests, each with two nests of two alternatives
three_level_tree <- function(lambda) nl_tree(
    parent = c(NA, 1, 1, 2, 2, 3, 3),
    nest = c(4, 4, 5, 5, 6, 6, 7, 7),
    lambda = c(1, rep(lambda, 6))
)

# Figure 2: 15 nests and 25 alternatives. The last alternative is attached to the root.
large_tree <- nl_tree(
    parent = c(NA, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 13, 13, 13),
    nest = c(8, 8, 9, 9, 10, 10, 11, 11, 11, 12, 12, 12, 14, 14, 15, 15, 15, 15, 15, 16, 16, 7, 7, 7, 1),
    lambda = c(1, .82, .74, .62, .78, .81, .42, .38, .75, .45, .66, .55, .85, .32, .70, .59)
)
