# Analytic outcomes of nested logit trees, to check the simulations against: inclusive values, choice probabilities, and error correlations

# Inclusive value of each nest for utilities V
nl_inclusive <- function(tree, V) {
    iv <- numeric(length(tree$parent))
    for (k in rev(seq_along(iv))) {
        inside <- c(V[tree$nest == k], iv[which(tree$parent == k)])
        m <- max(inside)
        iv[k] <- m + tree$Lambda[k] * log(sum(exp((inside - m) / tree$Lambda[k])))
    }
    iv
}

# Choice probabilities
nl_probs <- function(tree, V) {
    iv <- nl_inclusive(tree, V)
    P <- rep(1, length(iv))
    for (k in seq_along(iv)[-1]) {
        p <- tree$parent[k]
        P[k] <- P[p] * exp((iv[k] - iv[p]) / tree$Lambda[p])
    }
    P[tree$nest] * exp((V - iv[tree$nest]) / tree$Lambda[tree$nest])
}

# Deepest nest shared by each pair of alternatives
nl_shared_nest <- function(tree) {
    # Nest k and every node above it, up to the root
    path <- function(k) if (is.na(k)) NULL else c(k, path(tree$parent[k]))
    paths <- lapply(tree$nest, path)
    sapply(paths, function(a) sapply(paths, function(b) max(intersect(a, b))))    # nests come after the nodes above them, so the deepest has the largest index
}

# Correlation matrix of the errors
nl_corr <- function(tree) {
    corr <- 1 - matrix(tree$Lambda[nl_shared_nest(tree)]^2, length(tree$nest))
    diag(corr) <- 1
    corr
}
