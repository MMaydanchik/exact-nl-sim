# Exact method: nested logit errors from Kanter's (1975) representation of positive stable draws

# Standard Gumbel draws
rgumbel <- function(n) -log(-log(runif(n)))

# Draws of nu = lambda * log(Z), with Z positive stable
rnu_exact <- function(n, lambda, u = runif(n), w = rexp(n)) {
    if (lambda == 1) return(rep(0, n))
    U <- pi * u
    log_Z <- (1 - lambda) / lambda * (log(sin((1 - lambda) * U)) - log(w)) + log(sin(lambda * U)) - log(sin(U)) / lambda
    lambda * log_Z
}

# Random inputs for n error vectors. They do not depend on lambda, so they can be held fixed while lambda changes.
nl_draws <- function(n, tree) {
    N <- length(tree$parent) - 1
    J <- length(tree$nest)
    list(
        u = matrix(runif(n * N), n),
        w = matrix(rexp(n * N), n),
        gumbel = matrix(rgumbel(n * J), n)
    )
}

# Errors from nest components nu (one column per nest below the root) and Gumbel draws (one column per alternative), as in Equation (3)
nl_errors <- function(tree, nu, gumbel) {
    n <- nrow(gumbel)
    sums <- matrix(0, n, length(tree$parent))
    for (k in seq_along(tree$parent)[-1]) {
        p <- tree$parent[k]
        sums[, k] <- sums[, p] + tree$Lambda[p] * nu[, k - 1]
    }
    sums[, tree$nest] + rep(tree$Lambda[tree$nest], each = n) * gumbel
}

# n vectors of nested logit errors, one column per alternative
nlsim_exact <- function(n, tree, draws = nl_draws(n, tree)) {
    nu <- sapply(seq_along(tree$lambda)[-1], function(k) rnu_exact(n, tree$lambda[k], draws$u[, k - 1], draws$w[, k - 1]))
    nl_errors(tree, matrix(nu, n), draws$gumbel)
}
