# Gumbel method: a Gumbel distribution with the first two moments of nu (Wang and Ye 2024, eq. 6)

# Euler's constant, the mean of a standard Gumbel
euler <- -digamma(1)

# Draws of nu
rnu_gumbel <- function(n, lambda, u = runif(n)) {
    scale <- sqrt(1 - lambda^2)
    euler * (1 - lambda - scale) - scale * log(-log(u))
}

# n vectors of nested logit errors, one column per alternative
nlsim_gumbel <- function(n, tree) {
    nu <- sapply(tree$lambda[-1], function(lambda) rnu_gumbel(n, lambda))
    gumbel <- matrix(rgumbel(n * length(tree$nest)), n)
    nl_errors(tree, matrix(nu, n), gumbel)
}
