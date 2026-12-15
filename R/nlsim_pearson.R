# Pearson method: a Pearson distribution with the first four moments of nu (Bunch and Rocke 2016). Needs the package PearsonDS.

# Euler's constant, the mean of a standard Gumbel
euler <- -digamma(1)

# Apéry's constant, zeta(3)
apery <- -0.5 * psigamma(1, deriv = 2)

# Draws of nu. PearsonDS draws its own uniforms, so there is no argument u.
rnu_pearson <- function(n, lambda) {
    k <- (1 - lambda^(1:4)) * c(euler, pi^2 / 6, 2 * apery, pi^4 / 15)
    moments <- c(
        mean = k[1],
        variance = k[2],
        skewness = k[3] / k[2]^1.5,
        kurtosis = k[4] / k[2]^2 + 3
    )
    PearsonDS::rpearson(n, moments = moments)
}

# n vectors of nested logit errors, one column per alternative
nlsim_pearson <- function(n, tree) {
    nu <- sapply(tree$lambda[-1], function(lambda) rnu_pearson(n, lambda))
    gumbel <- matrix(rgumbel(n * length(tree$nest)), n)
    nl_errors(tree, matrix(nu, n), gumbel)
}
