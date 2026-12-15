# Fourier method: numerical inversion of the characteristic function (Townsend 2025). Needs the packages fourierin and pracma.

# Draws of nu
rnu_fourier <- function(n, lambda, u = runif(n)) {
    sigma <- 1 - lambda
    # Characteristic function of nu / sigma
    cf <- function(t) exp(log(pracma::gammaz(1 - 1i * t / sigma)) - log(pracma::gammaz(1 - 1i * lambda * t / sigma)))
    bound <- 400 * min(sigma, 0.1)
    fit <- fourierin::fourierin(
        cf,
        lower_int = -bound,
        upper_int = bound,
        lower_eval = -10,
        upper_eval = max(30, 10 / sigma),
        const_adj = -1,
        freq_adj = -1,
        resolution = 2^15
    )

    # Density and CDF of nu / sigma on a grid
    density <- pmax(0, Re(fit$values))
    density[density == 0] <- min(density[density > 0]) / 1000
    cdf <- cumsum(density) / sum(density)

    # Invert the CDF by linear interpolation
    i <- findInterval(u, cdf, all.inside = TRUE)
    weight <- (u - cdf[i]) / (cdf[i + 1] - cdf[i])
    sigma * (weight * fit$w[i + 1] + (1 - weight) * fit$w[i])
}

# n vectors of nested logit errors, one column per alternative. This fixes a bug in Townsend's R package nev when nests have different lambdas.
nlsim_fourier <- function(n, tree) {
    nu <- sapply(tree$lambda[-1], function(lambda) rnu_fourier(n, lambda))
    gumbel <- matrix(rgumbel(n * length(tree$nest)), n)
    nl_errors(tree, matrix(nu, n), gumbel)
}
