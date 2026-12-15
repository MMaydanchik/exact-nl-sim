# Normal method: correlated normals with Gumbel margins (Calastri et al. 2017). As in NORTA (Cario and Nelson 1997), the normal correlations are adjusted so that the Gumbel correlations match the nested logit. Needs the package statmod.

# Standard normal draws to standard Gumbel draws, through the normal CDF
normal_to_gumbel <- function(x) -log(-pnorm(x, log.p = TRUE))

# Gauss-Hermite nodes and weights for a standard normal
quadrature <- statmod::gauss.quad.prob(64, dist = "normal")

# Gumbel correlation produced by normals with correlation rho, by Gauss-Hermite quadrature
gumbel_corr <- function(rho) {
    x <- quadrature$nodes
    w <- quadrature$weights
    g <- normal_to_gumbel(x)
    g2 <- normal_to_gumbel(outer(rho * x, sqrt(1 - rho^2) * x, `+`))
    g_mean <- sum(w * g)
    (sum(outer(w, w) * g * g2) - g_mean^2) / (sum(w * g^2) - g_mean^2)
}

# The function that maps each Gumbel correlation to the normal correlation that produces it, from a grid of normal correlations
normal_calibration <- function(grid = 401) {
    rho <- seq(0, 1, length.out = grid)
    splinefun(sapply(rho, gumbel_corr), rho, method = "monoH.FC")
}

# n vectors of nested logit errors, one column per alternative
nlsim_normal <- function(
    n,
    tree,
    calibration = normal_calibration(),
    shared = nl_shared_nest(tree),
    x = matrix(rnorm(n * length(tree$nest)), n)
) {
    corr <- calibration(1 - tree$Lambda[shared]^2)
    omega <- matrix(corr, length(tree$nest))
    diag(omega) <- 1
    normal_to_gumbel(x %*% chol(omega))
}
