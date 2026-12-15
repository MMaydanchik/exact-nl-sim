# Table 3: computation time

source("R/load.R")
set.seed(773202)

# Seconds per call of f, repeated until at least one second has passed
seconds <- function(f) {
    calls <- 1
    repeat {
        time <- system.time(for (i in 1:calls) f())[["elapsed"]]
        if (time >= 1) return(time / calls)
        calls <- 4 * calls    # batches of 1, 4, 16, 64, ... calls, until one takes a second
    }
}

# Panels A and B: n draws of a single error at each lambda. Random inputs are drawn once and reused across lambdas.
single <- list(
    exact = function(n, lambdas) {
        u <- runif(n)
        w <- rexp(n)
        gumbel <- rgumbel(n)
        for (lambda in lambdas) e <- rnu_exact(n, lambda, u, w) + lambda * gumbel
    },
    laplace = function(n, lambdas) {
        u <- runif(n)
        gumbel <- rgumbel(n)
        for (lambda in lambdas) e <- rnu_laplace(n, lambda, u) + lambda * gumbel
    },
    fourier = function(n, lambdas) {
        u <- runif(n)
        gumbel <- rgumbel(n)
        for (lambda in lambdas) e <- rnu_fourier(n, lambda, u) + lambda * gumbel
    },
    pearson = function(n, lambdas) {    # PearsonDS draws its own uniforms, so none are reused
        gumbel <- rgumbel(n)
        for (lambda in lambdas) e <- rnu_pearson(n, lambda) + lambda * gumbel
    },
    gumbel = function(n, lambdas) {
        u <- runif(n)
        gumbel <- rgumbel(n)
        for (lambda in lambdas) e <- rnu_gumbel(n, lambda, u) + lambda * gumbel
    }
)

# Figure 2 tree, for arbitrary parameters lambda
N <- length(large_tree$parent) - 1
J <- length(large_tree$nest)
update <- function(lambda) nl_tree(large_tree$parent, large_tree$nest, c(1, lambda))

# Panel C: for each method, n draws of the Figure 2 tree at each row of lambdas, with random inputs drawn once and reused across rows
reuse <- function(rnu) function(n, lambdas) {    # for the methods that draw nu
    u <- matrix(runif(n * N), n)
    gumbel <- matrix(rgumbel(n * J), n)
    for (i in 1:nrow(lambdas)) {
        nu <- sapply(1:N, function(k) rnu(n, lambdas[i, k], u[, k]))
        e <- nl_errors(update(lambdas[i, ]), nu, gumbel)
    }
}
full_tree <- list(
    exact = function(n, lambdas) {
        draws <- nl_draws(n, large_tree)
        for (i in 1:nrow(lambdas)) e <- nlsim_exact(n, update(lambdas[i, ]), draws)
    },
    laplace = reuse(rnu_laplace),
    fourier = reuse(rnu_fourier),
    pearson = reuse(function(n, lambda, u) rnu_pearson(n, lambda)),
    gumbel = reuse(rnu_gumbel),
    normal = function(n, lambdas) {
        calibration <- normal_calibration()
        shared <- nl_shared_nest(large_tree)
        x <- matrix(rnorm(n * J), n)
        for (i in 1:nrow(lambdas)) e <- nlsim_normal(n, update(lambdas[i, ]), calibration, shared, x)
    }
)

# Panel B: 1,000 values of lambda, the first 0.5 (as in Panel A) and the rest uniform on (0.05, 0.95)
lambda_path <- c(0.5, runif(999, 0.05, 0.95))

# Panel C: 1,000 lambda vectors for the Figure 2 tree, the first its own and the rest with each lambda within 0.04 of it
figure2 <- large_tree$lambda[-1]
tree_path <- rbind(figure2, t(replicate(999, figure2 + runif(length(figure2), -0.04, 0.04))))

# Timings, one row per panel, method and size
results <- NULL
add <- function(panel, method, size, time) results <<- rbind(results, data.frame(panel, method, size, seconds = time))

for (m in names(single)) {
    single[[m]](100, 0.5)                       # loads packages before timing
    for (S in 10^(2:7)) add("A", m, S, seconds(function() single[[m]](S, 0.5)))
    for (L in 10^(0:3)) add("B", m, L, seconds(function() single[[m]](100, lambda_path[1:L])))
}
for (m in names(full_tree)) for (L in 10^(0:3)) add("C", m, L, seconds(function() full_tree[[m]](100, tree_path[1:L, , drop = FALSE])))

write.csv(results, "results/table3.csv", row.names = FALSE)
