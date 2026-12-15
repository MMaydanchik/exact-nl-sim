# Table 2: choice shares and maximum utility on the Figure 2 tree

source("R/load.R")

n <- 100000                                     # draws per replication
reps <- 2000                                    # replications
boot <- 1000                                    # bootstrap resamples
cores <- as.integer(Sys.getenv("CORES", 1))     # cores for running replications in parallel, set by the environment variable CORES; Windows runs on 1 only

tree <- large_tree
J <- length(tree$nest)

# Utilities, drawn once uniformly on (-0.25, 0.25) and fixed for every replication
set.seed(773202)
V <- runif(J, -0.25, 0.25)
P <- nl_probs(tree, V)

# Maximum utility is Gumbel, located at the root's inclusive value.
euler <- -digamma(1)
location <- nl_inclusive(tree, V)[1]
pmax_utility <- function(x) exp(-exp(-(x - location)))

# Its 50th, 90th and 99th percentiles
prob <- c(0.5, 0.9, 0.99)
quantiles <- location - log(-log(prob))

# The normal method's calibration is the same in every replication.
calibration <- normal_calibration()
methods$normal <- function(n, tree) nlsim_normal(n, tree, calibration)

# One replication of method m
one_rep <- function(r, m) {
    set.seed(r)
    U <- methods[[m]](n, tree) + rep(V, each = n)
    choice <- max.col(U, ties.method = "first")
    best <- U[cbind(1:n, choice)]
    count <- tabulate(choice, J)
    c(
        share = count / n,
        chisq_p = pchisq(sum((count - n * P)^2 / (n * P)), df = J - 1, lower.tail = FALSE),
        ad_p = goftest::ad.test(best, null = pmax_utility, estimated = FALSE)$p.value,
        mean_error = mean(best) - (location + euler),
        tail_error = sapply(quantiles, function(q) mean(best > q)) / (1 - prob) - 1
    )
}

# Mean and its standard error
estimate <- function(x) c(estimate = mean(x), se = sd(x) / sqrt(length(x)))

results <- NULL
for (m in seq_along(methods)) {
    x <- do.call(rbind, parallel::mclapply(1:reps, one_rep, m = m, mc.cores = cores))

    # Largest relative share error
    share <- x[, paste0("share", 1:J)]
    largest_error <- function(s) max(abs(colMeans(s) / P - 1))

    # Bootstrap standard error
    set.seed(773202)
    resampled <- replicate(boot, largest_error(share[sample(reps, replace = TRUE), ]))

    # Rejection rate of test p at level a
    reject <- function(p, a) estimate(x[, p] < a)
    stats <- rbind(
        chisq10 = reject("chisq_p", 0.10),
        chisq05 = reject("chisq_p", 0.05),
        chisq01 = reject("chisq_p", 0.01),
        largest = c(largest_error(share), sd(resampled)),
        ad10 = reject("ad_p", 0.10),
        ad05 = reject("ad_p", 0.05),
        ad01 = reject("ad_p", 0.01),
        mean_error = estimate(x[, "mean_error"]),
        tail50_error = estimate(x[, "tail_error1"]),
        tail90_error = estimate(x[, "tail_error2"]),
        tail99_error = estimate(x[, "tail_error3"])
    )
    rows <- data.frame(
        method = names(methods)[m],
        statistic = rownames(stats),
        stats,
        row.names = NULL
    )
    results <- rbind(results, rows)
}
write.csv(results, "results/table2.csv", row.names = FALSE)
