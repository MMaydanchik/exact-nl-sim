# Table 1: accuracy on the two-level tree in Figure 1, Panel A

source("R/load.R")

n <- 100000                                     # draws per replication
reps <- 2000                                    # replications
cores <- as.integer(Sys.getenv("CORES", 1))     # cores for running replications in parallel, set by the environment variable CORES; Windows runs on 1 only

lambdas <- c(0.1, 0.5, 0.9)
J <- length(two_level_tree(0.5)$nest)

# Standard Gumbel 50th, 90th and 99th percentiles
prob <- c(0.5, 0.9, 0.99)
quantiles <- -log(-log(prob))

# Standard Gumbel CDF
pgumbel <- function(x) exp(-exp(-x))

# Utilities, redrawn until every choice probability exceeds 0.02
draw_V <- function(tree) repeat {
    V <- runif(J, -1, 1)
    if (min(nl_probs(tree, V)) > 0.02) return(V)
}

# One replication of method m at the l-th lambda
one_rep <- function(r, m, l) {
    tree <- two_level_tree(lambdas[l])
    set.seed(r)
    V <- draw_V(tree)            # drawn first, so every method faces the same V
    e <- methods[[m]](n, tree)

    # Marginal distributions and correlations
    ad_p <- apply(e, 2, function(x) goftest::ad.test(x, null = pgumbel, estimated = FALSE)$p.value)
    tail_error <- sapply(quantiles, function(q) mean(e > q)) / (1 - prob) - 1
    corr_error <- mean((cor(e) - nl_corr(tree))[upper.tri(diag(J))])

    # Choice shares
    P <- nl_probs(tree, V)
    choice <- max.col(e + rep(V, each = n), ties.method = "first")
    chisq <- sum((tabulate(choice, J) - n * P)^2 / (n * P))

    c(
        corr_error = corr_error,
        ad_p = ad_p,
        tail_error = tail_error,
        share_p = pchisq(chisq, df = J - 1, lower.tail = FALSE)
    )
}

# Mean and its standard error
estimate <- function(x) c(estimate = mean(x), se = sd(x) / sqrt(length(x)))

results <- NULL
for (m in seq_along(methods)) for (l in seq_along(lambdas)) {
    x <- do.call(rbind, parallel::mclapply(1:reps, one_rep, m = m, l = l, mc.cores = cores))

    # Rejection rate of the AD tests at level a
    ad <- function(a) {
        reject <- x[, paste0("ad_p", 1:J)] < a
        by_nest <- c(rowMeans(reject[, 1:2]), rowMeans(reject[, 3:4]))    # tests in the same nest are correlated, so average them
        estimate(by_nest)                                                   # nests are independent
    }
    # Rejection rate of the share tests at level a
    share <- function(a) estimate(x[, "share_p"] < a)
    stats <- rbind(
        corr_error = estimate(x[, "corr_error"]),
        ad10 = ad(0.10),
        ad05 = ad(0.05),
        ad01 = ad(0.01),
        tail50_error = estimate(x[, "tail_error1"]),
        tail90_error = estimate(x[, "tail_error2"]),
        tail99_error = estimate(x[, "tail_error3"]),
        share10 = share(0.10),
        share05 = share(0.05),
        share01 = share(0.01)
    )
    rows <- data.frame(
        method = names(methods)[m],
        lambda = lambdas[l],
        statistic = rownames(stats),
        stats,
        row.names = NULL
    )
    results <- rbind(results, rows)
}
write.csv(results, "results/table1.csv", row.names = FALSE)
