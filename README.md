# Exact Simulation of Nested Logit Draws

Code for Maydanchik, "Exact Simulation of Nested Logit Draws".

`R/nlsim_exact.R` draws exact nested logit errors for any tree, in base R.

- `nl_tree(parent, nest, lambda)` describes a tree: the node above each nest, the nest of each alternative, and each nest's lambda
- `nlsim_exact(n, tree, draws)` returns n draws of the errors, one column per alternative
  - `nl_draws(n, tree)`, the default `draws`, gives a uniform and an exponential per nest below the root and a Gumbel per alternative
  - `rnu_exact` turns a nest's uniform and exponential into nu = lambda log Z, by Equation (1)
  - `nl_errors` combines the nest components and Gumbel draws into errors, by Equation (3)

```r
source("R/trees.R")
source("R/nlsim_exact.R")

# Figure 1, Panel A, with lambda_1 = 0.5 and lambda_2 = 0.8
tree <- nl_tree(
    parent = c(NA, 1, 1),
    nest = c(2, 2, 3, 3),
    lambda = c(1, 0.5, 0.8)
)

# Random inputs
n <- 1000
draws <- nl_draws(n, tree)

# Nest components, one column per nest below the root
nu <- sapply(seq_along(tree$lambda)[-1], function(k) rnu_exact(n, tree$lambda[k], draws$u[, k - 1], draws$w[, k - 1]))

# Errors, one column per alternative
errors <- nl_errors(tree, matrix(nu, n), draws$gumbel)

# The same steps in one call
errors <- nlsim_exact(n, tree)
```

## Replication

| Script | Output |
|---|---|
| `table1.R` | Table 1: accuracy |
| `table2.R` | Table 2: choice shares and consumer surplus |
| `table3.R` | Table 3: computation time |
| `tables.R` | LaTeX rows for Tables 1-3, from `results/` |
| `figures.R` | Figures 1 and 2 |

Run each script from this folder, for example `Rscript table1.R`. Tables 1 and 2 take more than a day on one core, mostly for the Laplace method; on Mac or Linux, set the number of cores with `CORES=56 Rscript table1.R`. `figures.R` also prints the four numbers quoted in the note to Figure 2.

`results/`, `tables/`, and `figures/` hold the outputs used in the paper. `tables.R` rebuilds the LaTeX rows from `results/` without rerunning the tables, and `figures.R` runs on its own.

The five comparison methods are in the other `R/nlsim_*.R` files. They need the packages `fourierin`, `pracma`, `PearsonDS`, and `statmod`; the tables also need `goftest`, and the figures need `ggplot2`, `tikzDevice`, and LaTeX. The paper's results were computed on the University of Chicago's Acropolis cluster (Intel Xeon E5-2690 v4 @ 2.60GHz), in R 4.4.1: Tables 1 and 2 on 56 cores each, and Table 3 on a dedicated 56-core node.

`R/rlaptrans.R` is by Martin Ridout (2009), downloaded from https://www.kent.ac.uk/smsas/personal/msr/rlaptrans.html, with the lines marked "# Added" letting the random draws be supplied and reused.

## License

MIT License, see LICENSE. `R/rlaptrans.R` is by [Martin Ridout](https://www.kent.ac.uk/smsas/personal/msr/webfiles/software.html) and is not covered.
