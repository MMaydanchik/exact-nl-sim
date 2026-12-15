# Loads the trees, the analytic outcomes, and the six methods

files <- c(
    "trees",
    "analytic_outcomes",
    "nlsim_exact",
    "rlaptrans",
    "nlsim_laplace",
    "nlsim_fourier",
    "nlsim_pearson",
    "nlsim_gumbel",
    "nlsim_normal"
)
for (f in files) source(paste0("R/", f, ".R"))

# The methods, in the order of the tables
methods <- list(
    exact   = nlsim_exact,
    laplace = nlsim_laplace,
    fourier = nlsim_fourier,
    pearson = nlsim_pearson,
    gumbel  = nlsim_gumbel,
    normal  = nlsim_normal
)
