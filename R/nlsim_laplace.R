# Laplace method: numerical inversion of the Laplace transform (Ridout 2009), with his code in rlaptrans.R

# Draws of nu. With u = NULL, Ridout's code draws its own uniforms.
rnu_laplace <- function(n, lambda, u = NULL) lambda * log(rlaptrans(n, function(s) exp(-s^lambda), u = u))

# n vectors of nested logit errors, one column per alternative
nlsim_laplace <- function(n, tree) {
    nu <- sapply(tree$lambda[-1], function(lambda) rnu_laplace(n, lambda))
    gumbel <- matrix(rgumbel(n * length(tree$nest)), n)
    nl_errors(tree, matrix(nu, n), gumbel)
}
