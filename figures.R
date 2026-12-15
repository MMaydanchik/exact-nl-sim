# Figures 1 and 2

source("R/load.R")
library(ggplot2)
library(tikzDevice)

# Saves a plot as TikZ in figures/
save_tikz <- function(name, plot, width, height) {
    tikz(paste0("figures/", name, ".tex"), width = width, height = height)
    print(plot)
    invisible(dev.off())
}

# Draws a tree, with the alternatives numbered left to right
plot_tree <- function(tree, nest_labels, nest_size, leaf_size, nest_text, leaf_text, line) {
    J <- length(tree$nest)
    nests <- seq_along(tree$parent)
    depth <- rep(0, length(nests))
    for (k in nests[-1]) depth[k] <- depth[tree$parent[k]] + 1
    D <- max(depth) + 1                                # depth of the deepest alternatives
    height <- 0.62                                     # vertical gap between depths

    x_alt <- 1:J                                       # alternatives, left to right
    x <- numeric(length(nests))
    for (k in rev(nests)) x[k] <- mean(c(x[which(tree$parent == k)], x_alt[tree$nest == k]))    # each nest at the average of the nodes directly below it
    y <- (D - depth) * height
    y_alt <- y[tree$nest] - height

    branches <- data.frame(
        x = c(x[-1], x_alt),
        y = c(y[-1], y_alt),
        xend = x[c(tree$parent[-1], tree$nest)],
        yend = y[c(tree$parent[-1], tree$nest)]
    )
    nest_nodes <- data.frame(x = x[-1], y = y[-1], label = nest_labels)
    leaves <- data.frame(x = x_alt, y = y_alt, label = 1:J)
    levels <- data.frame(x = -J / 40, y = (D:0) * height, label = sprintf("$d=%d$", 0:D))

    ggplot() +
        geom_segment(aes(x, y, xend = xend, yend = yend), branches, colour = "grey45", linewidth = line) +
        geom_point(aes(x, y), nest_nodes, shape = 21, size = nest_size, stroke = .4, fill = "#dce7ff", colour = "blue") +
        geom_text(aes(x, y, label = label), nest_nodes, size = nest_text) +
        annotate("point", x[1], y[1], size = 2) +
        geom_point(aes(x, y), leaves, shape = 21, size = leaf_size, stroke = .4, fill = "white", colour = "grey20") +
        geom_text(aes(x, y, label = label), leaves, size = leaf_text) +
        geom_text(aes(x, y, label = label), levels, size = nest_text) +
        coord_cartesian(xlim = c(-0.4 - J / 40, J + .6), ylim = c(-.3, y[1] + .3), clip = "off") +
        theme_void(base_size = 10.5)
}

# Figure 1: example trees -------------------------------------------------------

example <- function(tree) {
    N <- length(tree$parent) - 1
    plot_tree(tree, sprintf("$\\lambda_{%d}$", 1:N), nest_size = 9.5, leaf_size = 8.5, nest_text = 3.4, leaf_text = 2.9, line = .4)
}
save_tikz("figure1_a", example(two_level_tree(0.5)), 3.6, 2.3)
save_tikz("figure1_b", example(three_level_tree(0.5)), 4.6, 2.7)

# Figure 2: validation ----------------------------------------------------------

panel_a <- plot_tree(large_tree, sprintf("%.2f", large_tree$lambda[-1]), nest_size = 8.2, leaf_size = 6.8, nest_text = 2.3, leaf_text = 2.1, line = .35)
save_tikz("figure2_a", panel_a, 6.3, 2.5)

# Simulated and analytic correlations
n <- 200000
set.seed(773202)
draws <- nlsim_exact(n, large_tree)
simulated <- cor(draws)
analytic <- nl_corr(large_tree)
pairs <- upper.tri(analytic)
errors <- (simulated - analytic)[pairs]

# Bootstrapped mean correlation error, with its 95% interval
bootstrap <- replicate(500, {
    resample <- draws[sample(n, replace = TRUE), ]
    mean((cor(resample) - analytic)[pairs])
})
interval <- quantile(bootstrap, c(.025, .975))
print(c(mean = mean(errors), bootstrap_mean = mean(bootstrap), interval))    # the numbers quoted in the Figure 2 note

# Shared style for Panels B to E
style <- theme_bw(base_size = 9.5) + theme(
    panel.grid.minor = element_blank(),
    legend.title = element_text(size = 8.5),
    legend.text = element_text(size = 8)
)

# Panel B: all errors against the Gumbel density
h <- hist(draws, breaks = 100, plot = FALSE)
panel_b <- ggplot(data.frame(x = h$mids, y = h$density), aes(x, y)) +
    geom_col(fill = "#BFE3FF", colour = "white", linewidth = .1, width = diff(h$breaks)[1]) +
    geom_function(fun = function(x) exp(-x - exp(-x)), n = 400, xlim = c(-4, 10), colour = "#050573", linewidth = .6) +
    coord_cartesian(xlim = c(-4, 10)) +
    labs(x = "nested logit error", y = "density") +
    style
save_tikz("figure2_b", panel_b, 3.74, 2.61)

# Panel C: correlation matrix
heat <- data.frame(row = c(row(simulated)), column = c(col(simulated)), corr = c(simulated))
panel_c <- ggplot(heat, aes(column, row, fill = corr)) +
    geom_tile() +
    scale_fill_gradientn(
        colours = c("white", "#BFE3FF", "#1E88E5", "#050573"),
        values = c(0, 0.33, 0.66, 1),
        limits = c(0, 1),
        oob = scales::squish,
        guide = guide_colourbar(display = "rectangles", nbin = 100)
    ) +
    scale_x_continuous(breaks = seq(1, ncol(simulated), 4), expand = c(0, 0)) +
    scale_y_reverse(breaks = seq(1, ncol(simulated), 4), expand = c(0, 0)) +
    coord_equal() +
    labs(x = "alternative", y = "alternative") +
    style +
    theme(panel.grid = element_blank(), legend.margin = margin(5, 32, 5, 5))    # the legend's right margin lines the panel up with Panel E
save_tikz("figure2_c", panel_c, 3.74, 2.61)

# Panels D and E: correlation errors, and the bootstrapped mean error
histogram <- function(x, center, limit, labels, ...)
    ggplot(data.frame(x), aes(x)) +
        geom_histogram(colour = "white", linewidth = .25, fill = "#1E88E5", alpha = .85, ...) +
        geom_vline(xintercept = 0, linewidth = .45, colour = "#8a2d2d") +
        geom_vline(xintercept = center, linewidth = .45) +
        coord_cartesian(xlim = c(-limit, limit)) +
        scale_x_continuous(labels = scales::label_number()) +
        labs(x = labels[1], y = labels[2]) +
        style

panel_d <- histogram(errors, mean(errors), 0.01, c("simulated minus analytic correlation", "number of pairs"), bins = 18, boundary = 0)
save_tikz("figure2_d", panel_d, 3.74, 2.61)
panel_e <- histogram(bootstrap, mean(bootstrap), 0.004, c("mean correlation error", "frequency"), bins = 20) +
    geom_vline(xintercept = interval, linewidth = .4, colour = "grey40", linetype = "dashed")
save_tikz("figure2_e", panel_e, 3.74, 2.61)
