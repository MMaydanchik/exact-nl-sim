# Writes the rows of Tables 1-3 as LaTeX macros, from the files in results/

methods <- c("exact", "laplace", "fourier", "pearson", "gumbel", "normal")

# One macro per panel: a row of cells for each label
write_panel <- function(table, panel, labels, cells) {
    rows <- paste0(labels, " & ", apply(cells, 1, paste, collapse = " & "), " \\\\")
    writeLines(c(sprintf("\\newcommand{\\Table%sRows%s}{%%", table, panel), rows, "}"), sprintf("tables/table%s_%s.tex", c(One = 1, Two = 2, Three = 3)[table], panel))
}

# "estimate (se)" for each statistic and method, with a sign on errors
cells <- function(x, statistics, format, scale) {
    i <- sapply(methods, function(m) match(paste(m, statistics), paste(x$method, x$statistic)))
    matrix(sprintf(format, scale * x$estimate[i], scale * x$se[i]), length(statistics))
}
rate <- "%.3f\\ (%.3f)"
error <- "%+.3f\\ (%.3f)"

# Table 1: one panel per lambda
x <- read.csv("results/table1.csv")
statistics <- c("corr_error", "ad10", "ad05", "ad01", "tail50_error", "tail90_error", "tail99_error", "share10", "share05", "share01")
labels <- c(
    "Correlation error",
    sprintf("AD reject rate - %d\\%%", c(10, 5, 1)),
    sprintf("$\\Pr(\\varepsilon > q_{%d})$ error (\\%%)", c(50, 90, 99)),
    sprintf("Share $\\chi^2$ reject rate - %d\\%%", c(10, 5, 1))
)
format <- c(error, rep(rate, 3), rep(error, 3), rep(rate, 3))
scale <- c(1, 1, 1, 1, 100, 100, 100, 1, 1, 1)
lambdas <- c(A = 0.1, B = 0.5, C = 0.9)
for (panel in names(lambdas)) write_panel("One", panel, labels, cells(x[x$lambda == lambdas[panel], ], statistics, format, scale))

# Table 2: choice shares, then maximum utility
x <- read.csv("results/table2.csv")
labels <- c(
    sprintf("$\\chi^2$ reject rate - %d\\%%", c(10, 5, 1)),
    "Largest share error (\\%)"
)
write_panel("Two", "A", labels, cells(x, c("chisq10", "chisq05", "chisq01", "largest"), rate, c(1, 1, 1, 100)))
labels <- c(
    sprintf("AD reject rate - %d\\%%", c(10, 5, 1)),
    "$\\mathrm{E}(\\max U)$ error",
    sprintf("$\\Pr(\\max U > q_{%d})$ error (\\%%)", c(50, 90, 99))
)
write_panel("Two", "B", labels, cells(x, c("ad10", "ad05", "ad01", "mean_error", "tail50_error", "tail90_error", "tail99_error"), c(rep(rate, 3), rep(error, 4)), c(1, 1, 1, 1, 100, 100, 100)))

# Table 3: seconds, one panel per experiment
x <- read.csv("results/table3.csv")
for (panel in c("A", "B", "C")) {
    y <- x[x$panel == panel, ]
    sizes <- unique(y$size)
    time <- sapply(methods, function(m) y$seconds[match(paste(m, sizes), paste(y$method, y$size))])
    text <- ifelse(is.na(time), "---", ifelse(time < 0.0001, "$<0.0001$", sprintf("%.4f", time)))
    write_panel("Three", panel, format(sizes, big.mark = ",", scientific = FALSE, trim = TRUE), matrix(text, length(sizes)))
}
