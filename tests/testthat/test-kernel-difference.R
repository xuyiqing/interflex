## Delta-method standard errors of the differences in `diff.estimate`, kernel
## estimator. The effects at two moderator values come from separate local fits.

quiet <- function(expr) {
    utils::capture.output(out <- suppressMessages(suppressWarnings(expr)))
    out
}

diff_table <- function(data, vartype = "delta", ...) {
    quiet(interflex(
        estimator = "kernel", data = data, X = "x", neval = 10, vartype = vartype,
        nboots = 100, parallel = FALSE, figure = FALSE, ...
    ))$diff.estimate[[1]]
}

make_data <- function(n = 400, seed = 1) {
    set.seed(seed)
    d <- data.frame(x = rnorm(n), z = rnorm(n), d = rbinom(n, 1, 0.5), dc = rnorm(n), g = rep(1:40, length.out = n))
    d$y <- with(d, d + x + z + rnorm(n))
    d$yc <- with(d, dc + x + rnorm(n))
    d$yb <- rbinom(n, 1, plogis(with(d, -0.5 + 0.5 * d + 0.3 * x)))
    d
}

test_that("differences between far-apart moderator values have the SE of two unrelated fits", {
    set.seed(3)
    n <- 400
    d <- data.frame(x = rep(c(0, 100), each = n / 2) + rnorm(n), d = rbinom(n, 1, 0.5))
    d$y <- d$d + rnorm(n)
    ## no observation has weight in both local fits, so the variances add up
    out <- quiet(interflex(
        estimator = "kernel", data = d, Y = "y", D = "d", X = "x", bw = 1, X.eval = c(-1, 0, 1, 99, 100, 101),
        diff.values = c(0, 100), vartype = "delta", figure = FALSE
    ))
    curve <- out$est.kernel[[1]]
    sds <- vapply(c(0, 100), function(v) curve[which.min(abs(curve[, "X"] - v)), "sd"], numeric(1))
    expect_equal(as.numeric(out$diff.estimate[[1]][1, "sd"]), sqrt(sum(sds^2)), tolerance = 0.02)
})

test_that("delta SEs of the differences agree with the bootstrap", {
    skip_on_cran()
    d <- make_data()
    cases <- list(
        list(Y = "y", D = "d"),
        list(Y = "y", D = "d", Z = "z", diff.values = c(-1, 1)),
        list(Y = "y", D = "d", Z = "z", FE = "g"),
        list(Y = "yc", D = "dc"),
        list(Y = "yb", D = "d", method = "logit")
    )
    for (k in cases) {
        delta <- do.call(diff_table, c(list(data = d, bw = 1), k))
        set.seed(5)
        boot <- do.call(diff_table, c(list(data = d, bw = 1, vartype = "bootstrap"), k))
        expect_equal(as.numeric(delta[, 1]), as.numeric(boot[, 1]), tolerance = 1e-8)
        ratio <- as.numeric(delta[, "sd"]) / as.numeric(boot[, "sd"])
        expect_true(all(ratio > 0.6 & ratio < 1.5), info = paste(names(k), k, collapse = " "))
    }
})

test_that("a constant effect is not reported as varying with the moderator", {
    skip_on_cran()
    p <- vapply(1:20, function(s) {
        as.numeric(diff_table(make_data(300, s), Y = "y", D = "d", Z = "z", bw = 1)[3, "p-value"])
    }, numeric(1))
    expect_lte(sum(p < 0.05), 5)
})
