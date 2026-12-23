## The bootstrap uniform (sup-t) band: estimate +/- c * bootstrap SD.

boot_draws <- function(k = 30, B = 200, ell = 0.35) {
    x <- seq(-1, 1, length.out = k)
    S <- exp(-outer(x, x, "-")^2 / (2 * ell^2)) + diag(1e-8, k)
    list(S = S, L = t(chol(S)), est = sin(x), B = B)
}

test_that("the band is centered on the estimate and scales with the bootstrap SD", {
    s <- boot_draws(); set.seed(1)
    m <- s$est + s$L %*% matrix(rnorm(30 * s$B), 30)
    out <- calculate_boot_uniformCI(m, s$est, 0.05)
    expect_equal(rowMeans(out$Q_j), s$est)
    crit <- (out$Q_j[, 2] - s$est) / apply(m, 1, sd)
    expect_equal(crit, rep(crit[1], 30))
    # wider than pointwise, narrower than Bonferroni
    expect_gt(crit[1], qnorm(0.975))
    expect_lt(crit[1], qnorm(1 - 0.05 / 60))
    expect_equal(out$coverage, mean(apply(m, 2, function(v) all(v >= out$Q_j[, 1] & v <= out$Q_j[, 2]))))
})

test_that("the band covers the whole curve about 95% of the time at the default nboots", {
    skip_on_cran()
    s <- boot_draws(); set.seed(2)
    hit <- replicate(600, {
        est <- as.numeric(s$est + s$L %*% rnorm(30))
        b <- calculate_boot_uniformCI(est + s$L %*% matrix(rnorm(30 * s$B), 30), est, 0.05)$Q_j
        all(b[, 1] <= s$est & s$est <= b[, 2])
    })
    # the percentile search used through 1.4.1 covers about 0.90 here
    expect_gt(mean(hit), 0.92)
    expect_lt(mean(hit), 0.98)
})

test_that("incomplete draws, constant points and single points are handled", {
    set.seed(3)
    m <- matrix(rnorm(3 * 50), 3)
    m_na <- cbind(m, c(NA, 1, 1))
    set.seed(4); a <- calculate_boot_uniformCI(m, 1:3)
    set.seed(4); b <- calculate_boot_uniformCI(m_na, 1:3)
    expect_equal(a, b)

    m[2, ] <- 5
    z <- calculate_boot_uniformCI(m, c(0, 5, 0))$Q_j
    expect_equal(z[2, ], c(5, 5))
    expect_true(all(is.finite(z)))

    one <- calculate_boot_uniformCI(m[1, , drop = FALSE], 0)$Q_j
    expect_equal(dim(one), c(1L, 2L))
    expect_equal(one[2] / sd(m[1, ]), qnorm(0.975), tolerance = 0.1)

    expect_warning(na <- calculate_boot_uniformCI(matrix(NA_real_, 3, 5), 1:3), "Too few complete")
    expect_true(all(is.na(na$Q_j)))
})

test_that("each estimator centers its bootstrap uniform band on its own estimates", {
    skip_on_cran()
    set.seed(5); n <- 300
    d <- data.frame(x = rnorm(n, 2), z = rnorm(n), g = sample(c("a", "b", "c"), n, TRUE), dc = rnorm(n), xg = sample(1:3, n, TRUE))
    d$y <- with(d, x + (g == "b") * x + z + rnorm(n)); d$yc <- with(d, x + dc * (0.3 + 0.2 * x) + z + rnorm(n))
    fit <- function(...) {
        utils::capture.output(o <- suppressMessages(suppressWarnings(interflex(
            data = d, Z = "z", figure = FALSE, parallel = FALSE, verbose = FALSE, ...))))
        o
    }
    centered <- function(tabs) for (tb in tabs) {
        up <- grep("upper.*uniform", colnames(tb)); lo <- grep("lower.*uniform", colnames(tb))
        expect_length(c(lo, up), 2)
        expect_equal(as.numeric(tb[, lo] + tb[, up]) / 2, as.numeric(tb[, 2]))
        expect_true(all(tb[, up] > tb[, lo]))
    }
    for (e in c("linear", "kernel")) {
        bw <- if (e == "kernel") 1
        a <- fit(estimator = e, Y = "y", D = "g", X = "x", vartype = "bootstrap", nboots = 30, bw = bw)
        b <- fit(estimator = e, Y = "yc", D = "dc", X = "x", vartype = "bootstrap", nboots = 30, bw = bw)
        for (o in list(a, b)) for (part in c("est.", "pred.", "link."))
            centered(o[[paste0(part, if (e == "kernel") "kernel" else "lin")]])
    }
    centered(fit(estimator = "lasso", Y = "yc", D = "dc", X = "x", nboots = 15)$est.lasso)
    centered(fit(estimator = "lasso", Y = "yc", D = "dc", X = "xg", gate = TRUE, nboots = 15)$g.est)
})
