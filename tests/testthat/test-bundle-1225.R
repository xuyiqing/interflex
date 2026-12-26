## Regression tests for the problems found by the bug hunt of 2026-12-25.

quiet <- function(expr) {
    utils::capture.output(out <- suppressMessages(expr))
    out
}

fit <- function(...) {
    quiet(interflex(..., parallel = FALSE, cores = 1, figure = FALSE, verbose = FALSE))
}

group_data <- function(n = 600, seed = 1, levels = 3) {
    set.seed(seed)
    d <- data.frame(X = sample(seq_len(levels), n, TRUE), Z = rnorm(n), D = rbinom(n, 1, 0.5))
    d$Y <- d$D * d$X + d$Z + rnorm(n)
    d
}

test_that("inter.test takes percentiles of the moderator, not of the evaluation grid", {
    skip_on_cran()
    set.seed(1)
    n <- 1000
    d <- data.frame(X = rexp(n), D = rbinom(n, 1, 0.5))
    d$Y <- d$D * (1 + 2 * d$X) + d$X + rnorm(n)
    p <- c(0.25, 0.5, 0.75)
    q <- unname(quantile(d$X, p))
    out <- fit(estimator = "linear", Y = "Y", D = "D", X = "X", data = d, base = "0",
               diff.values = p, percentile = TRUE)
    hand <- unname(coef(lm(Y ~ D * X, d))["D:X"]) * c(q[2] - q[1], q[3] - q[2], q[3] - q[1])
    got <- inter.test(out, diff.values = p, percentile = TRUE)[[1]]
    expect_equal(as.numeric(got$diff.estimate), hand, tolerance = 0.005)
    expect_equal(as.numeric(got$diff.estimate), as.numeric(out$diff.estimate[[1]][, 1]), tolerance = 0.005)
    expect_equal(rownames(got)[1], "50% vs 25%")
    ## both ends of the range are allowed
    expect_silent(quiet(inter.test(out, diff.values = c(0, 1), percentile = TRUE)))

    k <- fit(estimator = "kernel", bw = 1, vartype = "bootstrap", nboots = 20, neval = 20,
             Y = "Y", D = "D", X = "X", data = d, base = "0")
    expect_equal(inter.test(k, diff.values = p, percentile = TRUE)[[1]][, 1],
                 inter.test(k, diff.values = q)[[1]][, 1])

    ## fits saved by an earlier version do not hold the moderator
    out$diff.info$X.values <- NULL
    expect_error(inter.test(out, diff.values = p, percentile = TRUE), "Refit")
})

test_that("DML group effects are in the outcome's units for every learner", {
    skip_on_cran()
    skip_if_not_installed("nnet")
    set.seed(1)
    n <- 600
    d <- data.frame(X = sample(1:3, n, TRUE), Z = rnorm(n))
    d$D <- rbinom(n, 1, plogis(0.3 * d$Z))
    d$Dc <- 0.3 * d$Z + rnorm(n)
    d$Y <- 100 + 8 * d$Z + (2 * d$X - 1) * d$D + rnorm(n)
    d$Yc <- 100 + 8 * d$Z + (2 * d$X - 1) * d$Dc + rnorm(n)
    learners <- c("nn", if (requireNamespace("lightgbm", quietly = TRUE) &&
        requireNamespace("mlr3extralearners", quietly = TRUE)) "hgb")
    cases <- list(c("Y", "D"), c("Yc", "Dc"))
    for (m in learners) for (v in cases) {
        set.seed(1)
        o <- suppressWarnings(fit(estimator = "dml", Y = v[1], D = v[2], X = "X", Z = "Z", data = d,
                                  gate = TRUE, model.y = m, model.t = m))
        g <- o$g.est[[1]]
        at <- approx(o$est.dml[[1]]$X, o$est.dml[[1]]$ME, xout = 1:3)$y
        expect_equal(g$ME, at, tolerance = 0.05, info = paste(m, v[2]))
        expect_equal(g[["upper CI(95%)"]] - g$ME, qnorm(0.975) * g$sd, tolerance = 1e-6)
        expect_identical(as.numeric(g$X), c(1, 2, 3))
    }
})

test_that("DML respects treat.type = \"continuous\" with few treatment values", {
    skip_on_cran()
    set.seed(1)
    n <- 600
    d <- data.frame(X = runif(n, -2, 2), Z = rnorm(n), D = sample(0:4, n, TRUE))
    d$Y <- d$D * (1 + d$X) + d$Z + rnorm(n)
    o <- fit(estimator = "dml", Y = "Y", D = "D", X = "X", Z = "Z", data = d,
             treat.type = "continuous", model.y = "linear", model.t = "linear")
    e <- o$est.dml[[1]]
    expect_lt(max(abs(e$ME - (1 + e$X))), 0.5)
})

test_that("lasso group effects accept a treatment column named D", {
    skip_on_cran()
    d <- group_data(400)
    d2 <- setNames(d, c("X", "Z", "treat", "Y"))
    est <- function(D, dat) {
        set.seed(1)
        suppressWarnings(fit(estimator = "lasso", Y = "Y", D = D, X = "X", Z = "Z", data = dat,
                             base = "0", gate = TRUE, nboots = 5))$g.est[[1]]
    }
    expect_equal(est("D", d), est("treat", d2))
})

test_that("kernel group effects work with two to four levels", {
    skip_on_cran()
    for (K in 2:4) for (v in c("delta", "bootstrap")) {
        d <- group_data(600, seed = K, levels = K)
        o <- fit(estimator = "kernel", Y = "Y", D = "D", X = "X", Z = "Z", data = d, base = "0",
                 gate = TRUE, bw = 1, vartype = v, nboots = 20)
        g <- o$g.est[[1]]
        expect_equal(unname(g[, 1]), as.numeric(seq_len(K)))
        expect_lt(max(abs(g[, 2] - seq_len(K))), 0.6)
        expect_true(all(is.finite(g[, 3])))
    }
    ## two levels: the local model is saturated, so it is the regression by group
    d <- group_data(600, seed = 9, levels = 2)
    o <- fit(estimator = "kernel", Y = "Y", D = "D", X = "X", data = d, base = "0", gate = TRUE, bw = 1)
    hand <- sapply(1:2, function(k) with(d[d$X == k, ], mean(Y[D == 1]) - mean(Y[D == 0])))
    expect_equal(unname(o$g.est[[1]][, 2]), hand, tolerance = 1e-6)
    ## the limit for curves stays
    expect_error(fit(estimator = "kernel", Y = "Y", D = "D", X = "X", data = d, base = "0", bw = 1,
                     X.eval = 1:2), "Inappropriate bandwidth")
})

test_that("linear fits with fewer than five moderator values accept bootstrap and simulation", {
    skip_on_cran()
    d <- group_data(300)
    d$Dc <- rnorm(300)
    for (v in c("bootstrap", "simu")) for (D in c("D", "Dc")) {
        o <- fit(estimator = "linear", Y = "Y", D = D, X = "X", Z = "Z", data = d,
                 vartype = v, nboots = 20, nsimu = 50, neval = 5)
        expect_true(all(is.finite(o$est.lin[[1]][, 3])))
        expect_equal(nrow(o$diff.estimate[[1]]), 1)
    }
})

test_that("forest group effects have a valid standard error", {
    skip_on_cran()
    old <- options(grf.num.threads = 1)
    on.exit(options(old))
    est <- se <- NULL
    for (r in 1:20) {
        d <- group_data(400, seed = r)
        g <- fit(estimator = "grf", Y = "Y", D = "D", X = "X", Z = "Z", data = d, base = "0",
                 gate = TRUE, grf.num.trees = 200)$g.est[[1]]
        est <- rbind(est, g$ME)
        se <- rbind(se, g$sd)
    }
    ## the old standard error was about a ninth of the spread across samples
    ratio <- mean(se) / mean(apply(est, 2, sd))
    expect_gt(ratio, 0.7)
    expect_lt(ratio, 1.4)
    truth <- matrix(1:3, 20, 3, byrow = TRUE)
    expect_gt(mean(abs(est - truth) < 1.96 * se), 0.85)
    ## and averaging the forest's predictions pulled the groups together by 0.2
    expect_lt(max(abs(colMeans(est) - 1:3)), 0.15)

    ## same estimator as grf's own
    set.seed(1)
    cf <- grf::causal_forest(d[c("X", "Z")], d$Y, d$D, num.trees = 200, seed = 1)
    ours <- interflex:::.grf_group_effects(interflex:::.grf_scores(cf), d$X)
    theirs <- sapply(1:3, function(k) grf::average_treatment_effect(cf, subset = d$X == k))
    expect_equal(ours$ME, unname(theirs[1, ]), tolerance = 1e-8)
    expect_equal(ours$sd, unname(theirs[2, ]), tolerance = 1e-8)
})

test_that("the forest curve averages over units and ignores where a covariate is centred", {
    skip_on_cran()
    old <- options(grf.num.threads = 1)
    on.exit(options(old))
    set.seed(1)
    n <- 1000
    d <- data.frame(X = runif(n, -1, 1), D = rbinom(n, 1, 0.5))
    d$Z <- d$X + rnorm(n)                       # covariate related to the moderator
    d$Y <- (1 + d$X + 2 * d$Z) * d$D + d$Z + rnorm(n, 0, 0.5)
    d2 <- transform(d, Z = Z + 3)
    curve <- function(dat) {
        set.seed(9)
        fit(estimator = "grf", Y = "Y", D = "D", X = "X", Z = "Z", data = dat, base = "0",
            grf.num.trees = 500)$est.grf[[1]]
    }
    a <- curve(d)
    b <- curve(d2)
    expect_lt(max(abs(a$ME - b$ME)), 0.2)
    expect_equal(dim(a), c(50L, 5L))
    ## E[effect | X = x] = 1 + x + 2 E[Z | X = x] = 1 + 3x
    inner <- abs(a$X) < 0.9
    expect_lt(max(abs(a$ME - (1 + 3 * a$X))[inner]), 0.6)
    expect_gt(mean(abs(a$ME - (1 + 3 * a$X)) < 1.96 * a$sd), 0.7)

    ## few values: the curve passes through the group effects
    g <- fit(estimator = "grf", Y = "Y", D = "D", X = "X", Z = "Z", data = group_data(400), base = "0",
             gate = TRUE, grf.num.trees = 200)
    ends <- g$est.grf[[1]][c(1, 50), c("X", "ME")]
    expect_equal(ends$ME, g$g.est[[1]]$ME[c(1, 3)], tolerance = 1e-8)
    ## values bunched at one point do not break the spline
    d$Xb <- ifelse(runif(n) < 0.8, 0, d$X)
    expect_true(all(is.finite(fit(estimator = "grf", Y = "Y", D = "D", X = "Xb", Z = "Z", data = d,
                                  base = "0", grf.num.trees = 200)$est.grf[[1]]$sd)))
})

test_that("linear group effects use weights and the linear model", {
    skip_on_cran()
    set.seed(5)
    n <- 400
    d <- data.frame(X = sample(1:3, n, TRUE), w = rnorm(n), Z = rnorm(n), wt = sample(1:4, n, TRUE))
    d$D <- rbinom(n, 1, 0.5)
    d$Dc <- rnorm(n) + 0.3 * d$Z
    d$Y <- d$D * (1 + 4 * (d$wt > 2)) + d$Z + rnorm(n)
    d$Yc <- d$Dc * (1 + 4 * (d$wt > 2)) + d$Z + rnorm(n)
    est <- function(dat, Y, D, w = NULL, seed = 1) {
        set.seed(seed)
        fit(estimator = "linear", Y = Y, D = D, X = "X", Z = c("w", "Z"), data = dat, weights = w,
            gate = TRUE, CI = FALSE)$g.est[[1]]$ME
    }
    for (v in list(c("Y", "D"), c("Yc", "Dc"))) {
        weighted <- est(d, v[1], v[2], "wt")
        ## an integer weight is the same as repeating the row
        expect_equal(weighted, est(d[rep(seq_len(n), d$wt), ], v[1], v[2]), tolerance = 1e-8)
        expect_gt(mean(weighted) - mean(est(d, v[1], v[2])), 0.3)
    }
    ## the estimate is OLS by arm: no lasso, so no random seed
    expect_identical(est(d, "Y", "D", seed = 1), est(d, "Y", "D", seed = 2))
    ols <- function(k) predict(lm(Y ~ factor(X) + w + I(w^2) + Z + I(Z^2), d[d$D == k, ]), d)
    expect_equal(est(d, "Y", "D"), as.numeric(tapply(ols(1) - ols(0), d$X, mean)), tolerance = 1e-8)

    ## the bootstrap uses them too
    boot <- fit(estimator = "linear", Y = "Y", D = "D", X = "X", Z = "Z", data = d, weights = "wt",
                gate = TRUE, nboots = 40)$g.est[[1]]
    expect_true(all(boot$ME > boot[["lower CI(95%)"]] & boot$ME < boot[["upper CI(95%)"]]))
})

test_that("dml and grf say that weights are not used, and run", {
    skip_on_cran()
    d <- group_data(300)
    d$w <- runif(300, 1, 2)
    d$Xc <- runif(300)
    run <- function(e, w, ...) {
        set.seed(1)
        fit(estimator = e, Y = "Y", D = "D", Z = "Z", data = d, base = "0", weights = w, ...)
    }
    expect_warning(a <- run("grf", "w", X = "X", gate = TRUE, grf.num.trees = 100), "grf estimator does not use \"weights\"")
    expect_equal(a$g.est, run("grf", NULL, X = "X", gate = TRUE, grf.num.trees = 100)$g.est)
    expect_warning(b <- run("dml", "w", X = "Xc", model.y = "linear", model.t = "linear"),
                   "dml estimator does not use \"weights\"")
    expect_equal(b$est.dml[[1]]$ME, run("dml", NULL, X = "Xc", model.y = "linear", model.t = "linear")$est.dml[[1]]$ME)
})
