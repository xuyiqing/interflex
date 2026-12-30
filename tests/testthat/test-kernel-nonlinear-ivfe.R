## Kernel estimator: delta-method standard errors with a nonlinear outcome model,
## instruments with and without fixed effects, and intervals with fixed effects.

quiet <- function(expr) {
    utils::capture.output(out <- suppressMessages(suppressWarnings(expr)))
    out
}

fit_kernel <- function(data, ...) {
    args <- utils::modifyList(
        list(
            estimator = "kernel", data = data, X = "x", bw = 1, neval = 6,
            vartype = "delta", parallel = FALSE, figure = FALSE
        ),
        list(...)
    )
    quiet(do.call(interflex, args))
}

make_nonlinear <- function(n = 400, seed = 1) {
    set.seed(seed)
    d <- data.frame(x = rnorm(n), z = rnorm(n), dc = rnorm(n), db = rbinom(n, 1, 0.5))
    d$yb <- rbinom(n, 1, plogis(0.5 * d$dc + 0.3 * d$x))
    d$yp <- rpois(n, exp(0.3 * d$dc + 0.2 * d$x))
    d
}

make_iv <- function(n = 500, seed = 2) {
    set.seed(seed)
    d <- data.frame(x = rnorm(n), z = rnorm(n), w = rnorm(n), g = rep(1:5, length.out = n))
    u <- rnorm(n)
    d$dc <- d$w + u + rnorm(n)
    d$db <- as.numeric(1.5 * d$w + u + rnorm(n) > 0)
    noise <- d$x + d$z + u + d$g + rnorm(n)
    d$yc <- d$dc + noise
    d$yb <- d$db + noise
    for (k in 2:5) d[[paste0("g", k)]] <- as.numeric(d$g == k)
    d
}

test_that("a continuous treatment has delta SEs with nonlinear outcomes", {
    d <- make_nonlinear()
    cases <- list(
        list(Y = "yb", method = "logit"),
        list(Y = "yb", method = "logit", Z = "z", full.moderate = TRUE),
        list(Y = "yb", method = "probit", Z = "z"),
        list(Y = "yp", method = "poisson")
    )
    for (k in cases) {
        out <- do.call(fit_kernel, c(list(data = d, D = "dc"), k))
        ## diff.estimate is a character table
        for (sds in list(out$est.kernel[[1]][, "sd"], out$pred.kernel[[1]][, "sd"], as.numeric(out$diff.estimate[[1]][, "sd"]))) {
            expect_true(all(is.finite(sds) & sds > 0), info = paste(names(k), k, collapse = " "))
        }
    }
})

test_that("the logit delta SE equals a numerical delta-method calculation", {
    d <- make_nonlinear()
    out <- fit_kernel(d, Y = "yb", D = "dc", method = "logit", X.eval = c(d$x[1:5]), D.ref = 0.4, bw = 1e4)
    ## with a huge bandwidth every local fit is one global logit
    x0 <- out$est.kernel[[1]][1, "X"]
    d$dx <- d$x - x0
    m <- suppressWarnings(glm(yb ~ dx * dc, data = d, family = binomial))
    me <- function(b) dlogis(b[1] + 0.4 * b[3]) * b[3]
    grad <- vapply(1:4, function(j) {
        h <- replace(numeric(4), j, 1e-5)
        (me(coef(m) + h) - me(coef(m) - h)) / 2e-5
    }, numeric(1))
    expect_equal(as.numeric(out$est.kernel[[1]][1, 2]), as.numeric(me(coef(m))), tolerance = 1e-5)
    se <- sqrt(drop(t(grad) %*% sandwich::vcovHC(m, type = "HC2") %*% grad))
    expect_equal(as.numeric(out$est.kernel[[1]][1, "sd"]), se, tolerance = 1e-3)
})

test_that("a binary treatment has SEs for predicted outcomes with a nonlinear model", {
    out <- fit_kernel(make_nonlinear(), Y = "yb", D = "db", method = "logit", Z = "z", full.moderate = TRUE)
    for (tab in out$pred.kernel) expect_true(all(is.finite(tab[, "sd"]) & tab[, "sd"] > 0))
})

test_that("instruments with fixed effects equal instruments with group indicators", {
    d <- make_iv()
    for (k in list(list(Y = "yc", D = "dc"), list(Y = "yb", D = "db"))) {
        fe <- do.call(fit_kernel, c(list(data = d, IV = "w", Z = "z", FE = "g"), k))
        ind <- do.call(fit_kernel, c(list(data = d, IV = "w", Z = c("z", paste0("g", 2:5))), k))
        expect_equal(fe$est.kernel[[1]][, 2], ind$est.kernel[[1]][, 2], tolerance = 1e-5)
        ## differences and the average effect use the same robust variance in both
        expect_equal(as.numeric(as.matrix(fe$diff.estimate[[1]])[, 1:2]), as.numeric(as.matrix(ind$diff.estimate[[1]])[, 1:2]), tolerance = 0.02)
        expect_equal(as.numeric(unlist(fe$Avg.estimate)[1:2]), as.numeric(unlist(ind$Avg.estimate)[1:2]), tolerance = 0.02)
        expect_true(all(is.finite(fe$est.kernel[[1]][, "sd"]) & fe$est.kernel[[1]][, "sd"] > 0))
    }
})

test_that("instruments with fixed effects work with the bootstrap, cross-validation and an absorbed moderator", {
    skip_on_cran()
    d <- make_iv()
    delta <- fit_kernel(d, Y = "yc", D = "dc", IV = "w", FE = "g", X.eval = c(-1, -0.5, 0, 0.5, 1))
    set.seed(5)
    boot <- fit_kernel(d, Y = "yc", D = "dc", IV = "w", FE = "g", X.eval = c(-1, -0.5, 0, 0.5, 1), vartype = "bootstrap", nboots = 100)
    expect_equal(delta$est.kernel[[1]][, 2], boot$est.kernel[[1]][, 2], tolerance = 1e-8)
    ratio <- delta$est.kernel[[1]][, "sd"] / boot$est.kernel[[1]][, "sd"]
    expect_true(all(ratio > 0.6 & ratio < 1.5))

    set.seed(5)
    cv <- fit_kernel(d, Y = "yc", D = "dc", IV = "w", FE = "g", Z = "z", full.moderate = TRUE, bw = NULL, grid = 3, kfold = 3)
    expect_true(is.finite(cv$bw))
    expect_true(all(is.finite(cv$est.kernel[[1]][, "sd"])))

    ## a moderator that is constant within the fixed effect
    d$firm <- rep(1:50, length.out = nrow(d))
    d$x <- rnorm(50)[d$firm]
    absorbed <- fit_kernel(d, Y = "yc", D = "dc", IV = "w", FE = "firm")
    expect_true(all(is.finite(absorbed$est.kernel[[1]][, "sd"])))
})

test_that("the curve's SEs with instruments are the robust ones", {
    d <- make_iv()
    set.seed(4)
    d$yh <- d$dc + d$x + rnorm(nrow(d)) * abs(d$w) * 2
    ## with a huge bandwidth every local fit is one global regression
    out <- fit_kernel(d, Y = "yh", D = "dc", IV = "w", X.eval = d$x[1:5], bw = 1e4)$est.kernel[[1]]
    d$dx <- d$x - out[1, "X"]
    m <- AER::ivreg(yh ~ dx * dc | dx * w, data = d)
    expect_equal(as.numeric(out[1, 2]), as.numeric(coef(m)["dc"]), tolerance = 1e-5)
    robust <- sqrt(sandwich::vcovHC(m, type = "HC1")["dc", "dc"])
    expect_equal(as.numeric(out[1, "sd"]), robust, tolerance = 1e-3)
})

test_that("intervals with fixed effects use the residual degrees of freedom", {
    d <- make_iv()
    out <- fit_kernel(d, Y = "yc", D = "dc", Z = "z", FE = "g")$est.kernel[[1]]
    multiplier <- (out[, 5] - out[, 2]) / out[, 3]
    ## 500 observations, 4 slopes and 5 groups
    expect_equal(as.numeric(multiplier), rep(qt(0.975, 500 - 9), nrow(out)), tolerance = 1e-6)
})
