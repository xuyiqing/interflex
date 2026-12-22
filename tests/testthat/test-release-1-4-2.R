## Regression tests for the problems fixed in 1.4.2.

make_data <- function(n = 300, seed = 1) {
    set.seed(seed)
    d <- data.frame(x = rnorm(n, 2, 1), z = rnorm(n), d = rbinom(n, 1, 0.5), dc = rnorm(n))
    d$y <- with(d, 1 + x + d * (0.5 + x) + z + rnorm(n))
    d$yp <- rpois(n, exp(with(d, -0.5 + 0.2 * x + 0.3 * d * x)))
    d$yb <- rbinom(n, 1, plogis(with(d, -1 + 0.3 * x + 0.4 * d * x + 0.3 * z)))
    d$yc <- rbinom(n, 1, plogis(with(d, -1 + 0.3 * x + dc * (0.2 + 0.2 * x))))
    d
}

quiet <- function(expr) {
    utils::capture.output(out <- suppressMessages(suppressWarnings(expr)))
    out
}

avg_row <- function(out) {
    a <- out$Avg.estimate
    if (is.data.frame(a)) a <- unlist(a[1, ]) else if (is.list(a)) a <- a[[1]]
    stats::setNames(as.numeric(unlist(a)[1:2]), c("est", "sd"))
}

test_that("kernel delta SE of the average effect agrees with the bootstrap", {
    skip_on_cran()
    d <- make_data(400)
    cases <- list(
        list(Y = "y", D = "d", Z = "z", method = "linear"),
        list(Y = "yp", D = "d", Z = NULL, method = "poisson"),
        list(Y = "yb", D = "d", Z = "z", method = "logit"),
        list(Y = "yb", D = "d", Z = "z", method = "probit"),
        list(Y = "yc", D = "dc", Z = NULL, method = "logit")
    )
    for (k in cases) {
        fit <- function(v) {
            avg_row(quiet(interflex(
                estimator = "kernel", method = k$method, data = d, Y = k$Y, D = k$D,
                X = "x", Z = k$Z, bw = 1, neval = 10, vartype = v, nboots = 60,
                parallel = FALSE, figure = FALSE
            )))
        }
        set.seed(5)
        delta <- fit("delta")
        boot <- fit("bootstrap")
        expect_equal(delta[["est"]], boot[["est"]], tolerance = 1e-6)
        ## the bootstrap also resamples the moderator, so it can be somewhat larger
        expect_gt(delta[["sd"]] / boot[["sd"]], 0.6)
        expect_lt(delta[["sd"]] / boot[["sd"]], 1.4)
    }
})

test_that("influence of a local fit reproduces its HC2 variance", {
    skip_on_cran()
    d <- make_data()
    d$k <- dnorm(d$x - 2)
    fit <- suppressWarnings(stats::glm(yp ~ x * d, data = d, family = stats::poisson, weights = k))
    psi <- interflex:::.kernel_influence(fit, seq_len(nrow(d)))$psi
    expect_equal(crossprod(psi), sandwich::vcovHC(fit, type = "HC2"), tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("average-effect delta SE does not depend on the moderator's scale", {
    skip_on_cran()
    d <- make_data()
    d$x10 <- d$x * 10
    for (est in c("linear", "kernel")) {
        for (m in c("logit", "poisson")) {
            sd_of <- function(X, bw) {
                avg_row(quiet(interflex(
                    estimator = est, method = m, data = d, Y = if (m == "logit") "yb" else "yp",
                    D = "d", X = X, bw = bw, neval = 10, vartype = "delta", figure = FALSE
                )))[["sd"]]
            }
            a <- sd_of("x", 1)
            expect_true(is.finite(a) && a > 0)
            expect_equal(a, sd_of("x10", 10), tolerance = 0.02)
        }
    }
})

test_that("fully moderated kernel average effect ignores a covariate's origin", {
    skip_on_cran()
    d <- make_data(500)
    d$yz <- rbinom(500, 1, plogis(with(d, -1 + 0.3 * x + 0.4 * d * x + 0.8 * z * sin(2 * x))))
    d$z10 <- d$z + 10 # the same model, written differently
    fit <- function(Z) {
        avg_row(quiet(interflex(
            estimator = "kernel", method = "logit", data = d, Y = "yz", D = "d", X = "x", Z = Z,
            full.moderate = TRUE, bw = 0.5, neval = 6, vartype = "delta", figure = FALSE
        )))
    }
    expect_equal(fit("z10"), fit("z"), tolerance = 0.005)
})

test_that("kernel works when fixed effects absorb the moderator", {
    skip_on_cran()
    d <- make_data(400)
    d$g <- rep(1:40, each = 10)
    d$xg <- rnorm(40)[d$g]
    d$yg <- with(d, d * (0.5 + xg) + xg + rnorm(400))
    out <- quiet(interflex(
        estimator = "kernel", data = d, Y = "yg", D = "d", X = "xg", FE = "g",
        bw = 1, neval = 10, vartype = "delta", figure = FALSE
    ))
    tab <- out$est.kernel[[1]]
    expect_equal(nrow(tab), 10)
    expect_true(all(is.finite(tab[, "sd"])))
    expect_equal(unname(coef(lm(tab[, "TE"] ~ tab[, "X"]))[2]), 1, tolerance = 0.4)
})

test_that("raw plot keeps the treatment axis for a continuous treatment", {
    d <- make_data()
    d$dose <- d$dc * 5 + 60
    out <- interflex(estimator = "raw", data = d, Y = "y", D = "dose", X = "x", figure = FALSE)
    range <- ggplot2::ggplot_build(out$figure)$layout$panel_params[[1]]$x.range
    expect_lte(range[1], min(d$dose))
    expect_gte(range[2], max(d$dose))
})

test_that("binning Wald test works with panel-corrected standard errors", {
    skip_on_cran()
    set.seed(2)
    p <- expand.grid(year = 1:15, unit = 1:12)
    p$x <- rnorm(180)
    p$d <- rnorm(180)
    p$y <- with(p, x + d * (1 + x) + rnorm(180))
    out <- quiet(interflex(
        estimator = "binning", data = p, Y = "y", D = "d", X = "x", vcov.type = "pcse",
        cl = "unit", time = "year", vartype = "delta", figure = FALSE
    ))
    expect_true(is.finite(as.numeric(out$tests$p.wald)))
})

test_that("lasso says when it ignores clusters or weights", {
    skip_on_cran()
    d <- make_data()
    d$g <- rep(1:30, 10)
    d$w <- 1
    run <- function(...) {
        utils::capture.output(suppressMessages(interflex(
            estimator = "lasso", data = d, Y = "y", D = "d", X = "x", Z = "z",
            CI = FALSE, figure = FALSE, ...
        )))
    }
    expect_warning(run(cl = "g"), "does not use \"cl\"")
    expect_warning(run(weights = "w"), "does not use \"weights\"")
})

test_that("lasso runs without covariates or a basis expansion", {
    skip_on_cran()
    d <- make_data()
    for (D in c("d", "dc")) {
        out <- quiet(interflex(
            estimator = "lasso", data = d, Y = "y", D = D, X = "x", basis.type = "none",
            nboots = 5, cores = 1, figure = FALSE
        ))
        expect_true(all(is.finite(out$est.lasso[[1]][, 2])))
    }
})

test_that("failed bootstrap draws are dropped with a warning", {
    draws <- rbind(1:3, NA, 2:4, 3:5)
    expect_warning(interflex:::.check_draws(draws), "1 of 4")
    expect_error(interflex:::.check_draws(rbind(NA, NA, 1:3)), "2 of 3")
    expect_silent(interflex:::.check_draws(rbind(1:3, 2:4)))
})

test_that("kernel cross-validation survives an empty fold", {
    skip_on_cran()
    d <- make_data(38)
    for (s in 1:4) {
        set.seed(s)
        messages <- character()
        withCallingHandlers(
            utils::capture.output(out <- suppressMessages(interflex(
                estimator = "kernel", data = d, Y = "y", D = "dc", X = "x",
                neval = 10, vartype = "delta", parallel = FALSE, figure = FALSE
            ))),
            warning = function(w) {
                messages <<- c(messages, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        )
        expect_false(any(grepl("No finite CV loss", messages)))
    }
})

test_that("continuous-treatment lasso handles points the final stage cannot fit", {
    skip_on_cran()
    d <- make_data(200)
    d$x[1:2] <- c(30, 31) # a gap no local fit can bridge
    set.seed(3)
    out <- quiet(interflex(
        estimator = "lasso", data = d, Y = "y", D = "dc", X = "x", Z = "z",
        basis.type = "none", reduce.dimension = "kernel", bw = 0.4,
        nboots = 8, cores = 1, figure = FALSE
    ))
    tab <- out$est.lasso[[1]]
    expect_gt(nrow(tab), 3)
    expect_true(all(is.finite(tab[, 2])))
})
