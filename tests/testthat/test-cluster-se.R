## Clustered standard errors: "cl" alone clusters them in the linear, binning and
## kernel estimators, and an explicit vcov.type still decides (#42).

quiet <- function(expr) {
    utils::capture.output(out <- suppressMessages(suppressWarnings(expr)))
    out
}

## 40 groups of 10; treatment D and shocks to the outcome vary by group
make_clustered <- function(seed = 3, groups = 40, size = 10) {
    set.seed(seed)
    g <- rep(seq_len(groups), each = size)
    n <- length(g)
    d <- data.frame(
        g = g, yr = rep(seq_len(size), groups), D = rep(0:1, length.out = groups)[g],
        W = rbinom(n, 1, 0.5), x = rnorm(groups)[g] + rnorm(n), z = rnorm(n)
    )
    d$Di <- as.numeric(d$W + rnorm(n) > 0.5)
    d$Dc <- rnorm(groups)[g] + rnorm(n)
    shock <- rnorm(groups)[g]
    d$y <- shock + d$z + rnorm(n)
    d$yb <- rbinom(n, 1, plogis(shock))
    d$W2 <- d$Dc + rnorm(n)
    d
}

at <- c(-1, -0.5, 0, 0.5, 1)

run <- function(estimator, data, ...) {
    args <- utils::modifyList(
        list(estimator = estimator, data = data, Y = "y", D = "D", X = "x", figure = FALSE, parallel = FALSE),
        list(...)
    )
    if (estimator != "binning" && is.null(args$X.eval)) args$X.eval <- at
    if (estimator == "kernel" && is.null(args$bw)) args$bw <- 1
    quiet(do.call(interflex, args))
}

curve_sd <- function(out) as.numeric(out[[intersect(c("est.lin", "est.bin", "est.kernel"), names(out))[1]]][[1]][, 3])
diff_sd <- function(out) as.numeric(out$diff.estimate[[1]][, "sd"])
avg_sd <- function(out) as.numeric(unlist(out$Avg.estimate)[2])

test_that("cl alone gives clustered standard errors, and an explicit vcov.type wins", {
    skip_on_cran()
    d <- make_clustered()
    for (estimator in c("linear", "binning", "kernel")) {
        none <- run(estimator, d)
        only_cl <- run(estimator, d, cl = "g")
        cluster <- run(estimator, d, cl = "g", vcov.type = "cluster")
        robust <- run(estimator, d, cl = "g", vcov.type = "robust")
        expect_equal(curve_sd(only_cl), curve_sd(cluster), info = estimator)
        expect_equal(curve_sd(robust), curve_sd(none), info = estimator)
        expect_true(mean(curve_sd(only_cl) / curve_sd(none)) > 1.5, info = estimator)
    }
})

test_that("with a very wide bandwidth the kernel has the linear estimator's clustered SEs", {
    skip_on_cran()
    d <- make_clustered()
    cases <- list(
        list(D = "D"),
        list(D = "Di", Z = "z", full.moderate = TRUE),
        list(D = "Dc", Z = "z"),
        list(D = "D", Y = "yb", method = "logit"),
        list(D = "Di", FE = "g"),
        list(D = "Dc", FE = "yr"),
        list(D = "Di", IV = "W"),
        list(D = "Di", IV = "W", FE = "yr"),
        list(D = "Dc", IV = "W2", FE = "g", Z = "z")
    )
    for (k in cases) {
        info <- paste(names(k), k, collapse = " ")
        lin <- do.call(run, c(list("linear", d, cl = "g", vcov.type = "cluster"), k))
        ker <- do.call(run, c(list("kernel", d, cl = "g", vcov.type = "cluster", bw = 1e5), k))
        expect_equal(curve_sd(ker), curve_sd(lin), tolerance = 0.02, info = info)
        expect_equal(diff_sd(ker), diff_sd(lin), tolerance = 0.03, info = info)
        expect_equal(avg_sd(ker), avg_sd(lin), tolerance = 0.03, info = info)
    }
})

test_that("the kernel's clustered delta SEs agree with the block bootstrap", {
    skip_on_cran()
    d <- make_clustered()
    for (k in list(list(D = "D"), list(D = "Dc", FE = "yr"))) {
        delta <- do.call(run, c(list("kernel", d, cl = "g"), k))
        set.seed(5)
        boot <- do.call(run, c(list("kernel", d, cl = "g", vartype = "bootstrap", nboots = 100), k))
        ratio <- c(
            curve_sd(delta) / curve_sd(boot), diff_sd(delta) / diff_sd(boot), avg_sd(delta) / avg_sd(boot)
        )
        expect_true(all(ratio > 0.6 & ratio < 1.6), info = paste(round(ratio, 2), collapse = " "))
    }
})

test_that("copies of the data add no information when clustered on the original row", {
    skip_on_cran()
    d <- make_clustered(groups = 300, size = 1)
    d$row <- seq_len(nrow(d))
    d$fe <- rep(1:5, length.out = nrow(d))
    copies <- d[rep(d$row, 5), ]

    ## Wald test of the binning estimator with fixed effects
    d$y <- d$y + 0.1 * d$D * d$x^2
    copies$y <- d$y[copies$row]
    wald <- function(data) as.numeric(run("binning", data, FE = "fe", cl = "row")$tests$p.wald)
    expect_lt(abs(qnorm(wald(copies)) - qnorm(wald(d))), 0.3)

    ## group effects of the linear estimator
    d$g3 <- rep(1:3, each = 100)
    copies$g3 <- d$g3[copies$row]
    for (treat in c("D", "Dc")) {
        gate_sd <- function(data) {
            set.seed(1)
            run("linear", data, X = "g3", D = treat, X.eval = 1:3, gate = TRUE, cl = "row", nboots = 200)$g.est[[1]]$sd
        }
        ratio <- gate_sd(copies) / gate_sd(d)
        expect_true(all(ratio > 0.75 & ratio < 1.33), info = paste(treat, paste(round(ratio, 2), collapse = " ")))
    }
})

test_that("the kernel reports SEs when a fixed effect has a single observation", {
    skip_on_cran()
    d <- make_clustered()
    d$fe <- c(1:3, rep(4:20, length.out = nrow(d) - 3))
    for (cl in list(NULL, "g")) {
        ker <- run("kernel", d, D = "Di", FE = "fe", cl = cl, bw = 1e5)
        lin <- run("linear", d, D = "Di", FE = "fe", cl = cl)
        expect_equal(curve_sd(ker), curve_sd(lin), tolerance = 0.02)
        expect_equal(diff_sd(ker), diff_sd(lin), tolerance = 0.03)
        expect_equal(avg_sd(ker), avg_sd(lin), tolerance = 0.03)
    }
})

test_that("clustering that cannot be done is reported", {
    d <- make_clustered()
    d$one <- 1
    expect_error(run("kernel", d, cl = "one"), "at least two clusters")
    expect_warning(
        utils::capture.output(suppressMessages(interflex(
            "kernel", data = d, Y = "y", D = "D", X = "x", bw = 1, X.eval = at, figure = FALSE,
            cl = "g", time = "yr", vcov.type = "pcse"
        ))),
        "does not support vcov.type"
    )
})

test_that("a treatment stored as text works in larger samples", {
    d <- make_clustered(groups = 100, size = 15)
    d$text <- ifelse(d$D == 1, "yes", "no")
    expect_equal(curve_sd(run("linear", d, D = "text", base = "no")), curve_sd(run("linear", d)))
})

test_that("the binning Wald test with fixed effects follows vcov.type", {
    skip_on_cran()
    set.seed(1)
    n <- 500
    d <- data.frame(x = rnorm(n), D = rbinom(n, 1, 0.5), one = rep(1:2, n / 2))
    d$y <- rnorm(n) * exp(0.7 * abs(d$x)) + 0.4 * d$D * d$x^2
    d$arm <- sample(0:2, n, replace = TRUE)
    p_values <- function(treat, type, ...) {
        tests <- run("binning", d, D = treat, vcov.type = type, ...)$tests
        as.numeric(c(tests$p.wald, vapply(tests$sub.test, function(s) s$p.wald, character(1))))
    }
    ## a two-level fixed effect is the same model as the matching covariate
    for (treat in c("D", "arm")) {
        for (type in c("homoscedastic", "robust")) {
            expect_equal(p_values(treat, type, FE = "one") + 1, p_values(treat, type, Z = "one") + 1,
                tolerance = 0.01, info = paste(treat, type))
        }
        expect_gt(max(abs(p_values(treat, "robust", FE = "one") - p_values(treat, "homoscedastic", FE = "one"))), 0.02)
    }
})
