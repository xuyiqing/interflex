interflex.grf <- function(data,
                          Y, # outcome
                          D, # treatment indicator
                          X, # moderator
                          treat.info,
                          diff.info,
                          Z = NULL, # covariates
                          weights = NULL, # weighting variable
                          gate = FALSE,
                          num.trees = 4000,
                          figure = TRUE,
                          show.uniform.CI = TRUE,
                          CI = CI,
                          order = NULL,
                          subtitles = NULL,
                          show.subtitles = NULL,
                          Xdistr = "histogram", # ("density","histogram","none")
                          main = NULL,
                          Ylabel = NULL,
                          Dlabel = NULL,
                          Xlabel = NULL,
                          xlab = NULL,
                          ylab = NULL,
                          xlim = NULL,
                          ylim = NULL,
                          theme.bw = TRUE,
                          show.grid = TRUE,
                          cex.main = NULL,
                          cex.sub = NULL,
                          cex.lab = NULL,
                          cex.axis = NULL,
                          interval = NULL,
                          file = NULL,
                          ncols = NULL,
                          pool = FALSE,
                          color = NULL,
                          legend.title = NULL,
                          show.all = FALSE,
                          scale = 1.1,
                          height = 7,
                          width = 10) {
    covariates <- c(X, Z)

    diff.values.plot <- diff.info[["diff.values.plot"]]
    ti <- .extract_treat_info(treat.info)
    treat.type <- ti$treat.type
    all.treat <- all.treat.origin <- NULL
    if (treat.type == "discrete") {
        other.treat <- ti$other.treat
        other.treat.origin <- ti$other.treat.origin
        all.treat <- ti$all.treat
        all.treat.origin <- ti$all.treat.origin
    }
    if (treat.type == "continuous") {
        D.sample <- ti$D.sample
        label.name <- ti$label.name
    }
    dens <- .compute_density(data, X, D, weights, treat.type, all.treat, all.treat.origin)
    de <- dens$de
    treat_den <- dens$treat_den
    hists <- .compute_histograms(data, X, D, weights, treat.type, all.treat, all.treat.origin)
    hist.out <- hists$hist.out
    treat.hist <- hists$treat.hist
    if (treat.type == "continuous") {
        de.tr <- NULL
    }

    treat.base <- treat.info[["base"]]

    TE.output.all.list <- list()
    gate.list <- list()
    if (treat.type == "discrete") {
        for (char in other.treat) {
            data_part <- data[data[[D]] %in% c(treat.base, char), ]
            data_part[data_part[[D]] == treat.base, D] <- 0L
            data_part[data_part[[D]] == char, D] <- 1L
            data_part[[D]] <- as.numeric(data_part[[D]])
            causal.forest <- causal_forest(data_part[covariates], data_part[[Y]], data_part[[D]], num.trees = num.trees)
            scores <- .grf_scores(causal.forest)
            TE.output.all <- .grf_curve(scores, data_part[[X]])
            TE.output.all.list[[other.treat.origin[char]]] <- TE.output.all

            if (isTRUE(gate)) {
                gate.list[[other.treat.origin[char]]] <- .grf_group_effects(
                    scores, data_part[[X]]
                )
            }
        }
    }
    if (treat.type == "discrete") {
        final.output <- list(
            diff.info = diff.info,
            treat.info = treat.info,
            est.grf = TE.output.all.list,
            Xlabel = Xlabel,
            Dlabel = Dlabel,
            Ylabel = Ylabel,
            de = de,
            hist.out = hist.out,
            de.tr = treat_den,
            count.tr = treat.hist,
            estimator = "grf"
        )
    }

    if (isTRUE(gate)) {
        final.output$g.est <- gate.list
    }

    # Plot
    if (figure) {
        class(final.output) <- "interflex"
        figure.output <- plot.interflex(
            x = final.output,
            order = order,
            subtitles = subtitles,
            show.subtitles = show.subtitles,
            CI = CI,
            diff.values = diff.values.plot,
            Xdistr = Xdistr,
            main = main,
            Ylabel = Ylabel,
            Dlabel = Dlabel,
            Xlabel = Xlabel,
            xlab = xlab,
            ylab = ylab,
            xlim = xlim,
            ylim = ylim,
            theme.bw = theme.bw,
            show.grid = show.grid,
            cex.main = cex.main,
            cex.sub = cex.sub,
            cex.lab = cex.lab,
            cex.axis = cex.axis,
            # bin.labs = bin.labs, # bin labels
            interval = interval, # interval in replicated papers
            file = file,
            ncols = ncols,
            # pool plot
            pool = pool,
            legend.title = legend.title,
            color = color,
            show.all = show.all,
            show.uniform.CI = show.uniform.CI,
            scale = scale,
            height = height,
            width = width
        )
        final.output <- c(final.output, list(figure = figure.output))
    }

    class(final.output) <- "interflex"
    return(final.output)
}

# --------------------------------------------------------------------------
# Doubly robust scores of a causal forest with a 0/1 treatment, one per unit.
# Their average over any set of units estimates that set's average effect, and
# unlike the forest's own predictions they are close to independent, so the
# usual standard error of a mean applies (grf::average_treatment_effect() does
# the same). Extreme propensity scores are trimmed as in the DML estimator.
# --------------------------------------------------------------------------
.grf_scores <- function(forest, trim = 0.01) {
    e <- forest$W.hat
    e.trim <- pmin(pmax(e, trim), 1 - trim)
    n.trim <- sum(e != e.trim)
    if (n.trim > 0) {
        warning(sprintf(
            "The forest's estimated treatment probability is below %s or above %s for %d of %d units and was set to that limit. The treated and comparison groups overlap little there; the effects may be unreliable.",
            trim, 1 - trim, n.trim, length(e)
        ), call. = FALSE)
    }
    grf::get_scores(forest, debiasing.weights = (forest$W.orig - e.trim) / (e.trim * (1 - e.trim)))
}

# Effect curve: the average effect among units with the same moderator value,
# E[Y(1) - Y(0) | X = x], estimated by regressing the scores on a spline in X
# (heteroskedasticity-robust variance), as the DML estimator does.
.grf_curve <- function(scores, x, n.grid = 50) {
    x <- as.numeric(x)
    grid <- seq(min(x), max(x), length.out = n.grid)
    lv <- sort(unique(x))
    if (length(lv) <= 5) {
        # few values: the average effect at each value, joined by straight lines
        degree <- 1
        knots <- lv[-c(1, length(lv))]
    } else {
        degree <- 2
        knots <- unique(quantile(x, c(0.25, 0.5, 0.75), names = FALSE))
        knots <- knots[knots > min(x) & knots < max(x)]
    }
    basis <- function(at) {
        bs(at, knots = knots, degree = degree, Boundary.knots = range(x), intercept = TRUE)
    }
    B <- basis(x)
    # values bunched at a few points may not support every knot
    while (length(knots) > 0 && qr(B)$rank < ncol(B)) {
        knots <- knots[-ceiling(length(knots) / 2)]
        B <- basis(x)
    }
    bread <- solve(crossprod(B))
    beta <- bread %*% crossprod(B, scores)
    V <- bread %*% crossprod(B * as.numeric(scores - B %*% beta)) %*% bread
    B.grid <- basis(grid)
    est <- as.numeric(B.grid %*% beta)
    se <- sqrt(pmax(rowSums((B.grid %*% V) * B.grid), 0))
    data.frame(
        "X" = grid,
        "ME" = est,
        "sd" = se,
        "lower CI(95%)" = est - 1.96 * se,
        "upper CI(95%)" = est + 1.96 * se
    )
}

# Average effect within each level of the moderator, from the scores
.grf_group_effects <- function(scores, x) {
    groups <- sort(unique(x))
    est <- vapply(groups, function(g) mean(scores[x == g]), numeric(1))
    se <- vapply(groups, function(g) sd(scores[x == g]) / sqrt(sum(x == g)), numeric(1))
    data.frame(
        X               = groups,
        ME              = est,
        sd              = se,
        `lower CI(95%)` = est - 1.96 * se,
        `upper CI(95%)` = est + 1.96 * se,
        check.names = FALSE
    )
}
