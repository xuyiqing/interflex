interflex.kernel <- function(data,
                             Y, # outcome
                             D, # treatment indicator
                             X, # moderator
                             treat.info,
                             diff.info,
                             bw = NULL,
                             bw.select = c("cv.min", "cv.1se", "cv.1se.ess", "ess"),
                             cv.balance = NULL,
                             bw.se.mult = 1,
                             bw.ess.min = NULL,
                             bw.varD.min = NULL,
                             bw.ess.quantile = 0,
                             bw.cv.bins = 10,
                             kfold = 10,
                             grid = 30,
                             metric = "MSE",
                             Z = NULL, # covariates
                             FE = NULL, # fixed effects
                             IV = NULL, # instrumental variables
                             weights = NULL, # weighting variable
                             full.moderate = FALSE, # fully moderated model
                             # Z.X = NULL, # fully moderated terms
                             neval = 50,
                             X.eval = NULL,
                             method = "linear", ## "probit"; "logit"; "poisson"; "nbinom"
                             CI = TRUE,
                             vartype = "bootstrap", ## "delta"; "bootstrap"
                             vcov.type = "robust", ## "robust"; "cluster"
                             nboots = 200,
                             parallel = FALSE,
                             cores = NULL,
                             cl = NULL, # variable to be clustered on
                             # predict = FALSE,
                             Z.ref = NULL, # same length as Z, set the value of Z when estimating marginal effects/predicted value
                             figure = TRUE,
                             show.uniform.CI = TRUE,
                             order = NULL,
                             subtitles = NULL,
                             show.subtitles = NULL,
                             Xdistr = "histogram", # c("density","histogram","none")
                             main = NULL,
                             Ylabel = NULL,
                             Dlabel = NULL,
                             Xlabel = NULL,
                             xlab = NULL,
                             ylab = NULL,
                             xlim = NULL,
                             ylim = NULL,
                             user_xlim_explicit = FALSE,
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
                             width = 10,
                             gate = FALSE,
                             verbose = TRUE) {
    if (!is.null(bw) && !(is.numeric(bw) && length(bw) == 1 && is.finite(bw) && bw > 0)) {
        stop("\"bw\" must be a single positive number.", call. = FALSE)
    }
    WEIGHTS <- NULL
    uniform.coverage <- NULL
    if (length(bw.select) != 1L) bw.select <- bw.select[1L]
    bw.select <- match.arg(bw.select, c("cv.min", "cv.1se", "cv.1se.ess", "ess"))
    if (is.null(cv.balance)) {
        cv.balance <- bw.select == "cv.1se.ess"
    }
    cv.balance <- isTRUE(cv.balance)
    bw.se.mult <- as.numeric(bw.se.mult)
    if (!is.finite(bw.se.mult) || bw.se.mult < 0) bw.se.mult <- 1
    bw.ess.quantile <- as.numeric(bw.ess.quantile)
    if (!is.finite(bw.ess.quantile)) bw.ess.quantile <- 0
    bw.ess.quantile <- min(max(bw.ess.quantile, 0), 1)
    bw.cv.bins <- as.integer(bw.cv.bins)
    if (!is.finite(bw.cv.bins) || bw.cv.bins < 2) bw.cv.bins <- 10L
    n <- dim(data)[1]

    binary <- FALSE
    if (length(unique(data[, Y])) == 2) {
        if ((0 %in% unique(data[, Y])) & (1 %in% unique(data[, Y]))) {
            binary <- TRUE
        }
    }

    diff.values.plot <- diff.info[["diff.values.plot"]]
    diff.values <- diff.info[["diff.values"]]
    difference.name <- diff.info[["difference.name"]]

    ti <- .extract_treat_info(treat.info)
    treat.type <- ti$treat.type
    all.treat <- all.treat.origin <- NULL
    if (treat.type == "discrete") {
        other.treat <- ti$other.treat
        other.treat.origin <- ti$other.treat.origin
        all.treat <- ti$all.treat
        all.treat.origin <- ti$all.treat.origin
        base <- ti$base
    }
    if (treat.type == "continuous") {
        D.sample <- ti$D.sample
        label.name <- ti$label.name
    }
    ncols <- ti$ncols

    if (!is.null(cl)) { ## find clusters
        clusters <- unique(data[, cl])
        id.list <- split(1:n, data[, cl])
    }
    ## cluster of each observation, when the delta-method standard errors are clustered
    vcov.cluster <- NULL
    if (vcov.type == "cluster" && vartype == "delta" && isTRUE(as.logical(CI))) {
        vcov.cluster <- data[, cl]
    }

    # X.eval
    #X.eval0 <- X.eval
    #X.eval <- seq(min(data[, X]), max(data[, X]), length.out = neval)
    #X.eval <- sort(c(X.eval, X.eval0))
    #neval <- length(X.eval)
    if(is.null(X.eval)){
       ## PAD-001: gated grid restriction to user-supplied xlim, see linear.R.
       if (isTRUE(user_xlim_explicit) && treat.type == "continuous" &&
           !is.null(xlim) && length(xlim) == 2L &&
           all(is.finite(xlim)) && xlim[2] > xlim[1]) {
           X.eval <- seq(xlim[1], xlim[2], length.out = neval)
       } else {
           X.eval <- seq(min(data[,X]), max(data[,X]), length.out = neval)
       }
    }
    else{
        neval <- length(X.eval)
    }

    # 

    if (treat.type == "discrete") {
        for (char in other.treat) {
            data[, paste0("D", ".", char)] <- as.numeric(data[, D] == char)
        }
    }

    if (is.null(weights)) {
        w <- rep(1, n)
    } else {
        w <- data[, weights]
    }

    data[, "WEIGHTS"] <- w

    # Xdensity
    suppressWarnings(Xdensity <- density(data[, X], weights = w))
    Xdensity <- .kernel_prepare_density(Xdensity, data[, X], w)
    if (!is.finite(Xdensity$adapt.g)) {
        stop("Cannot compute the adaptive kernel bandwidth: the estimated density of the moderator is zero at every observation with a positive weight.", call. = FALSE)
    }

    ## Bandwidth-selection support diagnostics and balanced-loss helpers.
    weighted.var.local <- function(v, wt) {
        ok <- is.finite(v) & is.finite(wt) & wt > 0
        if (sum(ok) <= 1 || sum(wt[ok]) <= 0) return(NA_real_)
        mu <- sum(wt[ok] * v[ok]) / sum(wt[ok])
        sum(wt[ok] * (v[ok] - mu)^2) / sum(wt[ok])
    }

    adaptive.bw.at <- function(x, bw.cand, Xdensity.object) {
        .kernel_local_bw(x, bw.cand, Xdensity.object)
    }

    effective.sample.size <- function(w.local) {
        ok <- is.finite(w.local) & w.local > 0
        if (!any(ok)) return(0)
        sw <- sum(w.local[ok])
        sw2 <- sum(w.local[ok]^2)
        if (!is.finite(sw) || !is.finite(sw2) || sw2 <= 0) return(0)
        (sw^2) / sw2
    }

    balanced.mean.loss <- function(loss, x, n.bins = bw.cv.bins) {
        ok <- is.finite(loss) & is.finite(x)
        loss <- loss[ok]
        x <- x[ok]
        if (length(loss) == 0) return(NA_real_)
        n.bins <- min(max(2L, as.integer(n.bins)), length(unique(x)))
        if (n.bins < 2L) return(mean(loss, na.rm = TRUE))
        breaks <- unique(stats::quantile(x, probs = seq(0, 1, length.out = n.bins + 1), na.rm = TRUE, type = 7))
        if (length(breaks) < 3L) return(mean(loss, na.rm = TRUE))
        xb <- cut(x, breaks = breaks, include.lowest = TRUE)
        bin.loss <- tapply(loss, xb, mean, na.rm = TRUE)
        mean(bin.loss, na.rm = TRUE)
    }

    balanced.auc <- function(true, pred, x, n.bins = bw.cv.bins) {
        ok <- is.finite(true) & is.finite(pred) & is.finite(x)
        true <- true[ok]
        pred <- pred[ok]
        x <- x[ok]
        if (length(true) < 3 || length(unique(true)) <= 1) return(NA_real_)
        n.bins <- min(max(2L, as.integer(n.bins)), length(unique(x)))
        if (n.bins < 2L) {
            auc.out <- tryCatch({
                suppressMessages(roc.y <- roc(true, pred, levels = c(0, 1)))
                as.numeric(roc.y$auc)
            }, error = function(e) NA_real_)
            return(auc.out)
        }
        breaks <- unique(stats::quantile(x, probs = seq(0, 1, length.out = n.bins + 1), na.rm = TRUE, type = 7))
        if (length(breaks) < 3L) {
            auc.out <- tryCatch({
                suppressMessages(roc.y <- roc(true, pred, levels = c(0, 1)))
                as.numeric(roc.y$auc)
            }, error = function(e) NA_real_)
            return(auc.out)
        }
        xb <- cut(x, breaks = breaks, include.lowest = TRUE)
        auc.by.bin <- tapply(seq_along(true), xb, function(ii) {
            if (length(ii) < 3 || length(unique(true[ii])) <= 1) return(NA_real_)
            tryCatch({
                suppressMessages(roc.y <- roc(true[ii], pred[ii], levels = c(0, 1)))
                as.numeric(roc.y$auc)
            }, error = function(e) NA_real_)
        })
        mean(as.numeric(auc.by.bin), na.rm = TRUE)
    }

    local.ncoef <- 2
    if (treat.type == "discrete") {
        local.ncoef <- local.ncoef + 2 * length(other.treat)
    } else {
        local.ncoef <- local.ncoef + 2
    }
    if (!is.null(Z)) {
        local.ncoef <- local.ncoef + length(Z)
        if (full.moderate) local.ncoef <- local.ncoef + length(Z)
    }
    if (is.null(bw.ess.min)) {
        if (treat.type == "discrete") {
            bw.ess.min <- max(20, 5 * local.ncoef)
        } else {
            bw.ess.min <- max(30, 8 * local.ncoef)
        }
    }
    bw.ess.min <- as.numeric(bw.ess.min)
    if (!is.finite(bw.ess.min) || bw.ess.min < 0) bw.ess.min <- 0

    if (treat.type == "continuous" && is.null(bw.varD.min)) {
        bw.varD.min <- 0.01 * weighted.var.local(data[, D], w)
        if (!is.finite(bw.varD.min)) bw.varD.min <- 0
    }
    if (treat.type != "continuous") bw.varD.min <- NA_real_

    support.diagnostics.for.bw <- function(bw.cand,
                                           X.points = X.eval,
                                           data.support = data,
                                           weights.support = w,
                                           Xdensity.support = Xdensity) {
        if (length(X.points) == 0) return(data.frame())
        if (treat.type == "discrete") {
            arms <- if (!is.null(all.treat)) all.treat else unique(data.support[, D])
            out <- lapply(X.points, function(x0) {
                h0 <- adaptive.bw.at(x0, bw.cand, Xdensity.support)
                if (!is.finite(h0) || h0 <= 0) {
                    arm.ess <- rep(0, length(arms))
                } else {
                    kw <- dnorm((data.support[, X] - x0) / h0) * weights.support
                    arm.ess <- sapply(arms, function(dlev) {
                        effective.sample.size(kw * as.numeric(data.support[, D] == dlev))
                    })
                }
                names(arm.ess) <- paste0("ESS.", make.names(as.character(arms)))
                c(X = x0, min.ESS = min(arm.ess, na.rm = TRUE), arm.ess)
            })
            out <- as.data.frame(do.call(rbind, out))
            rownames(out) <- NULL
            return(out)
        } else {
            out <- lapply(X.points, function(x0) {
                h0 <- adaptive.bw.at(x0, bw.cand, Xdensity.support)
                if (!is.finite(h0) || h0 <= 0) {
                    n.eff <- 0
                    varD <- NA_real_
                } else {
                    kw <- dnorm((data.support[, X] - x0) / h0) * weights.support
                    n.eff <- effective.sample.size(kw)
                    varD <- weighted.var.local(data.support[, D], kw)
                }
                c(X = x0, n.eff = n.eff, varD = varD)
            })
            out <- as.data.frame(do.call(rbind, out))
            rownames(out) <- NULL
            return(out)
        }
    }

    summarize.support.for.bw <- function(bw.cand, X.points = X.eval) {
        diag <- support.diagnostics.for.bw(bw.cand, X.points = X.points)
        if (treat.type == "discrete") {
            ess.stat <- suppressWarnings(as.numeric(stats::quantile(diag$min.ESS, probs = bw.ess.quantile, na.rm = TRUE, type = 7)))
            min.ess <- suppressWarnings(min(diag$min.ESS, na.rm = TRUE))
            admissible <- is.finite(ess.stat) && ess.stat >= bw.ess.min
            return(data.frame(
                bw = bw.cand,
                support.ESS.stat = ess.stat,
                support.min.ESS = min.ess,
                support.admissible = admissible
            ))
        } else {
            ess.stat <- suppressWarnings(as.numeric(stats::quantile(diag$n.eff, probs = bw.ess.quantile, na.rm = TRUE, type = 7)))
            varD.stat <- suppressWarnings(as.numeric(stats::quantile(diag$varD, probs = bw.ess.quantile, na.rm = TRUE, type = 7)))
            min.ess <- suppressWarnings(min(diag$n.eff, na.rm = TRUE))
            min.varD <- suppressWarnings(min(diag$varD, na.rm = TRUE))
            admissible <- is.finite(ess.stat) && ess.stat >= bw.ess.min &&
                is.finite(varD.stat) && varD.stat >= bw.varD.min
            return(data.frame(
                bw = bw.cand,
                support.ESS.stat = ess.stat,
                support.min.ESS = min.ess,
                support.varD.stat = varD.stat,
                support.min.varD = min.varD,
                support.admissible = admissible
            ))
        }
    }

    # fixed effects
    if (is.null(FE)) {
        use_fe <- 0
    } else {
        use_fe <- 1
    }

    ## Function A: weighted glm
    # generate estimate of coef at a specific value(x) of the moderator
    # input:x, data, bw, weights, Xdensity
    # weights: vector

    wls.iv.fe <- function(x, data, bw, weights, Xdensity, vcov = TRUE, influence = FALSE) {
        data.touse <- data
        data.touse[, "delta.x"] <- data.touse[, X] - x

        ## regressors that are their own instruments, as in wls.iv
        exogenous.var <- "delta.x"
        if (!is.null(Z)) {
            exogenous.var <- c(exogenous.var, Z)
            if (full.moderate) {
                for (a in Z) {
                    data.touse[, paste0(a, ".delta.x")] <- data.touse[, a] * data.touse[, "delta.x"]
                    exogenous.var <- c(exogenous.var, paste0(a, ".delta.x"))
                }
            }
        }

        endogenous.var <- c()
        if (treat.type == "discrete") {
            for (char in other.treat) {
                data.touse[, paste0("D.delta.x", ".", char)] <- data.touse[, paste0("D", ".", char)] * data.touse[, "delta.x"]
                endogenous.var <- c(endogenous.var, paste0("D", ".", char), paste0("D.delta.x", ".", char))
            }
        }
        if (treat.type == "continuous") {
            data.touse[, "D.delta.x"] <- data.touse[, D] * data.touse[, "delta.x"]
            endogenous.var <- c(endogenous.var, D, "D.delta.x")
        }

        excluded.iv <- c()
        for (sub.iv in IV) {
            data.touse[, paste0("delta.x.", sub.iv)] <- data.touse[, sub.iv] * data.touse[, "delta.x"]
            excluded.iv <- c(excluded.iv, sub.iv, paste0("delta.x.", sub.iv))
        }

        expected.reg <- c(exogenous.var, endogenous.var)
        result.names <- c("x0", "(Intercept)", expected.reg)
        make.status.result <- function(status, aliased = character(0)) {
            list(
                result = stats::setNames(rep(NA_real_, length(result.names)), result.names),
                model.vcov = NULL, model.df = NULL, data.touse = NULL,
                status = status, aliased = aliased
            )
        }
        ## fixest reports the instrumented regressors as "fit_<name>"
        drop.fit <- function(nm) {
            instrumented <- nm %in% paste0("fit_", endogenous.var)
            nm[instrumented] <- substring(nm[instrumented], 5)
            nm
        }

        # construct weight
        if (is.null(Xdensity$adapt.g)) Xdensity <- .kernel_prepare_density(Xdensity, data[, X], weights)  # defensive fallback
        bw.adapt <- .kernel_local_bw(x, bw, Xdensity)
        k <- dnorm(data.touse[, "delta.x"] / bw.adapt) * weights
        data.touse[, "WEIGHTS"] <- k
        R <- is.finite(k) & k > 0

        if (is.na(bw.adapt) || !any(R)) {
            return(make.status.result("no usable kernel weights"))
        }

        formula <- paste0(
            Y, "~", paste0(exogenous.var, collapse = "+"), "|", paste0(FE, collapse = "+"), "|",
            paste0(endogenous.var, collapse = "+"), "~", paste0(excluded.iv, collapse = "+")
        )
        fe_res <- tryCatch(
            feols(fml = as.formula(formula), data = data.touse[R, ], weights = k[R], vcov = "hetero", notes = FALSE),
            error = function(e) "error"
        )

        if (typeof(fe_res) != "list") {
            return(make.status.result("estimation failed"))
        }

        coefs <- coef(fe_res)
        names(coefs) <- drop.fit(names(coefs))
        present.reg <- expected.reg[is.finite(coefs[expected.reg])]
        aliased.reg <- setdiff(expected.reg, present.reg)
        ## A moderator absorbed by a fixed effect: see wls.fe.
        if (identical(aliased.reg, "delta.x") && x.absorbed) {
            coefs["delta.x"] <- 0
            aliased.reg <- character(0)
        }
        if (length(aliased.reg) > 0) {
            return(make.status.result("coefficients not identified", aliased = aliased.reg))
        }

        result <- stats::setNames(c(x, mean(fe_res$sumFE), coefs[expected.reg]), result.names)

        model.vcov <- NULL
        if (vcov) {
            model.vcov.original <- tryCatch(vcov(fe_res, vcov = "hetero"), error = function(e) NULL)
            if (!is.null(model.vcov.original)) {
                dimnames(model.vcov.original) <- lapply(dimnames(model.vcov.original), drop.fit)
            }
            if (!.kernel_vcov_usable(model.vcov.original, present.reg)) {
                return(make.status.result("variance not estimable"))
            }
            all.reg <- c("(Intercept)", expected.reg)
            model.vcov <- matrix(0, length(all.reg), length(all.reg), dimnames = list(all.reg, all.reg))
            model.vcov[present.reg, present.reg] <- model.vcov.original[present.reg, present.reg]
        }

        fit.influence <- if (influence) .kernel_influence(fe_res, which(R))
        if (!is.null(fit.influence)) {
            colnames(fit.influence$psi) <- drop.fit(colnames(fit.influence$psi))
        }

        return(list(
            result = result, model.vcov = model.vcov,
            model.df = degrees_freedom(fe_res, type = "resid"), data.touse = data.touse,
            influence = fit.influence,
            status = "ok", aliased = character(0)
        ))
    }

    x.absorbed <- use_fe == 1 && any(vapply(FE, function(fe) {
        all(tapply(data[, X], as.character(data[, fe]), function(v) length(unique(v)) == 1))
    }, logical(1)))

    wls.fe <- function(x, data, bw, weights, Xdensity, vcov = TRUE, influence = FALSE) {
        data.touse <- data
        data.touse[, "delta.x"] <- data.touse[, X] - x
        use.variable <- c(Y, "delta.x")
        n.coef <- 1

        if (treat.type == "discrete") {
            for (char in other.treat) {
                data.touse[, paste0("D.delta.x", ".", char)] <- data.touse[, paste0("D", ".", char)] * data.touse[, "delta.x"]
                use.variable <- c(use.variable, c(paste0("D", ".", char), paste0("D.delta.x", ".", char)))
                n.coef <- n.coef + 2
            }
        }

        if (treat.type == "continuous") {
            data.touse[, "D.delta.x"] <- data.touse[, D] * data.touse[, "delta.x"]
            use.variable <- c(use.variable, c(D, "D.delta.x"))
            n.coef <- n.coef + 2
        }

        if (!is.null(Z)) {
            use.variable <- c(use.variable, Z)
            n.coef <- n.coef + length(Z)
            if (full.moderate) {
                for (a in Z) {
                    data.touse[, paste0(a, ".delta.x")] <- data.touse[, a] * data.touse[, "delta.x"]
                    use.variable <- c(use.variable, paste0(a, ".delta.x"))
                    n.coef <- n.coef + 1
                }
            }
        }

        expected.reg <- use.variable[2:length(use.variable)]
        result.names <- c("x0", "(Intercept)", expected.reg)
        make.status.result <- function(status, aliased = character(0)) {
            list(
                result = stats::setNames(rep(NA_real_, length(result.names)), result.names),
                model.vcov = NULL, model.df = NULL, data.touse = NULL,
                status = status, aliased = aliased
            )
        }

        if (is.null(Xdensity$adapt.g)) Xdensity <- .kernel_prepare_density(Xdensity, data[, X], weights)  # defensive fallback
        bw.adapt <- .kernel_local_bw(x, bw, Xdensity)
        k <- dnorm(data.touse[, "delta.x"] / bw.adapt) * weights
        data.touse[, "WEIGHTS"] <- k
        R <- is.finite(k) & k > 0

        if (is.na(bw.adapt) || !any(R)) {
            return(make.status.result("no usable kernel weights"))
        }

        formula <- paste0(use.variable[1], "~", paste0(expected.reg, collapse = "+"), "|", paste0(FE, collapse = "+"))
        fe_res <- tryCatch(
            feols(fml = as.formula(formula), data = data.touse[R, ], weights = k[R], vcov = "hetero", notes = FALSE),
            error = function(e) "error"
        )

        if (typeof(fe_res) != "list") {
            return(make.status.result("estimation failed"))
        }

        coefs <- coef(fe_res)
        missing.reg <- setdiff(expected.reg, names(coefs))
        present.reg <- intersect(expected.reg, names(coefs))
        nonfinite.reg <- present.reg[!is.finite(coefs[present.reg])]
        aliased.reg <- union(missing.reg, nonfinite.reg)
        ## A moderator that never varies within a fixed effect is absorbed by it.
        ## The marginal effect does not involve the moderator's own slope.
        if (identical(aliased.reg, "delta.x") && x.absorbed) {
            coefs["delta.x"] <- 0
            aliased.reg <- character(0)
            present.reg <- setdiff(expected.reg, "delta.x")
        }
        if (length(aliased.reg) > 0) {
            return(make.status.result("coefficients not identified", aliased = aliased.reg))
        }

        result <- stats::setNames(c(x, mean(fe_res$sumFE), coefs[expected.reg]), result.names)

        if (vcov) {
            model.vcov.original <- tryCatch(vcov(fe_res, vcov = "hetero"), error = function(e) NULL)
            if (!.kernel_vcov_usable(model.vcov.original, present.reg)) {
                return(make.status.result("variance not estimable"))
            }
            if (!"delta.x" %in% rownames(model.vcov.original)) {
                padded <- matrix(0, length(expected.reg), length(expected.reg), dimnames = list(expected.reg, expected.reg))
                padded[present.reg, present.reg] <- model.vcov.original[present.reg, present.reg]
                model.vcov.original <- padded
            }
            model.vcov <- cbind(0, rbind(0, model.vcov.original))
            rownames(model.vcov) <- c("(Intercept)", rownames(model.vcov.original))
            colnames(model.vcov) <- c("(Intercept)", colnames(model.vcov.original))
        } else {
            model.vcov <- NULL
        }

        return(list(
            result = result, model.vcov = model.vcov,
            model.df = degrees_freedom(fe_res, type = "resid"), data.touse = data.touse,
            influence = if (influence) .kernel_influence(fe_res, which(R)),
            status = "ok", aliased = character(0)
        ))
    }

    wls.iv <- function(x, data, bw, weights, Xdensity, vcov = TRUE, influence = FALSE) {
        data.touse <- data
        data.touse[, "delta.x"] <- data.touse[, X] - x
        formula <- paste0(Y, "~delta.x")
        all.var.name <- c("(Intercept)", "delta.x")
        n.coef <- 2
        if (treat.type == "discrete") {
            for (char in other.treat) {
                data.touse[, paste0("D.delta.x", ".", char)] <- data.touse[, paste0("D", ".", char)] * data.touse[, "delta.x"]
                formula <- paste0(formula, "+", paste0("D", ".", char), "+", paste0("D.delta.x", ".", char))
                all.var.name <- c(all.var.name, paste0("D", ".", char), paste0("D.delta.x", ".", char))
                n.coef <- n.coef + 2
            }
        }
        if (treat.type == "continuous") {
            data.touse[, "D.delta.x"] <- data.touse[, D] * data.touse[, "delta.x"]
            formula <- paste0(formula, "+", D, "+", "D.delta.x")
            all.var.name <- c(all.var.name, D, "D.delta.x")
            n.coef <- n.coef + 2
        }
        if (!is.null(Z)) {
            formula <- paste0(formula, "+", paste0(Z, collapse = "+"))
            all.var.name <- c(all.var.name, Z)
            n.coef <- n.coef + length(Z)
            if (full.moderate) {
                for (a in Z) {
                    data.touse[, paste0(a, ".delta.x")] <- data.touse[, a] * data.touse[, "delta.x"]
                    formula <- paste0(formula, "+", paste0(a, ".delta.x"))
                    all.var.name <- c(all.var.name, paste0(a, ".delta.x"))
                    n.coef <- n.coef + 1
                }
            }
        }
        formula.iv <- "delta.x"
        for (sub.iv in IV) {
            data.touse[, paste0("delta.x.", sub.iv)] <- data.touse[, sub.iv] * data.touse[, "delta.x"]
            formula.iv <- paste0(formula.iv, "+", sub.iv)
            formula.iv <- paste0(formula.iv, "+", paste0("delta.x.", sub.iv))
        }
        # if(!is.null(Z)){
        # 	formula.iv <- paste0(formula.iv,"+",paste0(Z,collapse="+"))
        # 	if(full.moderate){
        # 		formula.iv <- paste0(formula.iv,"+",paste0(Z.X,collapse="+"))
        # 	}
        # }
        if (!is.null(Z)) {
            formula.iv <- paste0(formula.iv, "+", paste0(Z, collapse = "+"))
            if (full.moderate) {
                for (a in Z) {
                    formula.iv <- paste0(formula.iv, "+", paste0(a, ".delta.x"))
                }
            }
        }
        formula <- paste0(formula, "|", formula.iv)
        formula <- as.formula(formula)

        result.names <- c("x0", all.var.name)
        make.status.result <- function(status, aliased = character(0)) {
            list(
                result = stats::setNames(rep(NA_real_, length(result.names)), result.names),
                model.vcov = NULL, model.df = NULL, data.touse = NULL,
                status = status, aliased = aliased
            )
        }

        if (is.null(Xdensity$adapt.g)) Xdensity <- .kernel_prepare_density(Xdensity, data[, X], weights)  # defensive fallback
        bw.adapt <- .kernel_local_bw(x, bw, Xdensity)
        k <- dnorm(data.touse[, "delta.x"] / bw.adapt) * weights
        data.touse[, "WEIGHTS"] <- k
        R <- is.finite(k) & k > 0

        if (is.na(bw.adapt) || !any(R)) {
            return(make.status.result("no usable kernel weights"))
        }

        suppressWarnings( # correct
            iv.reg <- tryCatch(
                ivreg(formula, data = data.touse[R, ], weights = k[R]),
                error = function(e) {
                    return("error")
                }
            )
        )
        if (typeof(iv.reg) != "list") {
            return(make.status.result("estimation failed"))
        }

        coefs <- iv.reg$coefficients
        bad <- !is.finite(coefs)
        if (any(bad)) {
            return(make.status.result("coefficients not identified", aliased = names(coefs)[bad]))
        }

        if (vcov) {
            ## vcov() for ivreg models has no robust option, so the robust variance is
            ## built from the influence used for the differences and the average effect
            psi <- .kernel_influence(iv.reg, which(R))$psi
            model.vcov <- if (!is.null(psi)) crossprod(psi)
            if (!.kernel_vcov_usable(model.vcov, names(coefs))) {
                return(make.status.result("variance not estimable"))
            }
        } else {
            model.vcov <- NULL
        }

        result <- stats::setNames(c(x, coefs), result.names)

        return(list(
            result = result, model.vcov = model.vcov,
            model.df = iv.reg$df.residual, data.touse = data.touse,
            influence = if (influence) .kernel_influence(iv.reg, which(R)),
            status = "ok", aliased = character(0)
        ))
    }

    wls.nofe <- function(x, data, bw, weights, Xdensity, vcov = TRUE, influence = FALSE) {
        data.touse <- data
        data.touse[, "delta.x"] <- data.touse[, X] - x
        formula <- paste0(Y, "~delta.x")
        all.var.name <- c("(Intercept)", "delta.x")
        n.coef <- 2
        if (treat.type == "discrete") {
            for (char in other.treat) {
                data.touse[, paste0("D.delta.x", ".", char)] <- data.touse[, paste0("D", ".", char)] * data.touse[, "delta.x"]
                formula <- paste0(formula, "+", paste0("D", ".", char), "+", paste0("D.delta.x", ".", char))
                all.var.name <- c(all.var.name, paste0("D", ".", char), paste0("D.delta.x", ".", char))
                n.coef <- n.coef + 2
            }
        }
        if (treat.type == "continuous") {
            data.touse[, "D.delta.x"] <- data.touse[, D] * data.touse[, "delta.x"]
            formula <- paste0(formula, "+", D, "+", "D.delta.x")
            all.var.name <- c(all.var.name, D, "D.delta.x")
            n.coef <- n.coef + 2
        }
        if (!is.null(Z)) {
            formula <- paste0(formula, "+", paste0(Z, collapse = "+"))
            all.var.name <- c(all.var.name, Z)
            n.coef <- n.coef + length(Z)
            if (full.moderate) {
                for (a in Z) {
                    data.touse[, paste0(a, ".delta.x")] <- data.touse[, a] * data.touse[, "delta.x"]
                    formula <- paste0(formula, "+", paste0(a, ".delta.x"))
                    all.var.name <- c(all.var.name, paste0(a, ".delta.x"))
                    n.coef <- n.coef + 1
                }
            }
        }

        formula <- as.formula(formula)

        result.names <- c("x0", all.var.name)
        make.status.result <- function(status, aliased = character(0)) {
            list(
                result = stats::setNames(rep(NA_real_, length(result.names)), result.names),
                model.vcov = NULL, model.df = NULL, data.touse = NULL,
                status = status, aliased = aliased
            )
        }

        if (is.null(Xdensity$adapt.g)) Xdensity <- .kernel_prepare_density(Xdensity, data[, X], weights)  # defensive fallback
        bw.adapt <- .kernel_local_bw(x, bw, Xdensity)
        k <- dnorm(data.touse[, "delta.x"] / bw.adapt) * weights
        data.touse[, "WEIGHTS"] <- k
        R <- is.finite(k) & k > 0

        if (is.na(bw.adapt) || !any(R)) {
            return(make.status.result("no usable kernel weights"))
        }

        fit.data <- data.touse[R, ]
        fit.w <- k[R]

        if (method == "linear") {
            suppressWarnings( # correct
                glm.reg <- tryCatch(
                    glm(formula, data = fit.data, weights = fit.w),
                    error = function(e) {
                        return("error")
                    }
                )
            )
        }

        if (method == "logit") {
            suppressWarnings( # correct
                glm.reg <- tryCatch(
                    glm(formula, data = fit.data, weights = fit.w, family = binomial(link = "logit")),
                    error = function(e) {
                        return("error")
                    }
                )
            )
        }

        if (method == "probit") {
            suppressWarnings( # correct
                glm.reg <- tryCatch(
                    glm(formula, data = fit.data, weights = fit.w, family = binomial(link = "probit")),
                    error = function(e) {
                        return("error")
                    }
                )
            )
        }

        if (method == "poisson") {
            suppressWarnings( # correct
                glm.reg <- tryCatch(
                    glm(formula, data = fit.data, weights = fit.w, family = poisson),
                    error = function(e) {
                        return("error")
                    }
                )
            )
        }

        if (method == "nbinom") {
            suppressWarnings( # correct
                glm.reg <- tryCatch(
                    glm.nb(formula, data = fit.data, weights = fit.w, control = glm.control(epsilon = 1e-5, maxit = 200)),
                    error = function(e) {
                        return("error")
                    }
                )
            )
        }

        if (typeof(glm.reg) != "list") {
            return(make.status.result("estimation failed"))
        }

        if (!isTRUE(glm.reg$converged)) {
            return(make.status.result("did not converge"))
        }

        coefs <- glm.reg$coefficients
        bad <- !is.finite(coefs)
        if (any(bad)) {
            return(make.status.result("coefficients not identified", aliased = names(coefs)[bad]))
        }

        glm.reg.df <- glm.reg$df.residual

        if (vcov) {
            hv <- tryCatch(stats::hatvalues(glm.reg), error = function(e) NULL)
            if (is.null(hv) || !all(is.finite(hv)) || any(hv > LEVERAGE_MAX)) {
                return(make.status.result("variance not estimable"))
            }
            glm.reg.vcov <- tryCatch(sandwich::vcovHC(glm.reg, type = "HC2"), error = function(e) NULL)
            if (!.kernel_vcov_usable(glm.reg.vcov, names(coefs))) {
                return(make.status.result("variance not estimable"))
            }
        } else {
            glm.reg.vcov <- NULL
        }

        result <- stats::setNames(c(x, coefs), result.names)
        return(list(
            result = result, model.vcov = glm.reg.vcov, model.df = glm.reg.df, data.touse = data.touse,
            influence = if (influence) .kernel_influence(glm.reg, which(R)),
            status = "ok", aliased = character(0)
        ))
    }

    wls <- function(x, data, bw, weights, Xdensity, vcov = TRUE, influence = FALSE) {
        fit.fun <- if (use_fe == 1) {
            if (is.null(IV)) wls.fe else wls.iv.fe
        } else {
            if (is.null(IV)) wls.nofe else wls.iv
        }
        clustered <- !is.null(vcov.cluster) && (vcov || influence)
        out <- fit.fun(
            x = x, data = data, bw = bw, weights = weights, Xdensity = Xdensity,
            vcov = vcov, influence = influence || clustered
        )
        if (clustered && out$status == "ok") {
            out$influence <- .kernel_cluster_influence(out$influence, vcov.cluster)
            if (vcov) {
                if (is.null(out$influence)) {
                    out$result[] <- NA_real_
                    return(list(
                        result = out$result, model.vcov = NULL, model.df = NULL, data.touse = NULL,
                        status = "variance not estimable", aliased = character(0)
                    ))
                }
                sums <- rowsum(out$influence$psi, vcov.cluster[out$influence$rows])
                out$model.vcov[] <- 0
                out$model.vcov[colnames(sums), colnames(sums)] <- crossprod(sums)
            }
        }
        if (influence) out$influence$fit <- NULL else out$influence <- NULL
        out
    }

    ## Standard error of a sum of influences, one value per row of the data
    influence.sd <- function(total) {
        if (!is.null(vcov.cluster)) total <- rowsum(total, vcov.cluster)
        sqrt(sum(total^2))
    }

    # Function # Cross-Validation / bandwidth selection
    need.select.bw <- is.null(bw)
    bw.support.grid <- NULL
    support.diagnostics <- NULL

    choose.ess.bandwidth <- function(support.table) {
        valid <- which(support.table$support.admissible & is.finite(support.table$bw))
        if (length(valid) == 0) {
            warning("No bandwidth satisfies the local ESS/rank constraint; using the largest grid bandwidth.")
            return(max(support.table$bw, na.rm = TRUE))
        }
        min(support.table$bw[valid], na.rm = TRUE)
    }

    choose.cv.bandwidth <- function(Error, support.table = NULL) {
        Error <- as.data.frame(Error)
        select.metric <- metric
        if (cv.balance) {
            bal.metric <- paste0(metric, ".bal")
            if (bal.metric %in% colnames(Error) && !all(is.na(Error[, bal.metric]))) {
                select.metric <- bal.metric
            } else {
                warning(paste0("Balanced CV metric '", bal.metric, "' is unavailable; falling back to '", metric, "'."))
            }
        }
        if (!(select.metric %in% colnames(Error)) || all(is.na(Error[, select.metric]))) {
            fallback <- if ("MSE" %in% colnames(Error) && !all(is.na(Error[, "MSE"]))) "MSE" else "MAE"
            if (fallback %in% colnames(Error) && !all(is.na(Error[, fallback]))) {
                warning(paste0("CV metric '", select.metric, "' is unavailable; falling back to '", fallback, "'."))
            }
            select.metric <- fallback
        }

        se.metric <- paste0(select.metric, ".se")
        metric.se <- if (se.metric %in% colnames(Error)) Error[, se.metric] else rep(0, nrow(Error))
        metric.se[!is.finite(metric.se)] <- 0
        maximize <- grepl("^AUC", select.metric)

        if (!cv.balance && bw.select %in% c("cv.min", "cv.1se")) {
            # Legacy scale: the old selector used mean fold metric divided by mean
            # number of effective evaluation points; AUC used the product.
            if (maximize) {
                objective <- Error[, select.metric] * Error[, "Num.Eff.Points"]
                objective.se <- metric.se * Error[, "Num.Eff.Points"]
            } else {
                objective <- Error[, select.metric] / Error[, "Num.Eff.Points"]
                objective.se <- metric.se / Error[, "Num.Eff.Points"]
            }
        } else {
            # New selectors use the CV loss directly; local support is handled by
            # the admissibility constraint rather than by scaling with grid size.
            objective <- Error[, select.metric]
            objective.se <- metric.se
        }
        objective[!is.finite(objective)] <- NA_real_
        objective.se[!is.finite(objective.se)] <- 0

        admissible <- rep(TRUE, nrow(Error))
        if (!is.null(support.table)) {
            admissible <- support.table$support.admissible
        }
        valid <- which(admissible & is.finite(objective) & is.finite(Error[, "bw"]))
        if (length(valid) == 0 && !is.null(support.table)) {
            warning("No bandwidth satisfies the local ESS/rank constraint with a finite CV loss; using the largest finite-CV grid bandwidth.")
            valid <- which(is.finite(objective) & is.finite(Error[, "bw"]))
            admissible <- rep(TRUE, nrow(Error))
        }
        if (length(valid) == 0) {
            warning("No finite CV loss was available; using the largest grid bandwidth.")
            chosen.bw <- max(Error[, "bw"], na.rm = TRUE)
            Error$CV.loss.used <- objective
            Error$CV.loss.se.used <- objective.se
            Error$CV.metric.used <- select.metric
            Error$CV.admissible <- admissible
            Error$CV.selected <- Error[, "bw"] == chosen.bw
            return(list(bw = chosen.bw, Error = Error, metric = select.metric))
        }

        if (maximize) {
            best.idx <- valid[which.max(objective[valid])]
        } else {
            best.idx <- valid[which.min(objective[valid])]
        }

        if (bw.select == "cv.min") {
            chosen.bw <- Error[best.idx, "bw"]
        } else {
            if (maximize) {
                threshold <- objective[best.idx] - bw.se.mult * objective.se[best.idx]
                candidates <- valid[objective[valid] >= threshold]
            } else {
                threshold <- objective[best.idx] + bw.se.mult * objective.se[best.idx]
                candidates <- valid[objective[valid] <= threshold]
            }
            if (length(candidates) == 0) candidates <- best.idx
            chosen.bw <- max(Error[candidates, "bw"], na.rm = TRUE)
        }

        Error$CV.loss.used <- objective
        Error$CV.loss.se.used <- objective.se
        Error$CV.metric.used <- select.metric
        Error$CV.admissible <- admissible
        Error$CV.selected <- Error[, "bw"] == chosen.bw
        list(bw = chosen.bw, Error = Error, metric = select.metric)
    }

    if (need.select.bw) {
        if (length(grid) == 1) {
            rangeX <- max(data[, X]) - min(data[, X])
            bw.grid <- exp(seq(log(rangeX / 100), log(rangeX), length.out = grid))
        } else {
            bw.grid <- grid
        }
        if (bw.select == "ess") {
            CV <- FALSE
            if (verbose) cat("Selecting bandwidth by local support constraints ... \n")
        } else {
            CV <- TRUE
            cat("Cross-validating bandwidth ... \n")
        }
    } else {
        CV <- FALSE
    }

    cv.metric.names <- c(
        "Num.Eff.Points", "Cross Entropy", "AUC", "MSE", "MAE",
        "MSE.link", "MAE.link",
        "Cross Entropy.bal", "AUC.bal", "MSE.bal", "MAE.bal",
        "MSE.link.bal", "MAE.link.bal"
    )
    empty.cv.output <- function() {
        output <- rep(NA_real_, length(cv.metric.names))
        names(output) <- cv.metric.names
        output
    }

    if (CV) {
        # weights: name of a variable
        getError.CV <- function(train, test, bw, neval, weights_name, Xdensity) {
            if (is.null(weights_name)) {
                w.touse.cv <- rep(1, dim(train)[1])
            } else {
                w.touse.cv <- train[, weights_name]
            }

            if (use_fe == 1) {
                fe_res <- feols(fml = as.formula(paste0(Y, " ~ 1 | ", paste(FE, collapse = "+"))), data = train, weights = w.touse.cv)
                FEvalues <- fixef(fe_res)
                FEnumbers <- fe_res$fixef_sizes
                FE_coef <- matrix(0, nrow = sum(FEnumbers), ncol = 1)
                rowname <- c()
                fe_index_name <- c()
                offset <- 0
                for (fe in FE) {
                    for (i in 1:FEnumbers[[fe]]) {
                        FE_coef[offset + i, 1] <- FEvalues[[fe]][i]
                        rowname <- c(rowname, paste0(fe, ".", names(FEvalues[[fe]])[i]))
                        fe_index_name <- c(fe_index_name, fe)
                    }
                    offset <- offset + FEnumbers[[fe]]
                }
                rownames(FE_coef) <- rowname
                train[, Y] <- fe_res$residuals
            }

            X.eval.cv <- seq(min(train[, X]), max(train[, X]), length.out = neval)

            # Demean FE first, then use the no-FE local WLS in the CV training sample.
            if (is.null(IV)) {
                coef.grid.cv <- c()
                for (x in X.eval.cv) {
                    coef.grid.cv <- rbind(coef.grid.cv, wls.nofe(x = x, data = train, bw = bw, weights = w.touse.cv, Xdensity = Xdensity, vcov = FALSE)$result)
                }
            } else {
                coef.grid.cv <- t(sapply(X.eval.cv, function(x) wls.iv(x = x, data = train, bw = bw, weights = w.touse.cv, Xdensity = Xdensity, vcov = FALSE)$result))
            }
            coef.grid.cv <- na.omit(coef.grid.cv)
            if (is.null(dim(coef.grid.cv)) || dim(coef.grid.cv)[1] == 0) return(empty.cv.output())
            eff.eval.point <- dim(coef.grid.cv)[1]
            X.eval.cv <- coef.grid.cv[, "x0"]
            if (dim(coef.grid.cv)[1] <= neval / 2) return(empty.cv.output())

            esCoef.cv <- function(x) { ## obtain the coefficients for x[i]
                Xnew.cv <- abs(X.eval.cv - x)
                d1 <- min(Xnew.cv)
                label1 <- which.min(Xnew.cv)
                Xnew.cv[label1] <- Inf
                d2 <- min(Xnew.cv) ## distance between x[i] and the second nearest x in training set
                label2 <- which.min(Xnew.cv)
                if (d1 == 0) {
                    func <- coef.grid.cv[label1, ]
                } else if (d2 == 0) {
                    func <- coef.grid.cv[label2, ]
                } else { ## weighted average
                    func1 <- coef.grid.cv[label1, ]
                    func2 <- coef.grid.cv[label2, ]
                    func <- (func1 * d2 + func2 * d1) / (d1 + d2)
                }
                return(func)
            }

            ## Limit test set to the support of the training data.
            test <- test[which(test[, X] >= min(train[, X]) & test[, X] <= max(train[, X])), ]

            add_FE <- rep(0, dim(test)[1])
            if (use_fe == 1) {
                # Additive FE contribution in held-out data.
                add_FE <- matrix(0, nrow = dim(test)[1], ncol = length(FE))
                colnames(add_FE) <- FE
                for (fe in FE) {
                    add_FE[, fe] <- 0
                    fe_name <- paste0(fe, ".", test[, fe])
                    find_FE_index <- which(fe_name %in% rownames(FE_coef))
                    not_find_FE_index <- which(!fe_name %in% rownames(FE_coef))
                    add_FE[find_FE_index, fe] <- FE_coef[fe_name[find_FE_index], ]
                    add_FE[not_find_FE_index, fe] <- mean(FE_coef[which(fe_index_name == fe), ])
                }
                add_FE <- rowSums(add_FE)
                add_FE <- add_FE + mean(fe_res$sumFE)
            }

            if (dim(test)[1] < 3) return(empty.cv.output())

            Knn <- t(sapply(test[, X], esCoef.cv))
            if (is.null(dim(Knn))) Knn <- matrix(Knn, nrow = 1)
            link <- Knn[, "(Intercept)"]

            if (treat.type == "discrete") {
                for (char in other.treat) {
                    link <- link + Knn[, paste0("D.", char)] * as.numeric(test[, D] == char) +
                        Knn[, paste0("D.delta.x", ".", char)] * (test[, X] - Knn[, "x0"]) * as.numeric(test[, D] == char)
                }
                link <- link + Knn[, "delta.x"] * (test[, X] - Knn[, "x0"])
            }

            if (treat.type == "continuous") {
                link <- link + Knn[, D] * test[, D] + Knn[, "delta.x"] * (test[, X] - Knn[, "x0"]) +
                    Knn[, "D.delta.x"] * (test[, X] - Knn[, "x0"]) * test[, D]
            }

            if (!is.null(Z)) {
                for (a in Z) {
                    link <- link + test[, a] * Knn[, a]
                }
                if (full.moderate) {
                    for (a in Z) {
                        link <- link + Knn[, paste0(a, ".delta.x")] * (test[, X] - Knn[, "x0"]) * test[, a]
                    }
                }
            }

            if (method == "logit") {
                E.pred <- exp(link) / (1 + exp(link))
            }

            if (method == "probit") {
                E.pred <- pnorm(link, 0, 1)
            }

            if (method == "linear") {
                E.pred <- link

                if (use_fe == 1) {
                    E.pred <- E.pred + add_FE
                }

                if (binary) {
                    E.pred[which(E.pred > 1)] <- 1
                    E.pred[which(E.pred < 0)] <- 0
                }
            }

            if (method == "poisson" | method == "nbinom") {
                E.pred <- exp(link)
            }

            valid.pred <- which(is.finite(E.pred))
            if (length(valid.pred) < 3) return(empty.cv.output())
            true <- test[valid.pred, Y]
            x.heldout <- test[valid.pred, X]
            E.pred <- E.pred[valid.pred]
            if (length(E.pred) < 3) return(empty.cv.output())

            mse.loss <- (true - E.pred)^2
            mae.loss <- abs(true - E.pred)
            mse <- mean(mse.loss, na.rm = TRUE)
            mae <- mean(mae.loss, na.rm = TRUE)
            mse.bal <- balanced.mean.loss(mse.loss, x.heldout, n.bins = bw.cv.bins)
            mae.bal <- balanced.mean.loss(mae.loss, x.heldout, n.bins = bw.cv.bins)

            cross.entropy <- NA_real_
            auc <- NA_real_
            cross.entropy.bal <- NA_real_
            auc.bal <- NA_real_
            if (binary) {
                pred.prob <- pmin(pmax(E.pred, 1e-15), 1 - 1e-15)
                true.num <- as.numeric(true)
                ce.loss <- -(true.num * log(pred.prob) + (1 - true.num) * log(1 - pred.prob))
                cross.entropy <- mean(ce.loss, na.rm = TRUE)
                cross.entropy.bal <- balanced.mean.loss(ce.loss, x.heldout, n.bins = bw.cv.bins)
                if (length(unique(true.num)) > 1) {
                    auc <- tryCatch({
                        suppressMessages(roc.y <- roc(true.num, pred.prob, levels = c(0, 1)))
                        as.numeric(roc.y$auc)
                    }, error = function(e) NA_real_)
                    auc.bal <- balanced.auc(true.num, pred.prob, x.heldout, n.bins = bw.cv.bins)
                }
            }

            mse.link <- NA_real_
            mae.link <- NA_real_
            mse.link.bal <- NA_real_
            mae.link.bal <- NA_real_
            if (method == "poisson" | method == "nbinom") {
                mse.link.loss <- (log(true + 1) - log(E.pred + 1))^2
                mae.link.loss <- abs(log(true + 1) - log(E.pred + 1))
                mse.link <- mean(mse.link.loss, na.rm = TRUE)
                mae.link <- mean(mae.link.loss, na.rm = TRUE)
                mse.link.bal <- balanced.mean.loss(mse.link.loss, x.heldout, n.bins = bw.cv.bins)
                mae.link.bal <- balanced.mean.loss(mae.link.loss, x.heldout, n.bins = bw.cv.bins)
            }

            output <- c(
                eff.eval.point, cross.entropy, auc, mse, mae,
                mse.link, mae.link,
                cross.entropy.bal, auc.bal, mse.bal, mae.bal,
                mse.link.bal, mae.link.bal
            )
            names(output) <- cv.metric.names
            return(output)
        }

        fold <- createFolds(factor(data[, D]), k = kfold, list = FALSE)

        cv.new <- function(bw, neval) {
            error <- matrix(NA_real_, kfold, length(cv.metric.names))
            colnames(error) <- cv.metric.names
            for (j in 1:kfold) { # K-fold CV
                testid <- which(fold == j)
                if (length(testid) == 0) next # small samples can leave a fold empty
                train <- data[-testid, ]
                test <- data[testid, ]
                suppressWarnings(Xdensity.train <- density(data[-testid, X], weights = w[-testid]))
                Xdensity.train <- .kernel_prepare_density(Xdensity.train, data[-testid, X], w[-testid])
                error[j, ] <- getError.CV(train = train, test = test, bw = bw, neval = neval, weights_name = "WEIGHTS", Xdensity = Xdensity.train)
            }

            error.imp <- error
            for (pp in colnames(error.imp)) {
                if (any(is.na(error.imp[, pp])) & !all(is.na(error.imp[, pp]))) {
                    if (grepl("AUC", pp)) {
                        error.imp[is.na(error.imp[, pp]), pp] <- min(error.imp[, pp], na.rm = TRUE)
                    } else {
                        error.imp[is.na(error.imp[, pp]), pp] <- max(error.imp[, pp], na.rm = TRUE)
                    }
                }
            }

            metric.mean <- apply(error.imp, 2, mean, na.rm = TRUE)
            metric.se <- apply(error.imp, 2, function(v) {
                vv <- v[is.finite(v)]
                if (length(vv) <= 1) return(0)
                stats::sd(vv, na.rm = TRUE) / sqrt(length(vv))
            })
            output <- c(bw, metric.mean, metric.se)
            names(output) <- c("bw", cv.metric.names, paste0(cv.metric.names, ".se"))
            return(output)
        }

        cv.output.names <- c("bw", cv.metric.names, paste0(cv.metric.names, ".se"))
        n.cv.output <- length(cv.output.names)

        ## -----------------------------------------------------------------------------------
        if (parallel) {
            maxcores <- parallelly::availableCores()
            cores <- min(maxcores, cores)
            pcfg <- .parallel_config(length(bw.grid), cores)
            if (pcfg$use_parallel) {
              .setup_parallel(cores)
              on.exit(future::plan(future::sequential), add = TRUE)
            }
            `%op%` <- pcfg$op
            ## message already printed by interflex()
            Error <- suppressWarnings(progressr::with_progress({
                p <- progressr::progressor(steps = length(bw.grid))
                foreach(
                    bw = bw.grid, .combine = rbind,
                    .export = c("p"),
                    .packages = c("ModelMetrics", "pROC", "MASS", "AER"),
                    .inorder = FALSE,
                    .options.future = list(seed = TRUE)
                ) %op% {
                    cv.output.sub <- try(cv.new(bw, neval = neval), silent = TRUE)
                    p()
                    if ("try-error" %in% class(cv.output.sub)) {
                        out <- rep(NA_real_, n.cv.output)
                        names(out) <- cv.output.names
                        out["bw"] <- bw
                        return(out)
                    } else {
                        return(cv.output.sub)
                    }
                }
            }, handlers = .progress_handler("Cross-validation")))
        } else {
            Error <- matrix(NA_real_, length(bw.grid), n.cv.output)
            colnames(Error) <- cv.output.names
            cli::cli_progress_bar("Cross-validation", total = length(bw.grid),
                                  clear = TRUE)
            for (i in 1:length(bw.grid)) {
                suppressWarnings(cv.output.sub <- try(cv.new(bw = bw.grid[i], neval = neval), silent = FALSE))
                if ("try-error" %in% class(cv.output.sub)) {
                    Error[i, ] <- NA_real_
                    Error[i, "bw"] <- bw.grid[i]
                } else {
                    Error[i, ] <- cv.output.sub
                }
                cli::cli_progress_update()
            }
            cli::cli_progress_done()
        }

        Error <- as.data.frame(Error)
        colnames(Error) <- cv.output.names
        rownames(Error) <- NULL

        if (bw.select == "cv.1se.ess") {
            bw.support.grid <- do.call(rbind, lapply(bw.grid, summarize.support.for.bw, X.points = X.eval))
            rownames(bw.support.grid) <- NULL
            Error <- cbind(Error, bw.support.grid[, setdiff(colnames(bw.support.grid), "bw"), drop = FALSE])
        }

        selection <- choose.cv.bandwidth(Error, support.table = bw.support.grid)
        bw <- selection$bw
        Error <- selection$Error
        cat(paste0("Optimal bw=", round(bw, 4), ".\n"))
        if (!(is.numeric(bw) && length(bw) == 1 && is.finite(bw) && bw > 0)) {
            stop("Bandwidth selection failed: no candidate bandwidth gave a usable result. Supply 'bw' directly or check the moderator.", call. = FALSE)
        }
    } else {
        if (need.select.bw && bw.select == "ess") {
            bw.support.grid <- do.call(rbind, lapply(bw.grid, summarize.support.for.bw, X.points = X.eval))
            rownames(bw.support.grid) <- NULL
            bw <- choose.ess.bandwidth(bw.support.grid)
            Error <- as.data.frame(bw.support.grid)
            Error$CV.loss.used <- NA_real_
            Error$CV.loss.se.used <- NA_real_
            Error$CV.metric.used <- NA_character_
            Error$CV.admissible <- Error$support.admissible
            Error$CV.selected <- Error$bw == bw
            cat(paste0("Optimal bw=", round(bw, 4), ".\n"))
            if (!(is.numeric(bw) && length(bw) == 1 && is.finite(bw) && bw > 0)) {
                stop("Bandwidth selection failed: no candidate bandwidth gave a usable result. Supply 'bw' directly or check the moderator.", call. = FALSE)
            }
        } else {
            Error <- NULL
        }
    }

    # Core Estimation, gen grid points

    N <- length(X.eval)
    count <- 1
    results <- list()
    coef.grid <- c()
    for (x in X.eval) {
        results[[count]] <- wls(x = x, data = data, bw = bw, weights = w, Xdensity = Xdensity)
        coef.grid <- rbind(coef.grid, results[[count]]$result)
        count <- count + 1
    }

    fit.status <- vapply(results, function(r) r$status, character(1))
    keep <- fit.status == "ok"

    if (any(!keep)) {
        dropped.idx <- which(!keep)
        dropped.x <- X.eval[dropped.idx]
        shown.x <- dropped.x[seq_len(min(5, length(dropped.x)))]
        xs <- paste(format(signif(shown.x, 4)), collapse = ", ")
        if (length(dropped.x) > 5) xs <- paste0(xs, ", ...")
        reason.levels <- c(
            "no usable kernel weights", "estimation failed", "did not converge",
            "coefficients not identified", "variance not estimable"
        )
        reason.counts <- table(factor(fit.status[dropped.idx], levels = reason.levels))
        reason.counts <- reason.counts[reason.counts > 0]
        reasons <- paste(paste0(names(reason.counts), " (", as.integer(reason.counts), ")"), collapse = "; ")
        aliased.all <- sort(unique(unlist(lapply(results[dropped.idx], function(r) r$aliased))))
        aliased.msg <- if (length(aliased.all) > 0) {
            paste0(" Coefficients not identified: ", paste(aliased.all, collapse = ", "), ".")
        } else {
            ""
        }
        warning(sprintf(
            "The kernel estimator dropped %d of %d evaluation points (X = %s) because the local fit there is not usable: %s.%s A larger bandwidth usually helps.",
            length(dropped.x), N, xs, reasons, aliased.msg
        ), call. = FALSE)
    }

    ## Group effects are evaluated at the moderator's levels only, so two or three
    ## points can be all there are; any two levels can be compared.
    too.few <- if (isTRUE(gate)) sum(keep) < 2L else sum(keep) <= MIN_USABLE_POINTS
    if (too.few) {
        stop(sprintf(
            "Inappropriate bandwidth: only %d of %d evaluation points have a usable local fit (bw = %s). Try a larger bandwidth.",
            sum(keep), N, format(signif(bw, 4))
        ), call. = FALSE)
    } else if (sum(keep) <= N / 2) {
        warning(sprintf(
            "Inappropriate bandwidth: only %d of %d evaluation points have a usable local fit (bw = %s).",
            sum(keep), N, format(signif(bw, 4))
        ), call. = FALSE)
    }

    coef.grid <- coef.grid[keep, , drop = FALSE]
    results <- results[keep]
    model.vcovs <- lapply(results, function(r) r$model.vcov)
    model.dfs <- vapply(results, function(r) as.numeric(r$model.df), numeric(1))
    X.eval <- coef.grid[, "x0"]
    neval <- length(X.eval)

    if (verbose) cat(paste0("Number of evaluation points:", neval, "\n"))

    # Part D: fit the local models at each diff.values point once, up front, so
    # gen.kernel.difference() below does not need to refit. diff.fits.main is
    # reused by every non-bootstrap call; the bootstrap loop builds its own.
    diff.fits.main <- NULL
    if (!is.null(diff.values)) {
        diff.fits.main <- lapply(diff.values, function(v) {
            wls(
                x = v, data = data, bw = bw, weights = w, Xdensity = Xdensity,
                influence = isTRUE(CI) && vartype == "delta"
            )
        })
        diff.status.main <- vapply(diff.fits.main, function(r) r$status, character(1))
        if (any(diff.status.main != "ok")) {
            bad.idx <- which(diff.status.main != "ok")[1]
            warning(sprintf(
                "The local fit at diff.values = %s is not usable (%s); the differences and their standard errors are reported as NA.",
                format(signif(diff.values[bad.idx], 4)), diff.status.main[bad.idx]
            ), call. = FALSE)
        }
    }

    support.diagnostics <- support.diagnostics.for.bw(bw, X.points = X.eval)
    if (treat.type == "discrete" && nrow(support.diagnostics) > 0) {
        support.diagnostics$weak.support <- !is.finite(support.diagnostics$min.ESS) | support.diagnostics$min.ESS < bw.ess.min
    }
    if (treat.type == "continuous" && nrow(support.diagnostics) > 0) {
        support.diagnostics$weak.support <- !is.finite(support.diagnostics$n.eff) |
            support.diagnostics$n.eff < bw.ess.min |
            !is.finite(support.diagnostics$varD) |
            support.diagnostics$varD < bw.varD.min
    }

    gen.sd <- function(result, char = NULL, D.ref = NULL, to.diff = FALSE) {
        coef.grid <- result$result
        x_prev <- coef.grid["x0"]
        model.vcov <- result$model.vcov
        data.touse <- result$data.touse
        x <- data.touse[which.min(abs(data.touse[[X]] - x_prev)), "delta.x"]
        if (treat.type == "discrete") {
            link.1 <- coef.grid["(Intercept)"] + x * coef.grid["delta.x"] + 1 * coef.grid[paste0("D.", char)] + x * coef.grid[paste0("D.delta.x.", char)]
            link.0 <- coef.grid["(Intercept)"] + x * coef.grid["delta.x"]
            if (!is.null(Z)) {
                for (a in Z) {
                    target.Z <- Z.ref[a]
                    link.1 <- link.1 + target.Z * coef.grid[a]
                    link.0 <- link.0 + target.Z * coef.grid[a]
                }
            }

            if (!is.null(Z)) {
                if (!full.moderate) {
                    vec.1 <- c(1, x, 1, x, Z.ref)
                    vec.0 <- c(1, x, 0, 0, Z.ref)
                    target.slice <- c("(Intercept)", "delta.x", paste0("D.", char), paste0("D.delta.x.", char), Z)
                } else {
                    vec.1 <- c(1, x, 1, x, Z.ref, x * Z.ref)
                    vec.0 <- c(1, x, 0, 0, Z.ref, x * Z.ref)
                    target.slice <- c("(Intercept)", "delta.x", paste0("D.", char), paste0("D.delta.x.", char), Z, paste0(Z, ".delta.x"))
                }
            } else {
                vec.1 <- c(1, x, 1, x)
                vec.0 <- c(1, x, 0, 0)
                target.slice <- c("(Intercept)", "delta.x", paste0("D.", char), paste0("D.delta.x.", char))
            }
            if (method == "logit") {
                vec <- vec.1 * exp(link.1) / (1 + exp(link.1))^2 - vec.0 * exp(link.0) / (1 + exp(link.0))^2
            }
            if (method == "probit") {
                vec <- vec.1 * dnorm(link.1) - vec.0 * dnorm(link.0)
            }
            if (method == "poisson" | method == "nbinom") {
                vec <- vec.1 * exp(link.1) - vec.0 * exp(link.0)
            }
            if (method == "linear") {
                vec <- vec.1 - vec.0
            }
            temp.vcov.matrix <- model.vcov[target.slice, target.slice]
            if (to.diff) {
                return(stats::setNames(vec, target.slice))
            }
            delta.sd <- sqrt((t(vec) %*% temp.vcov.matrix %*% vec)[1, 1])
            return(delta.sd)
        }

        if (treat.type == "continuous") {
            link <- coef.grid["(Intercept)"] + x * coef.grid["delta.x"] + coef.grid[D] * D.ref + coef.grid["D.delta.x"] * x * D.ref
            if (!is.null(Z)) {
                for (a in Z) {
                    target.Z <- Z.ref[a]
                    link <- link + target.Z * coef.grid[a]
                    if (full.moderate) {
                        link <- link + target.Z * coef.grid[paste0(a, ".delta.x")] * x
                    }
                }
            }

            if (!is.null(Z)) {
                if (!full.moderate) {
                    vec1 <- c(1, x, D.ref, D.ref * x, Z.ref)
                    vec0 <- c(0, 0, 1, x, rep(0, length(Z)))
                    target.slice <- c("(Intercept)", "delta.x", D, "D.delta.x", Z)
                } else {
                    vec1 <- c(1, x, D.ref, D.ref * x, Z.ref, x * Z.ref)
                    vec0 <- c(0, 0, 1, x, rep(0, length(Z)), rep(0, length(Z)))
                    target.slice <- c("(Intercept)", "delta.x", D, "D.delta.x", Z, paste0(Z, ".delta.x"))
                }
            } else {
                vec1 <- c(1, x, D.ref, D.ref * x)
                vec0 <- c(0, 0, 1, x)
                target.slice <- c("(Intercept)", "delta.x", D, "D.delta.x")
            }

            temp.vcov.matrix <- model.vcov[target.slice, target.slice]

            if (method == "logit") {
                vec <- -(coef.grid[D] + x * coef.grid["D.delta.x"]) * (exp(link) - exp(-link)) / (2 + exp(link) + exp(-link))^2 * vec1 + exp(link) / (1 + exp(link))^2 * vec0
            }
            if (method == "probit") {
                vec <- dnorm(link) * vec0 - (coef.grid[D] + x * coef.grid["D.delta.x"]) * link * dnorm(link) * vec1
            }
            if (method == "poisson" | method == "nbinom") {
                vec <- (coef.grid[D] + x * coef.grid["D.delta.x"]) * exp(link) * vec1 + exp(link) * vec0
            }
            if (method == "linear") {
                vec <- vec0
            }

            if (to.diff) {
                return(stats::setNames(vec, target.slice))
            }

            delta.sd <- sqrt((t(vec) %*% temp.vcov.matrix %*% vec)[1, 1])
            return(delta.sd)
        }
    }

    ## Function B: estimate TE/ME; E.predict(E.base);
    # 1, estimate treatment effects/marginal effects given model.coef;
    # 2, estimate E.pred given treat/D;
    # 3, input: coef.grid; char(discrete)/D.ref(continuous);
    # 4, output: marginal effects/treatment effects/E.pred/E.base
    gen.kernel.TE <- function(coef.grid, char = NULL, D.ref = NULL, base.flag = FALSE) {
        if (is.null(char)) {
            treat.type <- "continuous"
        }
        if (is.null(D.ref)) {
            treat.type == "discrete"
        }
        neval <- dim(coef.grid)[1]

        gen.link.sd <- function(result, base = FALSE) {
            coef.grid <- result$result
            x_prev <- coef.grid["x0"]
            model.vcov <- result$model.vcov
            data.touse <- result$data.touse
            x <- data.touse[which.min(abs(data.touse[[X]] - x_prev)), "delta.x"]
            if (treat.type == "discrete") {
                if (!is.null(Z)) {
                    if (!base) {
                        vec <- c(1, x, 1, x, Z.ref)
                        target.slice <- c("(Intercept)", "delta.x", paste0("D.", char), paste0("D.delta.x.", char), Z)
                    } else {
                        vec <- c(1, x, Z.ref)
                        target.slice <- c("(Intercept)", "delta.x", Z)
                    }
                } else {
                    if (!base) {
                        vec <- c(1, x, 1, x)
                        target.slice <- c("(Intercept)", "delta.x", paste0("D.", char), paste0("D.delta.x.", char))
                    } else {
                        vec <- c(1, x)
                        target.slice <- c("(Intercept)", "delta.x")
                    }
                }

                temp.vcov.matrix <- model.vcov[target.slice, target.slice]
                link.sd <- sqrt((t(vec) %*% temp.vcov.matrix %*% vec)[1, 1])
                return(link.sd)
            }

            if (treat.type == "continuous") {
                if (!is.null(Z)) {
                    vec <- c(1, x, D.ref, D.ref * x, Z.ref)
                    target.slice <- c("(Intercept)", "delta.x", D, "D.delta.x", Z)
                    if (full.moderate) {
                        vec <- c(vec, Z.ref * x)
                        target.slice <- c(target.slice, paste0(Z, ".delta.x"))
                    }
                } else {
                    vec <- c(1, x, D.ref, D.ref * x)
                    target.slice <- c("(Intercept)", "delta.x", D, "D.delta.x")
                }

                temp.vcov.matrix <- model.vcov[target.slice, target.slice]
                link.sd <- sqrt((t(vec) %*% temp.vcov.matrix %*% vec)[1, 1])
                return(link.sd)
            }
        }

        gen.predict.sd <- function(result, base = FALSE) {
            coef.grid <- result$result
            x_prev <- coef.grid["x0"]
            model.vcov <- result$model.vcov
            data.touse <- result$data.touse
            x <- data.touse[which.min(abs(data.touse[[X]] - x_prev)), "delta.x"]
            if (treat.type == "discrete") {
                if (!base) {
                    link <- coef.grid["(Intercept)"] + x * coef.grid["delta.x"] + 1 * coef.grid[paste0("D.", char)] + x * coef.grid[paste0("D.delta.x.", char)]
                }
                if (base) {
                    link <- coef.grid["(Intercept)"] + x * coef.grid["delta.x"]
                }
                if (!is.null(Z)) {
                    for (a in Z) {
                        target.Z <- Z.ref[a]
                        link <- link + target.Z * coef.grid[a]
                        if (full.moderate) {
                            link <- link + target.Z * coef.grid[paste0(a, ".delta.x")] * x
                        }
                    }
                }

                if (!is.null(Z)) {
                    if (!base) {
                        vec <- c(1, x, 1, x, Z.ref)
                        target.slice <- c("(Intercept)", "delta.x", paste0("D.", char), paste0("D.delta.x.", char), Z)
                    } else {
                        vec <- c(1, x, Z.ref)
                        target.slice <- c("(Intercept)", "delta.x", Z)
                    }
                } else {
                    if (!base) {
                        vec <- c(1, x, 1, x)
                        target.slice <- c("(Intercept)", "delta.x", paste0("D.", char), paste0("D.delta.x.", char))
                    } else {
                        vec <- c(1, x)
                        target.slice <- c("(Intercept)", "delta.x")
                    }
                }

                temp.vcov.matrix <- model.vcov[target.slice, target.slice]
                if (method == "logit") {
                    vec <- vec * exp(link) / (1 + exp(link))^2
                }
                if (method == "probit") {
                    vec <- vec * dnorm(link)
                }
                if (method == "poisson" | method == "nbinom") {
                    vec <- vec * exp(link)
                }
                if (method == "linear") {
                    vec <- vec
                }
                predict.sd <- sqrt((t(vec) %*% temp.vcov.matrix %*% vec)[1, 1])
                return(predict.sd)
            }

            if (treat.type == "continuous") {
                link <- coef.grid["(Intercept)"] + x * coef.grid["delta.x"] + coef.grid[D] * D.ref + coef.grid["D.delta.x"] * x * D.ref
                if (!is.null(Z)) {
                    for (a in Z) {
                        target.Z <- Z.ref[a]
                        link <- link + target.Z * coef.grid[a]
                        if (full.moderate) {
                            link <- link + target.Z * coef.grid[paste0(a, ".delta.x")] * x
                        }
                    }
                }

                if (!is.null(Z)) {
                    vec <- c(1, x, D.ref, D.ref * x, Z.ref)
                    target.slice <- c("(Intercept)", "delta.x", D, "D.delta.x", Z)
                } else {
                    vec <- c(1, x, D.ref, D.ref * x)
                    target.slice <- c("(Intercept)", "delta.x", D, "D.delta.x")
                }

                temp.vcov.matrix <- model.vcov[target.slice, target.slice]
                if (method == "logit") {
                    vec <- vec * exp(link) / (1 + exp(link))^2
                }
                if (method == "probit") {
                    vec <- vec * dnorm(link)
                }
                if (method == "poisson" | method == "nbinom") {
                    vec <- vec * exp(link)
                }
                if (method == "linear") {
                    vec <- vec
                }
                predict.sd <- sqrt((t(vec) %*% temp.vcov.matrix %*% vec)[1, 1])
                return(predict.sd)
            }
        }

        gen.TE <- function(coef.grid) {
            if (treat.type == "discrete") {
                link.1 <- coef.grid[, "(Intercept)"] + coef.grid[, paste0("D.", char)]
                link.0 <- coef.grid[, "(Intercept)"] + 0
                if (!is.null(Z)) {
                    for (a in Z) {
                        target.Z <- Z.ref[a]
                        link.1 <- link.1 + target.Z * coef.grid[, a]
                        link.0 <- link.0 + target.Z * coef.grid[, a]
                        # if(full.moderate){
                        # 	link.1 <- link.1 + target.Z*coef.grid[,paste0(a,".X")]*coef.grid[,'x0']
                        # 	link.0 <- link.0 + target.Z*coef.grid[,paste0(a,".X")]*coef.grid[,'x0']
                        # }
                    }
                }
                if (method == "linear") {
                    TE <- link.1 - link.0
                    E.pred <- link.1
                    E.base <- link.0
                }
                if (method == "logit") {
                    E.pred <- E.prob.1 <- exp(link.1) / (1 + exp(link.1))
                    E.base <- E.prob.0 <- exp(link.0) / (1 + exp(link.0))
                    TE <- E.prob.1 - E.prob.0
                }
                if (method == "probit") {
                    E.pred <- E.prob.1 <- pnorm(link.1, 0, 1)
                    E.base <- E.prob.0 <- pnorm(link.0, 0, 1)
                    TE <- E.prob.1 - E.prob.0
                }

                if (method == "poisson" | method == "nbinom") {
                    E.pred <- E.y.1 <- exp(link.1)
                    E.base <- E.y.0 <- exp(link.0)
                    TE <- E.y.1 - E.y.0
                }
                names(TE) <- rep(paste0("TE.", char), neval)
                names(E.pred) <- rep(paste0("Predict.", char), neval)
                names(E.base) <- rep(paste0("Predict.", base), neval)
                gen.TE.output <- list(TE = TE, E.pred = E.pred, E.base = E.base, link.1 = link.1, link.0 = link.0)
            }

            if (treat.type == "continuous") {
                link <- coef.grid[, "(Intercept)"] + D.ref * coef.grid[, D]
                if (!is.null(Z)) {
                    for (a in Z) {
                        target.Z <- Z.ref[a]
                        link <- link + target.Z * coef.grid[, a]
                        # if(full.moderate){
                        # 	link <- link + target.Z*coef.grid[,paste0(a,".X")]*coef.grid[,'x0']
                        # }
                    }
                }
                if (method == "logit") {
                    ME <- exp(link) / (1 + exp(link))^2 * coef.grid[, D]
                    E.pred <- exp(link) / (1 + exp(link))
                }
                if (method == "probit") {
                    ME <- coef.grid[, D] * dnorm(link)
                    E.pred <- pnorm(link, 0, 1)
                }
                if (method == "linear") {
                    ME <- coef.grid[, D]
                    E.pred <- link
                }
                if (method == "poisson" | method == "nbinom") {
                    ME <- exp(link) * coef.grid[, D]
                    E.pred <- exp(link)
                }
                names(ME) <- rep(paste0("ME.", names(D.sample)[D.sample == D.ref]), neval)
                names(E.pred) <- rep(paste0("Predict.", names(D.sample)[D.sample == D.ref]), neval)
                gen.TE.output <- list(ME = ME, E.pred = E.pred, link = link)
            }
            return(gen.TE.output)
        }

        if (!base.flag) {
            TE.sd <- c(mapply(function(x) gen.sd(x, char = char, D.ref = D.ref), x = results))
        } else {
            TE.sd <- NULL
        }

        if (treat.type == "discrete") {
            if (char == base) {
                link.sd <- c(sapply(results, function(x) gen.link.sd(x, base = TRUE)))
                predict.sd <- c(sapply(results, function(x) gen.predict.sd(x, base = TRUE)))
            } else {
                link.sd <- c(sapply(results, function(x) gen.link.sd(x)))
                predict.sd <- c(sapply(results, function(x) gen.predict.sd(x)))
            }
            names(predict.sd) <- rep(paste0("predict.sd.", char), neval)
        } else {
            link.sd <- c(sapply(results, function(x) gen.link.sd(x)))
            predict.sd <- c(sapply(results, function(x) gen.predict.sd(x)))
            names(predict.sd) <- rep(paste0("predict.sd.", names(D.sample)[D.sample == D.ref]), neval)
        }
        if (treat.type == "discrete") {
            if (char == base) {
                return(list(
                    TE.sd = TE.sd,
                    predict.sd = predict.sd,
                    link.sd = link.sd,
                    model.df = model.dfs
                ))
            }
        }

        gen.TE.output <- gen.TE(coef.grid = coef.grid)
        if (treat.type == "discrete") {
            return(list(
                TE = gen.TE.output$TE,
                E.pred = gen.TE.output$E.pred,
                E.base = gen.TE.output$E.base,
                link.1 = gen.TE.output$link.1,
                link.0 = gen.TE.output$link.0,
                TE.sd = TE.sd,
                predict.sd = predict.sd,
                link.sd = link.sd,
                model.df = model.dfs
            ))
        }

        if (treat.type == "continuous") {
            return(list(
                ME = gen.TE.output$ME,
                E.pred = gen.TE.output$E.pred,
                link = gen.TE.output$link,
                ME.sd = TE.sd,
                predict.sd = predict.sd,
                link.sd = link.sd,
                model.df = model.dfs
            ))
        }
    }

    ## Function C: estimate difference of TE/ME at different values of the moderator
    # 1,	input: coef.grid; char/D.ref; diff.values
    # 2,	output: difference of TE/ME at different values of the moderator
    gen.kernel.difference <- function(coef.grid, diff.values, diff.fits, char = NULL, D.ref = NULL) {
        if (is.null(diff.values)) {
            return(list(difference = NULL, difference.sd = NULL))
        }
        diff.ok <- !is.null(diff.fits) && all(vapply(diff.fits, function(r) r$status, character(1)) == "ok")
        if (is.null(char)) {
            treat.type <- "continuous"

            est.ME <- function(x) {
                Xnew <- abs(X.eval - x)
                d1 <- min(Xnew)
                label1 <- which.min(Xnew)
                Xnew[label1] <- Inf
                d2 <- min(Xnew)
                label2 <- which.min(Xnew)

                if (d1 == 0) {
                    link <- coef.grid[label1, "(Intercept)"] + coef.grid[label1, D] * D.ref
                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- Z.ref[a]
                            link <- link + target.Z * coef.grid[label1, a]
                            # if(full.moderate){
                            # 	link <- link + target.Z*coef.grid[label1,paste0(a,".X")]*x
                            # }
                        }
                    }
                    coef.grid.D <- coef.grid[label1, D]
                } else if (d2 == 0) {
                    link <- coef.grid[label2, "(Intercept)"] + coef.grid[label2, D] * D.ref
                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- Z.ref[a]
                            link <- link + target.Z * coef.grid[label2, a]
                            # if(full.moderate){
                            # 	link <- link + target.Z*coef.grid[label2,paste0(a,".X")]*x
                            # }
                        }
                    }
                    coef.grid.D <- coef.grid[label2, D]
                } else { ## weighted average
                    link.1 <- coef.grid[label1, "(Intercept)"] + coef.grid[label1, D] * D.ref +
                        coef.grid[label1, "D.delta.x"] * D.ref * (x - X.eval[label1]) +
                        coef.grid[label1, "delta.x"] * (x - X.eval[label1])

                    link.2 <- coef.grid[label2, "(Intercept)"] + coef.grid[label2, D] * D.ref +
                        coef.grid[label2, "D.delta.x"] * D.ref * (x - X.eval[label2]) +
                        coef.grid[label2, "delta.x"] * (x - X.eval[label2])

                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- Z.ref[a]
                            link.1 <- link.1 + target.Z * coef.grid[label1, a]
                            link.2 <- link.2 + target.Z * coef.grid[label2, a]
                            if (full.moderate) {
                                link.1 <- link.1 + target.Z * coef.grid[label1, paste0(a, ".delta.x")] * (x - X.eval[label1])
                                link.2 <- link.2 + target.Z * coef.grid[label2, paste0(a, ".delta.x")] * (x - X.eval[label2])
                            }
                        }
                    }

                    coef.grid.D.1 <- coef.grid[label1, D] + coef.grid[label1, "D.delta.x"] * (x - X.eval[label1])
                    coef.grid.D.2 <- coef.grid[label2, D] + coef.grid[label2, "D.delta.x"] * (x - X.eval[label2])
                    coef.grid.D <- (coef.grid.D.1 * d2 + coef.grid.D.2 * d1) / (d1 + d2)
                    link <- (link.1 * d2 + link.2 * d1) / (d1 + d2)
                }

                if (method == "logit") {
                    ME <- exp(link) / (1 + exp(link))^2 * coef.grid.D
                }
                if (method == "probit") {
                    ME <- coef.grid.D * dnorm(link)
                }
                if (method == "linear") {
                    ME <- coef.grid.D
                }
                if (method == "poisson" | method == "nbinom") {
                    ME <- exp(link) * coef.grid.D
                }

                return(ME)
            }
        }
        if (is.null(D.ref)) {
            treat.type == "discrete"

            est.TE <- function(x) { ## estimate the treatment effects for an observation
                Xnew <- abs(X.eval - x)
                d1 <- min(Xnew)
                label1 <- which.min(Xnew)
                Xnew[label1] <- Inf
                d2 <- min(Xnew)
                label2 <- which.min(Xnew)
                if (d1 == 0) {
                    link.1 <- coef.grid[label1, "(Intercept)"] + coef.grid[label1, paste0("D.", char)]
                    link.0 <- coef.grid[label1, "(Intercept)"] + 0
                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- Z.ref[a]
                            link.1 <- link.1 + target.Z * coef.grid[label1, a]
                            link.0 <- link.0 + target.Z * coef.grid[label1, a]
                            # if(full.moderate){
                            # 	link.1 <- link.1 + target.Z*coef.grid[label1,paste0(a,".X")]*x
                            # 	link.0 <- link.0 + target.Z*coef.grid[label1,paste0(a,".X")]*x
                            # }
                        }
                    }
                } else if (d2 == 0) {
                    link.1 <- coef.grid[label2, "(Intercept)"] + coef.grid[label2, paste0("D.", char)]
                    link.0 <- coef.grid[label2, "(Intercept)"] + 0
                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- Z.ref[a]
                            link.1 <- link.1 + target.Z * coef.grid[label2, a]
                            link.0 <- link.0 + target.Z * coef.grid[label2, a]
                            # if(full.moderate){
                            # 	link.1 <- link.1 + target.Z*coef.grid[label2,paste0(a,".X")]*x
                            # 	link.0 <- link.0 + target.Z*coef.grid[label2,paste0(a,".X")]*x
                            # }
                        }
                    }
                } else { ## weighted average
                    link.1.1 <- coef.grid[label1, "(Intercept)"] + coef.grid[label1, paste0("D.", char)] +
                        (coef.grid[label1, paste0("D.delta.x.", char)] + coef.grid[label1, "delta.x"]) * (x - X.eval[label1])
                    link.1.2 <- coef.grid[label2, "(Intercept)"] + coef.grid[label2, paste0("D.", char)] +
                        (coef.grid[label2, paste0("D.delta.x.", char)] + coef.grid[label2, "delta.x"]) * (x - X.eval[label2])
                    link.0.1 <- coef.grid[label1, "(Intercept)"] + coef.grid[label1, "delta.x"] * (x - X.eval[label1])
                    link.0.2 <- coef.grid[label2, "(Intercept)"] + coef.grid[label2, "delta.x"] * (x - X.eval[label2])
                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- Z.ref[a]
                            link.1.1 <- link.1.1 + target.Z * coef.grid[label1, a]
                            link.1.2 <- link.1.2 + target.Z * coef.grid[label2, a]
                            link.0.1 <- link.0.1 + target.Z * coef.grid[label1, a]
                            link.0.2 <- link.0.2 + target.Z * coef.grid[label2, a]
                            if (full.moderate) {
                                link.1.1 <- link.1.1 + target.Z * coef.grid[label1, paste0(a, ".delta.x")] * (x - X.eval[label1])
                                link.1.2 <- link.1.2 + target.Z * coef.grid[label2, paste0(a, ".delta.x")] * (x - X.eval[label2])
                                link.0.1 <- link.0.1 + target.Z * coef.grid[label1, paste0(a, ".delta.x")] * (x - X.eval[label1])
                                link.0.2 <- link.0.2 + target.Z * coef.grid[label2, paste0(a, ".delta.x")] * (x - X.eval[label2])
                            }
                        }
                    }

                    link.1 <- c((link.1.1 * d2 + link.1.2 * d1) / (d1 + d2))
                    link.0 <- c((link.0.1 * d2 + link.0.2 * d1) / (d1 + d2))
                }

                if (method == "linear") {
                    TE <- link.1 - link.0
                }
                if (method == "logit") {
                    E.prob.1 <- exp(link.1) / (1 + exp(link.1))
                    E.prob.0 <- exp(link.0) / (1 + exp(link.0))
                    TE <- E.prob.1 - E.prob.0
                }
                if (method == "probit") {
                    E.prob.1 <- pnorm(link.1, 0, 1)
                    E.prob.0 <- pnorm(link.0, 0, 1)
                    TE <- E.prob.1 - E.prob.0
                }
                if (method == "poisson" | method == "nbinom") {
                    E.y.1 <- exp(link.1)
                    E.y.0 <- exp(link.0)
                    TE <- E.y.1 - E.y.0
                }
                return(TE)
            }
        }

        if (!diff.ok) {
            n.diff <- if (length(diff.values) == 2) 1L else 3L
            difference <- rep(NA_real_, n.diff)
            difference.sd <- rep(NA_real_, n.diff)
            if (treat.type == "discrete") {
                names(difference) <- paste0(char, ".", difference.name)
                names(difference.sd) <- paste0("sd.", char, ".", difference.name)
            }
            if (treat.type == "continuous") {
                names(difference) <- paste0(names(D.sample)[D.sample == D.ref], ".", difference.name)
                names(difference.sd) <- paste0("sd.", names(D.sample)[D.sample == D.ref], ".", difference.name)
            }
            return(list(difference = difference, difference.sd = difference.sd))
        }

        # Delta-method standard errors. The effects being compared come from
        # separate local fits that share observations, so each observation's
        # contributions to the two effects are subtracted before squaring. The
        # fits carry no influence when the bootstrap supplies the standard errors.
        effect.influence <- lapply(diff.fits, function(fit) {
            if (is.null(fit$influence)) {
                return(NULL)
            }
            grad <- gen.sd(fit, char = char, D.ref = D.ref, to.diff = TRUE)
            use <- intersect(names(grad), colnames(fit$influence$psi))
            out <- numeric(nrow(fit$data.touse))
            out[fit$influence$rows] <- drop(fit$influence$psi[, use, drop = FALSE] %*% grad[use])
            out
        })
        diff.sd <- function(i, j) {
            if (is.null(effect.influence[[i]]) || is.null(effect.influence[[j]])) {
                return(NA_real_)
            }
            influence.sd(effect.influence[[i]] - effect.influence[[j]])
        }

        if (length(diff.values) == 2) {
            if (treat.type == "discrete") {
                difference <- c(est.TE(diff.values[2]) - est.TE(diff.values[1]))
            }
            if (treat.type == "continuous") {
                difference <- c(est.ME(diff.values[2]) - est.ME(diff.values[1]))
            }

            difference.sd <- diff.sd(2, 1)
        }

        if (length(diff.values) == 3) {
            if (treat.type == "discrete") {
                difference1 <- est.TE(diff.values[2]) - est.TE(diff.values[1])
                difference2 <- est.TE(diff.values[3]) - est.TE(diff.values[2])
                difference3 <- est.TE(diff.values[3]) - est.TE(diff.values[1])
                difference <- c(difference1, difference2, difference3)
            }

            if (treat.type == "continuous") {
                difference1 <- est.ME(diff.values[2]) - est.ME(diff.values[1])
                difference2 <- est.ME(diff.values[3]) - est.ME(diff.values[2])
                difference3 <- est.ME(diff.values[3]) - est.ME(diff.values[1])
                difference <- c(difference1, difference2, difference3)
            }

            difference.sd <- c(diff.sd(2, 1), diff.sd(3, 2), diff.sd(3, 1))
        }

        if (treat.type == "discrete") {
            names(difference) <- paste0(char, ".", difference.name)
            names(difference.sd) <- paste0("sd.", char, ".", difference.name)
        }
        if (treat.type == "continuous") {
            names(difference) <- paste0(names(D.sample)[D.sample == D.ref], ".", difference.name)
            names(difference.sd) <- paste0("sd.", names(D.sample)[D.sample == D.ref], ".", difference.name)
        }
        return(list(difference = difference, difference.sd = difference.sd))
    }

    ## Function D: estimate ATE/AME
    gen.ATE <- function(data, coef.grid, model.vcovs, char = NULL) {
        if (is.null(char)) {
            treat.type <- "continuous"
            weights <- data[, "WEIGHTS"]
        } else {
            treat.type <- "discrete"
            which.index <- which(data[, D] == char)
            sub.data <- data[which.index, ]
            weights <- data[which.index, "WEIGHTS"]
        }

        gen.ATE.sub <- function(index) {
            if (treat.type == "discrete") {
                x <- sub.data[index, X]
                Xnew <- abs(X.eval - x)
                d1 <- min(Xnew)
                label1 <- which.min(Xnew)
                Xnew[label1] <- Inf
                d2 <- min(Xnew)
                label2 <- which.min(Xnew)
                if (d1 == 0) {
                    link.1 <- coef.grid[label1, "(Intercept)"] + coef.grid[label1, paste0("D.", char)]
                    link.0 <- coef.grid[label1, "(Intercept)"] + 0
                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- sub.data[index, a]
                            link.1 <- link.1 + target.Z * coef.grid[label1, a]
                            link.0 <- link.0 + target.Z * coef.grid[label1, a]
                            # if(full.moderate){
                            # 	link.1 <- link.1 + target.Z*coef.grid[label1,paste0(a,".X")]*x
                            # 	link.0 <- link.0 + target.Z*coef.grid[label1,paste0(a,".X")]*x
                            # }
                        }
                    }
                } else if (d2 == 0) {
                    link.1 <- coef.grid[label2, "(Intercept)"] + coef.grid[label2, paste0("D.", char)]
                    link.0 <- coef.grid[label2, "(Intercept)"] + 0
                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- sub.data[index, a]
                            link.1 <- link.1 + target.Z * coef.grid[label2, a]
                            link.0 <- link.0 + target.Z * coef.grid[label2, a]
                            # if(full.moderate){
                            # 	link.1 <- link.1 + target.Z*coef.grid[label2,paste0(a,".X")]*x
                            # 	link.0 <- link.0 + target.Z*coef.grid[label2,paste0(a,".X")]*x
                            # }
                        }
                    }
                } else { ## weighted average
                    link.1.1 <- coef.grid[label1, "(Intercept)"] + coef.grid[label1, paste0("D.", char)] +
                        (coef.grid[label1, paste0("D.delta.x.", char)] + coef.grid[label1, "delta.x"]) * (x - X.eval[label1])
                    link.1.2 <- coef.grid[label2, "(Intercept)"] + coef.grid[label2, paste0("D.", char)] +
                        (coef.grid[label2, paste0("D.delta.x.", char)] + coef.grid[label2, "delta.x"]) * (x - X.eval[label2])
                    link.0.1 <- coef.grid[label1, "(Intercept)"] + coef.grid[label1, "delta.x"] * (x - X.eval[label1])
                    link.0.2 <- coef.grid[label2, "(Intercept)"] + coef.grid[label2, "delta.x"] * (x - X.eval[label2])
                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- sub.data[index, a]
                            link.1.1 <- link.1.1 + target.Z * coef.grid[label1, a]
                            link.1.2 <- link.1.2 + target.Z * coef.grid[label2, a]
                            link.0.1 <- link.0.1 + target.Z * coef.grid[label1, a]
                            link.0.2 <- link.0.2 + target.Z * coef.grid[label2, a]
                            if (full.moderate) {
                                link.1.1 <- link.1.1 + target.Z * coef.grid[label1, paste0(a, ".delta.x")] * (x - X.eval[label1])
                                link.1.2 <- link.1.2 + target.Z * coef.grid[label2, paste0(a, ".delta.x")] * (x - X.eval[label2])
                                link.0.1 <- link.0.1 + target.Z * coef.grid[label1, paste0(a, ".delta.x")] * (x - X.eval[label1])
                                link.0.2 <- link.0.2 + target.Z * coef.grid[label2, paste0(a, ".delta.x")] * (x - X.eval[label2])
                            }
                        }
                    }
                    link.1 <- c((link.1.1 * d2 + link.1.2 * d1) / (d1 + d2))
                    link.0 <- c((link.0.1 * d2 + link.0.2 * d1) / (d1 + d2))
                }

                if (method == "linear") {
                    TE <- link.1 - link.0
                }
                if (method == "logit") {
                    E.prob.1 <- exp(link.1) / (1 + exp(link.1))
                    E.prob.0 <- exp(link.0) / (1 + exp(link.0))
                    TE <- E.prob.1 - E.prob.0
                }
                if (method == "probit") {
                    E.prob.1 <- pnorm(link.1, 0, 1)
                    E.prob.0 <- pnorm(link.0, 0, 1)
                    TE <- E.prob.1 - E.prob.0
                }
                if (method == "poisson" | method == "nbinom") {
                    E.y.1 <- exp(link.1)
                    E.y.0 <- exp(link.0)
                    TE <- E.y.1 - E.y.0
                }

                return(TE)
            }

            if (treat.type == "continuous") {
                x <- data[index, X]
                Xnew <- abs(X.eval - x)
                d1 <- min(Xnew)
                label1 <- which.min(Xnew)
                Xnew[label1] <- Inf
                d2 <- min(Xnew)
                label2 <- which.min(Xnew)

                if (d1 == 0) {
                    link <- coef.grid[label1, "(Intercept)"] + coef.grid[label1, D] * data[index, D]
                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- data[index, a]
                            link <- link + target.Z * coef.grid[label1, a]
                            # if(full.moderate){
                            # 	link <- link + target.Z*coef.grid[label1,paste0(a,".X")]*x
                            # }
                        }
                    }
                    coef.grid.D <- coef.grid[label1, D]
                } else if (d2 == 0) {
                    link <- coef.grid[label2, "(Intercept)"] + coef.grid[label2, D] * data[index, D]
                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- data[index, a]
                            link <- link + target.Z * coef.grid[label2, a]
                            # if(full.moderate){
                            # 	link <- link + target.Z*coef.grid[label2,paste0(a,".X")]*x
                            # }
                        }
                    }
                    coef.grid.D <- coef.grid[label2, D]
                } else { ## weighted average
                    link.1 <- coef.grid[label1, "(Intercept)"] + coef.grid[label1, D] * data[index, D] +
                        coef.grid[label1, "D.delta.x"] * data[index, D] * (x - X.eval[label1]) +
                        coef.grid[label1, "delta.x"] * (x - X.eval[label1])

                    link.2 <- coef.grid[label2, "(Intercept)"] + coef.grid[label2, D] * data[index, D] +
                        coef.grid[label2, "D.delta.x"] * data[index, D] * (x - X.eval[label2]) +
                        coef.grid[label2, "delta.x"] * (x - X.eval[label2])

                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- data[index, a]
                            link.1 <- link.1 + target.Z * coef.grid[label1, a]
                            link.2 <- link.2 + target.Z * coef.grid[label2, a]
                            if (full.moderate) {
                                link.1 <- link.1 + target.Z * coef.grid[label1, paste0(a, ".delta.x")] * (x - X.eval[label1])
                                link.2 <- link.2 + target.Z * coef.grid[label2, paste0(a, ".delta.x")] * (x - X.eval[label2])
                            }
                        }
                    }

                    coef.grid.D.1 <- coef.grid[label1, D] + coef.grid[label1, "D.delta.x"] * (x - X.eval[label1])
                    coef.grid.D.2 <- coef.grid[label2, D] + coef.grid[label2, "D.delta.x"] * (x - X.eval[label2])

                    link <- (link.1 * d2 + link.2 * d1) / (d1 + d2)
                    coef.grid.D <- (coef.grid.D.1 * d2 + coef.grid.D.2 * d1) / (d1 + d2)
                }
                if (method == "logit") {
                    ME <- exp(link) / (1 + exp(link))^2 * coef.grid.D
                }
                if (method == "probit") {
                    ME <- coef.grid.D * dnorm(link)
                }
                if (method == "linear") {
                    ME <- coef.grid.D
                }
                if (method == "poisson" | method == "nbinom") {
                    ME <- exp(link) * coef.grid.D
                }
                names(ME) <- NULL
                return(ME)
            }
        }

        # Delta-method standard error of the average effect. The average uses the
        # local fits at every evaluation point, and those fits share
        # observations, so their estimates are correlated. Each observation's
        # contributions are summed over all the local fits before squaring.
        gen.ATE.sd <- function() {
            if (!isTRUE(CI) || vartype != "delta") {
                return(NA_real_)
            }
            tdata <- if (treat.type == "discrete") sub.data else data
            nt <- nrow(tdata)
            w.avg <- weights / sum(weights)
            p <- ncol(coef.grid) - 1
            coef.names <- colnames(coef.grid)[-1]
            D.name <- if (treat.type == "discrete") paste0("D.", char) else D
            DX.name <- if (treat.type == "discrete") paste0("D.delta.x.", char) else "D.delta.x"

            # the two nearest evaluation points and their interpolation weights
            near <- vapply(tdata[, X], function(x) {
                dist <- abs(X.eval - x)
                l1 <- which.min(dist)
                d1 <- dist[l1]
                dist[l1] <- Inf
                l2 <- which.min(dist)
                c(l1, l2, if (d1 == 0) c(1, 0) else c(dist[l2], d1) / (d1 + dist[l2]))
            }, numeric(4))
            label <- list(near[1, ], near[2, ])
            share <- list(near[3, ], near[4, ])

            # derivative of the link with respect to the local coefficients
            design <- function(m, d.value, slope = FALSE) {
                dx <- tdata[, X] - X.eval[label[[m]]]
                out <- matrix(0, nt, p, dimnames = list(NULL, coef.names))
                if (!slope) {
                    if ("(Intercept)" %in% coef.names) out[, "(Intercept)"] <- 1
                    if ("delta.x" %in% coef.names) out[, "delta.x"] <- dx
                    for (a in Z) {
                        out[, a] <- tdata[, a]
                        if (full.moderate) out[, paste0(a, ".delta.x")] <- tdata[, a] * dx
                    }
                }
                out[, D.name] <- d.value
                out[, DX.name] <- d.value * dx
                out * share[[m]]
            }
            linear.index <- function(R) {
                rowSums(R[[1]] * coef.grid[label[[1]], coef.names, drop = FALSE]) +
                    rowSums(R[[2]] * coef.grid[label[[2]], coef.names, drop = FALSE])
            }
            mean.d1 <- function(l) switch(method,
                linear = rep(1, length(l)), logit = stats::dlogis(l),
                probit = dnorm(l), exp(l)
            )
            mean.d2 <- function(l) switch(method,
                linear = rep(0, length(l)), logit = stats::dlogis(l) * (1 - 2 * stats::plogis(l)),
                probit = -l * dnorm(l), exp(l)
            )

            if (treat.type == "discrete") {
                R1 <- lapply(1:2, design, d.value = 1)
                R0 <- lapply(1:2, design, d.value = 0)
                h1 <- mean.d1(linear.index(R1))
                h0 <- mean.d1(linear.index(R0))
                grad <- lapply(1:2, function(m) w.avg * (h1 * R1[[m]] - h0 * R0[[m]]))
            } else {
                R1 <- lapply(1:2, design, d.value = tdata[, D])
                S1 <- lapply(1:2, design, d.value = 1, slope = TRUE)
                link <- linear.index(R1)
                slope <- linear.index(S1)
                grad <- lapply(1:2, function(m) {
                    w.avg * (mean.d2(link) * slope * R1[[m]] + mean.d1(link) * S1[[m]])
                })
            }

            total <- numeric(nrow(data))
            for (j in seq_along(X.eval)) {
                g <- colSums(grad[[1]][label[[1]] == j, , drop = FALSE]) +
                    colSums(grad[[2]][label[[2]] == j, , drop = FALSE])
                if (all(g == 0)) next
                fit <- wls(
                    x = X.eval[j], data = data, bw = bw, weights = data[, "WEIGHTS"],
                    Xdensity = Xdensity, vcov = FALSE, influence = TRUE
                )
                if (is.null(fit$influence)) {
                    return(NA_real_)
                }
                use <- intersect(coef.names, colnames(fit$influence$psi))
                total[fit$influence$rows] <- total[fit$influence$rows] +
                    drop(fit$influence$psi[, use, drop = FALSE] %*% g[use])
            }
            influence.sd(total)
        }

        if (treat.type == "discrete") {
            index.all <- c(1:dim(sub.data)[1])
            TE.all.real <- sapply(index.all, function(x) gen.ATE.sub(x))
            ATE <- weighted.mean(TE.all.real, weights, na.rm = TRUE)
            ATE.sd <- gen.ATE.sd()
            return(list(ATE = ATE, sd = ATE.sd))
        }

        if (treat.type == "continuous") {
            index.all <- c(1:dim(data)[1])
            ME.all.real <- sapply(index.all, function(x) gen.ATE.sub(x))
            names(ME.all.real) <- NULL
            AME <- weighted.mean(ME.all.real, weights, na.rm = TRUE)
            AME.sd <- gen.ATE.sd()
            return(list(AME = AME, sd = AME.sd))
        }
    }

    gen.ATE.boots <- function(data, coef.grid, char = NULL) {
        if (is.null(char)) {
            treat.type <- "continuous"
            weights <- data[, "WEIGHTS"]
        } else {
            treat.type <- "discrete"
            which.index <- which(data[, D] == char)
            sub.data <- data[which.index, ]
            weights <- data[which.index, "WEIGHTS"]
        }

        gen.ATE.sub <- function(index) {
            if (treat.type == "discrete") {
                x <- sub.data[index, X]
                Xnew <- abs(X.eval - x)
                d1 <- min(Xnew)
                label1 <- which.min(Xnew)
                Xnew[label1] <- Inf
                d2 <- min(Xnew)
                label2 <- which.min(Xnew)
                if (d1 == 0) {
                    link.1 <- coef.grid[label1, "(Intercept)"] + coef.grid[label1, paste0("D.", char)]
                    link.0 <- coef.grid[label1, "(Intercept)"] + 0
                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- sub.data[index, a]
                            link.1 <- link.1 + target.Z * coef.grid[label1, a]
                            link.0 <- link.0 + target.Z * coef.grid[label1, a]
                            # if(full.moderate){
                            # 	link.1 <- link.1 + target.Z*coef.grid[label1,paste0(a,".X")]*x
                            # 	link.0 <- link.0 + target.Z*coef.grid[label1,paste0(a,".X")]*x
                            # }
                        }
                    }
                } else if (d2 == 0) {
                    link.1 <- coef.grid[label2, "(Intercept)"] + coef.grid[label2, paste0("D.", char)]
                    link.0 <- coef.grid[label2, "(Intercept)"] + 0
                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- sub.data[index, a]
                            link.1 <- link.1 + target.Z * coef.grid[label2, a]
                            link.0 <- link.0 + target.Z * coef.grid[label2, a]
                            # if(full.moderate){
                            # 	link.1 <- link.1 + target.Z*coef.grid[label2,paste0(a,".X")]*x
                            # 	link.0 <- link.0 + target.Z*coef.grid[label2,paste0(a,".X")]*x
                            # }
                        }
                    }
                } else { ## weighted average
                    link.1.1 <- coef.grid[label1, "(Intercept)"] + coef.grid[label1, paste0("D.", char)] +
                        (coef.grid[label1, paste0("D.delta.x.", char)] + coef.grid[label1, "delta.x"]) * (x - X.eval[label1])
                    link.1.2 <- coef.grid[label2, "(Intercept)"] + coef.grid[label2, paste0("D.", char)] +
                        (coef.grid[label2, paste0("D.delta.x.", char)] + coef.grid[label2, "delta.x"]) * (x - X.eval[label2])
                    link.0.1 <- coef.grid[label1, "(Intercept)"] + coef.grid[label1, "delta.x"] * (x - X.eval[label1])
                    link.0.2 <- coef.grid[label2, "(Intercept)"] + coef.grid[label2, "delta.x"] * (x - X.eval[label2])
                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- sub.data[index, a]
                            link.1.1 <- link.1.1 + target.Z * coef.grid[label1, a]
                            link.1.2 <- link.1.2 + target.Z * coef.grid[label2, a]
                            link.0.1 <- link.0.1 + target.Z * coef.grid[label1, a]
                            link.0.2 <- link.0.2 + target.Z * coef.grid[label2, a]
                            if (full.moderate) {
                                link.1.1 <- link.1.1 + target.Z * coef.grid[label1, paste0(a, ".delta.x")] * (x - X.eval[label1])
                                link.1.2 <- link.1.2 + target.Z * coef.grid[label2, paste0(a, ".delta.x")] * (x - X.eval[label2])
                                link.0.1 <- link.0.1 + target.Z * coef.grid[label1, paste0(a, ".delta.x")] * (x - X.eval[label1])
                                link.0.2 <- link.0.2 + target.Z * coef.grid[label2, paste0(a, ".delta.x")] * (x - X.eval[label2])
                            }
                        }
                    }
                    link.1 <- c((link.1.1 * d2 + link.1.2 * d1) / (d1 + d2))
                    link.0 <- c((link.0.1 * d2 + link.0.2 * d1) / (d1 + d2))
                }

                if (method == "linear") {
                    TE <- link.1 - link.0
                }
                if (method == "logit") {
                    E.prob.1 <- exp(link.1) / (1 + exp(link.1))
                    E.prob.0 <- exp(link.0) / (1 + exp(link.0))
                    TE <- E.prob.1 - E.prob.0
                }
                if (method == "probit") {
                    E.prob.1 <- pnorm(link.1, 0, 1)
                    E.prob.0 <- pnorm(link.0, 0, 1)
                    TE <- E.prob.1 - E.prob.0
                }
                if (method == "poisson" | method == "nbinom") {
                    E.y.1 <- exp(link.1)
                    E.y.0 <- exp(link.0)
                    TE <- E.y.1 - E.y.0
                }

                return(TE)
            }

            if (treat.type == "continuous") {
                x <- data[index, X]
                Xnew <- abs(X.eval - x)
                d1 <- min(Xnew)
                label1 <- which.min(Xnew)
                Xnew[label1] <- Inf
                d2 <- min(Xnew)
                label2 <- which.min(Xnew)

                if (d1 == 0) {
                    link <- coef.grid[label1, "(Intercept)"] + coef.grid[label1, D] * data[index, D]
                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- data[index, a]
                            link <- link + target.Z * coef.grid[label1, a]
                            # if(full.moderate){
                            # 	link <- link + target.Z*coef.grid[label1,paste0(a,".X")]*x
                            # }
                        }
                    }
                    coef.grid.D <- coef.grid[label1, D]
                } else if (d2 == 0) {
                    link <- coef.grid[label2, "(Intercept)"] + coef.grid[label2, D] * data[index, D]
                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- data[index, a]
                            link <- link + target.Z * coef.grid[label2, a]
                            # if(full.moderate){
                            # 	link <- link + target.Z*coef.grid[label2,paste0(a,".X")]*x
                            # }
                        }
                    }
                    coef.grid.D <- coef.grid[label2, D]
                } else { ## weighted average
                    link.1 <- coef.grid[label1, "(Intercept)"] + coef.grid[label1, D] * data[index, D] +
                        coef.grid[label1, "D.delta.x"] * data[index, D] * (x - X.eval[label1]) +
                        coef.grid[label1, "delta.x"] * (x - X.eval[label1])

                    link.2 <- coef.grid[label2, "(Intercept)"] + coef.grid[label2, D] * data[index, D] +
                        coef.grid[label2, "D.delta.x"] * data[index, D] * (x - X.eval[label2]) +
                        coef.grid[label2, "delta.x"] * (x - X.eval[label2])

                    if (!is.null(Z)) {
                        for (a in Z) {
                            target.Z <- data[index, a]
                            link.1 <- link.1 + target.Z * coef.grid[label1, a]
                            link.2 <- link.2 + target.Z * coef.grid[label2, a]
                            if (full.moderate) {
                                link.1 <- link.1 + target.Z * coef.grid[label1, paste0(a, ".delta.x")] * (x - X.eval[label1])
                                link.2 <- link.2 + target.Z * coef.grid[label2, paste0(a, ".delta.x")] * (x - X.eval[label2])
                            }
                        }
                    }

                    coef.grid.D.1 <- coef.grid[label1, D] + coef.grid[label1, "D.delta.x"] * (x - X.eval[label1])
                    coef.grid.D.2 <- coef.grid[label2, D] + coef.grid[label2, "D.delta.x"] * (x - X.eval[label2])

                    link <- (link.1 * d2 + link.2 * d1) / (d1 + d2)
                    coef.grid.D <- (coef.grid.D.1 * d2 + coef.grid.D.2 * d1) / (d1 + d2)
                }
                if (method == "logit") {
                    ME <- exp(link) / (1 + exp(link))^2 * coef.grid.D
                }
                if (method == "probit") {
                    ME <- coef.grid.D * dnorm(link)
                }
                if (method == "linear") {
                    ME <- coef.grid.D
                }
                if (method == "poisson" | method == "nbinom") {
                    ME <- exp(link) * coef.grid.D
                }
                names(ME) <- NULL
                return(ME)
            }
        }

        if (treat.type == "discrete") {
            index.all <- c(1:dim(sub.data)[1])
            TE.all.real <- sapply(index.all, function(x) gen.ATE.sub(x))
            ATE <- weighted.mean(TE.all.real, weights, na.rm = TRUE)
            return(list(ATE = ATE))
        }

        if (treat.type == "continuous") {
            index.all <- c(1:dim(data)[1])
            ME.all.real <- sapply(index.all, function(x) gen.ATE.sub(x))
            names(ME.all.real) <- NULL
            AME <- weighted.mean(ME.all.real, weights, na.rm = TRUE)
            return(list(AME = AME))
        }
    }


    all.output.noCI <- list()
    if (treat.type == "discrete") {
        for (char in other.treat) {
            gen.TE.output <- gen.kernel.TE(coef.grid = coef.grid, char = char)
            gen.diff.output <- gen.kernel.difference(
                coef.grid = coef.grid,
                diff.values = diff.values,
                diff.fits = diff.fits.main,
                char = char
            )
            gen.ATE.output <- gen.ATE(data = data, coef.grid = coef.grid, model.vcovs = model.vcovs, char = char)

            all.output.noCI[[char]] <- list(
                TE = gen.TE.output,
                diff = gen.diff.output,
                ATE = gen.ATE.output
            )
        }
        gen.TE.output.base <- gen.kernel.TE(coef.grid = coef.grid, char = base, base.flag = TRUE)
    }

    if (treat.type == "continuous") {
        k <- 1
        for (D.ref in D.sample) {
            gen.ME.output <- gen.kernel.TE(coef.grid = coef.grid, D.ref = D.ref)

            gen.diff.output <- gen.kernel.difference(
                coef.grid = coef.grid,
                diff.values = diff.values,
                diff.fits = diff.fits.main,
                D.ref = D.ref
            )
            all.output.noCI[[label.name[k]]] <- list(
                ME = gen.ME.output,
                diff = gen.diff.output
            )
            k <- k + 1
        }

        AME.estimate <- gen.ATE(coef.grid = coef.grid, model.vcovs = model.vcovs, data = data)
        all.output.noCI[["AME"]] <- AME.estimate
    }

    if (CI) {
        if (vartype == "bootstrap") {
            # Part1: Bootstrap
            if (treat.type == "discrete") {
                all.length <- neval * length(other.treat) + # TE
                    neval * length(all.treat) + # pred
                    neval * length(all.treat) + # link
                    length(other.treat) * length(difference.name) + # diff
                    length(other.treat) # ATE
            }

            if (treat.type == "continuous") {
                all.length <- neval * length(label.name) + # ME
                    neval * length(label.name) + # pred
                    neval * length(label.name) + # link
                    length(label.name) * length(difference.name) + 1 # diff&AME
            }

            one.boot <- function() {
                if (is.null(cl)) {
                    smp <- sample(1:n, n, replace = TRUE)
                } else { ## block bootstrap
                    cluster.boot <- sample(clusters, length(clusters), replace = TRUE)
                    smp <- unlist(id.list[match(cluster.boot, clusters)])
                }
                data.boot <- data[smp, ]
                boot.out <- matrix(NA, nrow = all.length, ncol = 0)
                if (treat.type == "discrete") {
                    if (length(unique(data.boot[, D])) != length(unique(data[, D]))) {
                        return(boot.out)
                    }
                }

                if (is.null(weights)) {
                    w.touse <- rep(1, dim(data.boot)[1])
                } else {
                    w.touse <- data.boot[, weights]
                }

                # Xdensity
                suppressWarnings(Xdensity.boot <- density(data.boot[, X], weights = w.touse))
                Xdensity.boot <- .kernel_prepare_density(Xdensity.boot, data.boot[, X], w.touse)
                coef.grid.boot <- c()
                for (x in X.eval) {
                    coef.grid.boot <- rbind(coef.grid.boot, wls(x = x, data = data.boot, bw = bw, weights = w.touse, Xdensity = Xdensity.boot, vcov=FALSE)$result)
                }

                # Part D (bootstrap): fit the diff.values points once per replicate,
                # on this replicate's own sample and density (see the main-sample
                # analogue, diff.fits.main, right after the Part C fit loop). vcov
                # stays at its TRUE default, so a replicate whose variance cannot
                # be estimated is dropped. The replicate's own standard error is
                # not computed: the bootstrap does not use it.
                diff.fits.boot <- NULL
                if (!is.null(diff.values)) {
                    diff.fits.boot <- lapply(diff.values, function(v) wls(x = v, data = data.boot, bw = bw, weights = w.touse, Xdensity = Xdensity.boot))
                }

                boot.one.round <- c()
                if (treat.type == "discrete") {
                    for (char in other.treat) {
                        gen.TE.output <- gen.kernel.TE(coef.grid = coef.grid.boot, char = char)
                        gen.diff.output <- gen.kernel.difference(
                            coef.grid = coef.grid.boot,
                            diff.values = diff.values,
                            diff.fits = diff.fits.boot,
                            char = char
                        )

                        gen.ATE.output <- gen.ATE.boots(coef.grid = coef.grid.boot, data = data.boot, char = char)

                        TE.output <- gen.TE.output$TE
                        names(TE.output) <- rep(paste0("TE.", char), neval)

                        E.pred.output <- gen.TE.output$E.pred
                        names(E.pred.output) <- rep(paste0("pred.", char), neval)
                        E.base.output <- gen.TE.output$E.base

                        link.output <- gen.TE.output$link.1
                        names(link.output) <- rep(paste0("link.", char), neval)
                        link0.output <- gen.TE.output$link.0

                        diff.estimate.output <- c(gen.diff.output$difference)
                        if (!is.null(diff.values)) names(diff.estimate.output) <- rep(paste0("diff.", char), length(difference.name))

                        ATE.estimate <- c(gen.ATE.output$ATE)
                        names(ATE.estimate) <- paste0("ATE.", char)
                        boot.one.round <- c(boot.one.round, TE.output, E.pred.output, link.output, diff.estimate.output, ATE.estimate)
                    }
                    names(E.base.output) <- rep(paste0("pred.", base), neval)
                    boot.one.round <- c(boot.one.round, E.base.output)

                    names(link0.output) <- rep(paste0("link.", base), neval)
                    boot.one.round <- c(boot.one.round, link0.output)
                }

                if (treat.type == "continuous") {
                    k <- 1
                    for (D.ref in D.sample) {
                        gen.kernel.ME.output <- gen.kernel.TE(coef.grid = coef.grid.boot, D.ref = D.ref)
                        ME.output <- gen.kernel.ME.output$ME
                        names(ME.output) <- rep(paste0("ME.", label.name[k]), neval)
                        E.pred.output <- gen.kernel.ME.output$E.pred
                        names(E.pred.output) <- rep(paste0("pred.", label.name[k]), neval)

                        link.output <- gen.kernel.ME.output$link
                        names(link.output) <- rep(paste0("link.", label.name[k]), neval)

                        gen.diff.output <- gen.kernel.difference(
                            coef.grid = coef.grid.boot,
                            diff.values = diff.values,
                            diff.fits = diff.fits.boot,
                            D.ref = D.ref
                        )

                        diff.estimate.output <- c(gen.diff.output$difference)
                        if (!is.null(diff.values)) names(diff.estimate.output) <- rep(paste0("diff.", label.name[k]), length(difference.name))
                        boot.one.round <- c(boot.one.round, ME.output, E.pred.output, link.output, diff.estimate.output)
                        k <- k + 1
                    }
                    AME.estimate <- c(gen.ATE.boots(coef.grid = coef.grid.boot, data = data.boot)$AME)
                    names(AME.estimate) <- c("AME")
                    boot.one.round <- c(boot.one.round, AME.estimate)
                }
                boot.out <- cbind(boot.out, boot.one.round)
                rownames(boot.out) <- names(boot.one.round)
                colnames(boot.out) <- NULL

                return(boot.out)
            }

            if (parallel) {
                maxcores <- parallelly::availableCores()
                cores <- min(maxcores, cores)
                pcfg <- .parallel_config(nboots, cores)
                if (pcfg$use_parallel) {
                  .setup_parallel(cores)
                  on.exit(future::plan(future::sequential), add = TRUE)
                }
                `%op%` <- pcfg$op
                ## message already printed by interflex()

                suppressWarnings(
                    bootout <- progressr::with_progress({
                        p <- progressr::progressor(steps = nboots)
                        foreach(
                            i = 1:nboots, .combine = cbind,
                            .export = c("one.boot", "p"),
                            .packages = c("MASS", "AER"),
                            .inorder = FALSE,
                            .options.future = list(seed = TRUE)
                        ) %op% {
                            output.all <- try(one.boot(), silent = TRUE)
                            p()
                            if ("try-error" %in% class(output.all)) {
                                return(NA)
                            } else {
                                return(output.all)
                            }
                        }
                    }, handlers = .progress_handler("Bootstrap"))
                )
            } else {
                bootout <- matrix(NA, all.length, 0)
                cli::cli_progress_bar("Bootstrap", total = nboots,
                                      clear = TRUE)
                for (i in 1:nboots) {
                    suppressWarnings(tempdata <- try(one.boot(), silent = TRUE))
                    if ("try-error" %in% class(tempdata)) {
                        bootout <- cbind(bootout, NA)
                    } else {
                        bootout <- cbind(bootout, tempdata)
                    }
                    cli::cli_progress_update()
                }
                cli::cli_progress_done()
            }

            te.me.rows <- grepl(if (treat.type == "discrete") "^TE\\." else "^ME\\.", rownames(bootout))
            r <- sum(apply(bootout, 2, function(col) !all(is.na(col)) && any(is.na(col[te.me.rows]))))
            if (r > 0) {
                warning(sprintf(
                    "In %d of %d bootstrap replicates the local fit was not usable at one or more evaluation points; those replicate values are NA and are left out of the bootstrap standard errors and confidence intervals at those points.",
                    r, ncol(bootout)
                ), call. = FALSE)
            }

            if (treat.type == "discrete") {
                TE.output.all.list <- list()
                pred.output.all.list <- list()
                diff.output.all.list <- list()
                TE.vcov.list <- list()
                ATE.output.list <- list()
                link.output.all.list <- list()
                for (char in other.treat) {
                    gen.general.TE.output <- all.output.noCI[[char]]$TE
                    TE.output <- gen.general.TE.output$TE
                    E.pred.output <- gen.general.TE.output$E.pred
                    E.base.output <- gen.general.TE.output$E.base
                    link.output <- gen.general.TE.output$link.1
                    link0.output <- gen.general.TE.output$link.0
                    diff.estimate.output <- all.output.noCI[[char]]$diff$difference
                    ATE.estimate <- all.output.noCI[[char]]$ATE$ATE

                    TE.boot.matrix <- bootout[rownames(bootout) == paste0("TE.", char), ]
                    pred.boot.matrix <- bootout[rownames(bootout) == paste0("pred.", char), ]
                    base.boot.matrix <- bootout[rownames(bootout) == paste0("pred.", base), ]
                    link.boot.matrix <- bootout[rownames(bootout) == paste0("link.", char), ]
                    link0.boot.matrix <- bootout[rownames(bootout) == paste0("link.", base), ]
                    diff.boot.matrix <- bootout[rownames(bootout) == paste0("diff.", char), ]
                    ATE.boot.matrix <- matrix(bootout[rownames(bootout) == paste0("ATE.", char), ], nrow = 1)

                    if (length(diff.values) == 2) {
                        diff.boot.matrix <- matrix(diff.boot.matrix, nrow = 1)
                    }
                    if (length(diff.values) == 3) {
                        diff.boot.matrix <- as.matrix(diff.boot.matrix)
                    }
                    if (is.null(diff.values)) { # nothing to compare: one row of NA, as with "delta"
                        diff.estimate.output <- NA_real_
                        diff.boot.matrix <- matrix(NA_real_, 1, 1)
                    }

                    TE.boot.sd <- apply(TE.boot.matrix, 1, sd, na.rm = TRUE)
                    pred.boot.sd <- apply(pred.boot.matrix, 1, sd, na.rm = TRUE)
                    base.boot.sd <- apply(base.boot.matrix, 1, sd, na.rm = TRUE)
                    link.boot.sd <- apply(link.boot.matrix, 1, sd, na.rm = TRUE)
                    link0.boot.sd <- apply(link0.boot.matrix, 1, sd, na.rm = TRUE)
                    diff.boot.sd <- apply(diff.boot.matrix, 1, sd, na.rm = TRUE)
                    ATE.boot.sd <- apply(ATE.boot.matrix, 1, sd, na.rm = TRUE)

                    TE.boot.CI <- t(apply(TE.boot.matrix, 1, quantile, c(0.025, 0.975), na.rm = TRUE))
                    pred.boot.CI <- t(apply(pred.boot.matrix, 1, quantile, c(0.025, 0.975), na.rm = TRUE))
                    base.boot.CI <- t(apply(base.boot.matrix, 1, quantile, c(0.025, 0.975), na.rm = TRUE))
                    link.boot.CI <- t(apply(link.boot.matrix, 1, quantile, c(0.025, 0.975), na.rm = TRUE))
                    link0.boot.CI <- t(apply(link0.boot.matrix, 1, quantile, c(0.025, 0.975), na.rm = TRUE))
                    diff.boot.CI <- t(apply(diff.boot.matrix, 1, quantile, c(0.025, 0.975), na.rm = TRUE))
                    ATE.boot.CI <- matrix(t(apply(ATE.boot.matrix, 1, quantile, c(0.025, 0.975), na.rm = TRUE)), nrow = 1)

                    TE.boot.uniform.CI <- calculate_boot_uniformCI(TE.boot.matrix, TE.output, 0.05)
                    uniform.coverage <- TE.boot.uniform.CI$coverage
                    TE.boot.uniform.CI <- TE.boot.uniform.CI$Q_j

                    pred.boot.uniform.CI <- calculate_boot_uniformCI(pred.boot.matrix, E.pred.output, 0.05)
                    pred.boot.uniform.CI <- pred.boot.uniform.CI$Q_j

                    link.boot.uniform.CI <- calculate_boot_uniformCI(link.boot.matrix, link.output, 0.05)
                    link.boot.uniform.CI <- link.boot.uniform.CI$Q_j

                    if (length(diff.values) == 2) {
                        diff.boot.CI <- matrix(diff.boot.CI, nrow = 1)
                    }
                    if (length(diff.values) == 3) {
                        diff.boot.CI <- as.matrix(diff.boot.CI)
                    }

                    TE.boot.vcov <- cov(t(TE.boot.matrix), use = "na.or.complete")
                    rownames(TE.boot.vcov) <- NULL
                    colnames(TE.boot.vcov) <- NULL

                    TE.output.all <- cbind(X.eval, TE.output, TE.boot.sd, TE.boot.CI[, 1], TE.boot.CI[, 2], TE.boot.uniform.CI[, 1], TE.boot.uniform.CI[, 2])
                    colnames(TE.output.all) <- c("X", "TE", "sd", "lower CI(95%)", "upper CI(95%)", "lower uniform CI(95%)", "upper uniform CI(95%)")
                    rownames(TE.output.all) <- NULL
                    TE.output.all.list[[other.treat.origin[char]]] <- TE.output.all

                    pred.output.all <- cbind(X.eval, E.pred.output, pred.boot.sd, pred.boot.CI[, 1], pred.boot.CI[, 2], pred.boot.uniform.CI[, 1], pred.boot.uniform.CI[, 2])
                    colnames(pred.output.all) <- c("X", "E(Y)", "sd", "lower CI(95%)", "upper CI(95%)", "lower uniform CI(95%)", "upper uniform CI(95%)")
                    rownames(pred.output.all) <- NULL
                    pred.output.all.list[[other.treat.origin[char]]] <- pred.output.all

                    link.output.all <- cbind(X.eval, link.output, link.boot.sd, link.boot.CI[, 1], link.boot.CI[, 2], link.boot.uniform.CI[, 1], link.boot.uniform.CI[, 2])
                    colnames(link.output.all) <- c("X", "E(Y)", "sd", "lower CI(95%)", "upper CI(95%)", "lower uniform CI(95%)", "upper uniform CI(95%)")
                    rownames(link.output.all) <- NULL
                    link.output.all.list[[other.treat.origin[char]]] <- link.output.all


                    TE.vcov.list[[other.treat.origin[char]]] <- TE.boot.vcov

                    z.value <- diff.estimate.output / diff.boot.sd
                    p.value <- 2 * pnorm(-abs(z.value))
                    diff.output.all <- cbind(
                        diff.estimate.output, diff.boot.sd,
                        z.value, p.value, diff.boot.CI[, 1], diff.boot.CI[, 2]
                    )
                    colnames(diff.output.all) <- c("diff.estimate", "sd", "z-value", "p-value", "lower CI(95%)", "upper CI(95%)")
                    rownames(diff.output.all) <- difference.name
                    diff.output.all.list[[other.treat.origin[char]]] <- diff.output.all

                    ATE.z.value <- ATE.estimate / ATE.boot.sd
                    ATE.p.value <- 2 * pnorm(-abs(ATE.z.value))
                    ATE.output <- c(ATE.estimate, ATE.boot.sd, ATE.z.value, ATE.p.value, ATE.boot.CI[, 1], ATE.boot.CI[, 2])
                    names(ATE.output) <- c("ATE", "sd", "z-value", "p-value", "lower CI(95%)", "upper CI(95%)")
                    ATE.output.list[[other.treat.origin[char]]] <- ATE.output
                }
                # base
                base.boot.uniform.CI <- calculate_boot_uniformCI(base.boot.matrix, E.base.output, 0.05)
                base.boot.uniform.CI <- base.boot.uniform.CI$Q_j

                link0.boot.uniform.CI <- calculate_boot_uniformCI(link0.boot.matrix, link0.output, 0.05)
                link0.boot.uniform.CI <- link0.boot.uniform.CI$Q_j

                # base
                base.output.all <- cbind(X.eval, E.base.output, base.boot.sd, base.boot.CI[, 1], base.boot.CI[, 2], base.boot.uniform.CI[, 1], base.boot.uniform.CI[, 2])
                colnames(base.output.all) <- c("X", "E(Y)", "sd", "lower CI(95%)", "upper CI(95%)", "lower uniform CI(95%)", "upper uniform CI(95%)")
                rownames(base.output.all) <- NULL
                pred.output.all.list[[all.treat.origin[base]]] <- base.output.all

                link0.output.all <- cbind(X.eval, link0.output, link0.boot.sd, link0.boot.CI[, 1], link0.boot.CI[, 2], link0.boot.uniform.CI[, 1], link0.boot.uniform.CI[, 2])
                colnames(link0.output.all) <- c("X", "E(Y)", "sd", "lower CI(95%)", "upper CI(95%)", "lower uniform CI(95%)", "upper uniform CI(95%)")
                rownames(link0.output.all) <- NULL
                link.output.all.list[[all.treat.origin[base]]] <- link0.output.all
            }


            if (treat.type == "continuous") {
                ME.output.all.list <- list()
                pred.output.all.list <- list()
                diff.output.all.list <- list()
                ME.vcov.list <- list()
                link.output.all.list <- list()
                k <- 1
                for (D.ref in D.sample) {
                    label <- label.name[k]
                    gen.general.ME.output <- all.output.noCI[[label]]$ME
                    ME.output <- gen.general.ME.output$ME
                    E.pred.output <- gen.general.ME.output$E.pred
                    link.output <- gen.general.ME.output$link
                    diff.estimate.output <- all.output.noCI[[label]]$diff$difference

                    ME.boot.matrix <- bootout[rownames(bootout) == paste0("ME.", label), ]
                    pred.boot.matrix <- bootout[rownames(bootout) == paste0("pred.", label), ]
                    link.boot.matrix <- bootout[rownames(bootout) == paste0("link.", label), ]
                    diff.boot.matrix <- bootout[rownames(bootout) == paste0("diff.", label), ]
                    if (length(diff.values) == 2) {
                        diff.boot.matrix <- matrix(diff.boot.matrix, nrow = 1)
                    }
                    if (length(diff.values) == 3) {
                        diff.boot.matrix <- as.matrix(diff.boot.matrix)
                    }
                    if (is.null(diff.values)) { # nothing to compare: one row of NA, as with "delta"
                        diff.estimate.output <- NA_real_
                        diff.boot.matrix <- matrix(NA_real_, 1, 1)
                    }

                    ME.boot.vcov <- cov(t(ME.boot.matrix), use = "na.or.complete")
                    rownames(ME.boot.vcov) <- NULL
                    colnames(ME.boot.vcov) <- NULL

                    ME.boot.sd <- apply(ME.boot.matrix, 1, sd, na.rm = TRUE)
                    pred.boot.sd <- apply(pred.boot.matrix, 1, sd, na.rm = TRUE)
                    link.boot.sd <- apply(link.boot.matrix, 1, sd, na.rm = TRUE)
                    diff.boot.sd <- apply(diff.boot.matrix, 1, sd, na.rm = TRUE)

                    ME.boot.CI <- t(apply(ME.boot.matrix, 1, quantile, c(0.025, 0.975), na.rm = TRUE))
                    pred.boot.CI <- t(apply(pred.boot.matrix, 1, quantile, c(0.025, 0.975), na.rm = TRUE))
                    link.boot.CI <- t(apply(link.boot.matrix, 1, quantile, c(0.025, 0.975), na.rm = TRUE))
                    diff.boot.CI <- t(apply(diff.boot.matrix, 1, quantile, c(0.025, 0.975), na.rm = TRUE))

                    ME.boot.uniform.CI <- calculate_boot_uniformCI(ME.boot.matrix, ME.output, 0.05)
                    uniform.coverage <- ME.boot.uniform.CI$coverage
                    ME.boot.uniform.CI <- ME.boot.uniform.CI$Q_j

                    pred.boot.uniform.CI <- calculate_boot_uniformCI(pred.boot.matrix, E.pred.output, 0.05)
                    pred.boot.uniform.CI <- pred.boot.uniform.CI$Q_j

                    link.boot.uniform.CI <- calculate_boot_uniformCI(link.boot.matrix, link.output, 0.05)
                    link.boot.uniform.CI <- link.boot.uniform.CI$Q_j

                    ME.output.all <- cbind(X.eval, ME.output, ME.boot.sd, ME.boot.CI[, 1], ME.boot.CI[, 2], ME.boot.uniform.CI[, 1], ME.boot.uniform.CI[, 2])
                    colnames(ME.output.all) <- c("X", "ME", "sd", "lower CI(95%)", "upper CI(95%)", "lower uniform CI(95%)", "upper uniform CI(95%)")
                    rownames(ME.output.all) <- NULL
                    ME.output.all.list[[label]] <- ME.output.all

                    pred.output.all <- cbind(X.eval, E.pred.output, pred.boot.sd, pred.boot.CI[, 1], pred.boot.CI[, 2], pred.boot.uniform.CI[, 1], pred.boot.uniform.CI[, 2])
                    colnames(pred.output.all) <- c("X", "E(Y)", "sd", "lower CI(95%)", "upper CI(95%)", "lower uniform CI(95%)", "upper uniform CI(95%)")
                    rownames(pred.output.all) <- NULL
                    pred.output.all.list[[label]] <- pred.output.all

                    link.output.all <- cbind(X.eval, link.output, link.boot.sd, link.boot.CI[, 1], link.boot.CI[, 2], link.boot.uniform.CI[, 1], link.boot.uniform.CI[, 2])
                    colnames(link.output.all) <- c("X", "E(Y)", "sd", "lower CI(95%)", "upper CI(95%)", "lower uniform CI(95%)", "upper uniform CI(95%)")
                    rownames(link.output.all) <- NULL
                    link.output.all.list[[label]] <- link.output.all

                    ME.vcov.list[[label]] <- ME.boot.vcov

                    z.value <- diff.estimate.output / diff.boot.sd
                    p.value <- 2 * pnorm(-abs(z.value))
                    diff.output.all <- cbind(
                        diff.estimate.output, diff.boot.sd,
                        z.value, p.value, diff.boot.CI[, 1], diff.boot.CI[, 2]
                    )
                    colnames(diff.output.all) <- c("diff.estimate", "sd", "z-value", "p-value", "lower CI(95%)", "upper CI(95%)")
                    rownames(diff.output.all) <- difference.name
                    diff.output.all.list[[label]] <- diff.output.all

                    k <- k + 1
                }
                AME.estimate <- all.output.noCI$AME$AME
                AME.boot.matrix <- matrix(bootout[rownames(bootout) == "AME", ], nrow = 1)
                AME.boot.sd <- apply(AME.boot.matrix, 1, sd, na.rm = TRUE)
                AME.boot.CI <- matrix(t(apply(AME.boot.matrix, 1, quantile, c(0.025, 0.975), na.rm = TRUE)), nrow = 1)
                AME.z.value <- AME.estimate / AME.boot.sd
                AME.p.value <- 2 * pnorm(-abs(AME.z.value))
                AME.output <- c(AME.estimate, AME.boot.sd, AME.z.value, AME.p.value, AME.boot.CI[, 1], AME.boot.CI[, 2])
                names(AME.output) <- c("AME", "sd", "z-value", "p-value", "lower CI(95%)", "upper CI(95%)")
            }
        }

        if (vartype == "delta") {
            crit <- abs(qt(.025, df = model.dfs))
            if (treat.type == "discrete") {
                all.length <- neval * length(other.treat) + # TE
                    neval * length(all.treat) + # pred
                    neval * length(all.treat) + # link
                    length(other.treat) * length(difference.name) + # diff
                    length(other.treat) # ATE
            }

            if (treat.type == "continuous") {
                all.length <- neval * length(label.name) + # ME
                    neval * length(label.name) + # pred
                    neval * length(label.name) + # link
                    length(label.name) * length(difference.name) + 1 # diff&AME
            }

            if (treat.type == "discrete") {
                TE.output.all.list <- list()
                pred.output.all.list <- list()
                diff.output.all.list <- list()
                TE.vcov.list <- list()
                ATE.output.list <- list()
                link.output.all.list <- list()
                for (char in other.treat) {
                    gen.general.TE.output <- all.output.noCI[[char]]$TE
                    TE.output <- gen.general.TE.output$TE
                    E.pred.output <- gen.general.TE.output$E.pred
                    E.base.output <- gen.general.TE.output$E.base
                    link.output <- gen.general.TE.output$link.1
                    link0.output <- gen.general.TE.output$link.0
                    diff.estimate.output <- all.output.noCI[[char]]$diff
                    ATE.estimate <- all.output.noCI[[char]]$ATE

                    TE.delta.sd <- gen.general.TE.output$TE.sd
                    TE.output.all <- cbind(X.eval, TE.output, TE.delta.sd, TE.output - crit * TE.delta.sd, TE.output + crit * TE.delta.sd)
                    colnames(TE.output.all) <- c("X", "TE", "sd", "lower CI(95%)", "upper CI(95%)")
                    rownames(TE.output.all) <- NULL
                    TE.output.all.list[[other.treat.origin[char]]] <- TE.output.all

                    pred.delta.sd <- gen.general.TE.output$predict.sd
                    pred.output.all <- cbind(X.eval, E.pred.output, pred.delta.sd, E.pred.output - crit * pred.delta.sd, E.pred.output + crit * pred.delta.sd)
                    colnames(pred.output.all) <- c("X", "E(Y)", "sd", "lower CI(95%)", "upper CI(95%)")
                    rownames(pred.output.all) <- NULL
                    pred.output.all.list[[other.treat.origin[char]]] <- pred.output.all

                    link.delta.sd <- gen.general.TE.output$link.sd
                    link.output.all <- cbind(X.eval, link.output, link.delta.sd, link.output - crit * link.delta.sd, link.output + crit * link.delta.sd)
                    colnames(link.output.all) <- c("X", "E(Y)", "sd", "lower CI(95%)", "upper CI(95%)")
                    rownames(link.output.all) <- NULL
                    link.output.all.list[[other.treat.origin[char]]] <- link.output.all

                    TE.vcov.list[[other.treat.origin[char]]] <- NULL

                    diff.estimate.value <- diff.estimate.output$difference
                    diff.delta.sd <- diff.estimate.output$difference.sd

                    z.value <- diff.estimate.value / diff.delta.sd
                    p.value <- 2 * pnorm(-abs(z.value))
                    diff.output.all <- cbind(
                        diff.estimate.value, diff.delta.sd,
                        z.value, p.value, diff.estimate.value - crit[1] * diff.delta.sd, diff.estimate.value + crit[1] * diff.delta.sd
                    )

                    colnames(diff.output.all) <- c("diff.estimate", "sd", "z-value", "p-value", "lower CI(95%)", "upper CI(95%)")
                    rownames(diff.output.all) <- difference.name

                    diff.output.all.list[[other.treat.origin[char]]] <- diff.output.all

                    ATE.estimate.value <- ATE.estimate$ATE
                    ATE.delta.sd <- ATE.estimate$sd
                    ATE.z.value <- ATE.estimate.value / ATE.delta.sd
                    ATE.p.value <- 2 * pnorm(-abs(ATE.z.value))
                    ATE.output <- c(ATE.estimate.value, ATE.delta.sd, ATE.z.value, ATE.p.value, ATE.estimate.value - crit[1] * ATE.delta.sd, ATE.estimate.value + crit[1] * ATE.delta.sd)
                    names(ATE.output) <- c("ATE", "sd", "z-value", "p-value", "lower CI(95%)", "upper CI(95%)")
                    ATE.output.list[[other.treat.origin[char]]] <- ATE.output
                }
                # base
                base.delta.sd <- gen.TE.output.base$predict.sd
                base.output.all <- cbind(X.eval, E.base.output, base.delta.sd, E.base.output - crit * base.delta.sd, E.base.output + crit * base.delta.sd)
                colnames(base.output.all) <- c("X", "E(Y)", "sd", "lower CI(95%)", "upper CI(95%)")
                rownames(base.output.all) <- NULL

                pred.output.all.list[[all.treat.origin[base]]] <- base.output.all

                link0.delta.sd <- gen.TE.output.base$link.sd
                link0.output.all <- cbind(X.eval, link0.output, link0.delta.sd, link0.output - crit * link0.delta.sd, link0.output + crit * link0.delta.sd)
                colnames(link0.output.all) <- c("X", "E(Y)", "sd", "lower CI(95%)", "upper CI(95%)")
                rownames(link0.output.all) <- NULL
                link.output.all.list[[all.treat.origin[base]]] <- link0.output.all
            }


            if (treat.type == "continuous") {
                ME.output.all.list <- list()
                pred.output.all.list <- list()
                diff.output.all.list <- list()
                ME.vcov.list <- list()
                link.output.all.list <- list()
                k <- 1
                for (D.ref in D.sample) {
                    label <- label.name[k]
                    gen.general.ME.output <- all.output.noCI[[label]]$ME
                    ME.output <- gen.general.ME.output$ME
                    E.pred.output <- gen.general.ME.output$E.pred
                    link.output <- gen.general.ME.output$link
                    diff.estimate.output <- all.output.noCI[[label]]$diff

                    ME.delta.sd <- gen.general.ME.output$ME.sd
                    ME.output.all <- cbind(X.eval, ME.output, ME.delta.sd, ME.output - crit * ME.delta.sd, ME.output + crit * ME.delta.sd)
                    colnames(ME.output.all) <- c("X", "ME", "sd", "lower CI(95%)", "upper CI(95%)")
                    rownames(ME.output.all) <- NULL
                    ME.output.all.list[[label]] <- ME.output.all

                    pred.delta.sd <- gen.general.ME.output$predict.sd
                    pred.output.all <- cbind(X.eval, E.pred.output, pred.delta.sd, E.pred.output - crit * pred.delta.sd, E.pred.output + crit * pred.delta.sd)
                    colnames(pred.output.all) <- c("X", "E(Y)", "sd", "lower CI(95%)", "upper CI(95%)")
                    rownames(pred.output.all) <- NULL
                    pred.output.all.list[[label]] <- pred.output.all

                    link.delta.sd <- gen.general.ME.output$link.sd
                    link.output.all <- cbind(X.eval, link.output, link.delta.sd, link.output - crit * link.delta.sd, link.output + crit * link.delta.sd)
                    colnames(link.output.all) <- c("X", "E(Y)", "sd", "lower CI(95%)", "upper CI(95%)")
                    rownames(link.output.all) <- NULL
                    link.output.all.list[[label]] <- link.output.all

                    ME.vcov.list[[label]] <- NULL

                    diff.estimate.value <- diff.estimate.output$difference
                    diff.delta.sd <- diff.estimate.output$difference.sd
                    z.value <- diff.estimate.value / diff.delta.sd
                    p.value <- 2 * pnorm(-abs(z.value))
                    diff.output.all <- cbind(
                        diff.estimate.value, diff.delta.sd,
                        z.value, p.value, diff.estimate.value - crit[1] * diff.delta.sd, diff.estimate.value + crit[1] * diff.delta.sd
                    )
                    colnames(diff.output.all) <- c("diff.estimate", "sd", "z-value", "p-value", "lower CI(95%)", "upper CI(95%)")
                    rownames(diff.output.all) <- difference.name
                    diff.output.all.list[[label]] <- diff.output.all

                    k <- k + 1
                }
                AME.estimate.value <- all.output.noCI$AME$AME
                AME.delta.sd <- all.output.noCI$AME$sd
                AME.z.value <- AME.estimate.value / AME.delta.sd
                AME.p.value <- 2 * pnorm(-abs(AME.z.value))
                AME.output <- c(AME.estimate.value, AME.delta.sd, AME.z.value, AME.p.value, AME.estimate.value - crit[1] * AME.delta.sd, AME.estimate.value + crit[1] * AME.delta.sd)
                names(AME.output) <- c("AME", "sd", "z-value", "p-value", "lower CI(95%)", "upper CI(95%)")
            }
        }
    }

    if (!CI) {
        if (treat.type == "discrete") {
            TE.output.all.list <- list()
            pred.output.all.list <- list()
            diff.output.all.list <- list()
            link.output.all.list <- list()
            TE.vcov.list <- NULL
            ATE.output.list <- list()
            for (char in other.treat) {
                gen.general.TE.output <- all.output.noCI[[char]]$TE
                TE.output <- gen.general.TE.output$TE
                E.pred.output <- gen.general.TE.output$E.pred
                E.base.output <- gen.general.TE.output$E.base
                link.output <- gen.general.TE.output$link.1
                link0.output <- gen.general.TE.output$link.0
                diff.estimate.output <- all.output.noCI[[char]]$diff$difference
                ATE.estimate <- all.output.noCI[[char]]$ATE$ATE

                TE.output.all <- cbind(X.eval, TE.output)
                colnames(TE.output.all) <- c("X", "TE")
                rownames(TE.output.all) <- NULL
                TE.output.all.list[[other.treat.origin[char]]] <- TE.output.all

                pred.output.all <- cbind(X.eval, E.pred.output)
                colnames(pred.output.all) <- c("X", "E(Y)")
                rownames(pred.output.all) <- NULL
                pred.output.all.list[[other.treat.origin[char]]] <- pred.output.all

                link.output.all <- cbind(X.eval, link.output)
                colnames(link.output.all) <- c("X", "E(Y)")
                rownames(link.output.all) <- NULL
                link.output.all.list[[other.treat.origin[char]]] <- link.output.all

                if (!is.null(diff.estimate.output)) {
                    diff.output.all <- cbind(diff.estimate.output)
                    colnames(diff.output.all) <- c("diff.estimate")
                    rownames(diff.output.all) <- difference.name
                    diff.output.all.list[[other.treat.origin[char]]] <- diff.output.all
                }

                ATE.output <- c(ATE.estimate)
                names(ATE.output) <- c("ATE")
                ATE.output.list[[other.treat.origin[char]]] <- ATE.output
            }

            # base
            base.output.all <- cbind(X.eval, E.base.output)
            colnames(base.output.all) <- c("X", "E(Y)")
            rownames(base.output.all) <- NULL
            pred.output.all.list[[all.treat.origin[base]]] <- base.output.all

            link0.output.all <- cbind(X.eval, link0.output)
            colnames(link0.output.all) <- c("X", "E(Y)")
            rownames(link0.output.all) <- NULL
            link.output.all.list[[all.treat.origin[base]]] <- link0.output.all
        }

        if (treat.type == "continuous") {
            ME.output.all.list <- list()
            pred.output.all.list <- list()
            diff.output.all.list <- list()
            ME.vcov.list <- NULL
            link.output.all.list <- list()
            k <- 1
            for (D.ref in D.sample) {
                label <- label.name[k]
                gen.general.ME.output <- all.output.noCI[[label]]$ME
                ME.output <- gen.general.ME.output$ME
                E.pred.output <- gen.general.ME.output$E.pred
                link.output <- gen.general.ME.output$link
                diff.estimate.output <- all.output.noCI[[label]]$diff$difference

                ME.output.all <- cbind(X.eval, ME.output)
                colnames(ME.output.all) <- c("X", "ME")
                rownames(ME.output.all) <- NULL
                ME.output.all.list[[label]] <- ME.output.all

                pred.output.all <- cbind(X.eval, E.pred.output)
                colnames(pred.output.all) <- c("X", "E(Y)")
                rownames(pred.output.all) <- NULL
                pred.output.all.list[[label]] <- pred.output.all

                link.output.all <- cbind(X.eval, link.output)
                colnames(link.output.all) <- c("X", "E(Y)")
                rownames(link.output.all) <- NULL
                link.output.all.list[[label]] <- link.output.all

                if (!is.null(diff.estimate.output)) {
                    diff.output.all <- cbind(diff.estimate.output)
                    colnames(diff.output.all) <- c("diff.estimate")
                    rownames(diff.output.all) <- difference.name
                    diff.output.all.list[[label]] <- diff.output.all
                }

                k <- k + 1
            }
            AME.estimate <- all.output.noCI$AME$AME
            AME.output <- c(AME.estimate)
            names(AME.output) <- c("AME")
        }
    }


    # density or histogram
    dens <- .compute_density(data, X, D, weights, treat.type, all.treat, all.treat.origin)
    de <- dens$de
    treat_den <- dens$treat_den
    hists <- .compute_histograms(data, X, D, weights, treat.type, all.treat, all.treat.origin)
    hist.out <- hists$hist.out
    treat.hist <- hists$treat.hist
    if (treat.type == "continuous") {
        de.co <- de.tr <- NULL
    }

    ## Output
    if (treat.type == "discrete") {
        for (char in other.treat.origin) {
            if (CI) {
                new.diff.est <- as.data.frame(diff.output.all.list[[char]])
                for (i in 1:dim(new.diff.est)[1]) {
                    new.diff.est[i, ] <- sprintf(new.diff.est[i, ], fmt = "%#.3f")
                }
                diff.output.all.list[[char]] <- new.diff.est
                outss <- data.frame(lapply(ATE.output.list[[char]], function(x) t(data.frame(x))))
                colnames(outss) <- c("ATE", "sd", "z-value", "p-value", "lower CI(95%)", "upper CI(95%)")
                rownames(outss) <- c("Average Treatment Effect")
                outss[1, ] <- sprintf(outss[1, ], fmt = "%#.3f")
                ATE.output.list[[char]] <- outss
            }
        }

        final.output <- list(
            diff.info = diff.info,
            treat.info = treat.info,
            bw = bw,
            bw.select = bw.select,
            bw.selection.settings = list(
                cv.balance = cv.balance,
                bw.se.mult = bw.se.mult,
                bw.ess.min = bw.ess.min,
                bw.varD.min = bw.varD.min,
                bw.ess.quantile = bw.ess.quantile,
                bw.cv.bins = bw.cv.bins,
                local.ncoef = local.ncoef
            ),
            support.diagnostics = support.diagnostics,
            CV.output = Error,
            CI = CI,
            est.kernel = TE.output.all.list,
            uniform.coverage = uniform.coverage,
            pred.kernel = pred.output.all.list,
            link.kernel = link.output.all.list,
            diff.estimate = diff.output.all.list,
            vcov.matrix = TE.vcov.list,
            Avg.estimate = ATE.output.list,
            Xlabel = Xlabel,
            Dlabel = Dlabel,
            Ylabel = Ylabel,
            de = de,
            de.tr = treat_den, # density
            hist.out = hist.out,
            count.tr = treat.hist,
            estimator = "kernel",
            use.fe = use_fe
        )
    }

    if (treat.type == "continuous") {
        for (label in label.name) {
            if (CI) {
                new.diff.est <- as.data.frame(diff.output.all.list[[label]])
                for (i in 1:dim(new.diff.est)[1]) {
                    new.diff.est[i, ] <- sprintf(new.diff.est[i, ], fmt = "%#.3f")
                }
                diff.output.all.list[[label]] <- new.diff.est
            }
        }


        if (CI) {
            outss <- data.frame(lapply(AME.output, function(x) t(data.frame(x))))
            colnames(outss) <- c("AME", "sd", "z-value", "p-value", "lower CI(95%)", "upper CI(95%)")
            rownames(outss) <- c("Average Marginal Effect")
            outss[1, ] <- sprintf(outss[1, ], fmt = "%#.3f")
            AME.output <- outss
        }

        final.output <- list(
            diff.info = diff.info,
            treat.info = treat.info,
            bw = bw,
            bw.select = bw.select,
            bw.selection.settings = list(
                cv.balance = cv.balance,
                bw.se.mult = bw.se.mult,
                bw.ess.min = bw.ess.min,
                bw.varD.min = bw.varD.min,
                bw.ess.quantile = bw.ess.quantile,
                bw.cv.bins = bw.cv.bins,
                local.ncoef = local.ncoef
            ),
            support.diagnostics = support.diagnostics,
            CV.output = Error,
            CI = CI,
            est.kernel = ME.output.all.list,
            uniform.coverage = uniform.coverage,
            pred.kernel = pred.output.all.list,
            link.kernel = link.output.all.list,
            diff.estimate = diff.output.all.list,
            vcov.matrix = ME.vcov.list,
            Avg.estimate = AME.output,
            Xlabel = Xlabel,
            Dlabel = Dlabel,
            Ylabel = Ylabel,
            de = de, # density
            de.tr = de.tr,
            hist.out = hist.out,
            count.tr = NULL,
            estimator = "kernel",
            use.fe = use_fe
        )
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

## ---------------------------------------------------------------------------
## Adaptive kernel bandwidth: shared internal helpers.
##
## The local bandwidth at an evaluation point x0 is bw * sqrt(g / f(x0)), where
## f is the pilot density of the moderator and g normalizes it. g is the
## weighted geometric mean of the pilot density AT THE OBSERVATIONS (Abramson's
## rule), not over the whole density() grid: 02b2e7e took g over the grid,
## which can be driven arbitrarily small by empty gaps/long tails in the grid,
## collapsing local bandwidths to near zero and aliasing local-fit coefficients.
## These three helpers are used at every site that builds a density
## (interflex.kernel's main fit, the CV fold, the bootstrap replicate) and at
## every site that turns that density into a local bandwidth (adaptive.bw.at
## and the four wls.* local-fit functions).

## Nearest grid index j(v) = which.min(abs(grid - v)), vectorised. Ties go to
## the smaller (lower) index. NA input gives NA output.
.kernel_nearest_index <- function(grid, v) {
    i <- findInterval(v, grid, all.inside = TRUE)
    j <- ifelse((v - grid[i]) > (grid[i + 1L] - v), i + 1L, i)
    as.integer(j)
}

## Attach adapt.g (g, the weighted geometric mean of the density at the
## observations x with weights w) and adapt.floor (the smallest positive grid
## density value) to a stats::density() object built from (x, w). g is
## NA_real_ when no observation has both a positive weight and a positive
## density; adapt.floor is NA_real_ when the grid has no positive value.
.kernel_prepare_density <- function(dens, x, w) {
    idx <- .kernel_nearest_index(dens$x, x)
    fx <- dens$y[idx]
    usable <- is.finite(w) & w > 0 & is.finite(fx) & fx > 0
    if (any(usable)) {
        w.I <- w[usable]
        w.I <- w.I / max(w.I) # rescaling does not change the weighted mean; avoids overflow
        g <- exp(sum(w.I * log(fx[usable])) / sum(w.I))
    } else {
        g <- NA_real_
    }
    positive.y <- dens$y[is.finite(dens$y) & dens$y > 0]
    dens$adapt.g <- g
    dens$adapt.floor <- if (length(positive.y) > 0) min(positive.y) else NA_real_
    dens
}

## Local bandwidth h(x0) = bw * sqrt(adapt.g / f_eff(x0)), where f_eff(x0) is
## the density at the grid point nearest x0, or dens$adapt.floor when that is
## not finite or not positive (e.g. x0 falls in an empty gap). Returns
## NA_real_ whenever adapt.g is missing/non-finite/<=0, whenever no usable
## floor is available, or whenever the result is not a single finite number
## > 0 (this is what rejects bw <= 0, NA, Inf, or a length != 1 bw).
.kernel_local_bw <- function(x0, bw, dens) {
    g <- dens$adapt.g
    if (is.null(g) || !is.finite(g) || g <= 0) return(NA_real_)
    f0 <- dens$y[.kernel_nearest_index(dens$x, x0)]
    if (!is.finite(f0) || f0 <= 0) {
        f0 <- dens$adapt.floor
    }
    if (is.null(f0) || !is.finite(f0) || f0 <= 0) return(NA_real_)
    h <- bw * sqrt(g / f0)
    if (!(is.numeric(h) && length(h) == 1L && is.finite(h) && h > 0)) return(NA_real_)
    h
}

## A variance matrix is usable only if it exists, has every needed
## coefficient name on both dimensions, and is entirely finite. Shared by the
## variance checks in wls.nofe, wls.iv, wls.fe and wls.iv.fe.
.kernel_vcov_usable <- function(V, needed) {
    if (is.null(V)) return(FALSE)
    if (!all(needed %in% rownames(V)) || !all(needed %in% colnames(V))) return(FALSE)
    isTRUE(all(is.finite(V)))
}

## The leverage threshold above which sandwich's HC2 correction is unstable
## or undefined (1 - sqrt(machine epsilon), i.e. a hat value of essentially 1).
LEVERAGE_MAX <- 1 - sqrt(.Machine$double.eps)

## A kernel curve with at most this many usable evaluation points cannot support
## downstream inference; interflex.kernel() stops instead of returning. Group
## effects (gate = TRUE) have their own, lower limit.
MIN_USABLE_POINTS <- 3L

## This is the codes of "createFolds" in the package caret
"createFolds" <-
    function(y, k = 10, list = TRUE, returnTrain = FALSE) {
        if (class(y)[1] == "Surv") y <- y[, "time"]
        if (is.numeric(y)) {
            ## Group the numeric data based on their magnitudes
            ## and sample within those groups.

            ## When the number of samples is low, we may have
            ## issues further slicing the numeric data into
            ## groups. The number of groups will depend on the
            ## ratio of the number of folds to the sample size.
            ## At most, we will use quantiles. If the sample
            ## is too small, we just do regular unstratified
            ## CV
            cuts <- floor(length(y) / k)
            if (cuts < 2) cuts <- 2
            if (cuts > 5) cuts <- 5
            breaks <- unique(quantile(y, probs = seq(0, 1, length = cuts)))
            y <- cut(y, breaks, include.lowest = TRUE)
        }

        if (k < length(y)) {
            ## reset levels so that the possible levels and
            ## the levels in the vector are the same
            y <- factor(as.character(y))
            numInClass <- table(y)
            foldVector <- vector(mode = "integer", length(y))

            ## For each class, balance the fold allocation as far
            ## as possible, then resample the remainder.
            ## The final assignment of folds is also randomized.
            for (i in 1:length(numInClass)) {
                ## create a vector of integers from 1:k as many times as possible without
                ## going over the number of samples in the class. Note that if the number
                ## of samples in a class is less than k, nothing is produced here.
                min_reps <- numInClass[i] %/% k
                if (min_reps > 0) {
                    spares <- numInClass[i] %% k
                    seqVector <- rep(1:k, min_reps)
                    ## add enough random integers to get  length(seqVector) == numInClass[i]
                    if (spares > 0) seqVector <- c(seqVector, sample(1:k, spares))
                    ## shuffle the integers for fold assignment and assign to this classes's data
                    foldVector[which(y == names(numInClass)[i])] <- sample(seqVector)
                } else {
                    ## Here there are less records in the class than unique folds so
                    ## randomly sprinkle them into folds.
                    foldVector[which(y == names(numInClass)[i])] <- sample(1:k, size = numInClass[i])
                }
            }
        } else {
            foldVector <- seq(along = y)
        }

        if (list) {
            out <- split(seq(along = y), foldVector)
            names(out) <- paste("Fold", gsub(" ", "0", format(seq(along = out))), sep = "")
            if (returnTrain) out <- lapply(out, function(data, y) y[-data], y = seq(along = y))
        } else {
            out <- foldVector
        }
        out
    }

## Influence of each observation on the coefficients of one local fit, scaled so
## that crossprod(psi) is the robust variance reported for that fit: HC2 for the
## regressions without fixed effects, HC1 for the others. Returns NULL when the
## model does not provide what is needed.
.kernel_influence <- function(fit, rows) {
    if (inherits(fit, "fixest")) {
        rows <- rows[fixest::obs(fit)] # feols() drops fixed-effect singletons
    }
    psi <- tryCatch({
        ef <- as.matrix(sandwich::estfun(fit))
        ef %*% as.matrix(sandwich::bread(fit)) / nrow(ef)
    }, error = function(e) NULL)
    if (is.null(psi) || nrow(psi) != length(rows) || !all(is.finite(psi))) {
        return(NULL)
    }
    if (inherits(fit, "glm")) {
        h <- stats::hatvalues(fit)
        psi <- psi / sqrt(1 - h)
    } else if (inherits(fit, "fixest")) {
        V <- stats::vcov(fit, vcov = "hetero")
        colnames(psi) <- colnames(V)
        psi <- psi * sqrt(V[1, 1] / sum(psi[, 1]^2))
    } else {
        psi <- psi * sqrt(nrow(psi) / (nrow(psi) - ncol(psi)))
    }
    if (!all(is.finite(psi))) {
        return(NULL)
    }
    list(rows = rows, psi = psi, fit = fit)
}

## Rescales the influence from .kernel_influence() for clustered standard errors:
## the crossproduct of its sums within clusters is the clustered variance of the
## fit, with the small-sample correction of the linear estimator (vcovCluster()).
.kernel_cluster_influence <- function(influence, cluster) {
    if (is.null(influence)) return(NULL)
    fit <- influence$fit
    psi <- influence$psi
    g <- cluster[influence$rows]
    n <- nrow(psi)
    M <- length(unique(g))
    if (M < 2) return(NULL)
    if (inherits(fit, "fixest")) {
        g.all <- rep(NA, fit$nobs_origin) # vcov() wants one value per row supplied
        g.all[fixest::obs(fit)] <- g
        V <- stats::vcov(fit, cluster = g.all)
        psi <- psi * sqrt(sum(diag(V)) / sum(rowsum(psi, g)^2))
    } else {
        k <- ncol(psi)
        if (inherits(fit, "glm")) {
            psi <- psi * sqrt(1 - stats::hatvalues(fit)) # undo HC2
        } else {
            psi <- psi * sqrt((n - k) / n) # undo HC1
        }
        psi <- psi * sqrt(M / (M - 1) * (n - 1) / (n - k))
    }
    if (!all(is.finite(psi))) return(NULL)
    influence$psi <- psi
    influence
}
