## Uniform (sup-t) confidence band from bootstrap draws: estimate +/- c * SD, where
## the SDs and the critical value c come from the bootstrap covariance matrix,
## using the same rule as the delta-method band (calculate_delta_uniformCI).
## theta_matrix has one row per evaluation point and one column per draw;
## estimate holds the point estimates in the same row order.
## Returns the band (Q_j) and the share of the draws that lie entirely inside it.
calculate_boot_uniformCI <- function(theta_matrix, estimate, alpha = 0.05) {
  estimate <- as.numeric(estimate)
  stopifnot(length(estimate) == nrow(theta_matrix))
  # drop draws with NA
  theta_matrix <- theta_matrix[, colSums(is.na(theta_matrix)) == 0, drop = FALSE]
  if (ncol(theta_matrix) < 2) {
    warning("Too few complete bootstrap draws for a uniform confidence band; it is reported as NA.", call. = FALSE)
    return(list(Q_j = matrix(NA_real_, length(estimate), 2), coverage = NA_real_))
  }

  V <- cov(t(theta_matrix))
  se <- sqrt(diag(V))
  # points where the draws do not vary have a zero-width band
  varies <- se > 0
  crit <- 0
  if (any(varies)) {
    # the critical value is scale-free; correlations avoid badly scaled matrices
    crit <- unname(calculate_delta_uniformCI(cov2cor(V[varies, varies, drop = FALSE]), alpha))
  }

  Q_j <- cbind(estimate - crit * se, estimate + crit * se, deparse.level = 0)
  inside <- theta_matrix >= Q_j[, 1] & theta_matrix <= Q_j[, 2]
  list(Q_j = Q_j, coverage = mean(colSums(!inside) == 0))
}


calculate_delta_uniformCI <- function(Sigma_hat,alpha=0.05,N=2000){
    k <- nrow(Sigma_hat)
    V <- mvrnorm(N, mu = rep(0, k), Sigma = Sigma_hat)
    Sigma_inv_sqrt <- 1/(diag(Sigma_hat)^{0.5})
    max_vals <- apply(V, 1, function(v) {
        max(abs(Sigma_inv_sqrt * v))
    })
    q <- quantile(max_vals,1-alpha)
    return(q)
}