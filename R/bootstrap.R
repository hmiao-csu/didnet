#' Pairs Cluster Bootstrap for PTN Estimator
#'
#' Implements the pairs cluster bootstrap (Proposition 8) for the PTN
#' estimator. Resamples clusters (e.g., network communities or fund series)
#' with replacement and re-runs the full two-step procedure on each draw.
#'
#' @param object A fitted \code{"ptn"} object from \code{\link{ptn_estimate}}.
#' @param cluster Integer or factor vector (length N): cluster memberships
#'   for resampling. Required.
#' @param B Integer: number of bootstrap draws (default 999).
#' @param alpha Significance level for percentile CIs (default 0.05).
#' @param verbose Logical: print progress (default \code{TRUE}).
#'
#' @return A list of class \code{"ptn_boot"} with components:
#' \describe{
#'   \item{se_boot}{Bootstrap standard error of \eqn{\hat{\tau}_{\mathrm{PTN}}}.}
#'   \item{ci_boot}{Bootstrap percentile confidence interval.}
#'   \item{tau_boot}{Vector of bootstrap estimates (length \code{B}).}
#'   \item{gamma_boot}{Vector of bootstrap gamma estimates (if linear).}
#'   \item{se_analytical}{Analytical SE from the original fit.}
#'   \item{tau_hat}{Point estimate from the original fit.}
#'   \item{B}{Number of draws.}
#'   \item{n_valid}{Number of successful draws.}
#'   \item{n_fail}{Number of failed draws.}
#'   \item{elapsed}{Elapsed time in seconds.}
#' }
#'
#' @details
#' The bootstrap resamples entire clusters with replacement and re-runs
#' the full PTN pipeline on each draw: (1) re-estimate \eqn{\hat{\gamma}^*}
#' (or \eqn{\hat{f}^*}), (2) de-spillover, (3) re-estimate propensity
#' scores, (4) compute \eqn{\hat{\tau}^*}. This automatically captures
#' the joint estimation uncertainty from the two-step procedure.
#'
#' Percentile confidence intervals are
#' \eqn{[\hat{\tau}^*_{\alpha/2}, \hat{\tau}^*_{1-\alpha/2}]}.
#'
#' @seealso \code{\link{ptn_estimate}}
#'
#' @examples
#' \dontrun{
#' fit <- ptn_estimate(DY, D, W, cluster = community)
#' boot <- ptn_bootstrap(fit, cluster = community, B = 499)
#' print(boot)
#' }
#'
#' @export
ptn_bootstrap <- function(object, cluster, B = 999L, alpha = 0.05,
                          verbose = TRUE) {

  stopifnot(inherits(object, "ptn"))
  N <- object$N
  stopifnot(length(cluster) == N)

  DY <- object$DY
  D  <- object$D
  W  <- object$W
  f_spec  <- object$f_spec
  K_max   <- object$spillover$K_star  # use original K for speed
  if (is.null(K_max) || is.na(K_max)) K_max <- 8L
  K_max <- max(K_max, 1L)  # allow BIC to select at least up to original K

  clusters <- unique(cluster)
  n_clust  <- length(clusters)

  # Pre-compute cluster membership lists
  clust_idx <- lapply(clusters, function(k) which(cluster == k))
  names(clust_idx) <- as.character(clusters)

  tau_boot   <- rep(NA_real_, B)
  gamma_boot <- rep(NA_real_, B)
  n_fail <- 0L

  t0 <- Sys.time()

  for (b in seq_len(B)) {
    # Resample clusters with replacement
    boot_clust <- sample(n_clust, n_clust, replace = TRUE)

    # Build resampled index
    idx <- unlist(clust_idx[boot_clust])
    N_b <- length(idx)
    if (N_b < 20) { n_fail <- n_fail + 1L; next }

    DY_b <- DY[idx]
    D_b  <- D[idx]
    W_b  <- W[idx, idx, drop = FALSE]

    # Re-normalize W rows (they may not sum to 1 after subsetting)
    rs <- rowSums(W_b)
    rs[rs == 0] <- 1
    W_b <- W_b / rs

    N1_b <- sum(D_b)
    N0_b <- N_b - N1_b
    if (N1_b < 3 || N0_b < 5) { n_fail <- n_fail + 1L; next }

    res <- tryCatch({
      fit_b <- ptn_estimate(
        DY = DY_b, D = D_b, W = W_b,
        f_spec = f_spec, ipw = object$ipw_used,
        K_max = K_max, cluster = NULL, dist_mat = NULL
      )
      list(tau = fit_b$tau_hat, gamma = fit_b$gamma_hat)
    }, error = function(e) NULL)

    if (is.null(res)) {
      n_fail <- n_fail + 1L
    } else {
      tau_boot[b]   <- res$tau
      gamma_boot[b] <- res$gamma
    }

    if (verbose && (b %% 100 == 0 || b == 1)) {
      elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      rate <- b / elapsed
      eta <- (B - b) / rate
      cat(sprintf("  b = %4d / %d  (%.1f s elapsed, ~%.0f s remaining)\n",
                  b, B, elapsed, eta))
    }
  }

  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  tau_valid   <- tau_boot[!is.na(tau_boot)]
  gamma_valid <- gamma_boot[!is.na(gamma_boot)]
  n_valid <- length(tau_valid)

  se_boot <- stats::sd(tau_valid)
  ci_boot <- stats::quantile(tau_valid, probs = c(alpha / 2, 1 - alpha / 2))
  names(ci_boot) <- c("lower", "upper")

  if (verbose) {
    cat(sprintf("\n  Bootstrap complete: %.1f sec (%.3f sec/draw)\n",
                elapsed, elapsed / B))
    cat(sprintf("  Valid: %d / %d  (%.1f%% success)\n",
                n_valid, B, 100 * n_valid / B))
    cat(sprintf("  SE (analytical): %.4f\n", object$se))
    cat(sprintf("  SE (bootstrap):  %.4f\n", se_boot))
    cat(sprintf("  95%% CI (boot):  [%.4f, %.4f]\n",
                ci_boot[1], ci_boot[2]))
  }

  out <- list(
    se_boot       = se_boot,
    ci_boot       = ci_boot,
    tau_boot      = tau_valid,
    gamma_boot    = gamma_valid,
    se_analytical = object$se,
    tau_hat       = object$tau_hat,
    B             = B,
    n_valid       = n_valid,
    n_fail        = n_fail,
    alpha         = alpha,
    elapsed       = elapsed
  )

  class(out) <- "ptn_boot"
  out
}


#' @export
print.ptn_boot <- function(x, digits = 4, ...) {
  cat("Pairs Cluster Bootstrap for PTN Estimator\n")
  cat(sprintf("  B = %d draws (%d valid, %d failed)\n",
              x$B, x$n_valid, x$n_fail))
  cat(sprintf("  Elapsed: %.1f seconds\n\n", x$elapsed))
  cat(sprintf("  tau_PTN        = %.*f\n", digits, x$tau_hat))
  cat(sprintf("  SE (analytical)= %.*f\n", digits, x$se_analytical))
  cat(sprintf("  SE (bootstrap) = %.*f\n", digits, x$se_boot))
  cat(sprintf("  %d%% CI (boot) = [%.*f, %.*f]\n",
              round((1 - x$alpha) * 100),
              digits, x$ci_boot[1], digits, x$ci_boot[2]))
  invisible(x)
}
