#' Pre-Treatment Network (PTN) Estimator
#'
#' Estimates the direct average treatment effect on the treated (ATT) in a
#' difference-in-differences design with network spillovers, using the
#' pre-treatment network estimator of Miao, Wang, and Kokoszka (2026).
#'
#' @param DY Numeric vector (length N): first-differenced outcome
#'   \eqn{\bar{Y}_{i,\mathrm{post}} - \bar{Y}_{i,\mathrm{pre}}}.
#' @param D Integer or logical vector (length N): treatment indicator.
#' @param W N x N numeric matrix: row-normalized pre-treatment network.
#'   Entry \eqn{w_{ij}} is the weight of unit \eqn{j} in unit \eqn{i}'s
#'   neighborhood. Must have \code{diag(W) == 0}.
#' @param f_spec Character: \code{"linear"} for \eqn{f(g) = \gamma g} or
#'   \code{"semiparametric"} for B-spline sieve (default).
#' @param ipw Logical: apply inverse-probability weighting on network
#'   position (default \code{TRUE}). Addresses trend divergence bias (B2).
#' @param ipw_formula Formula for the propensity score model, e.g.,
#'   \code{D ~ degree + eigenvector_centrality}. If \code{NULL} (default),
#'   uses \code{D ~ degree + eigenvector_centrality}, computed from \code{W}.
#' @param ipw_data Optional data frame with covariates for \code{ipw_formula}.
#'   If \code{NULL}, degree and eigenvector centrality are computed from
#'   \code{W}.
#' @param K_max Integer: maximum B-spline knots for sieve (default 8).
#' @param cluster Integer or factor vector (length N): cluster memberships
#'   for cluster-robust inference (e.g., network communities). If \code{NULL},
#'   no cluster adjustment.
#' @param dist_mat N x N matrix of shortest-path distances for network HAC
#'   variance. If \code{NULL}, no HAC adjustment.
#' @param bandwidth HAC bandwidth. If \code{NULL}, set to \code{2 * diameter}.
#' @param alpha Significance level for confidence intervals (default 0.05).
#'
#' @return An object of class \code{"ptn"} with components:
#' \describe{
#'   \item{tau_hat}{Estimated direct ATT.}
#'   \item{se}{Standard error (conservative max of cluster-robust and HAC).}
#'   \item{ci}{Confidence interval (Wald).}
#'   \item{gamma_hat}{Estimated spillover coefficient (linear specification).}
#'   \item{spillover}{Output of \code{\link{estimate_spillover}}.}
#'   \item{tau_did}{Standard DiD estimate (for comparison / bias computation).}
#'   \item{bias}{DiD bias: \code{tau_did - tau_hat}.}
#'   \item{psi}{Influence function values (for variance computation).}
#'   \item{ipw_weights}{IPW weights (if \code{ipw = TRUE}).}
#'   \item{p_hat}{Estimated propensity scores (if \code{ipw = TRUE}).}
#'   \item{G}{Network exposure vector.}
#'   \item{N, N1, N0}{Sample sizes.}
#'   \item{call}{The matched call.}
#' }
#'
#' @details
#' The PTN estimator proceeds in four steps:
#' \enumerate{
#'   \item Estimate the spillover function \eqn{f(g)} from control-unit
#'     first differences via B-spline sieve regression.
#'   \item De-spillover control outcomes:
#'     \eqn{\tilde{Y}_i = Y_i - \hat{f}(G_i)} for controls.
#'   \item (Optional) Estimate propensity scores
#'     \eqn{p(x) = P(D_i = 1 \mid \eta_i)} and compute IPW weights.
#'   \item Compute the weighted DiD on de-spillovered outcomes.
#' }
#'
#' Inference uses the conservative maximum of cluster-robust (if
#' \code{cluster} is provided) and network HAC (if \code{dist_mat} is
#' provided) standard errors. If both are \code{NULL}, uses heteroskedasticity-
#' robust standard errors.
#'
#' @seealso \code{\link{ptn_bootstrap}} for bootstrap inference,
#'   \code{\link{ptn_sensitivity}} for sensitivity analysis.
#'
#' @examples
#' \dontrun{
#' # Simulate a simple example
#' N <- 200; W <- matrix(rbeta(N*N, 2, 5), N, N)
#' diag(W) <- 0; W <- W / rowSums(W)
#' D <- rbinom(N, 1, 0.4)
#' G <- as.numeric(W %*% D)
#' DY <- -1 * D + 0.5 * G + rnorm(N)
#' fit <- ptn_estimate(DY, D, W, f_spec = "linear")
#' print(fit)
#' }
#'
#' @export
ptn_estimate <- function(DY, D, W,
                         f_spec = c("semiparametric", "linear"),
                         ipw = TRUE,
                         ipw_formula = NULL,
                         ipw_data = NULL,
                         K_max = 8L,
                         cluster = NULL,
                         dist_mat = NULL,
                         bandwidth = NULL,
                         alpha = 0.05) {

  cl <- match.call()
  f_spec <- match.arg(f_spec)

  # ── Input validation ──────────────────────────────────────────────────
  D <- as.integer(D)
  N <- length(DY)
  stopifnot(length(D) == N, nrow(W) == N, ncol(W) == N)

  treat <- which(D == 1)
  ctrl  <- which(D == 0)
  N1 <- length(treat)
  N0 <- length(ctrl)
  pi_hat <- N1 / N
  stopifnot(N1 >= 3, N0 >= 10)

  # ── Compute network exposure ──────────────────────────────────────────
  G <- as.numeric(W %*% D)

  # ── Standard DiD (for bias comparison) ────────────────────────────────
  mean_T <- mean(DY[treat])
  mean_C <- mean(DY[ctrl])
  tau_did <- mean_T - mean_C

  # ── Step 1: Estimate spillover function ───────────────────────────────
  sieve <- estimate_spillover(DY[ctrl], G[ctrl], f_spec = f_spec,
                              K_max = K_max)
  f_hat <- sieve$f_hat
  gamma_hat <- sieve$gamma_hat

  # ── Step 2: De-spillover control outcomes ─────────────────────────────
  DY_tilde <- DY
  DY_tilde[ctrl] <- DY[ctrl] - f_hat(G[ctrl])

  # ── Step 3: IPW on network position ───────────────────────────────────
  omega <- rep(1, N)
  p_hat <- rep(pi_hat, N)

  if (ipw) {
    if (is.null(ipw_data)) {
      # Compute degree and eigenvector centrality from W
      A <- (W > 0) * 1
      degree_vec <- rowSums(A)
      degree_norm <- degree_vec / max(max(degree_vec), 1)

      # Power iteration for eigenvector centrality
      ec <- rep(1 / N, N)
      A_sym <- (A + t(A)) / 2
      for (iter in 1:50) {
        ec_new <- A_sym %*% ec
        ec_new <- ec_new / max(max(abs(ec_new)), 1e-12)
        if (max(abs(ec_new - ec)) < 1e-8) break
        ec <- as.numeric(ec_new)
      }
      ec <- as.numeric(ec)
      ec <- ec / max(max(ec), 1e-12)

      ipw_data <- data.frame(
        D = D, degree = degree_norm, ec = ec
      )
      ipw_formula <- D ~ degree + ec
    } else {
      ipw_data$D <- D
      if (is.null(ipw_formula)) {
        # Use all columns except D
        covs <- setdiff(names(ipw_data), "D")
        ipw_formula <- stats::as.formula(
          paste("D ~", paste(covs, collapse = " + "))
        )
      }
    }

    ps_fit <- tryCatch(
      stats::glm(ipw_formula, data = ipw_data,
                 family = stats::binomial(link = "logit")),
      error = function(e) NULL
    )

    if (!is.null(ps_fit)) {
      p_hat <- stats::fitted(ps_fit)
      p_hat <- pmin(pmax(p_hat, 0.05), 0.95)
    }

    omega[ctrl] <- p_hat[ctrl] / (1 - p_hat[ctrl])
    omega[treat] <- 1
  }

  # ── Step 4: Weighted DiD on de-spillovered outcomes ───────────────────
  if (ipw) {
    sum_w <- sum(omega[ctrl])
    mean_C_tilde <- if (sum_w > 1e-12) {
      sum(omega[ctrl] * DY_tilde[ctrl]) / sum_w
    } else {
      mean(DY_tilde[ctrl])
    }
    tau_hat <- mean_T - mean_C_tilde
  } else {
    mean_C_tilde <- mean(DY_tilde[ctrl])
    tau_hat <- mean_T - mean_C_tilde
    sum_w <- N0
  }

  # ── Influence function ────────────────────────────────────────────────
  if (ipw) {
    omega_bar <- sum_w / N0
    psi <- numeric(N)
    psi[treat] <- (DY[treat] - mean_T) / pi_hat
    psi[ctrl]  <- -omega[ctrl] / max(omega_bar, 1e-12) / (1 - pi_hat) *
      (DY_tilde[ctrl] - mean_C_tilde)
    psi[!is.finite(psi)] <- 0
  } else {
    psi <- numeric(N)
    psi[treat] <- (DY[treat] - mean_T) / pi_hat
    psi[ctrl]  <- -(DY_tilde[ctrl] - mean_C_tilde) / (1 - pi_hat)
  }

  # First-step correction (Newey 1994) for linear case
  if (!is.na(gamma_hat)) {
    G_bar_ctrl <- mean(G[ctrl])
    var_G_ctrl <- stats::var(G[ctrl]) * (N0 - 1) / N0
    if (var_G_ctrl > 1e-12) {
      alpha_est <- mean(DY[ctrl]) - gamma_hat * G_bar_ctrl
      resid_ctrl <- DY[ctrl] - alpha_est - gamma_hat * G[ctrl]
      psi_gamma <- numeric(N)
      psi_gamma[ctrl] <- (G[ctrl] - G_bar_ctrl) * resid_ctrl /
        var_G_ctrl / (1 - pi_hat)

      if (ipw && sum_w > 1e-12) {
        G_bar_w <- sum(omega[ctrl] * G[ctrl]) / sum_w
        psi <- psi + G_bar_w * psi_gamma
      } else {
        psi <- psi + G_bar_ctrl * psi_gamma
      }
    }
  }

  # ── Standard error ────────────────────────────────────────────────────
  se <- combined_se(psi, cluster = cluster, dist_mat = dist_mat,
                    bandwidth = bandwidth)

  z <- stats::qnorm(1 - alpha / 2)
  ci <- c(tau_hat - z * se, tau_hat + z * se)
  names(ci) <- c("lower", "upper")

  # ── Output ────────────────────────────────────────────────────────────
  out <- list(
    tau_hat     = tau_hat,
    se          = se,
    ci          = ci,
    gamma_hat   = gamma_hat,
    spillover   = sieve,
    tau_did     = tau_did,
    bias        = tau_did - tau_hat,
    bias_pct    = abs((tau_did - tau_hat) / tau_hat) * 100,
    psi         = psi,
    ipw_weights = omega,
    p_hat       = p_hat,
    G           = G,
    DY          = DY,
    D           = D,
    W           = W,
    N           = N,
    N1          = N1,
    N0          = N0,
    f_spec      = f_spec,
    ipw_used    = ipw,
    alpha       = alpha,
    call        = cl
  )

  class(out) <- "ptn"
  out
}


#' @export
print.ptn <- function(x, digits = 4, ...) {
  cat("Pre-Treatment Network (PTN) Estimator\n")
  cat(sprintf("  N = %d (N1 = %d treated, N0 = %d control)\n",
              x$N, x$N1, x$N0))
  cat(sprintf("  Spillover spec: %s", x$f_spec))
  if (!is.na(x$gamma_hat)) {
    cat(sprintf("  (gamma_hat = %.*f)", digits, x$gamma_hat))
  }
  if (!is.null(x$spillover$K_star) && x$spillover$K_star > 0) {
    cat(sprintf("  (K = %d knots)", x$spillover$K_star))
  }
  cat("\n")
  cat(sprintf("  IPW: %s\n", ifelse(x$ipw_used, "Yes", "No")))
  cat("\n")
  cat(sprintf("  tau_PTN  = %.*f  (SE = %.*f)\n",
              digits, x$tau_hat, digits, x$se))
  cat(sprintf("  tau_DiD  = %.*f\n", digits, x$tau_did))
  cat(sprintf("  Bias     = %.*f  (%.1f%% of |tau_PTN|)\n",
              digits, x$bias, x$bias_pct))
  cat(sprintf("  %d%% CI: [%.*f, %.*f]\n",
              round((1 - x$alpha) * 100), digits, x$ci[1], digits, x$ci[2]))
  invisible(x)
}


#' @export
summary.ptn <- function(object, ...) {
  z <- object$tau_hat / object$se
  p <- 2 * stats::pnorm(-abs(z))

  cat("Pre-Treatment Network (PTN) Estimator\n")
  cat("======================================\n\n")
  cat("Call:\n  ")
  print(object$call)
  cat("\n")

  cat(sprintf("Sample:  N = %d  (N1 = %d,  N0 = %d)\n",
              object$N, object$N1, object$N0))
  cat(sprintf("Spillover:  %s", object$f_spec))
  if (!is.na(object$gamma_hat)) {
    cat(sprintf(",  gamma = %.4f", object$gamma_hat))
  }
  if (object$spillover$K_star > 0) {
    cat(sprintf(",  K = %d knots", object$spillover$K_star))
  }
  cat(sprintf("\nIPW:  %s\n", ifelse(object$ipw_used, "Yes", "No")))
  cat(sprintf("BIC:  %.1f\n\n", object$spillover$bic))

  cat("Results:\n")
  cat(sprintf("  tau_PTN   = %8.4f\n", object$tau_hat))
  cat(sprintf("  SE        = %8.4f\n", object$se))
  cat(sprintf("  z         = %8.2f\n", z))
  cat(sprintf("  p-value   = %8.4f\n", p))
  cat(sprintf("  %d%% CI  = [%.4f, %.4f]\n\n",
              round((1 - object$alpha) * 100),
              object$ci[1], object$ci[2]))

  cat("Comparison with standard DiD:\n")
  cat(sprintf("  tau_DiD   = %8.4f\n", object$tau_did))
  cat(sprintf("  Bias      = %8.4f  (%.1f%% of |tau_PTN|)\n",
              object$bias, object$bias_pct))
  cat(sprintf("  Direction:  DiD %s the effect\n",
              ifelse(object$bias < 0, "OVERSTATES", "UNDERSTATES")))

  invisible(object)
}


#' @export
coef.ptn <- function(object, ...) {
  c(tau_ptn = object$tau_hat, gamma = object$gamma_hat,
    tau_did = object$tau_did)
}


#' @export
confint.ptn <- function(object, parm, level = 0.95, ...) {
  z <- stats::qnorm(1 - (1 - level) / 2)
  ci <- c(object$tau_hat - z * object$se, object$tau_hat + z * object$se)
  m <- matrix(ci, nrow = 1)
  colnames(m) <- c(paste0((1 - level) / 2 * 100, " %"),
                    paste0((1 - (1 - level) / 2) * 100, " %"))
  rownames(m) <- "tau_ptn"
  m
}
