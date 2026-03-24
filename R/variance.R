#' Network HAC Variance Estimator
#'
#' Computes the network HAC variance using a Bartlett kernel, as in
#' Proposition 6 of Miao, Wang, and Kokoszka (2026).
#'
#' @param psi Numeric vector of influence function values (length N).
#' @param dist_mat N x N matrix of shortest-path distances in the network.
#' @param bandwidth Kernel bandwidth (positive integer). If \code{NULL},
#'   computed as \code{2 * diameter} of the network.
#'
#' @return Scalar: estimated variance \eqn{\hat{V}_{\mathrm{HAC}} / N}.
#'
#' @details
#' The estimator is
#' \deqn{\hat{V}_{\mathrm{HAC}} = \frac{1}{N} \sum_{i,j} \psi_i \psi_j
#'   \kappa(d_{ij} / b_N)}
#' where \eqn{\kappa(x) = \max(1 - |x|, 0)} is the Bartlett kernel and
#' \eqn{d_{ij}} is the shortest-path distance between units \eqn{i} and
#' \eqn{j}.
#'
#' @export
network_hac_variance <- function(psi, dist_mat, bandwidth = NULL) {
  N <- length(psi)
  stopifnot(nrow(dist_mat) == N, ncol(dist_mat) == N)

  if (is.null(bandwidth)) {
    finite_d <- dist_mat[dist_mat > 0 & is.finite(dist_mat)]
    diameter <- if (length(finite_d) > 0) max(finite_d) else 1
    bandwidth <- max(3L, 2L * as.integer(diameter))
  }

  K_mat <- pmax(1 - dist_mat / bandwidth, 0)
  V <- as.numeric(crossprod(psi, K_mat %*% psi)) / N
  V / N
}


#' Cluster-Robust Variance Estimator
#'
#' Computes the cluster-robust variance, clustering by a grouping variable
#' (e.g., network community).
#'
#' @param psi Numeric vector of influence function values (length N).
#' @param cluster Factor or integer vector of cluster memberships (length N).
#'
#' @return Scalar: estimated variance with small-sample correction.
#'
#' @keywords internal
cluster_variance <- function(psi, cluster) {
  N <- length(psi)
  clusters <- unique(cluster)
  G <- length(clusters)
  cluster_sums <- tapply(psi, cluster, sum)
  correction <- (G / (G - 1)) * ((N - 1) / N)
  correction * sum(cluster_sums^2) / N / N
}


#' Combined Inference: Conservative Max of Cluster and HAC
#'
#' Returns the standard error from the larger of cluster-robust and
#' network HAC variance estimates.
#'
#' @param psi Influence function values.
#' @param cluster Cluster memberships.
#' @param dist_mat Network distance matrix.
#' @param bandwidth HAC bandwidth (optional).
#'
#' @return Scalar: standard error.
#'
#' @keywords internal
combined_se <- function(psi, cluster = NULL, dist_mat = NULL,
                        bandwidth = NULL) {
  ses <- c()

  if (!is.null(cluster)) {
    ses <- c(ses, sqrt(cluster_variance(psi, cluster)))
  }
  if (!is.null(dist_mat)) {
    ses <- c(ses, sqrt(network_hac_variance(psi, dist_mat, bandwidth)))
  }

  if (length(ses) == 0) {
    # Fallback: HC0
    return(stats::sd(psi) / sqrt(length(psi)))
  }

  max(ses)
}
