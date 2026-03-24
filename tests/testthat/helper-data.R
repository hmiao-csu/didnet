# Helper function to generate test data
# Used across multiple test files

generate_test_data <- function(N = 200, K = 10, tau0 = -1.0, gamma = 0.5,
                               p_in = 0.3, p_out = 0.02, seed = 42) {
  set.seed(seed)

  sizes <- rep(N / K, K)
  community <- rep(1:K, each = N / K)

  # Stochastic block model
  A <- matrix(0, N, N)
  for (i in 1:(N - 1)) {
    for (j in (i + 1):N) {
      p <- ifelse(community[i] == community[j], p_in, p_out)
      A[i, j] <- A[j, i] <- rbinom(1, 1, p)
    }
  }

  # Row-normalized weighted network
  W <- A * matrix(rbeta(N * N, 2, 5), N, N)
  diag(W) <- 0
  W[A == 0] <- 0
  rs <- rowSums(W)
  rs[rs == 0] <- 1
  W <- W / rs

  # Treatment correlated with community
  degree <- rowSums(A)
  treat_prob <- plogis(-1.5 + 1.5 * (community <= K / 3) +
                         0.3 * degree / max(degree))
  D <- rbinom(N, 1, treat_prob)

  # Ensure sufficient treated and control
  while (sum(D) < 0.15 * N || sum(D) > 0.85 * N) {
    D <- rbinom(N, 1, treat_prob)
  }

  G <- as.numeric(W %*% D)

  # Outcome with linear spillovers
  DY <- tau0 * D + gamma * G + rnorm(N, sd = 0.5)

  # Shortest-path distances
  dist_mat <- matrix(N, N, N)
  dist_mat[A == 1] <- 1
  diag(dist_mat) <- 0
  # Simple 2-hop approximation for tests (full BFS too slow here)
  A2 <- A %*% A
  dist_mat[A2 > 0 & dist_mat > 1] <- 2

  list(
    N = N, K = K, DY = DY, D = D, W = W, G = G,
    community = community, dist_mat = dist_mat, A = A,
    tau0 = tau0, gamma = gamma, degree = degree
  )
}
