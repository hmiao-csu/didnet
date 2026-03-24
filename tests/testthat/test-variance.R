test_that("network_hac_variance returns positive scalar", {
  N <- 50
  psi <- rnorm(N)
  dist_mat <- matrix(abs(outer(1:N, 1:N, "-")), N, N)

  v <- network_hac_variance(psi, dist_mat, bandwidth = 10)

  expect_true(is.numeric(v))
  expect_length(v, 1)
  expect_gt(v, 0)
})

test_that("network_hac_variance auto-computes bandwidth", {
  N <- 50
  psi <- rnorm(N)
  dist_mat <- matrix(abs(outer(1:N, 1:N, "-")), N, N)

  # Should not error with NULL bandwidth
  v <- network_hac_variance(psi, dist_mat, bandwidth = NULL)
  expect_gt(v, 0)
})

test_that("cluster_variance returns positive scalar", {
  N <- 100
  psi <- rnorm(N)
  cluster <- rep(1:10, each = 10)

  v <- didnet:::cluster_variance(psi, cluster)

  expect_true(is.numeric(v))
  expect_length(v, 1)
  expect_gt(v, 0)
})

test_that("combined_se takes max", {
  dat <- generate_test_data(N = 100, K = 5)
  psi <- rnorm(dat$N)

  se_cl  <- sqrt(didnet:::cluster_variance(psi, dat$community))
  se_hac <- sqrt(network_hac_variance(psi, dat$dist_mat))
  se_both <- didnet:::combined_se(psi, cluster = dat$community,
                                   dist_mat = dat$dist_mat)

  expect_equal(se_both, max(se_cl, se_hac))
})

test_that("variance estimators reject wrong dimensions", {
  expect_error(network_hac_variance(1:10, matrix(0, 5, 5)))
  expect_error(network_hac_variance(1:10, matrix(0, 10, 5)))
})
