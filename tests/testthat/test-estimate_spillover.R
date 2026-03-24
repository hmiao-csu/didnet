test_that("estimate_spillover returns correct structure", {
  dat <- generate_test_data()
  ctrl <- which(dat$D == 0)

  res <- estimate_spillover(dat$DY[ctrl], dat$G[ctrl], f_spec = "linear")

  expect_type(res, "list")
  expect_true(is.function(res$f_hat))
  expect_true(is.numeric(res$gamma_hat))
  expect_false(is.na(res$gamma_hat))
  expect_equal(res$K_star, 0)
  expect_true(is.numeric(res$bic))
  expect_equal(length(res$residuals), length(ctrl))
})

test_that("estimate_spillover linear recovers gamma near truth", {
  dat <- generate_test_data(N = 500, seed = 123)
  ctrl <- which(dat$D == 0)

  res <- estimate_spillover(dat$DY[ctrl], dat$G[ctrl], f_spec = "linear")

  # gamma should be within reasonable range of 0.5

  expect_gt(res$gamma_hat, -0.5)
  expect_lt(res$gamma_hat, 2.0)
})

test_that("estimate_spillover f_hat(0) = 0", {
  dat <- generate_test_data()
  ctrl <- which(dat$D == 0)

  res_lin <- estimate_spillover(dat$DY[ctrl], dat$G[ctrl], f_spec = "linear")
  expect_equal(res_lin$f_hat(0), 0)

  res_semi <- estimate_spillover(dat$DY[ctrl], dat$G[ctrl],
                                  f_spec = "semiparametric")
  expect_equal(res_semi$f_hat(0), 0, tolerance = 1e-10)
})

test_that("estimate_spillover semiparametric selects K by BIC", {
  dat <- generate_test_data(N = 300, seed = 77)
  ctrl <- which(dat$D == 0)

  res <- estimate_spillover(dat$DY[ctrl], dat$G[ctrl],
                             f_spec = "semiparametric", K_max = 5)

  expect_true(res$K_star >= 0)
  expect_true(res$K_star <= 5)
  expect_true(is.function(res$f_hat))
})

test_that("estimate_spillover rejects bad inputs", {
  expect_error(estimate_spillover(1:5, 1:3))  # mismatched lengths
  expect_error(estimate_spillover(1:3, 1:3))  # too few observations
})
