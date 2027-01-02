test_that("Wald conversion recovers correlations and upstream cross-products", {
  set.seed(814)
  N <- 81L
  X <- scale(matrix(rnorm(N * 4), N, 4))
  y <- drop(scale(.8 * X[, 1] - .4 * X[, 3] + rnorm(N)))
  z <- vapply(seq_len(ncol(X)), function(j) {
    coef(summary(stats::lm(y ~ X[, j])))[2, "t value"]
  }, numeric(1))
  converted <- iw_prepare_summary_inputs(z = z, R0 = cor(X), N = N)
  # These references come from the individual-level data, not a second copy
  # of the conversion formula. Compute directly from centered, scaled data.
  sufficient <- list(Xty = drop(crossprod(X, y)), XtX = crossprod(X),
                     yty = sum(y^2))
  expect_equal(converted$v, drop(cor(X, y)), tolerance = 1e-14)
  expect_equal(converted$effective_N * converted$v,
               unname(sufficient$Xty), tolerance = 1e-14)
  expect_equal(converted$effective_N * converted$R0,
               unname(sufficient$XtX), tolerance = 1e-14)
  expect_equal(converted$effective_N, sufficient$yty, tolerance = 1e-14)
  expect_equal(converted$supplied_N, N)

  common <- list(R0 = cor(X), L = 2, lambda_fixed = .001, eta0_fixed = 200)
  from_z <- do.call(susie_iw, c(list(z = z, N = N), common))
  from_v <- do.call(susie_iw, c(list(v = converted$v, N = N - 1), common))
  expect_identical(from_z$alpha, from_v$alpha)
  expect_identical(from_z$sets, from_v$sets)
  expect_identical(from_z$iw$effective_N, as.numeric(N - 1))
  expect_identical(from_z$iw$input, "z")
})
