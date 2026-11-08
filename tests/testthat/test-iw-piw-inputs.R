test_that("Wald conversion recovers correlations and upstream cross-products", {
  set.seed(814)
  N <- 81L
  X <- scale(matrix(rnorm(N * 4), N, 4))
  y <- drop(scale(.8 * X[, 1] - .4 * X[, 3] + rnorm(N)))
  z <- vapply(seq_len(ncol(X)), function(j) {
    coef(summary(stats::lm(y ~ X[, j])))[2, "t value"]
  }, numeric(1))
  converted <- iw_piw_prepare_summary_inputs(z = z, R0 = cor(X), N = N)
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

  for (fitter in list(susie_iw, susie_piw)) {
    common <- list(R0 = cor(X), L = 2, lambda_fixed = .001, eta0_fixed = 200)
    from_z <- do.call(fitter, c(list(z = z, N = N), common))
    from_v <- do.call(fitter, c(list(v = converted$v, N = N - 1), common))
    expect_identical(from_z$alpha, from_v$alpha)
    expect_identical(from_z$sets, from_v$sets)
    metadata <- if (inherits(from_z, "susie_iw")) from_z$iw else from_z
    expect_identical(metadata$effective_N, as.numeric(N - 1))
    expect_identical(metadata$input, "z")
  }
})

test_that("real RSS zero prior variances are excluded from PIW active support", {
  fit <- susie_piw(z = rep(0, 10), R0 = diag(10), N = 2000, L = 1:3,
                   lambda_fixed = .001, eta0_fixed = 200)
  for (i in seq_along(fit$piw$fits)) {
    rss <- fit$piw$fits[[i]]
    expect_true(rss$converged)
    expect_true(all(rss$V == 0))
    expect_length(fit$piw$configurations[[i]]$gamma, 0)
  }
  expect_equal(fit$scores$zero_variance_components, 1:3)
  expect_equal(fit$scores$active_L, rep(0L, 3))
  expect_equal(fit$scores$active_loglik, rep(0, 3))
  expect_true(all(is.finite(fit$scores$objective)))
  expect_equal(fit$reported_L, 0)
})

test_that("PIW validates shared summary data once before its candidate loop", {
  original <- iw_piw_validate_reference_matrix
  calls <- 0L
  local_mocked_bindings(iw_piw_validate_reference_matrix = function(...) {
    calls <<- calls + 1L
    original(...)
  }, .package = "susieRobust")
  fit <- susie_piw(v = c(.15, -.1, .01, 0, .02), R0 = diag(5), N = 2000, L = 1:3)
  expect_identical(calls, 1L)
  expect_equal(nrow(fit$scores), 3L)
  expect_identical(fit$piw$call, fit$call)
})
