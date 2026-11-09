test_that("IW initialization, moments, and optimization match independent references", {
  reference <- readRDS(test_path("fixtures", "iw-reference.rds"))
  v <- reference$v; R0 <- reference$R0; N <- reference$N; J <- length(v)
  spectrum <- iw_prepare_reference_spectrum(v, R0)
  first <- iw_fit(v, R0, N, L = 3, max_iter = 1,
                          lambda_fixed = reference$lambda, eta0_fixed = reference$eta0)
  expect_equal(first$alpha, reference$alpha, tolerance = 1e-8)
  expect_equal(first$fit$prior_variances, reference$prior_variances, tolerance = 1e-8)
  expect_equal(first$lower_bound, reference$lower_bound, tolerance = 1e-8)
  effects <- first$fit$effects
  posterior_moments <- list(
    expected_b_R0_b = iw_second_moment_matrix(effects, R0),
    expected_b_squared = iw_second_moment_identity(effects),
    expected_v_b_squared = iw_second_moment_along_v(effects, v))
  for (i in seq_len(nrow(reference$blocks))) {
    row <- reference$blocks[i, ]
    R <- (1 - row$lambda) * R0 + row$lambda * diag(J)
    spectral <- iw_reference_summary(spectrum, row$lambda)
    expect_equal(spectral$quadratic_form, drop(crossprod(v, solve(R, v))))
    expect_equal(spectral$log_determinant, as.numeric(determinant(R)$modulus))
    null <- iw_log_null_t(v, N, row$eta0, spectral)
    expect_equal(null, row$null, tolerance = 1e-8)
    chi <- N * (row$eta0 * ((1 - row$lambda) * iw_second_moment_matrix(effects, R0) +
      row$lambda * iw_second_moment_identity(effects)) +
      N * iw_second_moment_along_v(effects, v))
    expect_equal(chi, row$chi, tolerance = 1e-8)
    expect_equal(null + iw_gig_log_integral((row$eta0 + 3) / 2, chi),
                 row$objective, tolerance = 1e-8)
    evaluated <- iw_profiled_objective(row$eta0, row$lambda, v, N,
                                      spectrum, posterior_moments)
    expect_equal(evaluated$objective, row$objective, tolerance = 1e-8)
    expect_equal(evaluated$chi, row$chi, tolerance = 1e-8)
  }
  for (benchmark in reference$benchmarks) {
    bounds <- benchmark$bounds
    optimized <- iw_optimize_parameters(100, mean(bounds), v, R0,
      spectrum, N, effects, c(1, 1e5), bounds[1], bounds[2], optimizer_starts = 5)
    expect_true(optimized$lambda >= bounds[1] && optimized$lambda <= bounds[2])
    expect_true(optimized$eta0 >= 1 && optimized$eta0 <= 1e5)
    expect_gte(optimized$objective, benchmark$objective - 1e-3)
  }
  # Match the finite eta0 domain used by the independent optimizer benchmarks
  # above; this convergence fixture should not depend on a near-infinite fit.
  fit <- iw_fit(v, R0, N, L = 3, max_iter = 500, track_fit = TRUE,
                eta0_bounds = c(1, 1e5))
  expect_true(fit$converged, info = paste(capture.output(str(
    fit$diagnostics[c("posterior", "optimizer")], max.level = 2)), collapse = "\n"))
  expect_true(all(diff(fit$fit$elbo) >= -1e-5))
  expect_true(all(fit$optimization_trace$lambda >= 1e-5 & fit$optimization_trace$lambda <= .2))
})
