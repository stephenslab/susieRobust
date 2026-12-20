test_that("IW lbf matches susie with fixed variance in the known-LD limit", {
  skip_if_not_installed("susieR", "0.16.6")
  withr::local_seed(1)
  # With n = N + 1 standardized observations, X'X = N R0 and var(y) = 1.
  N <- 200
  X <- scale(matrix(rnorm((N + 1) * 10), N + 1, 10))
  y <- drop(scale(X[, 1] + 0.6 * X[, 2] + rnorm(N + 1)))
  reference <- suppressMessages(susieR::susie(
    X, y, L = 4, scaled_prior_variance = 0.2, estimate_prior_variance = FALSE,
    residual_variance = 1, estimate_residual_variance = FALSE, tol = 1e-12
  ))
  fit <- susie_iw(v = drop(crossprod(X, y)) / N, R0 = cor(X), N = N, L = 4,
                  scaled_prior_variance = 0.2, estimate_prior_variance = FALSE,
                  eta0_fixed = 1e10, lambda_fixed = 0, ser_fallback = FALSE,
                  tol = 1e-12)
  expect_true(fit$converged && reference$converged)
  expect_length(fit$lbf, 4L)
  expect_identical(fit$lbf, fit$raw_fit$lbf)
  # Allow for finite eta0, stopping rules and susieR's prior-weight offset.
  expect_lt(max(abs(fit$lbf - reference$lbf)), 1e-5)
})

test_that("IW lbf marginalizes SNPs with their prior weights on the log scale", {
  # A single update with identity working LD and a BF too large to exponentiate.
  N <- 10000
  v <- c(0.5, -0.5, 0.01)
  prior <- c(0.1, 0.2, 0.7)
  V <- 0.2
  effect <- iw_update_effect(rep(0, 3), v, working_matrix = diag(3),
                             working_diagonal = rep(1, 3), N = N,
                             prior_variance = V, inverse_omega_mean = 1,
                             prior_weights = prior)
  # The third SNP has negligible evidence relative to the tied leaders.
  top <- -0.5 * log1p(N * V) + 0.5 * (N * v[1])^2 / (N + 1 / V)
  expect_equal(effect$lbf, top + log(sum(prior[1:2])), tolerance = 1e-12)
  expect_equal(effect$alpha, c(1/3, 2/3, 0), tolerance = 1e-12)
})

test_that("SER fallback reports its own lbf and preserves the IW vector", {
  fit <- susie_iw(v = c(.25, .01, .02, .03), R0 = diag(4), N = 200, L = 3,
                  eta0_fixed = 100, lambda_fixed = .01, min_abs_corr = 1)
  expect_true(fit$postprocess$fallback_used)
  expect_length(fit$lbf, 1L)
  expect_identical(fit$lbf, fit$postprocess$reported_fit$lbf)
  expect_length(fit$raw_fit$lbf, 3L)
  expect_equal(fit$raw_fit$lbf, vapply(fit$raw_fit$effects, `[[`, numeric(1), "lbf"))
})
