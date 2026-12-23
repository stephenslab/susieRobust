test_that("scalar analytic scores agree with independent differences", {
  set.seed(180)
  p <- 16L
  v <- rnorm(p, sd = .02)
  moments <- list(expected_b_R0_b = .007, expected_b_squared = .009,
                  expected_v_b_squared = 5e-6)
  for (n in c(5, 25)) {
    R <- cor(matrix(rnorm(n * p), n, p))
    s <- iw_prepare_reference_spectrum(v, R)
    target <- function(eta, lambda) iw_profiled_objective(eta, lambda, v, 3000, s, moments)
    for (eta in c(100, 1e5, 1e8)) {
      lambda <- .023
      h <- 1e-5
      fit <- target(eta, lambda)
      numeric_eta <- (target(eta * exp(h), lambda)$objective -
                        target(eta * exp(-h), lambda)$objective) / (2 * h)
      numeric_lambda <- (target(eta, lambda + h * lambda)$objective -
                           target(eta, lambda - h * lambda)$objective) / (2 * h * lambda)
      # The log-eta score approaches zero at large eta. Subtracting two
      # nearly equal objective values limits absolute finite-difference accuracy.
      expect_lt(abs(fit$gradient[1] - numeric_eta), 1e-7)
      expect_equal(fit$gradient[2], numeric_lambda, tolerance = 1e-6)
      expect_identical(fit$inverse_omega_mean, iw_gig_inverse_omega_mean(fit$shape, fit$chi))
    }
  }
})

test_that("scalar LD products switch at half rank and preserve the full spectrum", {
  set.seed(181)
  p <- 24L
  v <- rnorm(p, sd = .025)
  for (rank in c(1L, 7L, 11L, 12L, 24L)) {
    R <- cov2cor(crossprod(matrix(rnorm(rank * p), rank, p)))
    E <- eigen(R, symmetric = TRUE)
    s <- iw_prepare_reference_spectrum(v, R, E)
    expect_equal(s$eigenvalues, pmax(E$values, 0), tolerance = 0)
    expect_identical(is.null(s$low_rank), rank >= p / 2)
    expect_null(s$bins)
    if (is.null(s$low_rank)) next
    expect_equal(s$low_rank$U %*% s$low_rank$weighted_t, R, tolerance = 1e-12)
    fit <- function(spec, ...) iw_fit(v, R, N = 2000, L = 3, max_iter = 12,
                                      reference_spectrum = spec, ...)
    dense <- s
    dense$low_rank <- NULL
    for (settings in list(list(eta0_fixed = 100, lambda_fixed = .04),
                          list(eta0_fixed = 500), list(lambda_fixed = .01), list())) {
      a <- do.call(fit, c(list(s), settings))
      b <- do.call(fit, c(list(dense), settings))
      expect_equal(a$pip, b$pip, tolerance = 1e-7)
      expect_equal(a$lower_bound, b$lower_bound, tolerance = 1e-8)
      expect_identical(a$converged, b$converged)
    }
  }
})

test_that("validation and input preparation run once across scalar starts", {
  prepare <- iw_prepare_inputs
  calls <- 0L
  local_mocked_bindings(iw_prepare_inputs = function(...) {
    calls <<- calls + 1L
    prepare(...)
  })
  R <- toeplitz(.55^(0:11))
  fit <- susie_iw(.15 * R[, 2], R, N = 2000, L = 2, lambda_min = 0,
                  eta0_init = c(1, 1000, 1e6), eta0_bounds = c(10, 1e5))
  expect_identical(calls, 1L)
  expect_equal(fit$diagnostics$multistart$history$initial_eta0, c(10, 1000, 1e5))
  expect_null(fit$iw$bins)
})
