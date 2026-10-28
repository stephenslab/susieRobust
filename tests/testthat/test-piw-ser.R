test_that("PIW validates SER after one iteration with fixed or estimated variance", {
  R0 <- toeplitz(.7^(0:5))
  v <- .12 * R0[, 2]
  for (estimate in c(FALSE, TRUE)) {
    for (V in c(0, .2)) {
      args <- list(v = v, R0 = R0, N = 2000, L = 1,
        scaled_prior_variance = V, estimate_prior_variance = estimate,
        prior_weights = c(1, 2, 0, 1, 3, 1),
        lambda_fixed = .01, eta0_fixed = 200)
      expect_no_warning(expect_no_message(
        fit <- do.call(susie_piw, c(args, list(max_iter = 1)))))
      repeated <- do.call(susie_piw, c(args, list(max_iter = 2)))
      expect_true(fit$converged)
      expect_true(fit$scores$rss_converged)
      expect_false(fit$scores$rss_converged_upstream)
      expect_true(fit$scores$ser_posterior_verified)
      expect_identical(fit$scores$rss_convergence_reason, "single_effect_exact")
      expect_true(fit$scores$eligible)
      expect_equal(fit$scores$rss_iterations, 1L)
      expect_true(is.na(fit$scores$rss_last_elbo_change))
      expect_equal(fit$alpha, repeated$alpha)
      expect_equal(fit$mu, repeated$mu)
      expect_equal(fit$mu2, repeated$mu2)
      expect_equal(fit$scores$objective, repeated$scores$objective)
      expect_true(fit$piw$fits[[1]]$converged)
      expect_false(fit$piw$fits[[1]]$rss_converged_upstream)
      expect_true(fit$diagnostics$posterior$candidates$ser_posterior_verified)
      expect_identical(fit$diagnostics$posterior$criterion, "single_effect_exact")
    }
  }
})

test_that("one-iteration SER remains eligible when multi-effect fits do not converge", {
  fit <- suppressWarnings(susie_piw(v = c(.15, -.1, .01, 0, .02),
    R0 = diag(5), N = 2000, L = 1:3, max_iter = 1,
    lambda_fixed = .01, eta0_fixed = 200))
  expect_identical(fit$selected_L, 1L)
  expect_identical(fit$scores$rss_converged, c(TRUE, FALSE, FALSE))
  expect_identical(fit$scores$rss_converged_upstream, rep(FALSE, 3))
  expect_identical(fit$scores$eligible, c(TRUE, FALSE, FALSE))
  expect_identical(fit$scores$rss_convergence_reason,
                   c("single_effect_exact", "rss_elbo", "rss_elbo"))
  expect_true(fit$converged)
  expect_false(fit$diagnostics$all_candidates_converged)
})

test_that("SER handling does not conceal invalid output or parameter failure", {
  args <- list(v = c(.15, -.1, .01, 0, .02), R0 = diag(5),
               N = 2000, L = 1, max_iter = 1)
  original <- fit_rss
  corrupt <- function(f) f
  local_mocked_bindings(fit_rss = function(...) corrupt(original(...)),
                        .package = "susieRobust")
  for (field in c("V", "alpha", "mu", "mu2", "KL", "elbo")) {
    corrupt <- function(f) { f[[field]][1] <- NA_real_; f }
    expect_error(do.call(susie_piw, args), "Invalid single-effect")
  }
  corrupt <- function(f) { f$alpha[] <- 0; f }
  expect_error(do.call(susie_piw, args), "Invalid single-effect")
  corrupt <- function(f) { f$mu[1] <- f$mu[1] + .1; f }
  expect_error(do.call(susie_piw, args), "moments do not match")
  corrupt <- function(f) { warning("prior variance optimizer failed"); f }
  expect_warning(do.call(susie_piw, args), "prior variance optimizer failed")
  corrupt <- function(f) f
  optimize <- aiw_optimize_parameters
  local_mocked_bindings(aiw_optimize_parameters = function(...) {
    result <- optimize(...); result$converged <- FALSE; result
  }, .package = "susieRobust")
  fit <- suppressWarnings(do.call(susie_piw, args))
  expect_true(fit$scores$rss_converged)
  expect_true(fit$scores$eligible)
  expect_false(fit$converged)
  expect_false(fit$diagnostics$optimizer$converged)
})

test_that("PIW defaults to 100 iterations without changing the shared RSS adapter", {
  expect_identical(formals(susie_piw)$max_iter, 100L)
  expect_identical(formals(susie_aiw)$max_iter, 100L)
  expect_identical(formals(fit_rss)$max_iter, 500L)
  fit <- susie_piw(v = c(.15, -.1, .01, 0, .02), R0 = diag(5),
    N = 2000, L = 1, lambda_fixed = .01, eta0_fixed = 200)
  expect_identical(fit$diagnostics$posterior$max_iter, 100L)
})
