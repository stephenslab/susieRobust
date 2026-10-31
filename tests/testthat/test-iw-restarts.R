test_that("IW accepts the first converged fresh attempt even at a lower ELBO", {
  args <- list(v = c(.15, .02, -.03), R0 = diag(3), N = 2000, L = 2,
    eta0_init = 10000, eta0_bounds = c(1, 1e8), lambda_init = .01,
    prior_variance = c(.2, .1), max_iter = 2L, tol = 1e-6, track_fit = TRUE)
  template <- do.call(iw_fit, args)
  calls <- list()
  local_mocked_bindings(iw_fit = function(...) {
    calls[[length(calls) + 1L]] <<- list(...)
    fit <- template
    n <- length(calls)
    fit$converged <- n == 2L
    fit$diagnostics$posterior$converged <- n == 2L
    fit$diagnostics$optimizer$converged <- TRUE
    fit$eta0 <- if (n == 1L) 1000 else 200
    fit$lower_bound <- if (n == 1L) 30 else 10
    fit
  })
  fit <- iw_fit_with_restarts(args, TRUE, 5L)
  h <- fit$diagnostics$restart$history
  expect_equal(h$initial_eta0, c(10000, 500))
  expect_equal(h$elbo, c(30, 10))
  expect_true(fit$converged)
  expect_equal(fit$lower_bound, 10)
  expected <- args; expected$eta0_init <- 500
  expect_identical(calls[[2]], expected)
  expect_equal(fit$diagnostics$restart$n_restarts, 1L)
  expect_equal(fit$diagnostics$restart$status, "converged_after_restart")
  expect_length(fit$diagnostics$restart$traces, 2L)
  expect_identical(fit$fit$diagnostics$restart, fit$diagnostics$restart)
})

test_that("IW restart budget counts additional attempts and retains failed status", {
  args <- list(v = c(.15, .02, -.03), R0 = diag(3), N = 2000, L = 2,
    eta0_init = 10000, max_iter = 1L)
  template <- do.call(iw_fit, args)
  calls <- numeric()
  local_mocked_bindings(iw_fit = function(...) {
    a <- list(...); calls <<- c(calls, a$eta0_init)
    fit <- template; fit$converged <- FALSE; fit$eta0 <- 2000
    # Also exercise a stationary ELBO with a failed parameter optimizer.
    fit$diagnostics$posterior$converged <- TRUE
    fit$diagnostics$optimizer$converged <- FALSE
    fit
  })
  fit <- iw_fit_with_restarts(args, TRUE, 3L)
  expect_equal(calls, c(10000, 1000, 500, 250))
  expect_false(fit$converged)
  expect_equal(fit$diagnostics$restart$status, "exhausted")
  expect_equal(fit$diagnostics$restart$n_restarts, 3L)
  expect_equal(fit$diagnostics$restart$total_iterations, 4L)
  expect_null(fit$diagnostics$restart$traces)
})

test_that("IW single attempts, fixed eta0 and the lower bound are respected", {
  args <- list(v = c(.15, .02, -.03), R0 = diag(3), N = 2000, L = 2,
    eta0_init = 10000, max_iter = 1L)
  original <- do.call(iw_fit, args)
  disabled <- iw_fit_with_restarts(args, FALSE, 5L)
  expect_identical(disabled$alpha, original$alpha)
  expect_identical(disabled$fit$elbo, original$fit$elbo)
  expect_equal(disabled$diagnostics$restart$status, "disabled")
  zero <- iw_fit_with_restarts(args, TRUE, 0L)
  expect_identical(zero$alpha, original$alpha)
  expect_equal(zero$diagnostics$restart$n_restarts, 0)
  fixed <- iw_fit_with_restarts(c(args, list(eta0_fixed = 100)), TRUE, 5L)
  expect_equal(fixed$eta0, 100)
  expect_equal(fixed$diagnostics$restart$status, "eta0_fixed")
  args$eta0_init <- .5; args$eta0_bounds <- c(1, 2)
  floor <- iw_fit_with_restarts(args, TRUE, 5L)
  expect_equal(floor$diagnostics$restart$history$initial_eta0, 1)
  expect_equal(floor$diagnostics$restart$status, "lower_bound_reached")
  expect_equal(floor$diagnostics$restart$n_restarts, 0)
})

test_that("Public IW restart controls are validated and preserve fallback semantics", {
  f <- formals(susie_iw)
  expect_identical(f$restart_on_nonconvergence, TRUE)
  expect_equal(f$max_restarts, 5L)
  expect_equal(f$eta0_init, 10000)
  expect_equal(f$max_iter, 200L)
  args <- list(v = c(.01, .01, .01), R0 = diag(3), N = 2000, L = 1,
               max_iter = 1L)
  for (x in list(NA, 1, "yes")) {
    expect_error(do.call(susie_iw,c(args,list(restart_on_nonconvergence=x))),
                 "restart_on_nonconvergence")
  }
  for (x in list(-1, .5, NA, Inf, "2")) {
    expect_error(do.call(susie_iw,c(args,list(max_restarts=x))), "max_restarts")
  }
  # This deliberately gives the upstream SER only one iteration as well.
  fit <- suppressWarnings(do.call(susie_iw,
    c(args,list(restart_on_nonconvergence=FALSE))))
  expect_false(fit$converged)
  expect_true(fit$diagnostics$fallback$used)
  expect_false(fit$raw_fit$converged)
  expect_equal(fit$diagnostics$restart$n_restarts, 0)
})
