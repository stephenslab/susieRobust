test_that("one call-local spectrum serves all starts, scalar and fixed fits", {
  prepare <- iw_prepare_reference_spectrum
  seen <- list()
  local_mocked_bindings(iw_prepare_reference_spectrum = function(v, R0, ...) {
    seen[[length(seen) + 1L]] <<- list(v = v, R0 = R0)
    prepare(v, R0, ...)
  })
  R0 <- toeplitz(.6^(0:7))
  args <- list(v = .15 * R0[, 2], R0 = R0, N = 2000, L = 2,
               max_iter = 2, track_fit = TRUE)
  fit <- suppressWarnings(do.call(susie_iw, args))
  expect_length(seen, 1L)
  expect_equal(fit$diagnostics$multistart$n_initializations, 4L)
  expect_equal(fit$diagnostics$multistart$history$initial_eta0,
               c(100, 1000, 5000, 10000))
  args$v <- -.1 * R0[, 7]
  args$eta0_init <- 1000
  scalar <- do.call(susie_iw, args)
  expect_length(seen, 2L)
  expect_identical(seen[[2L]]$v, args$v)
  expect_false(identical(seen[[1L]]$v, seen[[2L]]$v))
  expect_equal(scalar$diagnostics$multistart$n_initializations, 1L)
  args$R0 <- diag(8)
  args$eta0_init <- c(100, 1000, 5000, 10000)
  args$eta0_fixed <- 200
  fixed <- do.call(susie_iw, args)
  expect_length(seen, 3L)
  expect_identical(seen[[3L]]$R0, args$R0)
  expect_equal(fixed$diagnostics$multistart$n_initializations, 1L)
  expect_equal(fixed$eta0, 200)
})

test_that("cached and independently decomposed starts have identical public results", {
  core <- iw_fit
  compare_fields <- function(f) {
    h <- f$diagnostics$multistart$history
    h$elapsed_seconds <- NULL
    list(alpha = f$alpha, mu = f$mu, mu2 = f$mu2, V = f$V, pip = f$pip,
         raw_alpha = f$raw_alpha, raw_pip = f$raw_pip,
         eta0 = f$eta0, lambda = f$selected_lambda, sets = f$sets,
         fallback = f$postprocess$fallback_used, converged = f$converged,
         history = h, traces = f$diagnostics$multistart$traces)
  }
  R0 <- toeplitz(.7^(0:11))
  cases <- list(
    list(v = .15 * R0[, 2] - .12 * R0[, 10], R0 = R0),
    list(v = c(.15, rep(.005, 11)), R0 = diag(12)),
    list(z = c(6, rep(.1, 11)), R0 = matrix(1, 12, 12), lambda_fixed = .01))
  for (case in cases) {
    args <- c(case, list(N = 2000, L = 3, max_iter = 60, track_fit = TRUE))
    cached <- suppressWarnings(do.call(susie_iw, args))
    separate <- local({
      local_mocked_bindings(iw_fit = function(...) {
        a <- list(...); a$reference_spectrum <- NULL
        do.call(core, a)
      })
      suppressWarnings(do.call(susie_iw, args))
    })
    expect_identical(compare_fields(cached), compare_fields(separate))
  }
})

test_that("shared decomposition still rejects a non-PSD reference", {
  R0 <- matrix(c(1, .9, .9, .9, 1, -.9, .9, -.9, 1), 3)
  expect_error(susie_iw(v = c(.1, .02, .03), R0 = R0, N = 2000),
               "not positive semidefinite")
})
