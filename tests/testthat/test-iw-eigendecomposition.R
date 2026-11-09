# Compare inferential output only: wall-clock measurements necessarily differ.
iw_eigen_test_result <- function(fit) {
  history <- fit$diagnostics$multistart$history
  history$elapsed_seconds <- NULL
  list(alpha = fit$alpha, mu = fit$mu, mu2 = fit$mu2, V = fit$V,
       pip = fit$pip, sets = fit$sets, raw_alpha = fit$raw_alpha,
       raw_pip = fit$raw_pip, raw_elbo = fit$raw_fit$elbo,
       eta0 = fit$eta0, lambda = fit$selected_lambda, converged = fit$converged,
       fallback = fit$postprocess$fallback_used, history = history,
       trace = fit$iw$optimization_trace,
       R0 = fit$raw_fit$R0, Rbar = fit$raw_fit$Rbar, Rhat = fit$raw_fit$Rhat)
}

test_that("supplied decompositions preserve inference across public fitting paths", {
  R0 <- toeplitz(.7^(0:7))
  cases <- list(
    list(v = .15 * R0[, 2] - .12 * R0[, 7], R0 = R0),
    list(v = -.13 * R0[, 3], R0 = R0, eta0_init = 1000),
    list(z = c(7, rep(.1, 7)), R0 = R0, eta0_fixed = 200),
    list(v = c(.15, rep(.005, 7)), R0 = diag(8)),
    list(z = rep(5, 8), R0 = matrix(1, 8, 8), lambda_fixed = .01),
    list(v = .15 * R0[, 2] - .12 * R0[, 7], R0 = R0,
         return_R = TRUE, purity_matrix = "Rhat", ser_fallback = FALSE))
  for (case in cases) {
    args <- c(case, list(N = 2000, L = 3, max_iter = 60, track_fit = TRUE))
    computed <- suppressWarnings(do.call(susie_iw, args))
    cached <- suppressWarnings(do.call(susie_iw, c(args,
      list(R0_eigen = eigen(case$R0, symmetric = TRUE), check_R0_eigen = TRUE))))
    expect_identical(iw_eigen_test_result(cached), iw_eigen_test_result(computed))
    expect_equal(computed$diagnostics$timing$eigendecomposition_source, "computed")
    expect_equal(cached$diagnostics$timing$eigendecomposition_source, "supplied")
    expect_identical(cached$diagnostics$timing$eigendecomposition_seconds, 0)
  }
})

test_that("one decomposition is shared across starts and none is recomputed when supplied", {
  R0 <- toeplitz(.6^(0:7)); eig <- eigen(R0, symmetric = TRUE)
  compute <- iw_compute_reference_eigen
  calls <- 0L
  local_mocked_bindings(iw_compute_reference_eigen = function(R0) {
    calls <<- calls + 1L; compute(R0)
  })
  args <- list(v = .15 * R0[, 2], R0 = R0, N = 2000, L = 2, max_iter = 2)
  suppressWarnings(do.call(susie_iw, args))
  expect_identical(calls, 1L)
  for (start in list(list(), list(eta0_init = 1000), list(eta0_fixed = 200))) {
    suppressWarnings(do.call(susie_iw, c(args, start,
      list(R0_eigen = eig, check_R0_eigen = TRUE))))
  }
  expect_identical(calls, 1L)
  v2 <- -.12 * R0[, 7]
  a <- iw_prepare_reference_spectrum(args$v, R0, eig)
  b <- iw_prepare_reference_spectrum(v2, R0, eig)
  expect_false(identical(a$projected_v_squared, b$projected_v_squared))
  expect_equal(b$projected_v_squared, as.numeric(crossprod(eig$vectors, v2))^2)
  args$v <- v2
  reused <- suppressWarnings(do.call(susie_iw, c(args, list(R0_eigen = eig))))
  fresh <- suppressWarnings(do.call(susie_iw, args))
  expect_identical(iw_eigen_test_result(reused), iw_eigen_test_result(fresh))
})

test_that("zero and rounding-negative eigenvalues are accepted but singular unshrunk LD is not", {
  R0 <- matrix(1, 4, 4); eig <- eigen(R0, symmetric = TRUE)
  eig$values[2:4] <- 0
  v <- rep(.1, 4)
  expect_equal(iw_prepare_reference_spectrum(v, R0, eig)$eigenvalues, c(4, 0, 0, 0))
  expect_no_error(susie_iw(v, R0, N = 2000, L = 1, R0_eigen = eig,
                          eta0_fixed = 200, lambda_fixed = .01, max_iter = 2))
  expect_error(susie_iw(v, R0, N = 2000, L = 1, R0_eigen = eig,
                       eta0_fixed = 200, lambda_fixed = 0), "Rbar is not positive definite")
  eig$values[4] <- -1e-10
  original_values <- eig$values
  expect_equal(iw_prepare_reference_spectrum(v, R0, eig, check_R0_eigen = TRUE)$eigenvalues,
               c(4, 0, 0, 0))
  expect_identical(eig$values, original_values)
  eig$values[4] <- -.01
  expect_error(iw_prepare_reference_spectrum(v, R0, eig), "not positive semidefinite")
})

test_that("structural validation rejects malformed and truncated eigendecompositions", {
  R0 <- toeplitz(.6^(0:5)); eig <- eigen(R0, symmetric = TRUE); v <- rep(.1, 6)
  invalid <- list(1, list(), list(values = eig$values),
    list(values = eig$values[-1], vectors = eig$vectors),
    list(values = eig$values, vectors = eig$vectors[, -1]),
    list(values = matrix(eig$values, 1), vectors = eig$vectors),
    list(values = rep(NA_real_, 6), vectors = eig$vectors),
    list(values = rep(Inf, 6), vectors = eig$vectors),
    list(values = as.complex(eig$values), vectors = eig$vectors),
    list(values = eig$values, vectors = matrix(NA_real_, 6, 6)),
    list(values = eig$values, vectors = matrix(Inf, 6, 6)),
    list(values = eig$values, vectors = eig$vectors + 0i))
  for (bad in invalid) {
    expect_error(susie_iw(v, R0, N = 2000, R0_eigen = bad), "R0_eigen")
  }
  for (bad in list(NA, 1, "TRUE", logical(), c(TRUE, FALSE))) {
    expect_error(susie_iw(v, R0, N = 2000, check_R0_eigen = bad), "check_R0_eigen")
  }
})

test_that("optional consistency probes detect common mismatches without constraining the basis", {
  R0 <- toeplitz(.6^(0:7)); eig <- eigen(R0, symmetric = TRUE); v <- seq_len(8)/100
  bad <- eig; bad$vectors[1, ] <- -bad$vectors[1, ]
  expect_error(iw_prepare_reference_spectrum(v, R0, bad, TRUE), "consistency checks")
  bad <- eig; bad$vectors[, 1] <- 2 * bad$vectors[, 1]
  expect_error(iw_prepare_reference_spectrum(v, R0, bad, TRUE), "consistency checks")
  expect_error(iw_prepare_reference_spectrum(v, R0, eigen(diag(8)), TRUE), "consistency checks")
  # Reordering eigenpairs and flipping column signs leave the decomposition valid.
  perm <- c(8, 2, 4, 3, 7, 5, 1, 6)
  changed <- list(values = eig$values[perm], vectors = eig$vectors[, perm])
  changed$vectors[, 2] <- -changed$vectors[, 2]
  set.seed(817); rng <- .Random.seed
  a <- iw_prepare_reference_spectrum(v, R0, eig, TRUE)
  b <- iw_prepare_reference_spectrum(v, R0, changed, TRUE)
  expect_identical(.Random.seed, rng)
  expect_equal(iw_reference_summary(a, .01), iw_reference_summary(b, .01))
  # Orthogonal rotations inside a repeated-eigenvalue eigenspace are also valid.
  Q <- diag(8); Q[1:2, 1:2] <- matrix(c(1, 1, -1, 1)/sqrt(2), 2)
  expect_no_error(iw_prepare_reference_spectrum(v, diag(8),
    list(values = rep(1, 8), vectors = Q), TRUE))
  local_mocked_bindings(iw_check_reference_eigen = function(...) stop("probe called"))
  expect_no_error(iw_prepare_reference_spectrum(v, R0, eig))
  expect_error(iw_prepare_reference_spectrum(v, R0, eig, TRUE), "probe called")
})

test_that("eigendecomposition and projection timers exclude intervening validation", {
  clock <- c(10, 13, 20, 27); i <- 0L
  local_mocked_bindings(iw_elapsed_time = function() { i <<- i + 1L; clock[i] })
  s <- iw_prepare_reference_spectrum(c(.1, .01, .02), diag(3), record_timing = TRUE)
  expect_equal(s$timing$eigendecomposition_seconds, 3)
  expect_equal(s$timing$projection_seconds, 7)
  expect_identical(i, 4L)
})

test_that("total runtime includes final reporting, fallback and returned matrices", {
  clock <- 0
  compute <- iw_compute_reference_eigen; finalize <- iw_finalize_public_fit
  make_Rbar <- iw_make_Rbar; prepare <- iw_prepare_reference_spectrum
  local_mocked_bindings(
    iw_elapsed_time = function() clock,
    iw_compute_reference_eigen = function(R0) { clock <<- clock + 3; compute(R0) },
    iw_make_Rbar = function(...) { clock <<- clock + 5; make_Rbar(...) },
    iw_prepare_reference_spectrum = function(...) {
      # Simulate a measurable projection cost in the public timing arithmetic.
      out <- prepare(...); clock <<- clock + 7
      out$timing$projection_seconds <- 7
      out
    },
    iw_finalize_public_fit = function(...) {
      out <- finalize(...); clock <<- clock + 11; out
    })
  args <- list(v = c(.15, .01, .01), R0 = diag(3), N = 2000, L = 1,
               eta0_fixed = 200, lambda_fixed = .01, max_iter = 2, return_R = TRUE)
  computed <- do.call(susie_iw, args)
  t <- computed$diagnostics$timing
  expect_true(computed$postprocess$fallback_used)
  expect_true(is.matrix(computed$raw_fit$Rhat))
  expect_equal(t$total_seconds, 26)
  expect_equal(t$eigendecomposition_seconds, 3)
  expect_equal(t$without_eigendecomposition_seconds, 23)
  expect_equal(t$projection_seconds, 7)
  cached <- do.call(susie_iw, c(args, list(R0_eigen = eigen(diag(3)))))
  t <- cached$diagnostics$timing
  expect_equal(t$total_seconds, 23)
  expect_equal(t$eigendecomposition_seconds, 0)
  expect_equal(t$without_eigendecomposition_seconds, t$total_seconds)
})
