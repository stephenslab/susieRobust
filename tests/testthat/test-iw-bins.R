test_that("binned inference reduces to ordinary IW at a common weight", {
  set.seed(125)
  R <- cov2cor(crossprod(matrix(rnorm(8 * 13), 8, 13)))
  args <- list(v = 0.09 * R[, 2] - 0.05 * R[, 5], R0 = R, N = 3000,
               L = 3, eta0_fixed = 850, lambda_fixed = 0.003, return_R = TRUE,
               prior_weights = seq_len(13), ser_fallback = FALSE, track_fit = TRUE)
  old <- do.call(susie_iw, args)
  one <- do.call(susie_iw, c(args, list(eigen_bins = 1)))
  many <- do.call(susie_iw, c(args, list(eigen_bins = 10)))
  expect_identical(old$raw_alpha, one$raw_alpha)
  expect_identical(old$sets, one$sets)
  expect_equal(many$raw_fit$Rbar, old$raw_fit$Rbar, tolerance = 1e-11)
  expect_equal(many$raw_fit$elbo, old$raw_fit$elbo, tolerance = 1e-10)
  expect_equal(many$raw_alpha, old$raw_alpha, tolerance = 1e-10)
  expect_equal(many$sets, old$sets, tolerance = 1e-10)
  expect_equal(many$selected_lambda, rep(0.003, 10))
  expect_false(many$lambda_estimated)
  expect_equal(many$iw$bins$size[1], 5)
  expect_equal(nrow(many$iw$optimization_trace), length(many$raw_fit$elbo))
  expect_equal(nrow(summary(many)), 1)
  expect_equal(summary(many)$lambda[[1]], many$selected_lambda)
})

test_that("binned products, posterior moments and scores agree with dense calculations", {
  set.seed(43)
  for (n in c(6, 21)) {
    R <- cov2cor(crossprod(matrix(rnorm(n * 12), n, 12)))
    E <- eigen(R, symmetric = TRUE)
    N <- 2000
    v <- rnorm(12, sd = .03)
    spec <- iw_prepare_reference_spectrum(v, R, E, eigen_bins = 5)
    bins <- spec$bins
    d <- spec$eigenvalues
    lambda <- seq(.01, .05, .01)
    r <- d + (1 - d) * lambda[bins$bin]
    C <- E$vectors %*% diag(r) %*% t(E$vectors)
    expect_equal(iw_bin_diagonal(bins, lambda), diag(C), tolerance = 1e-12)
    expect_equal(iw_make_Rbar(R, lambda, bins), C, tolerance = 1e-12)
    expect_equal(lambda[1] * v + drop(bins$U %*% (iw_bin_weights(bins, lambda) *
      crossprod(bins$U, v))), drop(C %*% v), tolerance = 1e-12)
    effects <- lapply(1:3, function(i) {
      alpha <- runif(12)
      alpha <- alpha / sum(alpha)
      mu <- rnorm(12, sd = .1)
      list(alpha = alpha, mean = alpha * mu, second_moment = mu^2 + 1e-3)
    })
    H <- lapply(effects, function(e) drop(crossprod(bins$U, e$mean)))
    m <- iw_bin_moments(bins, effects, H, v)
    eq <- iw_second_moment_matrix(effects, C)
    expect_equal(m$intercept + sum(lambda * m$slope), eq, tolerance = 1e-12)
    target <- iw_bin_target(spec, N, m)
    eta <- 150
    value <- target(eta, lambda)
    null <- iw_log_null_t(v, N, eta, list(log_determinant = as.numeric(determinant(C)$modulus),
                                         quadratic_form = sum(v * solve(C, v))))
    chi <- N * (eta * eq + N * iw_second_moment_matrix(effects, tcrossprod(v)))
    expect_equal(value$objective, null + iw_gig_log_integral((eta + 3)/2, chi),
                 tolerance = 1e-10)
    objective <- function(x) target(exp(x[1]), x[-1])$objective
    x <- c(log(eta), lambda)
    numeric_score <- vapply(seq_along(x), function(j) {
      h <- diag(length(x))[, j] * 1e-6
      (objective(x + h) - objective(x - h)) / 2e-6
    }, numeric(1))
    expect_equal(value$gradient, numeric_score, tolerance = 1e-7)
  }
})

test_that("binned reporting uses the correct LD blocks and handles a rotated null basis", {
  R <- kronecker(diag(3), matrix(1, 2, 2))
  E <- eigen(R, symmetric = TRUE)
  args <- list(z = c(6, 5, 1, 1, 3, 3), R0 = R, N = 2000, eigen_bins = 5,
               L = 2, eta0_fixed = 200, lambda_fixed = c(.01, .15, .1, .02, .08),
               check_R0_eigen = TRUE, min_abs_corr = 0, estimate_prior_variance = FALSE)
  for (choice in c("Rbar", "Rhat", "R0")) {
    args$purity_matrix <- choice
    full <- do.call(susie_iw, c(args, list(return_R = TRUE, R0_eigen = E)))
    rotated <- E
    rotated$vectors[, 4:5] <- E$vectors[, 4:5] %*% matrix(c(1, -1, 1, 1), 2) / sqrt(2)
    lean <- do.call(susie_iw, c(args, list(R0_eigen = rotated)))
    expect_null(lean$selected_Rbar)
    expect_null(lean$raw_fit$Rhat)
    expect_identical(lean$sets$cs, full$sets$cs)
    expect_equal(lean$sets$purity, full$sets$purity, tolerance = 1e-12)
    expect_equal(full$purity_R, cov2cor(full$raw_fit[[choice]]), tolerance = 1e-12)
    expect_equal(full$iw$bins$size, c(3, 0, 0, 3, 0))
    expect_equal(full$iw$bins$diagonal, diag(full$selected_Rbar))
    expect_equal(full$raw_fit$prior_variances, rep(.2, 2))
  }
})

test_that("free IW-bins parameters respect bounds, flat bins, and the multistart contract", {
  R <- toeplitz(.7^(0:11))
  v <- .15 * R[, 3] - .1 * R[, 10]
  fit <- susie_iw(v, R, 2000, eigen_bins = 5, L = 3, eta0_init = c(50, 500),
                  lambda_init = 1:5 * .01, track_fit = TRUE, lambda_min = 0,
                  lambda_max = .08, eta0_bounds = c(1, 5000))
  h <- fit$diagnostics$multistart$history
  expect_equal(nrow(h), 2)
  expect_equal(h$lambda[[which(h$selected)]], fit$selected_lambda)
  expect_equal(fit$diagnostics$parameters$status[1], "empty")
  expect_false(fit$diagnostics$parameters$estimated[1])
  expect_true(all(fit$selected_lambda >= 0 & fit$selected_lambda <= .08))
  expect_true(fit$eta0 <= 5000)
  expect_true(all(diff(fit$raw_fit$elbo) >= -1e-6))
  expect_true(fit$converged)
  expect_true(fit$lambda_estimated)
  expect_equal(fit$selected_lambda[1], .01)
  fixed <- susie_iw(v, R, 2000, eigen_bins = 5, L = 2, eta0_init = 100,
                    lambda_min = .12, lambda_max = .12)
  expect_equal(fixed$selected_lambda, rep(.12, 5))
  expect_false(fixed$lambda_estimated)
  flat <- susie_iw(v, diag(12), 2000, eigen_bins = 3, L = 1, eta0_fixed = 50)
  expect_false(flat$lambda_estimated)
  expect_equal(flat$diagnostics$parameters$status, c("empty", "empty", "flat", "fixed"))
  expect_true(flat$diagnostics$fallback$used)
})

test_that("invalid bin counts, weights and singular priors fail before reporting", {
  R <- matrix(1, 4, 4)
  v <- rep(.02, 4)
  for (b in list(0, 1.5, NA, Inf, c(2, 3))) {
    expect_error(susie_iw(v, R, 100, eigen_bins = b), "eigen_bins")
  }
  expect_error(susie_iw(v, R, 100, eigen_bins = 3, lambda_init = c(.1, .1)), "lambda_init")
  expect_error(susie_iw(v, R, 100, eigen_bins = 3, lambda_fixed = c(.1, 2, .1)), "lambda_fixed")
  expect_error(susie_iw(v, R, 100, eigen_bins = 2, lambda_fixed = c(0, .1)), "positive definite")
})

test_that("positive quantiles use average ranks with a separate null bin", {
  d <- c(0, 0, 0.01, 0.02, 0.02, 0.02, 0.2, 0.4, 0.8, 3)
  expected <- c(1L, 1L, 2L, 3L, 3L, 3L, 4L, 4L, 5L, 5L)
  for (i in list(1:10, 10:1, c(2, 5, 4, 7, 6, 1, 10, 9, 3, 8))) {
    result <- iw_bin_design(d[i], diag(10)[, i], 5L)
    expect_identical(result$bin, expected[i])
  }
  expect_error(susie_iw(rep(0,4), diag(4), 100, eigen_bins = 1e8), "eigen_bins")
})

test_that("a fixed common weight respects tiny positive reference eigenvalues", {
  S <- diag(4)
  S[1,2] <- S[2,1] <- 1 - 5e-10
  E <- eigen(S, symmetric = TRUE)
  v <- c(0.04, 0.04, 0.01, 0.02)
  for (w in c(0,1e-5)) {
    f <- susie_iw(v, S, 5000, R0_eigen = E, eigen_bins = 5, lambda_fixed = w,
                  return_R = TRUE, eta0_fixed = 100, ser_fallback = FALSE)
    expect_equal(f$selected_Rbar, (1-w)*S + w*diag(4), tolerance = 1e-13)
    expect_identical(f$iw$bins$index[4], 1L)
    expect_identical(f$iw$bins$d, E$values)
    expect_equal(f$iw$bins$r, (1-w)*E$values + w, tolerance = 1e-13)
  }
})

test_that("a large null score does not obscure positive-bin derivatives", {
  spec <- list(eigenvalues = c(0, 2), projected_v_squared = c(.05^2, 0),
               bins = list(bin = 1:2, size = c(1L, 1L)))
  m <- list(intercept = 0, slope = c(0, 0), along_v = 0)
  g <- iw_bin_target(spec, 2e5, m)(1e8, c(1e-5, .1))$gradient
  expect_equal(g[3], .5 / 1.9, tolerance = 1e-12)
  # psi(x + 1) - psi(x) = 1 / x.
  expect_equal(iw_digamma_diff(5e7 + 1, 1) * (5e7 + 1), 1, tolerance = 1e-14)
})
