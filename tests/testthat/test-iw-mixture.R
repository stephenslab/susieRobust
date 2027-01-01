test_that("Mixture profiles agree with dense LW and linear means and gradients", {
  set.seed(33)
  for (n in c(20L, 65L)) {
    p <- 32L
    R <- cor(matrix(rnorm(n * p), n, p))
    v <- .1 * R[, 3] + rnorm(p, sd = .01)
    N <- 2000
    ref <- iw_prepare_reference_spectrum(v, R, mixture_N0 = n)$mixture
    lw <- unclass(ledoit_wolf(R, n))
    spectrum <- iw_mixture_spectrum(ref, N)
    fit <- susie_iw(v, R, N, L = 3, mixture = TRUE, N0 = n, eta0_init = 100,
                    ser_fallback = FALSE, return_R = TRUE)
    effects <- fit$raw_fit$effects
    M <- do.call(cbind, lapply(effects, `[[`, "mean"))
    m <- iw_mixture_moments(ref, effects, crossprod(ref$U, M), v)
    B <- tcrossprod(rowSums(M)) - tcrossprod(M)
    diag(B) <- diag(B) + Reduce("+", lapply(effects, function(e) e$alpha * e$m2))
    expect_equal(m$raw, sum(R * B))
    expect_equal(m$lw, sum(lw * B))
    expect_equal(m$id, sum(diag(B)))
    expect_equal(m$along, sum(tcrossprod(v) * B))
    for (w in c(0, .35, 1)) {
      G <- (1 - w) * lw + w * (.91 * R + .09 * diag(p))
      op <- iw_mixture_operator(ref, w, .09)
      expect_equal(iw_make_Rbar(R, .09, mixture = op), G, tolerance = 1e-10)
      expect_equal(op$diagonal, diag(G))
      dense <- iw_profiled_objective(800, 0, v, N, iw_prepare_reference_spectrum(v, G),
        list(expected_b_R0_b = sum(G * B), expected_b_squared = sum(diag(B)),
             expected_v_b_squared = sum(tcrossprod(v) * B)))
      expect_equal(iw_mixture_profile(800, w, .09, spectrum, m)$objective,
                   dense$objective, tolerance = 1e-10)
    }
    x <- c(log(800), .35, .09)
    f <- function(x) iw_mixture_profile(exp(x[1]), x[2], x[3], spectrum, m)
    fd <- apply(diag(3) * 1e-6, 2, function(dx)
      (f(x + dx)$objective - f(x - dx)$objective) / 2e-6)
    expect_equal(f(x)$gradient, fd, tolerance = 1e-5)
    info <- fit$iw$mixture
    expect_equal(info$weight_lw + info$weight_raw + info$weight_identity, 1)
    expect_equal(fit$selected_Rbar, info$weight_lw * lw + info$weight_raw * R +
                   info$weight_identity * diag(p), tolerance = 1e-10)
    expect_equal(fit$purity_R, R)
    expect_equal(info$rank, min(n - 1, p))
    if (n <= p) {
      expect_equal(info$g0, info$weight_lw * info$L0 + info$weight_identity)
    } else {
      expect_true(is.na(info$L0) && is.na(info$g0))
    }
  }
})

test_that("Mixture fits share the IW reporting, start and eigendecomposition contract", {
  set.seed(173)
  R <- cor(matrix(rnorm(23 * 48), 23, 48))
  v <- rnorm(48, sd = .008)
  x <- susie_iw(v, R, 5000, mixture = TRUE, N0 = 23, track_fit = TRUE)
  expect_s3_class(x, "susie_iw")
  expect_null(x$selected_Rbar)
  expect_null(x$raw_fit$R0)
  expect_identical(summary(x)$w_mix, x$w_mix)
  expect_equal(x$diagnostics$parameters$parameter, c("lambda", "eta0", "w_mix"))
  expect_equal(x$w_mix, 0)
  expect_false(x$lambda_estimated)
  expect_identical(x$diagnostics$parameters$status[1], "flat")
  expect_true(x$postprocess$fallback_used)
  multi <- x$diagnostics$multistart
  expect_equal(multi$n_initializations, 4)
  expect_equal(multi$history$w_mix[multi$history$selected], x$w_mix)
  expect_equal(tail(x$iw$optimization_trace$w_mix, 1), x$w_mix)
  expect_true(all(vapply(multi$traces, function(tr)
    tr$inner_starts[1] == 3 && all(tr$inner_starts[-1] == 2), logical(1))))
  E <- eigen(R, symmetric = TRUE)
  # Supplied eigenpairs need not be in decreasing order.
  ix <- rev(seq_len(ncol(R)))
  supplied <- list(values = E$values[ix], vectors = E$vectors[, ix])
  y <- susie_iw(v, R, 5000, mixture = TRUE, N0 = 23, R0_eigen = supplied,
                check_R0_eigen = TRUE, return_R = TRUE)
  expect_equal(x$raw_alpha, y$raw_alpha, tolerance = 1e-6)
  expect_equal(x$pip, y$pip)
  expect_equal(y$selected_Rbar, unclass(ledoit_wolf(R, 23)))
  expect_identical(y$diagnostics$timing$eigendecomposition_source, "supplied")
})

test_that("Mixture respects fixed coordinates, prior controls and alternative purity", {
  R <- toeplitz(.65^(0:11))
  z <- c(5, -3, 2, rep(0, 9))
  for (rule in c("Rbar", "Rhat")) {
    fit <- susie_iw(z = z, R0 = R, N = 3000, L = 2, N0 = 45, mixture = TRUE,
                    eta0_fixed = 80, lambda_fixed = .08, prior_weights = 1:12,
                    estimate_prior_variance = FALSE, scaled_prior_variance = c(.1, .3),
                    purity_matrix = rule, ser_fallback = FALSE, return_R = TRUE)
    expect_equal(fit$eta0, 80)
    expect_equal(fit$selected_lambda, .08)
    expect_equal(fit$diagnostics$parameters$status[1:2], c("fixed", "fixed"))
    expect_equal(fit$raw_fit$prior_variances, c(.1, .3))
    expect_equal(fit$purity_R, cov2cor(fit$raw_fit[[rule]]))
    expect_equal(fit$iw$effective_N, 2999)
  }
})

test_that("Mixture validates the input panel and strategy before fitting", {
  v <- rep(.02, 20)
  R <- diag(20)
  run <- function(...) susie_iw(v, R, 2000, mixture = TRUE, ...)
  expect_error(run(), "N0")
  expect_error(run(N0 = 13), "N0")
  expect_error(run(N0 = 20), "rank")
  expect_error(run(N0 = 50, eigen_bins = 2), "eigen_bins")
  expect_error(run(N0 = 50, lambda_min = 0), "positive")
  expect_error(run(N0 = 50, lambda_fixed = 0), "positive")
  expect_error(susie_iw(v, R, 2000, N0 = 50), "mixture")
  expect_error(susie_iw(v, ledoit_wolf(R, 50), 2000, mixture = TRUE, N0 = 50), "raw")
})

test_that("an interior weight reproduces the standalone RCC v9 Mixture fit", {
  set.seed(174)
  R <- cor(matrix(rnorm(30 * 70), 30, 70))
  v <- .08 * R[, 2] + .02 * rnorm(70)
  fit <- susie_iw(v, R, N = 5000, mixture = TRUE, N0 = 30)
  # Frozen values from the independent add-on worker with all four starts.
  expect_true(fit$converged)
  expect_true(fit$postprocess$fallback_used)
  expect_equal(fit$w_mix, .6152471428, tolerance = 1e-4)
  expect_equal(fit$selected_lambda, .2, tolerance = 1e-6)
  expect_equal(fit$eta0, 14.66054041, tolerance = 1e-4)
  expect_equal(fit$raw_pip[2], .5373225478, tolerance = 1e-4, ignore_attr = TRUE)
  expect_equal(fit$raw_fit$lower_bound, 164.19503894, tolerance = 1e-5)
})
