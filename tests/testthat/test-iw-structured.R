test_that("cached moments agree with the full posterior second moment", {
  set.seed(725)
  J <- 13; L <- 4
  X <- matrix(rnorm(7 * J), 7, J)
  R <- cov2cor(crossprod(X)) # deliberately singular
  v <- rnorm(J)
  effects <- lapply(seq_len(L), function(l) {
    alpha <- runif(J); alpha <- alpha / sum(alpha)
    mu <- rnorm(J); second <- mu^2 + rexp(J)
    list(alpha = alpha, mean = alpha * mu, second_moment = second)
  })
  means <- lapply(effects, `[[`, "mean")
  total <- Reduce(`+`, means)
  Q <- tcrossprod(total)
  for (e in effects) Q <- Q + diag(e$alpha * e$second_moment) - tcrossprod(e$mean)
  cached <- lapply(means, function(m) drop(R %*% m))
  expect_equal(iw_second_moment_cached(effects, cached, diag(R)), sum(R * Q), tolerance = 1e-12)
  expect_equal(iw_second_moment_identity(effects), sum(diag(Q)), tolerance = 1e-12)
  expect_equal(iw_second_moment_along_v(effects, v), drop(crossprod(v, Q %*% v)), tolerance = 1e-12)
})

test_that("structured purity blocks equal dense correlation matrices", {
  set.seed(726)
  R <- cov2cor(crossprod(matrix(rnorm(120), 10, 12)))
  v <- rnorm(12)
  core <- list(lambda = .03, eta0 = 700, N = 2000, v = v)
  object <- list(fit = core)
  Rbar <- .97 * R + .03 * diag(12)
  matrices <- list(R0 = R, Rbar = Rbar, Rhat = 700 * Rbar + 2000 * tcrossprod(v))
  for (choice in names(matrices)) {
    op <- iw_purity_reference(object, R, choice, materialize = FALSE)
    expected <- cov2cor(matrices[[choice]])
    expect_equal(dim(op), c(12L, 12L))
    expect_equal(op[c(7, 2, 7), c(3, 2), drop = FALSE], expected[c(7, 2, 7), c(3, 2), drop = FALSE], tolerance = 1e-12)
    expect_equal(op[1, 1], 1)
    expect_equal(op[, , drop = FALSE], expected, tolerance = 1e-12)
  }
})

test_that("lean public IW fits never construct a full regularized matrix", {
  local_mocked_bindings(iw_make_Rbar = function(...) stop("dense construction"))
  R <- .7^abs(outer(1:12, 1:12, `-`))
  for (purity in c("R0", "Rbar", "Rhat")) {
    fit <- susie_iw(v = seq(-.04, .04, length.out = 12), R0 = R, N = 2000,
      L = 2, eta0_fixed = 100, lambda_fixed = .01, max_iter = 5,
      purity_matrix = purity, return_R = FALSE, partition_ser = TRUE)
    expect_null(fit$raw_fit$Rbar)
    expect_null(fit$purity_R)
  }
})
