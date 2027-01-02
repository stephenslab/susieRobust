test_that("IW matches frozen public fits", {
  references <- readRDS(test_path("fixtures", "iw-public", "iw-reference.rds"))
  for (reference in references) {
    fit <- suppressWarnings(do.call(susie_iw, reference$args))
    for (field in names(reference$expected)) {
      expect_equal(fit[[field]], reference$expected[[field]], tolerance = 1e-6,
                   info = paste("IW reference", field))
    }
  }
})

test_that("internal SER has the exact conditional Gaussian moments", {
  v <- c(.05, -.1, .01, .2)
  N <- 2000
  V <- .03
  weights <- c(.1, .2, .3, .4)
  fit <- iw_ser_update(N * v, rep(N, 4), 1, V, weights, FALSE)
  variance <- V / (1 + N * V)
  expect_equal(fit$mu, N * v * variance, tolerance = 1e-14)
  expect_equal(fit$mu2, variance + fit$mu^2, tolerance = 1e-14)
  expect_identical(fit$V, V)
  log_bf <- -.5 * log1p(N * V) + .5 * N^2 * v^2 * variance
  probability <- exp(log_bf - max(log_bf)) * (weights + sqrt(.Machine$double.eps))
  expect_equal(fit$alpha, probability / sum(probability), tolerance = 1e-14)
  null <- iw_ser_update(rep(0, 4), rep(N, 4), 1, V, weights, TRUE)
  expect_identical(null$V, 0)
})

test_that("internal reporting preserves component thresholds, ties and purity", {
  fit <- list(alpha = rbind(c(.5,.5,0,0), c(.5,.5,0,0), c(0,0,.95,.05)),
              V = c(.2, .2, .2))
  R <- diag(4); R[1,2] <- R[2,1] <- .5
  sets <- iw_get_cs(fit, R, coverage = .95, min_abs_corr = .5)
  expect_identical(sets$cs, list(L3 = 3L, L1 = 1:2))
  expect_equal(sets$coverage, c(.95, 1))
  expect_equal(sets$purity$min.abs.corr, c(1, .5))
  expect_identical(sets$cs_index, c(3L, 1L))
  expect_identical(iw_get_cs(fit, R, min_abs_corr = .51)$cs, list(L3 = 3L))
  fit$V <- c(0, 1e-9, 1e-8)
  expect_equal(iw_get_pip(fit), c(0,0,.95,.05))
  expect_identical(iw_get_cs(fit, R)$cs, list(L3 = 3L))
  fit$V[] <- 0
  expect_equal(iw_get_pip(fit), rep(0,4))
  expect_null(iw_get_cs(fit, R)$cs)
})
