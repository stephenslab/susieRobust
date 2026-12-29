test_that("nonlinear shrinkage preserves the tutorial spectrum and scale", {
  R0 <- toeplitz(.6^(0:4))
  dimnames(R0) <- list(letters[1:5], letters[1:5])
  R_LW <- ledoit_wolf(R0, 50)
  expect_true(is.matrix(R_LW))
  expect_identical(dimnames(R_LW), dimnames(R0))
  expect_gt(max(abs(diag(R_LW) - 1)), .01)
  # Frozen values from workflowr tutorial 6's lw_eigenvalues().
  U <- eigen(R0, symmetric = TRUE)$vectors
  expected <- c(2.589272271228958, 1.212748860960869, .576644858977845,
                .411573067529067, .382698897202653)
  expect_equal(crossprod(U, R_LW %*% U), diag(expected), tolerance = 1e-12)

  # Fifteen duplicated pairs have fifteen zero modes. The estimate must
  # be independent of the choice of basis within the null space.
  R0 <- kronecker(diag(15), matrix(1, 2, 2))
  R_LW <- ledoit_wolf(R0, 16)
  positive <- R0 / 2
  expected <- .296153512870149 * positive + 1.557043270939570 * (diag(30) - positive)
  expect_equal(unclass(R_LW), expected, tolerance = 1e-12)
})

test_that("double shrinkage keeps the LW diagonal and uses raw LD for purity", {
  R0 <- toeplitz(.7^(0:11))
  v <- .15 * R0[, 3] - .1 * R0[, 10]
  R_LW <- ledoit_wolf(R0, 100)
  fit <- susie_iw(v = v, R0 = R_LW, N = 2000, lambda_min = 0, purity_matrix = R0)
  expect_true(fit$lambda_estimated)
  expect_equal(fit$iw$lambda_min, 0)
  expect_identical(fit$purity_matrix, "custom")
  expect_identical(summary(fit)$purity_matrix, "custom")
  expect_null(fit$purity_R)
  expect_null(fit$raw_fit$R0)
  for (w in c(0, .03)) {
    fit <- susie_iw(v, R_LW, 2000, L = 2, lambda_fixed = w, eta0_fixed = 200,
                    purity_matrix = R0, return_R = TRUE, ser_fallback = FALSE)
    expected <- (1 - w) * unclass(R_LW) + w * diag(12)
    expect_equal(fit$raw_fit$R0, unclass(R_LW))
    expect_equal(fit$selected_Rbar, expected)
    expect_equal(fit$purity_R, R0)
    expect_identical(fit$diagnostics$purity$matrix, "custom")
    other <- susie_iw(v, R_LW, 2000, L = 2, lambda_fixed = w, eta0_fixed = 200,
                      return_R = TRUE, ser_fallback = FALSE)
    expect_equal(other$purity_R, cov2cor(unclass(R_LW)))
    expect_identical(other$alpha, fit$alpha)
  }
})

test_that("custom purity changes both the fallback trigger and final sets", {
  R0 <- kronecker(diag(3), matrix(1, 2, 2))
  run <- function(P) susie_iw(c(.25, .25, -.18, -.18, 0, 0), R0, 5000, L = 2,
                              lambda_fixed = .01, eta0_fixed = 10000, purity_matrix = P)
  raw <- run(R0)
  independent <- run(diag(6))
  expect_identical(raw$raw_alpha, independent$raw_alpha)
  expect_false(raw$postprocess$fallback_used)
  expect_length(raw$sets$cs, 2)
  expect_true(independent$postprocess$fallback_used)
  expect_length(independent$sets$cs, 0)
})

test_that("LW inputs and custom purity matrices are validated separately", {
  R0 <- toeplitz(.7^(0:4))
  v <- rep(.01, 5)
  for (n in list(13, 30.5, NA, Inf, c(20, 21))) {
    expect_error(ledoit_wolf(R0, n), "N0")
  }
  expect_error(ledoit_wolf(diag(20), 16), "rank")
  expect_error(ledoit_wolf(2 * R0, 100), "unit diagonal")
  expect_error(ledoit_wolf(2 * R0 - diag(5), 100), "positive semidefinite")
  R_LW <- ledoit_wolf(R0, 100)
  expect_error(susie_piw(v, R_LW, 2000), "unit diagonal")
  expect_error(susie_iw(v, unclass(R_LW), 2000), "unit diagonal")
  bad <- R0
  bad[1, 2] <- NA
  for (P in list(diag(4), 2 * R0, bad, 2 * R0 - diag(5), upper.tri(R0) * R0)) {
    expect_error(susie_iw(v, R_LW, 2000, purity_matrix = P), "purity_matrix")
  }
})
