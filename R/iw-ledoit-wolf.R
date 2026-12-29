#' Estimate reference LD by Ledoit-Wolf nonlinear shrinkage
#'
#' Shrink the eigenvalues of a sample LD correlation matrix using the
#' reference panel alone. The estimate keeps the reference eigenvectors
#' and its diagonal can differ from one.
#'
#' @param R0 Symmetric positive-semidefinite sample LD correlation matrix
#'   for at least two variants, computed from centered reference genotypes.
#' @param N0 Reference panel sample size before centering, an integer of at
#'   least 14. The effective sample size is `N0 - 1`.
#' @return A numeric matrix of class `iw_ledoit_wolf` with the original
#'   dimensions and dimnames. Pass it directly to [susie_iw()] to preserve
#'   the estimated variances. Subsetting can drop the class, so select
#'   variants before computing the estimate.
#' @details
#' For double shrinkage, [susie_iw()] uses the mean
#' `(1 - lambda) * R_LW + lambda * I`. With `lambda_min = 0`, the optimizer
#' can select the nonlinear estimate alone. The bounds apply to the second
#' weight. Use the original correlation matrix
#' for `purity_matrix` to evaluate credible sets against the observed LD.
#'
#' The rank of the centered matrix must be at most `N0 - 1`.
#' The analytical estimator uses bandwidth `(N0 - 1)^(-1/3)`. Eigenvalues
#' below `1e-9` are treated as zero and assigned one common estimate.
#' The kernel calculation floors the leading `min(ncol(R0), N0 - 1)`
#' eigenvalues at `1e-5` as in the double-shrinkage tutorial.
#' @references Ledoit and Wolf (2020). Analytical nonlinear shrinkage of
#'   large-dimensional covariance matrices. Annals of Statistics, 48, 3043-3065.
#' @export
#' @examples
#' R0 <- toeplitz(0.7^(0:11))
#' v <- 0.15 * R0[, 3] - 0.10 * R0[, 10]
#' R_LW <- ledoit_wolf(R0, 100)
#' fit <- susie_iw(v = v, R0 = R_LW, N = 2000, L = 3,
#'                 lambda_min = 0, purity_matrix = R0)
#' fit$selected_lambda
ledoit_wolf <- function(R0, N0) {
  iw_piw_validate_scalar(N0, "N0", 14, integer = TRUE)
  if (!is.matrix(R0) || nrow(R0) < 2L) stop("R0 must be a matrix with at least two variants")
  R0 <- iw_piw_validate_reference_matrix(R0, nrow(R0))
  E <- iw_compute_reference_eigen((R0 + t(R0)) / 2)
  d <- iw_check_reference_values(E$values)
  d[d < 1e-9] <- 0
  n <- N0 - 1
  if (sum(d > 0) > n) stop("The rank of centered R0 cannot exceed N0 - 1")
  lw <- iw_lw_eigenvalues(d, n)
  estimate <- tcrossprod(sweep(E$vectors, 2L, sqrt(lw), "*"))
  dimnames(estimate) <- dimnames(R0)
  # Distinguish this unnormalized estimate from ordinary standardized LD.
  class(estimate) <- c("iw_ledoit_wolf", "matrix", "array")
  estimate
}

iw_lw_eigenvalues <- function(d, n) {
  p <- length(d)
  m <- min(n, p)
  ratio <- m / n
  x <- pmax(d[seq_len(m)], 1e-5)
  h <- n^(-1/3)
  a <- sqrt(5)
  lw <- vapply(x, function(z) {
    t <- (z - x) / (h * x)
    q <- 1 - t^2 / 5
    f <- mean(0.75 / a * pmax(q, 0) / (h * x))
    # Kernel Hilbert transform, using its limiting value at the two
    # endpoints and a series for distant eigenvalues to avoid cancellation.
    b <- -0.3 * t
    near <- abs(t) <= 50 & abs(t) != a
    b[near] <- b[near] + 0.75 / a * q[near] *
      log(abs((a - t[near]) / (a + t[near])))
    far <- abs(t) > 50
    y <- 1 / t[far]
    b[far] <- -y * (1 + y^2 * (1 + y^2 * (15/7 + y^2 * 125/21)))
    H <- mean(b / (h * x))
    z / ((1 - ratio * (1 + z * H))^2 + (pi * ratio * z * f)^2)
  }, numeric(1))
  if (p > n) {
    H0 <- (0.3 / h^2 + 0.75 / (a * h) * (1 - 1 / (5 * h^2)) *
           log((1 + a * h) / (1 - a * h))) * mean(1 / x)
    lw <- c(lw, rep(n / ((p - n) * H0), p - n))
  }
  if (any(d == 0)) lw[d == 0] <- mean(lw[d == 0])
  if (any(!is.finite(lw)) || any(lw <= 0)) stop("Invalid Ledoit-Wolf eigenvalues")
  lw
}
