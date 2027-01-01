# IW profiled objective, null likelihood, spectra, and posterior moments.
# No numerical parameter search occurs here.

# Evaluate the q(omega)-profiled objective at ordinary model parameters.
# q(b) is fixed; its three quadratic moments are cached by the caller.
iw_profiled_objective <- function(
    eta0, lambda, v, N, reference_spectrum, posterior_moments) {
  d <- reference_spectrum$eigenvalues
  r <- (1 - lambda) * d + lambda
  if (any(r <= 0)) return(list(objective = -Inf))
  projected <- reference_spectrum$projected_v_squared / r
  reference <- list(quadratic_form = sum(projected), log_determinant = sum(log(r)))

  expected_b_Rbar_b <-
    (1 - lambda) * posterior_moments$expected_b_R0_b +
    lambda * posterior_moments$expected_b_squared
  chi <- max(0, N * (
    eta0 * expected_b_Rbar_b + N * posterior_moments$expected_v_b_squared))
  shape <- (eta0 + 3) / 2
  gig <- iw_gig_centered(shape, chi)
  log_integral <- gig[1L]
  Q <- N * reference$quadratic_form
  slope <- posterior_moments$expected_b_squared - posterior_moments$expected_b_R0_b
  gradient <- iw_profiled_gradient(eta0, N, expected_b_Rbar_b, slope, gig, d, r,
                                   N * projected, Q, log1p(Q / eta0))
  objective <- iw_log_null_t(v, N, eta0, reference) + log_integral

  list(
    objective = objective,
    inverse_omega_mean = gig[2L],
    gradient = gradient,
    eta0 = eta0,
    lambda = lambda,
    shape = shape,
    chi = chi,
    log_integral = log_integral,
    expected_b_R0_b = posterior_moments$expected_b_R0_b,
    expected_b_squared = posterior_moments$expected_b_squared,
    expected_b_Rbar_b = expected_b_Rbar_b,
    expected_v_b_squared = posterior_moments$expected_v_b_squared,
    reference = reference
  )
}

# Score in log eta0 and ordinary lambda coordinates for both IW models.
# w contains the contributions to Q = N v' Rbar^{-1} v. The slope is
# d E[b' Rbar b] / d lambda with the current effect factors held fixed.
iw_profiled_gradient <- function(eta0, N, ref, slope, gig, d, r, w, Q, log_term,
                                 groups = NULL) {
  p <- length(d)
  factor <- (eta0 + p + 2) / (eta0 + Q)
  eta_score <- 0.5 * (eta0 * (iw_digamma_diff((eta0 + 2) / 2, p / 2) -
    log_term + gig[3L] - N * ref * gig[2L]) - p + factor * Q)
  terms <- (factor * w - 1) * (1 - d) / r
  # Sum each bin separately to avoid cancellation against the null space.
  sums <- if (is.null(groups)) sum(terms) else
    vapply(groups, function(i) sum(terms[i]), 0, USE.NAMES = FALSE)
  c(eta_score, 0.5 * (sums - N * eta0 * gig[2L] * slope))
}

# psi(x + h) - psi(x), avoiding subtraction of nearly equal values before
# multiplication by eta0. Above 10^4 the omitted x^-4 term is below 1e-18.
iw_digamma_diff <- function(x, h) {
  y <- x + h
  if (x < 1e4) return(digamma(y) - digamma(x))
  log1p(h / x) + (h / x) / y * (0.5 + (1 / x + 1 / y) / 12)
}

iw_log_null_t <- function(
    v, N, eta0, reference_summary) {
  number_of_variants <- length(v)
  # log Gamma(a + b) - log Gamma(a) = log Gamma(b) - log Beta(a, b).
  # Use the stable ratio throughout the estimation range: subtracting large
  # lgamma values introduces noise into finite-difference gradients near 1e8.
  lgamma(number_of_variants / 2) -
    lbeta((eta0 + 2) / 2, number_of_variants / 2) -
    number_of_variants / 2 * (log(pi) + log(eta0) - log(N)) -
    reference_summary$log_determinant / 2 -
    (eta0 + number_of_variants + 2) / 2 *
      log1p(N * reference_summary$quadratic_form / eta0)
}

iw_elapsed_time <- function() unname(proc.time()[3L])

iw_compute_reference_eigen <- function(R0) eigen(R0, symmetric = TRUE)

# Compute the spectral quantities needed by every null-t evaluation. Tiny
# negative eigenvalues caused by roundoff are set to zero; a materially
# negative eigenvalue indicates that R0 is not a valid LD matrix.
iw_prepare_reference_spectrum <- function(
    v, R0, R0_eigen = NULL, check_R0_eigen = FALSE, record_timing = FALSE,
    eigen_bins = 1L, lambda_fixed = NULL, mixture_N0 = NULL) {
  iw_piw_validate_flag(check_R0_eigen, "check_R0_eigen")
  supplied <- !is.null(R0_eigen)
  eigen_elapsed <- 0
  if (supplied) {
    decomposition <- R0_eigen
    J <- length(v)
    if (!is.list(decomposition)) stop("R0_eigen must be a list with values and vectors")
    values <- decomposition[["values"]]
    vectors <- decomposition[["vectors"]]
    if (!is.numeric(values) || is.complex(values) || !is.null(dim(values)) ||
        length(values) != J || any(!is.finite(values))) {
      stop("R0_eigen$values must be a finite real vector of length ncol(R0)")
    }
    if (!is.matrix(vectors) || !is.numeric(vectors) || is.complex(vectors) ||
        !identical(dim(vectors), c(J, J)) || any(!is.finite(vectors))) {
      stop("R0_eigen$vectors must be a finite real ncol(R0)-by-ncol(R0) matrix")
    }
  } else {
    if (record_timing) started <- iw_elapsed_time()
    decomposition <- iw_compute_reference_eigen(R0)
    if (record_timing) eigen_elapsed <- iw_elapsed_time() - started
  }
  eigenvalues <- iw_check_reference_values(decomposition$values)
  if (supplied && check_R0_eigen) {
    iw_check_reference_eigen(R0, eigenvalues, decomposition$vectors)
  }
  if (record_timing) started <- iw_elapsed_time()
  projected_v <- as.numeric(crossprod(decomposition$vectors, v))
  if (record_timing) projection_elapsed <- iw_elapsed_time() - started

  spectrum <- list(
    eigenvalues = eigenvalues,
    projected_v_squared = projected_v^2
  )
  if (!is.null(mixture_N0)) {
    spectrum$mixture <- iw_mixture_design(eigenvalues, decomposition$vectors,
                                          projected_v, v, mixture_N0)
  } else if (eigen_bins > 1L) {
    # A fixed common weight specifies exactly the original linear mean.
    # Retain even tiny positive values in that submodel (including lambda=0).
    if (length(unique(lambda_fixed)) != 1L) {
      spectrum$eigenvalues[eigenvalues < 1e-9] <- 0
    }
    spectrum$bins <- iw_bin_design(spectrum$eigenvalues, decomposition$vectors, eigen_bins)
  } else if (is.null(lambda_fixed) || lambda_fixed > 0) {
    # Two rectangular products cost about 2pr versus p^2. Discard
    # roundoff only for multiplication, keeping every eigenvalue in the
    # likelihood (including tiny positive values at fixed lambda = 0).
    p <- length(eigenvalues)
    scale <- max(1, max(eigenvalues))
    cutoff <- min(1e-9, p * .Machine$double.eps * scale)
    keep <- which(eigenvalues > cutoff)
    if (2 * length(keep) < p && min(decomposition$values) >= -cutoff) {
      U <- decomposition$vectors[, keep, drop = FALSE]
      # Cache diag(d) U' once so each sweep uses two ordinary products.
      spectrum$low_rank <- list(U = U, weighted_t = eigenvalues[keep] * t(U))
    }
  }
  if (record_timing) {
    spectrum$timing <- list(
      eigendecomposition_seconds = eigen_elapsed,
      projection_seconds = projection_elapsed,
      eigendecomposition_source = if (supplied) "supplied" else "computed")
  }
  spectrum
}

iw_check_reference_values <- function(eigenvalues) {
  scale <- max(1, max(abs(eigenvalues)))
  tolerance <- sqrt(.Machine$double.eps) * scale

  if (min(eigenvalues) < -tolerance) {
    stop(sprintf(
      paste0(
        "R0 is not positive semidefinite: its smallest eigenvalue is %.4g. ",
        "Repair R0 before fitting."
      ),
      min(eigenvalues)
    ))
  }
  eigenvalues[eigenvalues < 0] <- 0
  eigenvalues
}

# Three fixed probes cost O(J^2), do not touch the RNG, and catch many (not all)
# mismatched matrices or nonorthogonal bases. No J-by-J products are formed.
iw_check_reference_eigen <- function(R0, values, vectors) {
  J <- nrow(R0)
  probes <- cbind(rep(1, J), sin(seq_len(J)), cos(sqrt(2) * seq_len(J)))
  probes <- sweep(probes, 2L, sqrt(colSums(probes^2)), "/")
  projected <- crossprod(vectors, probes)
  orthogonal <- vectors %*% projected
  reconstructed <- vectors %*% (values * projected)
  target <- R0 %*% probes
  if (any(!is.finite(orthogonal)) || any(!is.finite(reconstructed)) ||
      any(sqrt(colSums((orthogonal - probes)^2)) > 1e-6) ||
      any(sqrt(colSums((reconstructed - target)^2)) >
          1e-6 * pmax(1, sqrt(colSums(target^2))))) {
    stop("R0_eigen failed consistency checks; use the full eigendecomposition of R0 in the same SNP order")
  }
  invisible(NULL)
}

iw_make_Rbar <- function(R0, lambda, bins = NULL, mixture = NULL) {
  if (!is.null(bins) || !is.null(mixture)) {
    op <- if (is.null(mixture)) {
      list(U = bins$U, weights = iw_bin_weights(bins, lambda), anchor = lambda[1L])
    } else mixture
    Rbar <- tcrossprod(sweep(op$U, 2L, op$weights, "*"), op$U)
    diag(Rbar) <- diag(Rbar) + op$anchor
    dimnames(Rbar) <- dimnames(R0)
    return((Rbar + t(Rbar)) / 2)
  }
  Rbar <- (1 - lambda) * R0
  diag(Rbar) <- diag(Rbar) + lambda
  (Rbar + t(Rbar)) / 2
}

# Evaluate log|Rbar(lambda)| and v' Rbar(lambda)^{-1} v using the spectrum.
iw_reference_summary <- function(reference_spectrum, lambda) {
  if (!is.null(reference_spectrum$bins)) lambda <- lambda[reference_spectrum$bins$bin]
  regularized_eigenvalues <-
    (1 - lambda) * reference_spectrum$eigenvalues + lambda
  if (any(!is.finite(regularized_eigenvalues)) ||
      any(regularized_eigenvalues <= 0)) {
    return(NULL)
  }

  list(
    quadratic_form = sum(
      reference_spectrum$projected_v_squared / regularized_eigenvalues
    ),
    log_determinant = sum(log(regularized_eigenvalues))
  )
}

# E_q(b' A b), evaluated without forming E_q(bb').
iw_second_moment_matrix <- function(effects, A) {
  total_mean <- Reduce(`+`, lapply(effects, `[[`, "mean"))
  value <- as.numeric(crossprod(total_mean, A %*% total_mean))
  diagonal <- diag(A)

  for (effect in effects) {
    value <- value +
      sum(effect$alpha * effect$second_moment * diagonal) -
      as.numeric(crossprod(effect$mean, A %*% effect$mean))
  }

  value
}

# E_q(b' b). This is the identity-matrix specialization of the function above.
iw_second_moment_identity <- function(effects) {
  total_mean <- Reduce(`+`, lapply(effects, `[[`, "mean"))
  value <- sum(total_mean^2)

  for (effect in effects) {
    value <- value +
      sum(effect$alpha * effect$second_moment) -
      sum(effect$mean^2)
  }

  value
}

# E_q{(v' b)^2}; vv' never needs to be formed for this calculation.
iw_second_moment_along_v <- function(effects, v) {
  total_mean <- Reduce(`+`, lapply(effects, `[[`, "mean"))
  value <- sum(v * total_mean)^2

  for (effect in effects) {
    value <- value +
      sum(effect$alpha * effect$second_moment * v^2) -
      sum(v * effect$mean)^2
  }

  max(0, value)
}

# Reuse R0 m_l from IBSS; no dense products or posterior covariance needed.
iw_second_moment_cached <- function(effects, reference_means, reference_diagonal) {
  total_mean <- Reduce(`+`, lapply(effects, `[[`, "mean"))
  value <- sum(total_mean * Reduce(`+`, reference_means))
  for (l in seq_along(effects)) {
    effect <- effects[[l]]
    value <- value + sum(effect$alpha * effect$second_moment * reference_diagonal) -
      sum(effect$mean * reference_means[[l]])
  }
  value
}
