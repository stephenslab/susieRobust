# IW profiled objective, null likelihood, spectra, and posterior moments.
# No numerical parameter search occurs here.

# Evaluate the q(omega)-profiled objective at ordinary model parameters.
# q(b) is fixed; its three quadratic moments are cached by the caller.
iw_profiled_objective <- function(
    eta0, lambda, v, N, reference_spectrum, posterior_moments) {
  reference <- iw_reference_summary(reference_spectrum, lambda)
  if (is.null(reference)) return(list(objective = -Inf))

  expected_b_Rbar_b <-
    (1 - lambda) * posterior_moments$expected_b_R0_b +
    lambda * posterior_moments$expected_b_squared
  chi <- max(0, N * (
    eta0 * expected_b_Rbar_b + N * posterior_moments$expected_v_b_squared))
  shape <- (eta0 + 3) / 2
  log_integral <- iw_gig_log_integral(shape, chi)
  objective <- iw_log_null_t(v, N, eta0, reference) + log_integral

  list(
    objective = objective,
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

iw_log_null_t <- function(
    v, N, eta0, reference_summary) {
  number_of_variants <- length(v)
  # Explicitly fixed concentrations can exceed the usual estimation range.
  # Avoid cancellation between two enormous lgamma values in that regime.
  if (eta0 > 1e8) {
    return(lgamma(number_of_variants / 2) -
      lbeta((eta0 + 2) / 2, number_of_variants / 2) -
      number_of_variants / 2 * (log(pi) + log(eta0) - log(N)) -
      reference_summary$log_determinant / 2 -
      (eta0 + number_of_variants + 2) / 2 *
        log1p(N * reference_summary$quadratic_form / eta0))
  }
  log_determinant_scale <-
    number_of_variants * log(eta0 / (N * (eta0 + 2))) +
    reference_summary$log_determinant

  lgamma((eta0 + number_of_variants + 2) / 2) -
    lgamma((eta0 + 2) / 2) -
    number_of_variants / 2 * log((eta0 + 2) * pi) -
    0.5 * log_determinant_scale -
    (eta0 + number_of_variants + 2) / 2 *
      log1p(N * reference_summary$quadratic_form / eta0)
}

# Compute the spectral quantities needed by every null-t evaluation. Tiny
# negative eigenvalues caused by roundoff are set to zero; a materially
# negative eigenvalue indicates that R0 is not a valid LD matrix.
iw_prepare_reference_spectrum <- function(v, R0) {
  decomposition <- eigen(R0, symmetric = TRUE)
  eigenvalues <- decomposition$values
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
  projected_v <- as.numeric(crossprod(decomposition$vectors, v))

  list(
    eigenvalues = eigenvalues,
    projected_v_squared = projected_v^2
  )
}

iw_make_Rbar <- function(R0, lambda) {
  Rbar <- (1 - lambda) * R0
  diag(Rbar) <- diag(Rbar) + lambda
  (Rbar + t(Rbar)) / 2
}

# Evaluate log|Rbar(lambda)| and v' Rbar(lambda)^{-1} v using the spectrum.
iw_reference_summary <- function(reference_spectrum, lambda) {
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
