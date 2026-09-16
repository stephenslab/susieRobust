# Stable GIG integrals, inverse-omega moments, softmax, and triangular solves.

collapsed_r_gig_inverse_omega_mean <- function(shape, chi) {
  stopifnot(shape > 1, chi >= 0)
  if (chi == 0 || collapsed_r_small_chi(shape, chi)) {
    return(1 / (2 * (shape - 1)))
  }

  value <- exp(
    collapsed_r_log_bessel_k(sqrt(chi), shape - 1) -
      collapsed_r_log_bessel_k(sqrt(chi), shape) -
      0.5 * log(chi)
  )
  if (is.finite(value) && value > 0) return(value)

  collapsed_r_gig_numeric_summary(shape, chi)$inverse_omega_mean
}

collapsed_r_gig_log_integral <- function(shape, chi) {
  stopifnot(shape > 1, chi >= 0)
  if (chi == 0) return(0)

  # This expansion is accurate when chi is small relative to shape^2 and
  # avoids loss of precision in high-order Bessel functions.
  if (collapsed_r_small_chi(shape, chi)) {
    first_order <- -chi / (4 * (shape - 1))
    second_order <- if (shape > 2) {
      chi^2 / (32 * (shape - 1)^2 * (shape - 2))
    } else {
      0
    }
    return(min(first_order + second_order, 0))
  }

  value <- log(2) + shape / 2 * log(chi) +
    collapsed_r_log_bessel_k(sqrt(chi), shape) -
    shape * log(2) - lgamma(shape)

  if (is.finite(value) && value <= 1e-8) return(min(value, 0))
  collapsed_r_gig_numeric_summary(shape, chi)$log_integral
}

collapsed_r_gig_chisq_kl <- function(
    chi, inverse_omega_mean, log_integral) {
  if (chi == 0) return(0)
  max(0, -chi * inverse_omega_mean / 2 - log_integral)
}

collapsed_r_log_bessel_k <- function(x, order) {
  log(besselK(x, order, expon.scaled = TRUE)) - x
}

collapsed_r_small_chi <- function(shape, chi) {
  chi <= max(1e-10, 1e-4 * shape^2)
}

# Numerically evaluate
#
#   E_{omega ~ chi-square(2 * shape)} exp{-chi / (2 omega)}
#
# when direct Bessel-function evaluation is unstable.
collapsed_r_gig_numeric_summary <- function(
    shape, chi, relative_tolerance = 1e-9) {
  stopifnot(shape > 1, chi >= 0)
  if (chi == 0) {
    return(list(
      log_integral = 0,
      inverse_omega_mean = 1 / (2 * (shape - 1))
    ))
  }

  integrate_log_kernel <- function(power) {
    log_integrand <- function(log_y) {
      y <- exp(log_y)
      power * log_y - y - chi / (4 * y)
    }

    mode_y <- (power + sqrt(power^2 + chi)) / 2
    mode_log_y <- log(mode_y)
    maximum <- log_integrand(mode_log_y)
    target <- maximum - 45

    find_bound <- function(direction) {
      bound <- mode_log_y
      step <- 0.5
      for (attempt in seq_len(100L)) {
        bound <- bound + direction * step
        value <- log_integrand(bound)
        if (!is.finite(value) || value <= target) return(bound)
        step <- min(4, 1.35 * step)
      }
      stop("Could not bracket the GIG log-integral")
    }

    lower <- find_bound(-1)
    upper <- find_bound(1)
    scaled_integrand <- function(log_y) {
      exp(vapply(log_y, log_integrand, numeric(1)) - maximum)
    }
    integral <- stats::integrate(
      scaled_integrand,
      lower = lower,
      upper = upper,
      rel.tol = relative_tolerance,
      subdivisions = 500L,
      stop.on.error = TRUE
    )$value

    log(integral) + maximum
  }

  log_denominator <- integrate_log_kernel(shape)
  log_numerator_without_half <- integrate_log_kernel(shape - 1)

  list(
    log_integral = log_denominator - lgamma(shape),
    inverse_omega_mean = 0.5 * exp(
      log_numerator_without_half - log_denominator
    )
  )
}

collapsed_r_softmax <- function(log_weights) {
  shifted <- log_weights - max(log_weights)
  weights <- exp(shifted)
  weights / sum(weights)
}

aiw_solve_chol <- function(chol_matrix, rhs) {
  backsolve(chol_matrix, forwardsolve(t(chol_matrix), rhs))
}
