# GIG normalizer and moments for SuSiE-IW. Center and rescale the integral
# directly: exp(x) K_a(x) can overflow at large a, and even adaptive integration
# on a fixed log-omega interval can miss the peak as eta0 grows.

iw_gig_inverse_omega_mean <- function(shape, chi) {
  iw_gig_centered(shape, chi)[[2L]]
}

iw_gig_log_integral <- function(shape, chi) {
  iw_gig_centered(shape, chi, log_only = TRUE)
}

iw_gig_chisq_kl <- function(
    chi, inverse_omega_mean, log_integral) {
  if (chi == 0) return(0)
  max(0, -chi * inverse_omega_mean / 2 - log_integral)
}

# Z = E[exp(-chi / (2 omega))] under omega ~ chi-square(2 a).
# Return log Z, E[1/omega] and E[log(omega/2)] - digamma(a), where the
# expectations are under the tilted distribution. These give d log Z / d chi
# (minus half the inverse moment) and d log Z / d a (the last entry).
# The scalar optimizer requests just log Z.
iw_gig_centered <- local({
  # Trapezoid grids in units of peak width. The left tail of the inverse
  # moment decays slowest at the IW shape limit a = 1.5 and chi near zero.
  fine <- (-384:48) / 4
  medium <- (-66:36) / 3
  coarse <- (-27:21) / 2

  function(shape, chi, log_only = FALSE) {
    a <- as.numeric(shape)
    chi <- as.numeric(chi)
    if (!is.finite(a) || a < 1.5 || !is.finite(chi) || chi < 0) {
      stop("IW requires finite shape >= 1.5 and finite chi >= 0")
    }
    if (chi == 0) {
      if (log_only) return(0)
      return(c(0, 0.5 / (a - 1), 0))
    }

    # In s = log(omega/2), the log kernel is a*s - exp(s) - chi*exp(-s)/4.
    # Its mode is log(a + u), with curvature -D. Rationalizing D - a gives
    # 2*u without subtracting nearly equal values.
    D <- sqrt(a * a + chi)
    if (!is.finite(D)) D <- a * sqrt(1 + (chi / a) / a)
    u <- (chi / D) / (2 * (1 + a / D))
    if (D > 64) {
      t <- coarse
      step <- 0.5
    } else if (D > 8) {
      t <- medium
      step <- 1 / 3
    } else {
      t <- fine
      step <- 0.25
    }

    # x = s - log(a + u). Subtract the log kernel at the mode analytically.
    x <- t / sqrt(D)
    if (D > 1e4) {
      # Here |x| <= 0.135. Expand sinh(x) - x to avoid cancellation.
      x2 <- x * x
      skew <- x * x2 / 6 * (1 + x2 / 20 * (1 + x2 / 42 * (1 + x2 / 72)))
      log_weights <- -D * (2 * sinh(x / 2)^2) - a * skew
    } else {
      log_weights <- -a * (expm1(x) - x) - 4 * u * sinh(x / 2)^2
    }
    weights <- exp(log_weights)
    total <- sum(weights)

    # Combine the mode height, Jacobian and gamma normalizer. For large a
    # evaluate the Stirling remainder directly, preserving low-order digits.
    if (a > 32) {
      r <- 1 / a
      r2 <- r * r
      constant <- -0.5 * log(2 * pi) -
        r * (1/12 - r2 * (1/360 - r2 * (1/1260 - r2/1680)))
    } else {
      constant <- (a - 0.5) * log(a) - a - lgamma(a)
    }
    shift <- log1p(u / a)
    log_z <- constant + a * shift - 2 * u - 0.5 * log1p(2 * u / a) +
      log(step * total)
    # Near chi = 0 rounding can exceed the distance to either bound.
    # The lower bound follows by Jensen's inequality under the prior.
    lower <- -0.25 * chi / (a - 1)
    if (log_z < lower || log_z >= 0) {
      if (max(lower - log_z, log_z) > 1e-12 * max(1, abs(log_z))) {
        stop("IW log normalizer violates its analytical bounds")
      }
      log_z <- lower
    }
    if (log_only) return(log_z)

    log_minus_psi <- if (a > 32) {
      r / 2 + r2 * (1/12 - r2 * (1/120 - r2 * (1/252 - r2/240)))
    } else {
      log(a) - digamma(a)
    }
    c(log_z,
      0.5 * (sum(weights * exp(-x)) / total) / (a + u),
      log_minus_psi + shift + sum(weights * x) / total)
  }
})
