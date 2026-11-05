# Recognize the exact single-effect posterior without requiring an ELBO repeat.
# The upstream fit estimates V (when requested); conditional on that V and
# fixed residual variance one, a single RSS effect has closed-form moments.
piw_validate_ser <- function(fit, v, R, N) {
  J <- length(v)
  valid <- length(fit$V) == 1L && is.finite(fit$V) && fit$V >= 0 &&
    identical(dim(fit$alpha), c(1L, J)) &&
    identical(dim(fit$mu), c(1L, J)) && identical(dim(fit$mu2), c(1L, J)) &&
    all(is.finite(c(fit$alpha, fit$mu, fit$mu2, fit$KL, fit$elbo))) &&
    length(fit$KL) == 1L && length(fit$elbo) >= 1L &&
    all(fit$alpha >= 0) && abs(sum(fit$alpha) - 1) < 1e-8
  if (!valid) stop("Invalid single-effect RSS posterior ",
                   "(probabilities, moments, V, KL or ELBO); cannot certify SER convergence")

  # s_j^2 = V / (1 + N R_jj V), m_j = N v_j s_j^2.
  # This also handles the degenerate V = 0 posterior without dividing by V.
  variance <- fit$V / (1 + N * diag(R) * fit$V)
  mean <- N * v * variance
  second_moment <- variance + mean^2
  matches <- function(actual, expected) {
    all(is.finite(expected)) &&
      all(abs(as.numeric(actual) - expected) <= 1e-8 * (1 + abs(expected)))
  }
  if (!matches(fit$mu, mean) || !matches(fit$mu2, second_moment)) {
    stop("Single-effect RSS moments do not match the exact SER posterior")
  }
  fit$ser_posterior_verified <- TRUE
  fit$rss_convergence_reason <- "single_effect_exact"
  fit$converged <- TRUE
  fit
}
