# Gaussian SER on sufficient statistics, with a scalar empirical-Bayes prior.
# The optimization bounds, numerical prior-weight adjustment and null decision
# reproduce the standard fixed-residual-variance path of susieR 0.16.6.
# The posterior formulas are also used by the internal PIW IBSS engine.
iw_piw_ser_update <- function(Xty, diagonal, residual_variance, V, prior_weights,
                              estimate_prior_variance = TRUE) {
  betahat <- (1 / diagonal) * Xty
  shat2 <- residual_variance / diagonal
  evaluate <- function(variance) {
    safe_shat2 <- pmax(shat2, .Machine$double.eps)
    lbf <- -0.5 * log(1 + variance / safe_shat2) +
      0.5 * betahat^2 * variance / (safe_shat2 * (variance + safe_shat2))
    lpo <- lbf + log(prior_weights + sqrt(.Machine$double.eps))
    weights <- exp(lpo - max(lpo))
    list(alpha = weights / sum(weights), lbf = lbf,
         loglik = log(sum(weights)) + max(lpo))
  }
  if (estimate_prior_variance) {
    objective <- function(logV) -evaluate(exp(logV))$loglik
    optimum <- stats::optim(log(max(c(betahat^2 - shat2, 1))), objective,
                            method = "Brent", lower = -30, upper = 15)$par
    if (objective(optimum) <= objective(log(V))) V <- exp(optimum)
    if (evaluate(0)$loglik >= evaluate(V)$loglik) V <- 0
  }
  posterior <- evaluate(V)
  variance <- V * shat2 / (V + shat2)
  mu <- variance / shat2 * betahat
  mu2 <- variance + mu^2
  alpha <- posterior$alpha
  KL <- -posterior$loglik - 0.5 * sum((-2 * alpha * mu * betahat + alpha * mu2) / shat2)
  list(alpha = alpha, mu = mu, mu2 = mu2, V = V, KL = KL,
       lbf = posterior$loglik, lbf_variable = posterior$lbf)
}

# Standalone single-effect fallback: no LD matrix or IBSS residual is needed.
# Keep the existing ELBO convergence rule and iteration-limit diagnostics.
iw_ser_ss <- function(v, N, prior_variance = 0.2, max_iter = 500L, tol = 1e-3) {
  p <- length(v)
  weights <- rep(1 / p, p)
  V <- prior_variance * N / (N - 1)
  elbo <- numeric(max_iter)
  converged <- FALSE
  for (iteration in seq_len(max_iter)) {
    effect <- iw_piw_ser_update(N * v, rep(N, p), 1, V, weights)
    V <- effect$V
    b <- effect$alpha * effect$mu
    er2 <- N - 2 * sum(b * (N * v)) + sum(b * (N * b)) -
      sum((b * N) * b) + sum(effect$alpha * effect$mu2 * N)
    elbo[iteration] <- -N / 2 * log(2 * pi) - er2 / 2 - effect$KL
    if (iteration > 1L) {
      change <- elbo[iteration] - elbo[iteration - 1L]
      if (change >= 0 && change < tol) { converged <- TRUE; break }
    }
  }
  if (!converged) warning("IBSS algorithm did not converge in ", max_iter, " iterations!", call. = FALSE)
  if (effect$V < 1e-9) {
    effect$V <- effect$KL <- effect$lbf <- 0
    effect$alpha <- weights
    effect$mu <- effect$mu2 <- effect$lbf_variable <- rep(0, p)
  }
  for (field in c("alpha", "mu", "mu2", "lbf_variable")) effect[[field]] <- matrix(effect[[field]], 1L)
  effect$sigma2 <- 1
  effect$pi <- weights
  effect$null_index <- 0
  effect$XtXr <- N * as.vector(effect$alpha * effect$mu)
  effect$X_column_scale_factors <- rep(1, p)
  effect$intercept <- NA_real_
  effect$elbo <- elbo[seq_len(iteration)]
  effect$niter <- iteration
  effect$converged <- converged
  effect$pip <- iw_piw_get_pip(effect)
  class(effect) <- "susie"
  effect
}
