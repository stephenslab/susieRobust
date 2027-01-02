# Optional IW fallback, set partitioning and Gaussian single-effect regression.

iw_apply_ser_fallback <- function(
    object, v, N, R = NULL, coverage = 0.95, min_abs_corr = 0.5,
    partition_ser = FALSE,
    max_partition_sets = 3L, min_partition_probability = 0.1,
    prior_variance = 0.2, max_iter = 500L, tol = 1e-3) {
  fit <- iw_unwrap_fit(object)
  R <- iw_selected_ld(object, R)
  if (is.null(R)) stop("Supply the LD matrix R used to assess purity")
  credible_sets <- iw_get_credible_sets(
    object, R = R, coverage = coverage, min_abs_corr = min_abs_corr
  )
  raw_sets <- iw_cs_list(credible_sets)
  if (length(raw_sets) > 1L) {
    return(structure(list(
      raw_sets = raw_sets, reported_sets = raw_sets,
      fallback_used = FALSE, partition_used = FALSE,
      partition = NULL, reported_fit = fit, pip = iw_pip(fit),
      raw_credible_sets = credible_sets
    ), class = "iw_postprocessed_fit"))
  }

  ser <- iw_fit_ser_rss(
    v = v, N = N, coverage = coverage, prior_variance = prior_variance,
    max_iter = max_iter, tol = tol
  )
  partition <- if (isTRUE(partition_ser)) {
    iw_partition_ser_set(
      fit = ser$fit, ser_set = ser$cs[[1L]], R = R,
      min_abs_corr = min_abs_corr, max_sets = max_partition_sets,
      min_probability = min_partition_probability
    )
  } else {
    list(
      sets = ser$cs, partition_used = FALSE, number_of_sets = 1L,
      original_purity = iw_minimum_set_correlation(ser$cs[[1L]], R),
      partition_purity = NULL, partition_probability = NULL,
      representatives = NULL, reason = "partition_disabled"
    )
  }
  reported_sets <- partition$sets[vapply(partition$sets, function(set) {
    iw_minimum_set_correlation(set, R) >= min_abs_corr
  }, logical(1))]
  structure(list(
    raw_sets = raw_sets, reported_sets = reported_sets,
    unfiltered_reported_sets = partition$sets,
    fallback_used = TRUE, partition_used = partition$partition_used,
    partition = partition, reported_fit = ser$fit,
    pip = iw_pip(ser$fit), raw_credible_sets = credible_sets
  ), class = "iw_postprocessed_fit")
}

# Rare rescue for an impure SER set. Complete-linkage clustering is accepted
# only if every child set is pure, carries enough SER probability, and has a
# representative separated from the representatives of the other child sets.
iw_partition_ser_set <- function(
    fit, ser_set, R, min_abs_corr = 0.5, max_sets = 3L,
    min_probability = 0.1) {
  probability <- as.numeric(fit$alpha[1L, ])
  ser_set <- unique(as.integer(ser_set))
  if (!inherits(R, "iw_ld_operator")) R <- as.matrix(R)
  original_purity <- iw_minimum_set_correlation(ser_set, R)
  no_partition <- function(reason) list(
    sets = list(ser_set), partition_used = FALSE, number_of_sets = 1L,
    original_purity = original_purity, reason = reason
  )
  if (length(ser_set) < 2L) return(no_partition("set_has_fewer_than_two_variants"))
  if (original_purity >= min_abs_corr) {
    return(no_partition("original_set_is_already_pure"))
  }

  absolute_ld <- abs(R[ser_set, ser_set, drop = FALSE])
  absolute_ld[!is.finite(absolute_ld)] <- 0
  diag(absolute_ld) <- 1
  distance <- 1 - absolute_ld
  distance[distance < 0] <- 0
  clustering <- stats::hclust(
    stats::as.dist(distance), method = "complete"
  )
  largest_candidate <- min(as.integer(max_sets), length(ser_set))
  for (number_of_sets in seq.int(2L, largest_candidate)) {
    membership <- stats::cutree(clustering, k = number_of_sets)
    candidate_sets <- unname(split(ser_set, membership))
    candidate_purity <- vapply(
      candidate_sets, iw_minimum_set_correlation, numeric(1), R = R
    )
    if (any(candidate_purity < min_abs_corr)) next
    candidate_probability <- vapply(candidate_sets, function(variants) {
      sum(probability[variants])
    }, numeric(1))
    if (any(candidate_probability < min_probability)) next
    representatives <- vapply(candidate_sets, function(variants) {
      variants[which.max(probability[variants])]
    }, integer(1))
    representative_ld <- abs(R[representatives, representatives, drop = FALSE])
    if (any(representative_ld[upper.tri(representative_ld)] >= min_abs_corr)) {
      next
    }
    names(candidate_sets) <- paste0("SER", seq_along(candidate_sets))
    return(list(
      sets = candidate_sets, partition_used = TRUE,
      number_of_sets = number_of_sets, original_purity = original_purity,
      partition_purity = candidate_purity,
      partition_probability = candidate_probability,
      representatives = representatives,
      reason = "partition_passed_all_checks"
    ))
  }
  no_partition("no_two_or_three_set_partition_passed_all_checks")
}

iw_fit_ser_rss <- function(
    v, N, coverage = 0.95, prior_variance = 0.2,
    max_iter = 500L, tol = 1e-3) {
  fit <- iw_ser_ss(v, N, prior_variance, max_iter, tol)
  probability <- as.numeric(fit$alpha[1L, ])
  ordered <- order(probability, decreasing = TRUE)
  cutoff <- which(cumsum(probability[ordered]) >= coverage)[1L]
  list(fit = fit, cs = list(ordered[seq_len(cutoff)]))
}

# Gaussian SER on sufficient statistics, with a scalar empirical-Bayes prior.
# The optimization bounds, numerical prior-weight adjustment and null decision
# reproduce the standard fixed-residual-variance path of susieR 0.16.6.
iw_ser_update <- function(Xty, diagonal, residual_variance, V, prior_weights,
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
    effect <- iw_ser_update(N * v, rep(N, p), 1, V, weights)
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
  effect$pip <- iw_get_pip(effect)
  class(effect) <- "susie"
  effect
}
