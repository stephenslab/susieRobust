# Internal sufficient-statistics IBSS engine for PIW's RSS candidates.
# Deliberately limited to unstandardized statistics and fixed residual variance;
# this is not a replacement for every option in the public susieR interface.
piw_susie_ss <- function(XtX, Xty, yty, n, L,
    residual_variance = 1, estimate_residual_variance = FALSE,
    scaled_prior_variance = 0.2, estimate_prior_variance = TRUE,
    prior_weights = NULL, standardize = FALSE, check_prior = FALSE,
    coverage = NULL, max_iter = 500L, tol = 1e-3,
    min_abs_corr = 0.5, n_purity = ncol(XtX)) {
  if (standardize || estimate_residual_variance || check_prior) {
    stop("Internal PIW RSS fitting requires unstandardized statistics, fixed residual variance and check_prior = FALSE")
  }
  XtX <- as.matrix(XtX)
  Xty <- as.numeric(Xty)
  p <- length(Xty)
  if (!is.numeric(XtX) || !identical(dim(XtX), c(p, p)) ||
      any(!is.finite(XtX)) || any(!is.finite(Xty)) || any(diag(XtX) <= 0)) {
    stop("XtX and Xty must be finite, conformable sufficient statistics with a positive diagonal")
  }
  iw_piw_validate_scalar(n, "n", lower = 1)
  iw_piw_validate_scalar(yty, "yty", lower = 0)
  iw_piw_validate_scalar(residual_variance, "residual_variance", lower = 0)
  if (n <= 1 || yty <= 0 || residual_variance <= 0) {
    stop("n must exceed one; yty and residual_variance must be positive")
  }
  iw_piw_validate_scalar(L, "L", lower = 1, upper = p, integer = TRUE)
  iw_piw_validate_scalar(max_iter, "max_iter", lower = 1, integer = TRUE)
  iw_piw_validate_scalar(tol, "tol", lower = 0)
  if (tol == 0) stop("tol must be positive")
  iw_piw_validate_flag(estimate_prior_variance, "estimate_prior_variance")
  if (is.null(prior_weights)) prior_weights <- rep(1 / p, p)
  if (length(prior_weights) != p || any(!is.finite(prior_weights)) ||
      any(prior_weights < 0) || sum(prior_weights) <= 0) stop("Invalid prior weights")
  prior_weights <- prior_weights / sum(prior_weights)
  if (!length(scaled_prior_variance) %in% c(1L, L) ||
      any(!is.finite(scaled_prior_variance)) || any(scaled_prior_variance < 0)) {
    stop("Invalid scaled prior variance")
  }
  L <- as.integer(L)
  V <- rep(scaled_prior_variance, length.out = L) * yty / (n - 1)
  alpha <- matrix(1 / p, L, p)
  mu <- mu2 <- matrix(0, L, p)
  lbf_variable <- matrix(NA_real_, L, p)
  KL <- lbf <- numeric(L)
  fitted <- numeric(p)
  diagonal <- diag(XtX)
  elbo <- numeric(max_iter)
  converged <- FALSE
  for (iteration in seq_len(max_iter)) {
    for (l in seq_len(L)) {
      without <- fitted - as.vector(XtX %*% (alpha[l, ] * mu[l, ]))
      effect <- iw_piw_ser_update(Xty - without, diagonal, residual_variance,
                                  V[l], prior_weights, estimate_prior_variance)
      alpha[l, ] <- effect$alpha
      mu[l, ] <- effect$mu
      mu2[l, ] <- effect$mu2
      V[l] <- effect$V
      KL[l] <- effect$KL
      lbf[l] <- effect$lbf
      lbf_variable[l, ] <- effect$lbf_variable
      fitted <- without + as.vector(XtX %*% (alpha[l, ] * mu[l, ]))
    }
    B <- alpha * mu
    mean <- colSums(B)
    er2 <- yty - 2 * sum(mean * Xty) + sum(mean * (XtX %*% mean)) -
      sum(rowSums((B %*% XtX) * B)) + sum(as.vector((alpha * mu2) %*% diagonal))
    elbo[iteration] <- -n / 2 * log(2 * pi * residual_variance) -
      er2 / (2 * residual_variance) - sum(KL)
    if (!is.finite(elbo[iteration])) stop("Non-finite RSS ELBO")
    if (iteration > 1L) {
      change <- elbo[iteration] - elbo[iteration - 1L]
      if (change >= 0 && change < tol) { converged <- TRUE; break }
    }
  }
  if (!converged) warning("IBSS algorithm did not converge in ", max_iter, " iterations!", call. = FALSE)
  inactive <- which(V < 1e-9)
  if (length(inactive)) {
    V[inactive] <- KL[inactive] <- lbf[inactive] <- 0
    alpha[inactive, ] <- rep(prior_weights, each = length(inactive))
    mu[inactive, ] <- mu2[inactive, ] <- lbf_variable[inactive, ] <- 0
  }
  fit <- structure(list(alpha = alpha, mu = mu, mu2 = mu2, V = V, KL = KL,
    lbf = lbf, lbf_variable = lbf_variable, sigma2 = residual_variance,
    pi = prior_weights, null_index = 0, XtXr = fitted,
    X_column_scale_factors = rep(1, p), intercept = NA_real_,
    elbo = elbo[seq_len(iteration)],
    niter = iteration, converged = converged), class = "susie")
  fit$pip <- iw_piw_get_pip(fit)
  if (!is.null(coverage)) fit$sets <- iw_piw_get_cs(fit, stats::cov2cor(XtX),
    coverage = coverage, min_abs_corr = min_abs_corr)
  if (!is.null(colnames(XtX))) {
    for (field in c("alpha", "mu", "mu2", "lbf_variable")) {
      colnames(fit[[field]]) <- colnames(XtX)
    }
    names(fit$pip) <- colnames(XtX)
  }
  fit
}
