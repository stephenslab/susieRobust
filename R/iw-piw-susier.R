# Shared upstream RSS fitting and conversion to susie-compatible objects.
# Only exported susieR interfaces are used in production.

fit_rss <- function(
    v, R, N, L, scaled_prior_variance = 0.2,
    estimate_prior_variance = TRUE, prior_weights = NULL,
    max_iter = 500L, tol = 1e-3) {
  fit <- iw_piw_susie_ss_function()(
    XtX = N * R, Xty = N * v, yty = N, n = N, L = as.integer(L),
    residual_variance = 1, estimate_residual_variance = FALSE,
    scaled_prior_variance = scaled_prior_variance,
    estimate_prior_variance = estimate_prior_variance,
    prior_weights = prior_weights, standardize = FALSE,
    check_prior = FALSE, coverage = NULL, max_iter = as.integer(max_iter), tol = tol)
  if (nrow(fit$alpha) != L || ncol(fit$alpha) != length(v)) {
    stop("The RSS fit changed the requested number of components or variants")
  }
  # Final reporting applies the caller's purity matrix. Older susieR versions
  # also omit PIPs when coverage is NULL, so refresh them explicitly.
  fit$pip <- susieR::susie_get_pip(fit)
  fit
}

# Resolve only exported upstream interfaces, never private susieR symbols.
iw_piw_susie_ss_function <- function() {
  exports <- getNamespaceExports("susieR")
  for (name in c("susie_ss", "susie_suff_stat")) {
    if (name %in% exports) return(getExportedValue("susieR", name))
  }
  stop("susieR does not export susie_ss() or susie_suff_stat()")
}

# Convert an internal collapsed-R fit to the core layout returned by susieR.
# A genuine susie fit is returned unchanged apart from refreshing its PIPs.
iw_as_susie_object <- function(fit) {
  if (inherits(fit, "susie")) {
    fit$pip <- susieR::susie_get_pip(fit)
    return(fit)
  }
  if (is.null(fit$alpha) || is.null(fit$effects)) {
    stop("Cannot convert the internal fit to a susie-compatible object")
  }
  result <- list(
    alpha = as.matrix(fit$alpha),
    mu = do.call(rbind, lapply(fit$effects, `[[`, "mu")),
    mu2 = do.call(rbind, lapply(fit$effects, `[[`, "m2")),
    V = as.numeric(fit$sigma2),
    pip = as.numeric(fit$pip),
    elbo = as.numeric(fit$elbo),
    converged = isTRUE(fit$converged),
    niter = length(fit$elbo),
    sets = NULL
  )
  class(result) <- "susie"
  result
}

iw_piw_require_susieR <- function() {
  if (!requireNamespace("susieR", quietly = TRUE)) {
    stop("Install the susieR package before fitting these models")
  }
}
