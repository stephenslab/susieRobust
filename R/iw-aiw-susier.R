# Upstream sufficient-statistics adapters for IW and AIW.
# Only exported susieR interfaces are used in production.

aiw_fit_rss <- function(v, R_rss, N, L, prior_weights,
                           scaled_prior_variance, estimate_prior_variance,
                           max_iter, tol) {
  fit <- iw_aiw_susie_ss_function()(
    XtX = N * R_rss, Xty = N * v, yty = N, n = N, L = L,
    residual_variance = 1, estimate_residual_variance = FALSE,
    scaled_prior_variance = scaled_prior_variance,
    estimate_prior_variance = estimate_prior_variance,
    prior_weights = prior_weights, standardize = FALSE,
    check_prior = FALSE, coverage = NULL, max_iter = max_iter, tol = tol)
  if (!isTRUE(fit$converged)) {
    message <- paste0("SuSiE-RSS did not converge for L = ", L,
         " within max_iter = ", max_iter, ". AIW selection aborted; ",
         "no candidate was dropped or selected. Inspect LD/summary-statistic ",
         "consistency and retry with a larger max_iter if appropriate.")
    stop(structure(list(message = message, call = NULL,
      diagnostics = list(converged = FALSE, stage = "rss", L = L,
        posterior = list(converged = FALSE, iterations = fit$niter,
                         max_iter = max_iter))),
      class = c("aiw_rss_convergence_error", "error", "condition")))
  }
  if (nrow(fit$alpha) != L || ncol(fit$alpha) != length(v)) {
    stop("The RSS fit changed the requested number of components or variants")
  }
  # Compute credible sets only at final reporting, using the chosen purity
  # matrix. Older susieR versions also omit PIPs when coverage is NULL.
  fit$pip <- susieR::susie_get_pip(fit)
  fit
}

# Standard SuSiE-RSS fit from the marginal association vector v and LD R.
iw_fit_rss <- function(
    v, R, N, L = 5L, prior_variance = 0.2,
    max_iter = 500L, tol = 1e-3) {
  iw_aiw_require_susieR()
  v <- as.numeric(v)
  R <- as.matrix(R)
  if (!all(dim(R) == c(length(v), length(v)))) {
    stop("R must be a square matrix matching v")
  }
  fit <- iw_aiw_susie_ss_function()(
    XtX = N * R, Xty = N * v, yty = N, n = N, L = as.integer(L),
    scaled_prior_variance = prior_variance,
    estimate_prior_variance = TRUE,
    residual_variance = 1,
    estimate_residual_variance = FALSE,
    standardize = FALSE,
    check_prior = FALSE,
    coverage = NULL,
    max_iter = as.integer(max_iter), tol = tol
  )
  # Defer purity filtering to final reporting and retain PIPs on all versions.
  fit$pip <- susieR::susie_get_pip(fit)
  fit
}

# Resolve only exported upstream interfaces, never private susieR symbols.
iw_aiw_susie_ss_function <- function() {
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

iw_aiw_require_susieR <- function() {
  if (!requireNamespace("susieR", quietly = TRUE)) {
    stop("Install the susieR package before fitting these models")
  }
}
