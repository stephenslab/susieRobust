# Convert an internal collapsed-R fit to the core layout returned by susieR.
# A genuine susie fit is returned unchanged apart from refreshing its PIPs.
iw_as_susie_object <- function(fit) {
  if (inherits(fit, "susie")) {
    fit$pip <- iw_get_pip(fit)
    return(fit)
  }
  if (is.null(fit$alpha) || is.null(fit$effects)) {
    stop("Cannot convert the internal fit to a susie-compatible object")
  }
  result <- list(
    alpha = as.matrix(fit$alpha),
    lbf = fit$lbf,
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
