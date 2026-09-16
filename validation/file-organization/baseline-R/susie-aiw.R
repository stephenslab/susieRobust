# SuSiE-AIW: the candidate-selection loop comes first, followed by the
# public interface and active-configuration calculations. See aiw-parameters.R
# for cached likelihoods, and aiw-optimization.R for the joint parameter search.

fit_aiw <- function(
    v, R0, N, L = seq_len(min(5L, ncol(R0) - 1L)),
    lambda_min = 1e-5, lambda_max = 0.2, lambda_init = NULL,
    rss_ridge = 1e-6, scaled_prior_variance = 0.2,
    estimate_prior_variance = TRUE, prior_weights = NULL,
    max_iter = 200L, tol = 1e-3, selection_tolerance = 1e-3,
    coverage = 0.95, min_abs_corr = 0.5,
    optimizer_starts = 5L, optimizer_control = list(),
    keep_fits = TRUE, verbose = FALSE,
    lambda_fixed = NULL, eta0_fixed = NULL, purity_matrix = "R0",
    eta0_min = 1e-6) {
  supplied_call <- match.call()
  inputs <- aiw_validate_inputs(
    v, R0, N, L, lambda_min, lambda_max, lambda_init, rss_ridge,
    scaled_prior_variance, estimate_prior_variance, prior_weights,
    max_iter, tol, selection_tolerance, coverage, min_abs_corr,
    optimizer_starts, optimizer_control, keep_fits, verbose,
    lambda_fixed, eta0_fixed, purity_matrix, eta0_min)
  v <- inputs$v
  R0 <- inputs$R0
  J <- length(v)
  L_candidates <- inputs$L
  prior_weights <- inputs$prior_weights
  lambda_min <- inputs$lambda_min
  lambda_max <- inputs$lambda_max
  lambda_fixed <- inputs$lambda_fixed
  eta0_fixed <- inputs$eta0_fixed
  if (!is.null(lambda_fixed)) lambda_init <- lambda_fixed

  # 1. Prepare the fixed RSS reference and cache the full reference spectrum.
  reference <- aiw_spectrum(R0, v)
  if (min((1 - lambda_min) * reference$values + lambda_min) <= 0) {
    stop("Use a positive lambda_min or lambda_fixed when R0 is singular")
  }
  R_rss <- (1 - rss_ridge) * R0 + rss_ridge * diag(J)
  fits <- vector("list", length(L_candidates))
  scores <- vector("list", length(L_candidates))
  configurations <- vector("list", length(L_candidates))
  optimizations <- vector("list", length(L_candidates))
  names(fits) <- names(configurations) <- names(optimizations) <-
    as.character(L_candidates)

  for (i in seq_along(L_candidates)) {
    # 2. Fit RSS once for this candidate and freeze its posterior and priors.
    fit <- tryCatch(aiw_fit_rss(v, R_rss, N, L_candidates[i], prior_weights,
      scaled_prior_variance, estimate_prior_variance, max_iter, tol),
      aiw_rss_convergence_error = function(error) {
        error$diagnostics$completed_candidates <- if (i > 1L) {
          do.call(rbind, scores[seq_len(i - 1L)])
        } else data.frame()
        stop(error)
      })
    configuration <- aiw_dominant_configuration(fit$alpha, fit$V)
    fixed <- aiw_fixed_score(fit, v, R_rss, N, configuration)

    # 3. Jointly maximize the inactive t likelihood over the free parameters.
    # Repeated locations enter once; exactly zero-variance components do not
    # enter the active block. Fixed lambda uses equal effective bounds.
    cache <- aiw_prepare_configuration(v, R0, N, configuration$gamma, reference)
    optimized <- aiw_optimize_parameters(cache, lambda_min, lambda_max,
      lambda_init, optimizer_starts, optimizer_control, eta0_fixed, inputs$eta0_min)
    if (!optimized$converged) {
      warning("The joint parameter search did not meet its stationarity tolerance for L = ",
              L_candidates[i])
    }

    # 4. Add the frozen active expectation and full original RSS KL penalty.
    inactive_loglik <- optimized$inactive_loglik
    objective <- fixed$active_loglik + inactive_loglik - fixed$KL
    if (!is.finite(objective)) stop("Non-finite AIW score for L = ", L_candidates[i])

    scores[[i]] <- aiw_candidate_diagnostics(
      L_candidates[i], fit, configuration, fixed, optimized, inactive_loglik, objective)
    fits[[i]] <- fit
    configurations[[i]] <- configuration
    optimizations[[i]] <- optimized
    if (verbose) message(sprintf(
      "L=%d lambda=%.6g eta0=%.6g AIW score=%.6f (%s)",
      L_candidates[i], optimized$lambda, optimized$eta0, objective, optimized$boundary))
  }

  # 5. Select a candidate, favoring the smaller count within the score tolerance.
  scores <- do.call(rbind, scores)
  eligible <- which(scores$objective >= max(scores$objective) - selection_tolerance)
  selected <- eligible[which.min(scores$L[eligible])]
  scores$selected <- seq_len(nrow(scores)) == selected

  # 6. Retain the selected RSS posterior; reported L counts filtered credible sets.
  selected_fit <- fits[[selected]]
  selected_fit$pip <- susieR::susie_get_pip(selected_fit)
  purity_R <- switch(inputs$purity_matrix,
    R0 = R0, Rrss = R_rss,
    Rbar = (1 - scores$lambda[selected]) * R0 + scores$lambda[selected] * diag(J))
  purity_R <- stats::cov2cor(purity_R)
  purity_R <- (purity_R + t(purity_R)) / 2
  selected_fit$sets <- susieR::susie_get_cs(selected_fit, Xcorr = purity_R,
    coverage = coverage, min_abs_corr = min_abs_corr, n_purity = J)
  aiw_build_result(selected_fit, selected, fits, scores, configurations,
                      optimizations, inputs, R_rss, supplied_call, purity_R)
}

# The public result preserves the selected RSS posterior. The chosen purity
# matrix affects reporting only. The z conversion matches the finite-
# sample RSS convention; v = X'y/N is accepted without that conversion.
#' Fine-map with RSS-guided SuSiE-AIW and joint mismatch estimation
#'
#' Fit RSS once per candidate component count, aggregate repeated active
#' locations, and jointly estimate mismatch parameters by maximizing the
#' inactive AIW Student-t likelihood before comparing candidate scores.
#'
#' @param v Numeric length-J vector of marginal associations, `X'y/N`, with
#'   standardized genotypes and phenotype variance one. Supply exactly one of
#'   `v` and `z`; variants must have the same order and effect-allele orientation
#'   in the summary statistics and `R0`.
#' @param R0 Symmetric positive-semidefinite J-by-J reference LD correlation
#'   matrix with unit diagonal. J must be at least two.
#' @param N GWAS sample size. Must exceed two when `z` is supplied.
#' @param z Optional numeric vector of marginal z-scores. The working statistic
#'   is `z / sqrt(z^2 + N - 2)` and the effective sample size is `N - 1`.
#'   The `v` interface uses the supplied `N` directly.
#' @param lambda_min,lambda_max Search bounds satisfying
#'   `0 <= lambda_min <= lambda_max <= 1`. Equal bounds fix lambda. A singular
#'   reference requires positive shrinkage. Ignored when `lambda_fixed` is set.
#' @param lambda_init Initial shrinkage within the search bounds, or `NULL`
#'   for an automatically chosen start. Ignored when `lambda_fixed` is set.
#' @param lambda_fixed,eta0_fixed `NULL` estimates the corresponding parameter;
#'   a scalar fixes it exactly, overriding its search bounds and initialization.
#'   Fixed lambda is in `[0, 1]`; fixed eta0 is positive or `Inf`.
#' @param eta0_min Positive finite lower bound for estimated concentration,
#'   default `1e-6`. The upper boundary is `Inf`, evaluated explicitly. Ignored
#'   when `eta0_fixed` is supplied; fixed values may lie below this bound.
#' @param estimate_prior_variance Whether to update effect prior variances.
#' @param coverage Requested credible-set posterior probability, strictly
#'   between zero and one. Defaults to 0.95.
#' @param min_abs_corr Minimum absolute pairwise correlation within each
#'   reported credible set, between zero and one. Defaults to 0.5.
#' @param optimizer_starts Number of initial points for the bounded searches.
#' @param optimizer_control Named list of numerical optimizer controls.
#' @param verbose Whether to print iteration or candidate diagnostics.
#' @param L Vector of distinct candidate component counts in `1:(J - 1)`.
#'   Defaults to `1:min(5, J - 1)`. Candidates are evaluated in increasing order.
#' @param rss_ridge Fixed reference shrinkage for RSS fitting and the active
#'   likelihood, default `1e-6`. It is separate from the estimated lambda.
#' @param scaled_prior_variance Initial nonnegative RSS prior variance relative
#'   to the working phenotype variance, as interpreted by `susieR`.
#' @param prior_weights Nonnegative variant weights, normalized internally;
#'   `NULL` uses uniform weights. Weights are passed to `susieR`.
#' @param max_iter,tol RSS iteration limit and absolute ELBO tolerance.
#' @param selection_tolerance Choose the smallest candidate L whose AIW score
#'   is within this nonnegative distance of the maximum. Default `1e-3`.
#' @param purity_matrix Reference for exact purity filtering: `"R0"` (default),
#'   `"Rbar"`, or `"Rrss"`. Rrss includes the fixed RSS ridge. Rhat is an IW
#'   surrogate and is not available for AIW.
#' @param keep_fits Whether to retain all candidate RSS fits under `aiw$fits`.
#' @return An object of classes `susie_aiw` and `susie`, containing:
#'   * `alpha`, `mu`, `mu2`, `V`, and `pip`: the selected RSS posterior.
#'   * `sets`, `reported_L`: final credible sets and their count after purity
#'     filtering. The count can be zero.
#'   * `selected_L`: selected candidate component count, before filtering.
#'   * `eta0`, `selected_lambda`: selected estimated or fixed parameter values.
#'   * `lambda_estimated`, `eta0_estimated`: parameter estimation flags.
#'   * `selected_gamma`, `selected_active_L`: unique positive-variance active
#'     variants and their count.
#'   * `selected_component_gamma`: ordered modes of all selected RSS components.
#'   * `eta0_min`: concentration lower bound, or `NA` when eta0 is fixed.
#'   * `selected_Rbar`, `R_rss`, `purity_matrix`, `purity_R`: reference matrices.
#'   * `scores`: one row per candidate, including active and inactive
#'     likelihoods, KL, total score, parameters, and convergence diagnostics.
#'   * `aiw`: candidate fits, optimizer attempts, and `rss_fit_count`.
#'   * `converged`, `diagnostics`: aggregate status and separate posterior,
#'     optimizer, parameter, fallback, and purity diagnostics.
#'   * `input`, `supplied_N`, `effective_N`: summary-statistic convention.
#' @details
#' The dominant ordered configuration consists of the componentwise modes.
#' Exactly zero prior variances are excluded from the active support; small
#' positive variances are retained. Conditional posterior means and variances
#' are summed at repeated locations. The active expectation uses these sums,
#' while the KL penalty retains the full original RSS variational distribution.
#'
#' Full and unique-active-block spectra are cached before optimization.
#' The free parameters maximize the inactive Student-t likelihood using
#' analytic derivatives, multiple bounded searches, and explicit searches on
#' the lambda endpoints, eta0 lower boundary, and eta0 = Inf boundary.
#' The infinite boundary uses its normal limit and a stable inverse-eta
#' expansion for derivatives. The normal profile is used only to initialize
#' the search. Empty active sets have an inactive J-dimensional t likelihood;
#' eta0 remains estimable under this likelihood.
#'
#' The selection score is `active_loglik + inactive_loglik - KL`. Joint
#' parameter optimization does not refit the frozen RSS posterior or certify
#' a global optimum. The dominant-configuration approximation is not itself
#' guaranteed to be a variational lower bound.
#'
#' If any RSS candidate fails to converge, the entire comparison aborts with
#' an `aiw_rss_convergence_error` condition. Its `diagnostics` field records the
#' failed candidate and any earlier completed candidates. A failure is not a
#' zero-signal result. No candidate is silently skipped. The small fixed ridge
#' does not guarantee RSS convergence under LD mismatch.
#'
#' Parameter stationarity failure produces a warning and a fit with
#' `converged = FALSE`. Aggregate convergence checks every candidate, including
#' candidates not selected. Every final set undergoes exact purity filtering;
#' there is no SER fallback for AIW.
#' @seealso [susie_iw()], [credible_sets()], [summarize_fit()], [plot_pip()]
#' @export
#' @examples
#' R0 <- toeplitz(0.7^(0:11))
#' v <- 0.15 * R0[, 3] - 0.10 * R0[, 10]
#' fit <- susie_aiw(v = v, R0 = R0, N = 2000, L = 1:3,
#'                    lambda_fixed = 0.001, eta0_fixed = 200)
#' summary(fit)
#' credible_sets(fit)
#' fit$diagnostics$parameters
susie_aiw <- function(
    v = NULL, R0, N, z = NULL, L = seq_len(min(5L, ncol(R0) - 1L)),
    lambda_min = 1e-5, lambda_max = 0.2, lambda_init = NULL,
    rss_ridge = 1e-6, scaled_prior_variance = 0.2,
    estimate_prior_variance = TRUE, prior_weights = NULL,
    max_iter = 200L, tol = 1e-3, selection_tolerance = 1e-3,
    coverage = 0.95, min_abs_corr = 0.5,
    optimizer_starts = 5L, optimizer_control = list(),
    keep_fits = TRUE, verbose = FALSE,
    lambda_fixed = NULL, eta0_fixed = NULL, purity_matrix = "R0",
    eta0_min = 1e-6) {
  supplied_call <- match.call()
  if (is.null(v) == is.null(z)) stop("Provide exactly one of v and z")
  validate_scalar(N, "N", lower = 2)
  effective_N <- N
  if (!is.null(z)) {
    if (!is.numeric(z) || !length(z) || any(!is.finite(z)) || N <= 2) {
      stop("z must be finite and N must exceed 2")
    }
    # Scale first so a large finite z cannot overflow when squared.
    scale <- pmax(abs(z), sqrt(N - 2))
    v <- (z / scale) / sqrt((z / scale)^2 + (sqrt(N - 2) / scale)^2)
    effective_N <- N - 1
  }
  method_fit <- fit_aiw(
    v = v, R0 = R0, N = effective_N,
    L = L,
    lambda_min = lambda_min,
    lambda_max = lambda_max,
    lambda_init = lambda_init,
    rss_ridge = rss_ridge,
    scaled_prior_variance = scaled_prior_variance,
    estimate_prior_variance = estimate_prior_variance,
    prior_weights = prior_weights,
    max_iter = max_iter,
    tol = tol,
    selection_tolerance = selection_tolerance,
    coverage = coverage,
    min_abs_corr = min_abs_corr,
    optimizer_starts = optimizer_starts,
    optimizer_control = optimizer_control,
    keep_fits = keep_fits,
    verbose = verbose,
    lambda_fixed = lambda_fixed,
    eta0_fixed = eta0_fixed,
    purity_matrix = purity_matrix, eta0_min = eta0_min)
  result <- method_fit$selected_fit
  result$method <- "SuSiE-AIW"
  result$selected_L <- method_fit$selected_L
  result$reported_L <- method_fit$reported_L
  result$selected_lambda <- method_fit$selected_lambda
  result$eta0 <- method_fit$eta0
  result$selected_eta0 <- method_fit$eta0
  result$selected_gamma <- method_fit$selected_gamma
  result$selected_component_gamma <- method_fit$selected_component_gamma
  result$selected_active_L <- method_fit$selected_active_L
  result$eta0_min <- method_fit$eta0_min
  result$selected_Rbar <- method_fit$selected_Rbar
  result$selected_Rtilde <- method_fit$R_rss
  result$R_rss <- method_fit$R_rss
  result$scores <- method_fit$scores
  result$aiw <- method_fit
  result$input <- if (is.null(z)) "v" else "z"
  result$supplied_N <- N
  result$effective_N <- effective_N
  result$converged <- method_fit$converged
  result$diagnostics <- method_fit$diagnostics
  result$purity_matrix <- method_fit$purity_matrix
  result$purity_R <- method_fit$purity_R
  result$lambda_fixed <- method_fit$lambda_fixed
  result$eta0_fixed <- method_fit$eta0_fixed
  result$lambda_estimated <- method_fit$lambda_estimated
  result$eta0_estimated <- method_fit$eta0_estimated
  result$call <- supplied_call
  class(result) <- unique(c("susie_aiw", class(result)))
  result
}

# The unrestricted ordered mode follows componentwise from the mean-field
# posterior. The active likelihood uses unique positive-variance locations.
aiw_dominant_configuration <- function(alpha, prior_variance = rep(1, nrow(alpha))) {
  L <- nrow(alpha)
  if (length(prior_variance) != L || any(!is.finite(prior_variance)) ||
      any(prior_variance < 0)) stop("Invalid RSS component prior variances")
  component_gamma <- max.col(alpha, ties.method = "first")
  components <- which(prior_variance > 0)
  gamma <- unique(component_gamma[components])
  group <- match(component_gamma[components], gamma)
  list(gamma = gamma, component_gamma = component_gamma, components = components,
    group = group, active_L = length(gamma), zero_variance = which(prior_variance == 0),
    duplicates = length(components) - length(gamma),
    aggregated_prior_variance = vapply(seq_along(gamma), function(k) {
      sum(prior_variance[components[group == k]])
    }, numeric(1)),
    log_probability = sum(log(alpha[cbind(seq_len(L), component_gamma)])))
}

# Aggregate conditional posterior moments at repeated locations. The complete
# original RSS KL stays unchanged, including location uncertainty in every row.
aiw_fixed_score <- function(fit, v, R_rss, N, configuration) {
  L <- nrow(fit$alpha)
  if (length(fit$KL) != L || any(!is.finite(fit$KL))) {
    stop("The RSS fit must contain a finite variational KL for every component")
  }
  gamma <- configuration$gamma
  components <- configuration$components
  if (!length(gamma)) return(list(active_loglik = 0, KL = sum(fit$KL),
    mean = numeric(), variance = numeric()))
  index <- cbind(components, configuration$component_gamma[components])
  means <- fit$mu[index]
  variances <- pmax(fit$mu2[index] - means^2, 0)
  beta_mean <- vapply(seq_along(gamma), function(k) {
    sum(means[configuration$group == k])
  }, numeric(1))
  beta_variance <- vapply(seq_along(gamma), function(k) {
    sum(variances[configuration$group == k])
  }, numeric(1))
  active_reference <- R_rss[gamma, gamma, drop = FALSE]
  chol_active <- tryCatch(chol(active_reference), error = function(e) {
    stop("The active RSS reference is singular; use a small fixed rss_ridge")
  })
  residual <- v[gamma] - drop(active_reference %*% beta_mean)
  expected_quadratic <- drop(crossprod(
    residual, aiw_solve_chol(chol_active, residual))) +
    sum(diag(active_reference) * beta_variance)
  active_loglik <- -length(gamma) / 2 * log(2 * pi / N) -
    sum(log(diag(chol_active))) - N / 2 * expected_quadratic
  list(active_loglik = active_loglik, KL = sum(fit$KL),
       mean = beta_mean, variance = beta_variance)
}
