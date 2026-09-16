# SuSiE-AIW: the candidate-selection loop comes first, followed by the
# public interface and active-configuration calculations. See aiw-parameters.R
# for the normal plug-in profile and Student-t scoring likelihood.

fit_aiw <- function(
    v, R0, N, L = seq_len(min(5L, ncol(R0) - 1L)),
    lambda_min = 1e-5, lambda_max = 0.2, lambda_init = NULL,
    rss_ridge = 1e-6, scaled_prior_variance = 0.2,
    estimate_prior_variance = TRUE, prior_weights = NULL,
    max_iter = 200L, tol = 1e-3, selection_tolerance = 1e-3,
    coverage = 0.95, min_abs_corr = 0.5,
    optimizer_starts = 5L, optimizer_control = list(),
    keep_fits = TRUE, verbose = FALSE,
    lambda_fixed = NULL, eta0_fixed = NULL, purity_matrix = "R0") {
  supplied_call <- match.call()
  inputs <- aiw_validate_inputs(
    v, R0, N, L, lambda_min, lambda_max, lambda_init, rss_ridge,
    scaled_prior_variance, estimate_prior_variance, prior_weights,
    max_iter, tol, selection_tolerance, coverage, min_abs_corr,
    optimizer_starts, optimizer_control, keep_fits, verbose,
    lambda_fixed, eta0_fixed, purity_matrix)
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
    configuration <- aiw_dominant_configuration(fit$alpha)
    fixed <- aiw_fixed_score(fit, v, R_rss, N, configuration$gamma)

    # 3. Profile eta0 when free, otherwise hold it fixed. Search lambda only
    # when free; fixed lambda is represented by equal effective bounds.
    cache <- aiw_prepare_configuration(v, R0, N, configuration$gamma, reference)
    optimized <- aiw_optimize_lambda(cache, lambda_min, lambda_max,
      lambda_init, optimizer_starts, optimizer_control, eta0_fixed)
    if (!optimized$converged) {
      warning("The lambda search did not meet its stationarity tolerance for L = ",
              L_candidates[i])
    }

    # 4. Compare candidates using the AIW t likelihood at the plug-in estimates.
    inactive_loglik <- aiw_inactive_loglik(
      optimized$eta0, optimized$active_quadratic, optimized$residual,
      optimized$logdet_conditional, J, L_candidates[i], N)
    objective <- fixed$active_loglik + inactive_loglik - fixed$KL
    if (!is.finite(objective)) stop("Non-finite AIW score for L = ", L_candidates[i])

    scores[[i]] <- aiw_candidate_diagnostics(
      L_candidates[i], fit, configuration, fixed, optimized, inactive_loglik, objective)
    fits[[i]] <- fit
    configurations[[i]] <- configuration$gamma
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
#' Fine-map with RSS-guided SuSiE-AIW and normal plug-in estimates
#'
#' Fit RSS once per candidate component count, estimate mismatch parameters
#' from the inactive normal working likelihood, and compare candidates using
#' the AIW Student-t likelihood at those plug-in estimates.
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
#'   `NULL` uses uniform weights. There must be at least `max(L)` variants
#'   with positive weight.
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
#'   * `eta0`, `selected_lambda`: selected plug-in or fixed parameter values.
#'   * `lambda_estimated`, `eta0_estimated`: parameter estimation flags.
#'   * `selected_gamma`: dominant distinct configuration for the selected L.
#'   * `selected_Rbar`, `R_rss`, `purity_matrix`, `purity_R`: reference matrices.
#'   * `scores`: one row per candidate, including active and inactive
#'     likelihoods, KL, total score, parameters, and convergence diagnostics.
#'   * `aiw`: candidate fits, optimizer attempts, and `rss_fit_count`.
#'   * `converged`, `diagnostics`: aggregate status and separate posterior,
#'     optimizer, parameter, fallback, and purity diagnostics.
#'   * `input`, `supplied_N`, `effective_N`: summary-statistic convention.
#' @details
#' The dominant configuration maximizes the sum of log component assignment
#' probabilities subject to distinct variant indices. Full and active-block
#' spectra are cached before parameter optimization. For free eta0, the normal
#' conditional variance is profiled analytically, with sampling floor `1/N`.
#' The estimate is `Inf` at that floor. Free lambda is searched within its
#' specified bounds using analytic derivatives and exact endpoint comparisons.
#'
#' The selection score is `active_loglik + inactive_loglik - KL`, using the
#' Student-t inactive likelihood at the normal plug-in parameters. The normal
#' profile is not itself the selection score. This is a plug-in approximation;
#' the searches do not certify a global optimum.
#'
#' If any RSS candidate fails to converge, the entire comparison aborts with
#' an `aiw_rss_convergence_error` condition. Its `diagnostics` field records the
#' failed candidate and any earlier completed candidates. A failure is not a
#' zero-signal result. No candidate is silently skipped. The small fixed ridge
#' does not guarantee RSS convergence under LD mismatch.
#'
#' Lambda stationarity failure produces a warning and a fit with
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
    lambda_fixed = NULL, eta0_fixed = NULL, purity_matrix = "R0") {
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
    purity_matrix = purity_matrix)
  result <- method_fit$selected_fit
  result$method <- "SuSiE-AIW"
  result$selected_L <- method_fit$selected_L
  result$reported_L <- method_fit$reported_L
  result$selected_lambda <- method_fit$selected_lambda
  result$eta0 <- method_fit$eta0
  result$selected_eta0 <- method_fit$eta0
  result$selected_gamma <- method_fit$selected_gamma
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

# The rectangular assignment problem maximizes sum(log(alpha[ell, gamma[ell]]))
# subject to distinct gamma entries. Use the row modes immediately when they
# are distinct; otherwise use a shortest-augmenting-path assignment algorithm
# in O(L^2 J), avoiding enumeration of configurations or subsets of components.
aiw_dominant_configuration <- function(alpha) {
  alpha <- as.matrix(alpha)
  L <- nrow(alpha)
  J <- ncol(alpha)
  if (!L || L > J || any(!is.finite(alpha)) || any(alpha < 0) ||
      any(rowSums(alpha) <= 0)) {
    stop("alpha must have nonnegative finite entries and positive row sums")
  }
  gamma <- max.col(alpha, ties.method = "first")
  if (!anyDuplicated(gamma)) {
    return(list(gamma = gamma,
                log_probability = sum(log(alpha[cbind(seq_len(L), gamma)]))))
  }

  costs <- -log(alpha)
  row_potential <- numeric(L)
  column_potential <- numeric(J + 1L)
  assigned_row <- integer(J + 1L)
  predecessor <- integer(J + 1L)
  # Column 1 is a dummy starting column; real variant j uses column j + 1.
  for (ell in seq_len(L)) {
    assigned_row[1L] <- ell
    column <- 1L
    distance <- rep(Inf, J + 1L)
    visited <- rep(FALSE, J + 1L)
    repeat {
      visited[column] <- TRUE
      row <- assigned_row[column]
      available <- which(!visited)
      reduced_cost <- costs[row, available - 1L] -
        row_potential[row] - column_potential[available]
      improved <- available[reduced_cost < distance[available]]
      distance[improved] <- reduced_cost[reduced_cost < distance[available]]
      predecessor[improved] <- column
      next_column <- available[which.min(distance[available])]
      increment <- distance[next_column]
      if (!is.finite(increment)) {
        stop("No distinct configuration has positive posterior probability")
      }
      row_potential[assigned_row[visited]] <-
        row_potential[assigned_row[visited]] + increment
      column_potential[visited] <- column_potential[visited] - increment
      distance[!visited] <- distance[!visited] - increment
      column <- next_column
      if (assigned_row[column] == 0L) break
    }
    repeat {
      previous_column <- predecessor[column]
      assigned_row[column] <- assigned_row[previous_column]
      column <- previous_column
      if (column == 1L) break
    }
  }
  occupied <- which(assigned_row[-1L] > 0L)
  gamma[assigned_row[occupied + 1L]] <- occupied
  list(gamma = gamma,
       log_probability = sum(log(alpha[cbind(seq_len(L), gamma)])))
}

# This entire term is fixed during lambda optimization. RSS and the active
# AIW factor use the same fixed matrix R_rss, including any requested ridge.
aiw_fixed_score <- function(fit, v, R_rss, N, gamma) {
  L <- length(gamma)
  active_reference <- R_rss[gamma, gamma, drop = FALSE]
  chol_active <- tryCatch(chol(active_reference), error = function(e) {
    stop("The active RSS reference is singular; use a small fixed rss_ridge")
  })
  index <- cbind(seq_len(L), gamma)
  beta_mean <- fit$mu[index]
  beta_variance <- pmax(fit$mu2[index] - beta_mean^2, 0)
  residual <- v[gamma] - drop(active_reference %*% beta_mean)
  expected_quadratic <- drop(crossprod(
    residual, aiw_solve_chol(chol_active, residual))) +
    sum(diag(active_reference) * beta_variance)
  active_loglik <- -L / 2 * log(2 * pi / N) -
    sum(log(diag(chol_active))) - N / 2 * expected_quadratic
  if (length(fit$KL) != L || any(!is.finite(fit$KL))) {
    stop("The RSS fit must contain a finite variational KL for every component")
  }
  list(active_loglik = active_loglik, KL = sum(fit$KL))
}
