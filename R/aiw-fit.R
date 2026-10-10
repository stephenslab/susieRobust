# SuSiE-AIW candidate fitting and selection first, then configuration calculations.
# See aiw-optimization.R for parameter search and aiw-likelihood.R for scoring.

aiw_fit <- function(
    v, R0, N, L = seq_len(min(5L, ncol(R0) - 1L)),
    lambda_min = 1e-5, lambda_max = 0.2, lambda_init = NULL,
    rss_ridge = 1e-4, scaled_prior_variance = 0.2,
    estimate_prior_variance = TRUE, prior_weights = NULL,
    max_iter = 200L, tol = 1e-3, selection_tolerance = 1e-3,
    coverage = 0.95, min_abs_corr = 0.5,
    optimizer_starts = 5L, optimizer_control = list(),
    keep_fits = TRUE, verbose = FALSE,
    lambda_fixed = NULL, eta0_fixed = NULL, purity_matrix = "R0",
    eta0_min = 1e-6, parameter_method = c("normal", "joint_t")) {
  supplied_call <- match.call()
  parameter_method <- match.arg(parameter_method)
  inputs <- aiw_validate_inputs(
    v, R0, N, L, lambda_min, lambda_max, lambda_init, rss_ridge,
    scaled_prior_variance, estimate_prior_variance, prior_weights,
    max_iter, tol, selection_tolerance, coverage, min_abs_corr,
    optimizer_starts, optimizer_control, keep_fits, verbose,
    lambda_fixed, eta0_fixed, purity_matrix, eta0_min, parameter_method)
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

    # 3. Estimate the free parameters by the chosen working likelihood.
    # Repeated locations enter once; exactly zero-variance components do not
    # enter the active block. Fixed lambda uses equal effective bounds.
    cache <- aiw_prepare_configuration(v, R0, N, configuration$gamma, reference)
    optimized <- aiw_optimize_parameters(cache, lambda_min, lambda_max,
      lambda_init, optimizer_starts, optimizer_control, eta0_fixed, inputs$eta0_min,
      parameter_method = parameter_method)
    if (!optimized$converged) {
      warning("The ", parameter_method,
              " parameter search did not meet its stationarity tolerance for L = ",
              L_candidates[i])
    }

    # 4. Use the t density at the fitted parameters for either method, then
    # add the frozen active expectation and full original RSS KL penalty.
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
