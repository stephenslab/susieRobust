# SuSiE-IW: the CAVI loop comes first, followed by the public interface
# and single-effect updates. Parameter optimization is in iw-parameters.R.

fit_collapsed_r <- function(
    v, R0, N, L = 5L,
    lambda_min = 1e-5,
    lambda_max = 0.2,
    lambda_init = NULL,
    eta0_init = 100,
    eta0_bounds = c(1, 1e8),
    prior_variance = 0.2,
    estimate_prior_variance = TRUE,
    prior_weights = NULL,
    max_iter = 200L,
    tol = 1e-4,
    optimizer_starts = 3L,
    optimizer_control = list(),
    verbose = FALSE,
    track_fit = FALSE,
    lambda_fixed = NULL, eta0_fixed = NULL) {
  supplied_call <- match.call()
  inputs <- collapsed_r_prepare_inputs(
    v, R0, N, L, lambda_min, lambda_max, lambda_init, eta0_init, eta0_bounds,
    prior_variance, estimate_prior_variance, prior_weights, max_iter, tol,
    optimizer_starts, optimizer_control, verbose, track_fit,
    lambda_fixed, eta0_fixed)
  v <- inputs$v
  R0 <- inputs$R0
  N <- inputs$N
  L <- inputs$L
  number_of_variants <- length(v)
  lambda_min <- inputs$lambda_min
  lambda_max <- inputs$lambda_max
  eta0_bounds <- inputs$eta0_bounds
  eta0 <- inputs$eta0
  lambda <- inputs$lambda
  prior_variances <- inputs$prior_variances
  prior_weights <- inputs$prior_weights
  lambda_fixed <- inputs$lambda_fixed
  eta0_fixed <- inputs$eta0_fixed

  # 1. Initialize the effect factors and the reference spectrum once.
  effects <- lapply(seq_len(L), function(effect_index) {
    collapsed_r_initialize_effect(
      number_of_variants,
      prior_variances[effect_index],
      prior_weights
    )
  })

  reference_spectrum <- collapsed_r_prepare_reference_spectrum(v, R0)
  Rbar <- collapsed_r_make_Rbar(R0, lambda)
  if (is.null(collapsed_r_reference_summary(
    reference_spectrum, lambda
  ))) {
    stop(
      "Rbar is not positive definite at the chosen lambda; ",
      "use a positive lambda_fixed, or increase lambda_init or lambda_min"
    )
  }
  working_matrix <- eta0 * Rbar + N * tcrossprod(v)
  working_diagonal <- diag(working_matrix)

  # Match the maintained Collapsed-R initialization: start q(omega) at its
  # chi-square prior, then update it after the first effect sweep. Profiling
  # it against broad, unfitted effect priors makes E(1/omega) artificially
  # small and can trap the fit at the lower eta0 bound.
  chi <- 0
  shape <- (eta0 + 3) / 2
  inverse_omega_mean <- 1 / (eta0 + 1)
  log_integral <- 0

  elbo <- numeric()
  converged <- FALSE
  trace_rows <- vector("list", as.integer(max_iter))

  for (iteration in seq_len(max_iter)) {
    total_mean <- Reduce(`+`, lapply(effects, `[[`, "mean"))

    # 2. Update each single-effect posterior with the current surrogate covariance.
    for (effect_index in seq_len(L)) {
      mean_without_effect <- total_mean - effects[[effect_index]]$mean
      old_mean <- effects[[effect_index]]$mean

      effects[[effect_index]] <- collapsed_r_update_effect(
        mean_without_effect = mean_without_effect,
        v = v,
        working_matrix = working_matrix,
        working_diagonal = working_diagonal,
        N = N,
        prior_variance = prior_variances[effect_index],
        inverse_omega_mean = inverse_omega_mean,
        prior_weights = prior_weights
      )
      total_mean <- total_mean - old_mean + effects[[effect_index]]$mean
    }

    # 3. Update the prior variances by empirical Bayes.
    if (isTRUE(estimate_prior_variance)) {
      prior_variances <- vapply(effects, function(effect) {
        max(sum(effect$alpha * effect$second_moment), 1e-12)
      }, numeric(1))
    }

    # 4. Hold q(b) fixed and update only free eta0/lambda coordinates,
    # profiling q(omega). If both are fixed, just evaluate that parameter pair.
    optimized <- collapsed_r_optimize_eta0_lambda(
      current_eta0 = eta0,
      current_lambda = lambda,
      v = v,
      R0 = R0,
      reference_spectrum = reference_spectrum,
      N = N,
      effects = effects,
      eta0_bounds = eta0_bounds,
      lambda_min = lambda_min,
      lambda_max = lambda_max,
      optimizer_starts = optimizer_starts,
      optimizer_control = optimizer_control,
      lambda_fixed = lambda_fixed, eta0_fixed = eta0_fixed
    )

    # 5. Update q(omega) and the surrogate covariance for the next sweep.
    eta0 <- optimized$eta0
    lambda <- optimized$lambda
    shape <- optimized$shape
    chi <- optimized$chi
    log_integral <- optimized$log_integral
    inverse_omega_mean <- collapsed_r_gig_inverse_omega_mean(shape, chi)
    omega_kl <- collapsed_r_gig_chisq_kl(chi, inverse_omega_mean, log_integral)

    Rbar <- collapsed_r_make_Rbar(R0, lambda)
    working_matrix <- eta0 * Rbar + N * tcrossprod(v)
    working_diagonal <- diag(working_matrix)

    # 6. Evaluate the full ELBO and check the relative improvement.
    negative_effect_kl <- collapsed_r_negative_effect_kl(
      effects, prior_variances, prior_weights
    )
    total_mean <- Reduce(`+`, lapply(effects, `[[`, "mean"))
    elbo[iteration] <- optimized$objective +
      N * sum(v * total_mean) +
      negative_effect_kl

    trace_rows[[iteration]] <- collapsed_r_iteration_diagnostics(
      iteration, elbo[iteration], optimized, inverse_omega_mean, effects, verbose)

    if (iteration > 1L) {
      elbo_change <- abs(elbo[iteration] - elbo[iteration - 1L])
      if (is.finite(elbo_change) &&
          elbo_change < tol * (1 + abs(elbo[iteration - 1L]))) {
        converged <- TRUE
        elbo <- elbo[seq_len(iteration)]
        trace_rows <- trace_rows[seq_len(iteration)]
        break
      }
    }
  }

  collapsed_r_build_result(
    effects, prior_variances, eta0, lambda, Rbar, inverse_omega_mean,
    shape, chi, omega_kl, elbo, trace_rows, inputs, converged, track_fit,
    supplied_call, optimized)
}

# Public interface: validate summary statistics, fit the core approximation,
# and assemble the reported posterior and credible sets.
#' Fine-map with the collapsed-R SuSiE-IW approximation
#'
#' Fit a sum of single effects while accounting for uncertainty in reference LD
#' through an inverse-Wishart model. Coordinate ascent alternates effect updates
#' and continuous estimation of the free mismatch parameters.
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
#'   Fixed lambda is in `[0, 1]`; fixed eta0 must be positive and finite.
#' @param estimate_prior_variance Whether to update effect prior variances.
#' @param coverage Requested credible-set posterior probability, strictly
#'   between zero and one. Defaults to 0.95.
#' @param min_abs_corr Minimum absolute pairwise correlation within each
#'   reported credible set, between zero and one. Defaults to 0.5.
#' @param optimizer_starts Number of initial points for the bounded searches.
#' @param optimizer_control Named list of numerical optimizer controls.
#' @param verbose Whether to print iteration or candidate diagnostics.
#' @param L Number of fitted components; one integer in `1:(J - 1)`.
#'   Defaults to `min(10, J - 1)`. This is not the reported credible-set count.
#' @param eta0_init,eta0_bounds Initial concentration and two increasing positive
#'   finite bounds for estimating eta0. Ignored when `eta0_fixed` is set.
#' @param scaled_prior_variance Initial effect variance, positive and either
#'   scalar or length L. The phenotype variance is one.
#' @param prior_weights Positive variant prior weights, normalized internally;
#'   `NULL` uses uniform weights.
#' @param purity_matrix Reference for purity: `"R0"` (default), `"Rbar"`, or
#'   `"Rhat"`. Rbar is `(1 - lambda) * R0 + lambda * I`; Rhat is the
#'   correlation-normalized fitted IW surrogate.
#' @param ser_fallback If `TRUE`, replace the reported posterior with a
#'   single-effect RSS fit when the core fit has at most one pure credible set.
#'   The core posterior remains available in `raw_fit`, `raw_alpha`, and `raw_pip`.
#' @param partition_ser Experimental option to partition an impure fallback
#'   set into separated pure groups. Defaults to `FALSE`. Individual child
#'   groups need not have the requested `coverage`; inspect `sets$coverage`.
#' @param max_partition_sets Maximum number of groups for optional partitioning.
#' @param min_partition_probability Minimum SER posterior mass per group.
#' @param max_iter,tol CAVI iteration limit and relative ELBO tolerance.
#' @param track_fit Whether to retain the full iteration trace in the core fit
#'   and public `iw$optimization_trace` field.
#' @return An object of classes `susie_iw` and `susie`, containing:
#'   * `alpha`, `mu`, `mu2`, `V`, and `pip`: final reported posterior.
#'   * `sets`: credible sets with purity, component indices, and coverage.
#'   * `reported_L`: number of final credible sets, possibly zero.
#'   * `eta0`, `selected_lambda`: fitted or fixed mismatch parameters.
#'   * `lambda_estimated`, `eta0_estimated`: parameter estimation flags.
#'   * `selected_Rbar`, `purity_matrix`, and `purity_R`: fitted reference and
#'     the selected purity rule and correlation matrix.
#'   * `raw_fit`, `raw_alpha`, `raw_pip`, `raw_sets`, `postprocess`: core
#'     results and any fallback processing.
#'   * `converged`, `diagnostics`: aggregate status and separate posterior,
#'     optimizer, parameter, fallback, and purity diagnostics.
#'   * `iw`: input convention, effective sample size, and optional trace.
#' @details
#' Every credible set, including a sole fallback set, is checked using all
#' its variants. Changing the purity reference affects reporting and can also
#' change whether SER fallback is triggered. With `ser_fallback = FALSE`, it
#' does not change the fitted posterior.
#'
#' The free parameters maximize the q(omega)-profiled ELBO using bounded
#' L-BFGS-B searches in log coordinates. Estimated eta0 has the finite bounds
#' in `eta0_bounds`. For the infinite-concentration limit, fit SuSiE-RSS
#' directly with the desired regularized reference; `eta0_fixed = Inf` is
#' not supported by this function.
#'
#' `converged` requires the relative ELBO criterion, final feasible parameter
#' stationarity, and convergence of any SER fallback. A successful fallback
#' does not conceal a failed core fit. Convergence does not certify a global
#' variational optimum. Inspect `diagnostics` before interpreting a fit.
#' @seealso [susie_aiw()], [credible_sets()], [summarize_fit()], [plot_pip()]
#' @export
#' @examples
#' R0 <- toeplitz(0.7^(0:11))
#' v <- 0.15 * R0[, 3] - 0.10 * R0[, 10]
#' fit <- susie_iw(v = v, R0 = R0, N = 2000, L = 3,
#'                    lambda_fixed = 0.001, eta0_fixed = 200)
#' summary(fit)
#' credible_sets(fit)
#' fit$diagnostics$parameters
susie_iw <- function(
    v = NULL, R0, N, z = NULL,
    L = min(10L, ncol(R0) - 1L),
    lambda_min = 1e-5,
    lambda_max = 0.2,
    lambda_init = NULL,
    eta0_init = 100,
    eta0_bounds = c(1, 1e8),
    scaled_prior_variance = 0.2,
    estimate_prior_variance = TRUE,
    prior_weights = NULL,
    coverage = 0.95,
    min_abs_corr = 0.5,
    ser_fallback = TRUE,
    partition_ser = FALSE,
    max_partition_sets = 3L,
    min_partition_probability = 0.1,
    max_iter = 200L,
    tol = 1e-4,
    optimizer_starts = 3L,
    optimizer_control = list(),
    verbose = FALSE,
    track_fit = FALSE,
    lambda_fixed = NULL, eta0_fixed = NULL,
    purity_matrix = "R0") {
  supplied_call <- match.call()
  purity_matrix <- match.arg(purity_matrix, c("R0", "Rbar", "Rhat"))
  validate_scalar(coverage, "coverage", .Machine$double.eps, 1 - .Machine$double.eps)
  validate_scalar(min_abs_corr, "min_abs_corr", 0, 1)
  validate_flag(ser_fallback, "ser_fallback")
  validate_flag(partition_ser, "partition_ser")
  validate_scalar(max_partition_sets, "max_partition_sets", 2, integer = TRUE)
  validate_scalar(min_partition_probability, "min_partition_probability", 0, 1)
  summary_data <- iw_prepare_summary_inputs(
    v = v, R0 = R0, N = N, z = z
  )
  method_fit <- fit_collapsed_r(
    v = summary_data$v,
    R0 = summary_data$R0,
    N = summary_data$effective_N,
    L = L,
    lambda_min = lambda_min,
    lambda_max = lambda_max,
    lambda_init = lambda_init,
    eta0_init = eta0_init,
    eta0_bounds = eta0_bounds,
    prior_variance = scaled_prior_variance,
    estimate_prior_variance = estimate_prior_variance,
    prior_weights = prior_weights,
    max_iter = max_iter,
    tol = tol,
    optimizer_starts = optimizer_starts,
    optimizer_control = optimizer_control,
    verbose = verbose,
    track_fit = track_fit,
    lambda_fixed = lambda_fixed, eta0_fixed = eta0_fixed
  )

  diagnostics <- list(
    approximation = "collapsed-R",
    selected_lambda = method_fit$selected_lambda,
    selected_Rbar = method_fit$selected_Rbar,
    eta0 = method_fit$eta0,
    eta0_estimated = method_fit$eta0_estimated,
    lambda_estimated = method_fit$lambda_estimated,
    lambda_min = method_fit$lambda_min,
    lambda_max = method_fit$lambda_max,
    L = method_fit$L,
    optimization_trace = if (isTRUE(track_fit)) {
      method_fit$optimization_trace
    } else {
      NULL
    },
    input = summary_data$input,
    supplied_N = summary_data$supplied_N,
    effective_N = summary_data$effective_N
  )

  purity_R <- iw_purity_reference(method_fit, summary_data$R0, purity_matrix)
  result <- iw_finalize_public_fit(
    method_fit = method_fit,
    v = summary_data$v,
    N = summary_data$effective_N,
    R = purity_R,
    method = "SuSiE-IW (collapsed-R)",
    subclass = "susie_iw",
    coverage = coverage,
    min_abs_corr = min_abs_corr,
    ser_fallback = ser_fallback,
    partition_ser = partition_ser,
    max_partition_sets = max_partition_sets,
    min_partition_probability = min_partition_probability,
    prior_variance = scaled_prior_variance,
    max_iter = max_iter,
    tol = tol,
    call = supplied_call,
    diagnostics = diagnostics
  )
  result$selected_lambda <- method_fit$selected_lambda
  result$selected_Rbar <- method_fit$selected_Rbar
  result$eta0 <- method_fit$eta0
  result$L <- method_fit$L
  result$reported_L <- length(result$sets$cs)
  result$lambda_fixed <- method_fit$lambda_fixed
  result$eta0_fixed <- method_fit$eta0_fixed
  result$lambda_estimated <- method_fit$lambda_estimated
  result$eta0_estimated <- method_fit$eta0_estimated
  result$purity_matrix <- purity_matrix
  result$purity_R <- purity_R
  result$diagnostics$purity <- list(matrix = purity_matrix, coverage = coverage,
    min_abs_corr = min_abs_corr, exact = TRUE, reported_L = result$reported_L)
  result
}

collapsed_r_initialize_effect <- function(
    number_of_variants, prior_variance, prior_weights) {
  posterior_variance <- rep(prior_variance, number_of_variants)
  posterior_second_moment <- posterior_variance
  posterior_mean_vector <- numeric(number_of_variants)
  list(
    alpha = prior_weights,
    mu = numeric(number_of_variants),
    variance = posterior_variance,
    second_moment = posterior_second_moment,
    mean = posterior_mean_vector,
    # Compatibility aliases used by the shared SER and plotting utilities.
    s2 = posterior_variance,
    m2 = posterior_second_moment,
    m = posterior_mean_vector
  )
}

collapsed_r_update_effect <- function(
    mean_without_effect, v, working_matrix, working_diagonal, N,
    prior_variance, inverse_omega_mean, prior_weights) {
  contribution_from_other_effects <- as.numeric(
    working_matrix %*% mean_without_effect
  )
  natural_mean <- v -
    inverse_omega_mean * contribution_from_other_effects

  posterior_variance <- 1 / (
    1 / prior_variance +
      N * inverse_omega_mean * working_diagonal
  )
  posterior_mean <- posterior_variance * N * natural_mean
  posterior_second_moment <- posterior_mean^2 + posterior_variance

  log_bayes_factor <-
    0.5 * (
      log(posterior_variance / prior_variance) + 1 -
        posterior_second_moment / prior_variance
    ) +
    N * posterior_mean * natural_mean -
    0.5 * N * inverse_omega_mean *
      working_diagonal * posterior_second_moment

  alpha <- collapsed_r_softmax(
    log(prior_weights) + log_bayes_factor
  )

  list(
    alpha = alpha,
    mu = posterior_mean,
    variance = posterior_variance,
    second_moment = posterior_second_moment,
    mean = alpha * posterior_mean,
    s2 = posterior_variance,
    m2 = posterior_second_moment,
    m = alpha * posterior_mean
  )
}

collapsed_r_negative_effect_kl <- function(
    effects, prior_variances, prior_weights) {
  value <- 0

  for (effect_index in seq_along(effects)) {
    effect <- effects[[effect_index]]
    active <- effect$alpha > 0
    normal_term <- 0.5 * (
      log(effect$variance / prior_variances[effect_index]) + 1 -
        effect$second_moment / prior_variances[effect_index]
    )
    value <- value + sum(effect$alpha[active] * (
      log(prior_weights[active]) - log(effect$alpha[active]) +
        normal_term[active]
    ))
  }

  value
}
