# Public SuSiE-IW interface. Read iw-fit.R for the numerical algorithm.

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
#' @param z Optional numeric vector of marginal Wald statistics. As in
#'   `susieR::susie_rss()` with known sample size, the working statistic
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
#'   finite bounds for estimating eta0. The initial concentration defaults to
#'   10000. Ignored when `eta0_fixed` is set.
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
#' @param max_iter,tol CAVI iteration limit and relative ELBO tolerance,
#'   defaulting to 200 per attempt and 1e-6, respectively.
#' @param restart_on_nonconvergence Restart a nonconverged IW core fit from
#'   scratch with a smaller initial concentration. Defaults to `TRUE`.
#'   Set to `FALSE` for a single attempt. Ignored when `eta0_fixed` is supplied.
#' @param max_restarts Maximum number of additional attempts, a nonnegative
#'   integer. Defaults to 5, allowing at most six attempts in total.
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
#'     optimizer, parameter, fallback, purity, and restart diagnostics.
#'     `diagnostics$restart` includes the attempt history, restart count,
#'     total IW iterations, stopping reason, and (with `track_fit = TRUE`)
#'     a trace for every attempt. Other posterior fields and traces describe
#'     the final attempt or its reported SER fallback.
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
#' A restart is triggered when the IW core fails either its relative ELBO
#' criterion or its final parameter-stationarity check. The next initial eta0
#' is `max(eta0_bounds[1], 0.5 * min(previous_init, previous_final_eta0))`;
#' the default lower bound is 1. All effect factors, effect prior variances,
#' and lambda are reinitialized using the original arguments. Accept the first
#' converged attempt, without comparing ELBOs across attempts. If the restart
#' budget is exhausted, return the last attempt with its nonconvergence flag.
#' Stop earlier if eta0 is fixed or the initial concentration cannot decrease
#' further. Credible-set reporting and optional SER fallback occur only after
#' the restart procedure, using the original reporting settings.
#'
#' `converged` requires the relative ELBO criterion, final feasible parameter
#' stationarity, and convergence of any SER fallback. A successful fallback
#' does not conceal a failed core fit. Convergence does not certify a global
#' variational optimum. Inspect `diagnostics` before interpreting a fit.
#' @seealso [susie_piw()], [credible_sets()], [summarize_fit()], [plot_pip()]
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
    eta0_init = 10000,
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
    tol = 1e-6,
    optimizer_starts = 3L,
    optimizer_control = list(),
    verbose = FALSE,
    track_fit = FALSE,
    lambda_fixed = NULL, eta0_fixed = NULL,
    purity_matrix = "R0",
    restart_on_nonconvergence = TRUE,
    max_restarts = 5L) {
  supplied_call <- match.call()
  purity_matrix <- match.arg(purity_matrix, c("R0", "Rbar", "Rhat"))
  iw_aiw_validate_scalar(coverage, "coverage", .Machine$double.eps, 1 - .Machine$double.eps)
  iw_aiw_validate_scalar(min_abs_corr, "min_abs_corr", 0, 1)
  iw_aiw_validate_flag(ser_fallback, "ser_fallback")
  iw_aiw_validate_flag(partition_ser, "partition_ser")
  iw_aiw_validate_scalar(max_partition_sets, "max_partition_sets", 2, integer = TRUE)
  iw_aiw_validate_scalar(min_partition_probability, "min_partition_probability", 0, 1)
  summary_data <- iw_aiw_prepare_summary_inputs(
    v = v, R0 = R0, N = N, z = z
  )
  method_fit <- iw_fit_with_restarts(list(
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
  ), restart_on_nonconvergence, max_restarts)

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
