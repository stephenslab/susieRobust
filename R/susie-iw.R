# Public SuSiE-IW interface. Read iw-fit.R for the numerical algorithm.

# Public interface: validate summary statistics, fit the core approximation,
# and assemble the reported posterior and credible sets.
#' Fine-map with the collapsed-R SuSiE-IW approximation
#'
#' Fit a sum of single effects while accounting for uncertainty in reference LD
#' through an inverse-Wishart model. Coordinate ascent alternates effect updates
#' and continuous estimation of the free mismatch parameters.
#' 
#' @param v Numeric vector of marginal associations. This
#'   should be \code{v = drop(t(X) \%*\% y)/N}, where \code{X} and
#'   \code{y} are the centered and rescaled versions of the X, y
#'   inputs to \code{susieR::susie()}, \code{X = scale(X,center
#'   = TRUE,scale = TRUE)}, \code{y = scale(y,center = TRUE,scale =
#'   TRUE).} Supply exactly one of \code{v} and \code{z}; variants must
#'   have the same order and effect-allele orientation in the
#'   summary statistics and \code{R0}.
#' 
#' @param R0 Symmetric positive-semidefinite J-by-J reference LD correlation
#'   matrix with unit diagonal, or the unnormalized estimate returned by
#'   [ledoit_wolf()]. J must be at least two.
#' 
#' @param R0_eigen Optional full eigendecomposition of `R0`, as returned by
#'   `eigen(R0, symmetric = TRUE)`, with `values` of length J and a J-by-J
#'   `vectors` matrix. Include zero eigenvalues and their eigenvectors; a
#'   truncated decomposition is not supported. It must correspond to the same
#'   (symmetrized) `R0`, SNP order, and allele orientation. `R0` is still required.
#'   `NULL` computes the decomposition once per call and shares it across starts.
#'   A supplied decomposition can be reused across different association vectors;
#'   the projection of the current working `v` is recomputed on every call.
#' @param check_R0_eigen Whether to run three deterministic matrix-vector
#'   consistency probes on a supplied decomposition (default FALSE). These
#'   O(J^2) checks detect many mismatches but do not establish full consistency.
#'   Dimensions, finite real entries, and eigenvalue tolerances are always checked.
#'   Tiny negative eigenvalues are clipped to zero; materially negative values
#'   are rejected. The caller remains responsible for supplying the correct
#'   decomposition. Ignored when `R0_eigen = NULL`.
#' @param eigen_bins Total number of spectral shrinkage bins (1 to J + 1). The default of 1 uses
#'   scalar shrinkage. For larger values, the first bin is the numerical null
#'   space. The remaining bins use empirical quantiles of positive eigenvalues,
#'   ordered from smallest to largest. See Details.
#' @param mixture If TRUE, jointly estimate the weight on linear IW relative
#'   to the unnormalized [ledoit_wolf()] estimate. Supply the raw reference
#'   correlation matrix as `R0`, set `N0`, use `eigen_bins = 1`, and keep the
#'   lower bound on lambda (or its fixed value) strictly positive.
#' @param N0 Reference sample size before centering for `mixture = TRUE`.
#'   Use an integer of at least 14. The rank of `R0` must be at most `N0 - 1`.
#'   Leave this argument NULL for other models.
#' @param N GWAS sample size. Must exceed two when `z` is supplied.
#' @param z Optional numeric vector of marginal Wald statistics. As in
#'   `susieR::susie_rss()` with known sample size, the working statistic
#'   is `z / sqrt(z^2 + N - 2)` and the effective sample size is `N - 1`.
#'   The `v` interface uses the supplied `N` directly.
#' @param lambda_min,lambda_max Search bounds satisfying
#'   `0 <= lambda_min <= lambda_max <= 1`. Equal bounds fix lambda. A singular
#'   reference requires positive shrinkage. Ignored when `lambda_fixed` is set.
#' @param lambda_init Initial shrinkage within the search bounds, or `NULL`
#'   for an automatically chosen start. Supply a scalar or one value per bin.
#'   Ignored when `lambda_fixed` is set.
#' @param lambda_fixed,eta0_fixed `NULL` estimates the corresponding parameter;
#'   a scalar fixes it exactly, overriding its search bounds and initialization.
#'   Fixed lambda is in `[0, 1]` and can also be a vector of length `eigen_bins`.
#'   A scalar applies to all bins. Fixed eta0 must be positive and finite.
#' @param estimate_prior_variance Whether to update effect prior variances.
#' @param coverage Requested credible-set posterior probability, strictly
#'   between zero and one. Defaults to 0.95.
#' @param min_abs_corr Minimum absolute pairwise correlation within each
#'   reported credible set, between zero and one. Defaults to 0.5.
#' @param optimizer_starts Maximum number of initial points for bounded
#'   searches. Mixture uses up to three starts on the first sweep and up to
#'   two on later sweeps.
#' @param optimizer_control Named list of numerical optimizer controls.
#' @param verbose Whether to print iteration or candidate diagnostics.
#' @param L Number of fitted components; one integer in `1:(J - 1)`.
#'   Defaults to `min(10, J - 1)`. This is not the reported credible-set count.
#' @param eta0_init Positive finite initial concentration or vector of independent
#'   starts, defaulting to `c(100, 1000, 5000, 10000)`. A scalar runs one fit.
#'   Starts are clipped to `eta0_bounds`. Ignored when `eta0_fixed` is set.
#' @param eta0_bounds Two increasing positive finite bounds for estimating eta0.
#'   Ignored when `eta0_fixed` is set.
#' @param scaled_prior_variance Initial effect variance, positive and either
#'   scalar or length L. The phenotype variance is one.
#' @param prior_weights Positive variant prior weights, normalized internally;
#'   `NULL` uses uniform weights.
#' @param purity_matrix Reference for purity: `"R0"` (default), `"Rbar"`, or
#'   `"Rhat"`. These use the original reference, the fitted IW mean or
#'   the fitted IW surrogate, each converted to correlations for purity.
#'   Alternatively supply a J-by-J LD correlation matrix in the same variant
#'   order. It controls credible-set purity and SER fallback only. For double
#'   shrinkage, pass the original LD matrix here and the result of
#'   [ledoit_wolf()] as `R0`.
#' @param return_R Whether to retain LD matrices in the result (default FALSE).
#'   If TRUE, `raw_fit` includes `R0`, `Rbar`, and unnormalized `Rhat`.
#'   Dense fitted matrices are constructed only for the selected fit when TRUE.
#'   If FALSE, updates use structured products and purity checks use only
#'   requested set blocks; LD matrices and their reporting aliases are omitted.
#'   PIPs, credible sets, and their purity summaries are still retained.
#' @param ser_fallback If `TRUE`, replace the reported posterior with a
#'   single-effect RSS fit when the core fit has at most one pure credible set.
#'   The core posterior remains available in `raw_fit`, `raw_alpha`, and `raw_pip`.
#' @param partition_ser Experimental option to partition an impure fallback
#'   set into separated pure groups. Defaults to `FALSE`. Individual child
#'   groups need not have the requested `coverage`; inspect `sets$coverage`.
#' @param max_partition_sets Maximum number of groups for optional partitioning.
#' @param min_partition_probability Minimum SER posterior mass per group.
#' @param max_iter,tol CAVI iteration limit and relative ELBO tolerance,
#'   defaulting to 200 per initialization and 1e-4, respectively.
#' @param track_fit Whether to retain the full iteration trace in the core fit
#'   and public `iw$optimization_trace` field, and every initialization's trace
#'   in `diagnostics$multistart$traces`.
#' @return An object of classes `susie_iw` and `susie`, containing:
#'   * `alpha`, `mu`, `mu2`, `V`, and `pip`: final reported posterior.
#'   * `lbf`: natural log Bayes factor for each single effect at its last
#'     update, in the row order of `alpha`. After SER fallback this contains
#'     one value. `raw_fit$lbf` always contains all `L` IW values.
#'   * `sets`: credible sets with purity, component indices, and coverage.
#'   * `reported_L`: number of final credible sets, possibly zero.
#'   * `eta0`, `selected_lambda`: fitted or fixed mismatch parameters. The
#'     weight vector has length `eigen_bins`. For multiple bins, `iw$bins` gives
#'     each eigenvalue's bin `index` in decomposition order, bin counts
#'     `size`, numerical eigenvalues `d`, fitted eigenvalues `r`, and the
#'     fitted mean's `diagonal`. The lambda columns in the
#'     summary, trace and start history are list columns for multiple bins.
#'   * For Mixture, `w_mix` is the weight on linear IW. `iw$mixture` records
#'     `N0`, numerical rank, the coefficients of LW, raw LD and the identity,
#'     and the LW and fitted null eigenvalues `L0` and `g0` (both missing at
#'     full rank). The start history and iteration traces include `w_mix`.
#'   * `lambda_estimated`, `eta0_estimated`: parameter estimation flags.
#'   * `selected_Rbar`, `purity_matrix`, and `purity_R`: fitted reference and
#'     the selected purity rule and correlation matrix. Matrix fields are only
#'     retained when `return_R = TRUE`. A supplied purity matrix is labeled
#'     `"custom"` in `purity_matrix` and `diagnostics$purity$matrix`.
#'   * `raw_fit`, `raw_alpha`, `raw_pip`, `raw_sets`, `postprocess`: core
#'     results and any fallback processing.
#'     When `return_R = TRUE`, `raw_fit$Rhat` stores the unnormalized surrogate
#'     `inverse_omega_mean * (eta0 * Rbar + N * tcrossprod(v))`, alongside
#'     `raw_fit$R0` and `raw_fit$Rbar`. Use `cov2cor(raw_fit$Rhat)` for
#'     correlation-based plotting. Storing Rhat adds approximately `8 * J^2`
#'     bytes for J variants.
#'   * `converged`, `diagnostics`: aggregate status and separate posterior,
#'     optimizer, parameter, fallback, purity, and initialization diagnostics.
#'     `diagnostics$multistart` includes the candidate history, selected start,
#'     selection pool, total IW iterations, runtime, and (with `track_fit = TRUE`)
#'     a trace for every initialization. History records requested and bounded
#'     initial eta0, final eta0/lambda, ELBO, iterations, runtime, convergence,
#'     eligibility, errors, warnings, and selection. Other posterior fields and
#'     traces describe the selected core or its reported SER fallback.
#'   * `diagnostics$timing`: wall-clock seconds measured within this call.
#'     `total_seconds` covers input processing, all starts, selection, purity
#'     checks, SER fallback, and optional returned matrices.
#'     `eigendecomposition_seconds` measures only the internal `eigen()` call;
#'     it is zero when the decomposition is supplied. `projection_seconds`
#'     measures the projection of the working `v` onto the eigenvectors.
#'     `without_eigendecomposition_seconds` is total minus eigendecomposition
#'     time; validation, projection, and reporting remain included.
#'     `eigendecomposition_source` is `"computed"` or `"supplied"`.
#'     Very short phases may measure zero at the clock's resolution.
#'   * `iw`: input convention, effective sample size, and optional trace.
#' @details
#' By default the inverse-Wishart mean is `(1 - lambda) * R0 + lambda * I`.
#'
#' With `mixture = TRUE`, the mean is
#' `(1 - w) * R_LW + w * ((1 - lambda) * R0 + lambda * I)`.
#' Here `R_LW` is the unnormalized nonlinear estimate from the same panel.
#' The first effect sweep uses linear IW at `lambda_init`. Subsequent sweeps
#' estimate `w` in `[0, 1]` jointly with any free lambda and eta0.
#' At `w = 0` the mean is purely nonlinear and free lambda is unidentified
#' (status `flat`). At `w = 1` it is linear IW. The bounds apply to lambda.
#' There is no additional cap on `g0 = (1 - w) * L0 + w * lambda`.
#' The default purity and fallback reference remains the raw panel LD.
#'
#' With `eigen_bins > 1`, IW-bins keeps the eigenvectors of `R0` and replaces
#' each eigenvalue `d` in bin `b` by `d + (1 - d) * lambda[b]`. Values below
#' `1e-9` belong to the first bin and are treated as zero. Fixing every
#' weight to one common value retains even tiny positive eigenvalues, giving
#' exactly the original linear shrinkage model. The remaining eigenvalues
#' are assigned by ascending midrank. For rank r among m positive eigenvalues,
#' the bin is `2 + floor((eigen_bins - 1) * ((r - 0.5) / m))`.
#' Ties stay together. Empty bins retain their initial
#' or fixed value and are marked `empty` in `diagnostics$parameters`.
#' Bins containing only eigenvalues equal to one have no effect on the fit.
#'
#' Free weights are estimated jointly with the concentration using the
#' association data. The mean can have a non-unit diagonal and its trace can
#' change. Only purity uses correlations. The bin count is a modeling choice.
#' Compare results across plausible counts, especially with strong signals or
#' population divergence. No reference sample size is needed.
#'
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
#' With multiple initializations, all starts run independently from the supplied
#' effect priors and lambda initialization. Select the largest finite core ELBO
#' among fits passing both posterior convergence and parameter stationarity.
#' Exact ties select the first supplied start. If no fit converges, warn and
#' select the largest finite ELBO across all returned fits, retaining
#' `converged = FALSE`. Candidate errors are recorded and excluded; if none has
#' a finite ELBO, the function errors. Invalid shared inputs fail immediately.
#' The reference eigendecomposition and projected summary statistics are shared
#' across starts within a call. Candidate runtimes exclude this shared setup;
#' `diagnostics$multistart$spectrum_elapsed_seconds` records its cost, and
#' `diagnostics$multistart$elapsed_seconds` includes setup plus all core runtimes.
#' These legacy fields do not measure the complete public call: spectrum setup
#' includes projection, and multistart time excludes final reporting. Use
#' `diagnostics$timing` for end-to-end runtime with and without eigendecomposition.
#' For both measurements from one run, leave `R0_eigen = NULL`. For reuse, compute
#' the decomposition before calling `susie_iw()` and pass the resulting object;
#' its external computation time is not recorded by the function. Passing an
#' unevaluated `eigen(...)` expression as the argument evaluates it during the
#' call and does not provide an eigendecomposition-free timing measurement.
#' A scalar initialization or fixed eta0 runs once and returns the usual fit
#' with its convergence flag. Credible-set reporting and optional SER fallback
#' occur only after selection, so fallback does not determine the winning start.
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
#' binned <- susie_iw(v, R0, 2000, L = 3, eigen_bins = 5, eta0_init = 100)
#' binned$selected_lambda
#' binned$iw$bins$size
#' mix <- susie_iw(v, R0, N = 2000, L = 3, mixture = TRUE, N0 = 100)
#' mix$w_mix
#' mix$iw$mixture
susie_iw <- function(
    v = NULL, R0, N, z = NULL,
    L = min(10L, ncol(R0) - 1L),
    lambda_min = 1e-5,
    lambda_max = 0.2,
    lambda_init = NULL,
    eta0_init = c(100, 1000, 5000, 10000),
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
    purity_matrix = "R0", return_R = FALSE,
    R0_eigen = NULL, check_R0_eigen = FALSE, eigen_bins = 1L,
    mixture = FALSE, N0 = NULL) {
  total_started <- iw_elapsed_time()
  supplied_call <- match.call()
  iw_piw_validate_flag(return_R, "return_R")
  iw_piw_validate_flag(check_R0_eigen, "check_R0_eigen")
  iw_piw_validate_scalar(coverage, "coverage", .Machine$double.eps, 1 - .Machine$double.eps)
  iw_piw_validate_scalar(min_abs_corr, "min_abs_corr", 0, 1)
  iw_piw_validate_flag(ser_fallback, "ser_fallback")
  iw_piw_validate_flag(partition_ser, "partition_ser")
  iw_piw_validate_scalar(max_partition_sets, "max_partition_sets", 2, integer = TRUE)
  iw_piw_validate_scalar(min_partition_probability, "min_partition_probability", 0, 1)
  lw <- inherits(R0, "iw_ledoit_wolf")
  iw_piw_validate_flag(mixture, "mixture")
  if (mixture) {
    if (lw) stop("Mixture requires raw reference LD as R0")
    iw_piw_validate_scalar(N0, "N0", 14, integer = TRUE)
    iw_piw_validate_scalar(eigen_bins, "eigen_bins", 1, 1, integer = TRUE)
  } else if (!is.null(N0)) {
    stop("N0 is only used with mixture = TRUE")
  }
  summary_data <- iw_piw_prepare_summary_inputs(
    v = v, R0 = if (lw) unclass(R0) else R0, N = N, z = z, unit_diagonal = !lw
  )
  # Reuse the reference correlation operator for a separate purity panel.
  purity_reference <- summary_data$R0
  if (is.matrix(purity_matrix)) {
    purity_reference <- iw_piw_validate_reference_matrix(
      purity_matrix, length(summary_data$v), name = "purity_matrix")
    if (max(abs(purity_reference)) > 1 + 1e-6) {
      stop("purity_matrix correlations must be in [-1, 1]")
    }
    purity_matrix <- "custom"
    purity_rule <- "R0"
  } else {
    purity_rule <- purity_matrix <- match.arg(purity_matrix, c("R0", "Rbar", "Rhat"))
  }
  # Normalize equal counts once to match the reference Mixture solver.
  if (mixture && is.null(prior_weights)) prior_weights <- rep(1, length(summary_data$v))
  method_fit <- iw_fit_multistart(list(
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
    lambda_fixed = lambda_fixed, eta0_fixed = eta0_fixed, eigen_bins = eigen_bins
  ), R0_eigen = R0_eigen, check_R0_eigen = check_R0_eigen, mixture_N0 = N0)

  if (return_R) {
    method_fit$selected_Rbar <- iw_make_Rbar(summary_data$R0, method_fit$selected_lambda,
                                             method_fit$bins, method_fit$mixture)
    method_fit$fit$Rbar <- method_fit$selected_Rbar
  }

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

  if (mixture) {
    w <- method_fit$w_mix
    lambda <- method_fit$selected_lambda
    op <- method_fit$mixture
    diagnostics$mixture <- list(
      N0 = N0, rank = op$rank, w_mix = w, weight_lw = 1 - w,
      weight_raw = w * (1 - lambda), weight_identity = w * lambda,
      L0 = op$L0, g0 = (1 - w) * op$L0 + w * lambda)
  }
  if (!is.null(method_fit$bins)) {
    bins <- method_fit$bins
    d <- numeric(length(bins$bin))
    d[bins$pos] <- bins$d
    r <- d + (1 - d) * method_fit$selected_lambda[bins$bin]
    diagnostics$bins <- list(index = bins$bin, size = bins$size, d = d, r = r,
                             diagonal = iw_bin_diagonal(bins, method_fit$selected_lambda))
  }
  purity_R <- iw_purity_reference(method_fit, purity_reference, purity_rule, materialize = FALSE)
  result <- iw_finalize_public_fit(
    method_fit = method_fit,
    v = summary_data$v,
    N = summary_data$effective_N,
    R = purity_R,
    method = if (mixture) "SuSiE-IW Mixture" else if (eigen_bins == 1L)
      "SuSiE-IW (collapsed-R)" else
      sprintf("SuSiE-IW (%d bins)", eigen_bins),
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
  if (mixture) result$w_mix <- method_fit$w_mix
  result$selected_lambda <- method_fit$selected_lambda
  if (eigen_bins > 1L) result$eigen_bins <- as.integer(eigen_bins)
  result$selected_Rbar <- method_fit$selected_Rbar
  result$eta0 <- method_fit$eta0
  result$L <- method_fit$L
  result$reported_L <- length(result$sets$cs)
  result$lambda_fixed <- method_fit$lambda_fixed
  result$eta0_fixed <- method_fit$eta0_fixed
  result$lambda_estimated <- method_fit$lambda_estimated
  result$eta0_estimated <- method_fit$eta0_estimated
  result$purity_matrix <- purity_matrix
  result$purity_R <- if (return_R) purity_R[, , drop = FALSE] else NULL
  result$diagnostics$purity <- list(matrix = purity_matrix, coverage = coverage,
    min_abs_corr = min_abs_corr, exact = TRUE, reported_L = result$reported_L)
  if (return_R) {
    core <- result$raw_fit
    result$raw_fit$Rhat <- core$inverse_omega_mean *
      (core$eta0 * core$Rbar + core$N * tcrossprod(core$v))
  } else {
    result$raw_fit[c("R0", "Rbar", "Rhat")] <- NULL
    result$postprocess$reported_fit[c("R0", "Rbar", "Rhat")] <- NULL
    result$selected_Rbar <- NULL
    result$iw$selected_Rbar <- NULL
    result$purity_R <- NULL
  }
  reference_timing <- method_fit$reference_timing
  total_elapsed <- iw_elapsed_time() - total_started
  result$diagnostics$timing <- list(
    total_seconds = total_elapsed,
    eigendecomposition_seconds = reference_timing$eigendecomposition_seconds,
    projection_seconds = reference_timing$projection_seconds,
    without_eigendecomposition_seconds =
      max(0, total_elapsed - reference_timing$eigendecomposition_seconds),
    eigendecomposition_source = reference_timing$eigendecomposition_source)
  result
}
