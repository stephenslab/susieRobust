# Public SuSiE-AIW interface. Read aiw-fit.R for candidate fitting and selection.

# The public result preserves the selected RSS posterior. The chosen purity
# matrix affects reporting only. The z conversion matches the finite-
# sample RSS convention; v = X'y/N is accepted without that conversion.
#' Fine-map with RSS-guided SuSiE-AIW
#'
#' Fit RSS once per candidate component count, aggregate repeated active
#' locations, and estimate mismatch parameters using a normal profile by
#' default, or joint Student-t optimization. Both methods compare candidate
#' scores using the inactive AIW Student-t likelihood at the fitted parameters.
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
#'   Fixed lambda is in `[0, 1]`; fixed eta0 is positive or `Inf`.
#' @param parameter_method Mismatch parameter estimation method: `"normal"`
#'   (default) profiles eta0 analytically and optimizes lambda under the normal
#'   working likelihood; `"joint_t"` jointly optimizes the inactive Student-t
#'   likelihood. Both methods use the Student-t likelihood for final scoring.
#' @param eta0_min Positive finite lower bound for concentration estimated by
#'   `parameter_method = "joint_t"`, default `1e-6`. Its upper boundary is `Inf`.
#'   Ignored for `"normal"` and when `eta0_fixed` is supplied. The normal profile
#'   has no imposed positive lower bound; fixed values may lie below this bound.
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
#'   likelihood, default `1e-4`. It is separate from the estimated lambda.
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
#'   * `parameter_method`: `"normal"` or `"joint_t"`.
#'   * `eta0_min`: joint concentration lower bound, or `NA` when unused.
#'   * `selected_Rbar`, `R_rss`, `purity_matrix`, `purity_R`: reference matrices.
#'   * `scores`: one row per candidate, including active and inactive
#'     likelihoods, KL, total score, parameters, and convergence diagnostics.
#'   * `aiw`: candidate fits, optimizer attempts, and `rss_fit_count`.
#'   * `converged`: RSS and parameter convergence of the selected candidate.
#'   * `diagnostics`: selected and all-candidate convergence, candidate failure
#'     lists, and posterior, optimizer, parameter, fallback, and purity details.
#'   * `input`, `supplied_N`, `effective_N`: summary-statistic convention.
#' @details
#' The dominant ordered configuration consists of the componentwise modes.
#' Exactly zero prior variances are excluded from the active support; small
#' positive variances are retained. Conditional posterior means and variances
#' are summed at repeated locations. The active expectation uses these sums,
#' while the KL penalty retains the full original RSS variational distribution.
#'
#' Full and unique-active-block spectra are cached before optimization.
#' With `parameter_method = "normal"`, eta0 is maximized analytically at each
#' lambda and a bounded one-dimensional search maximizes the normal profile.
#' The resulting parameters are then plugged into the inactive t density.
#' Eta0 can be `Inf` at the sampling-variance floor. If the active quadratic is
#' zero (including an empty active set), the normal likelihood does not identify
#' eta0; `Inf` is used by convention and `eta0_status` is `"unidentifiable"`.
#'
#' With `parameter_method = "joint_t"`, the free parameters maximize the
#' inactive Student-t likelihood using
#' analytic derivatives, multiple bounded searches, and explicit searches on
#' the lambda endpoints, eta0 lower boundary, and eta0 = Inf boundary.
#' The infinite boundary uses its normal limit and a stable inverse-eta
#' expansion for derivatives. The normal profile initializes this joint
#' search. Empty active sets have an inactive J-dimensional t likelihood;
#' eta0 remains estimable under this likelihood.
#'
#' The selection score is `active_loglik + inactive_loglik - KL`. Neither
#' parameter estimation method refits the frozen RSS posterior or certifies
#' a global optimum. The dominant-configuration approximation is not itself
#' guaranteed to be a variational lower bound.
#'
#' RSS nonconvergence produces a warning, but the final iterate is retained,
#' scored, and included in selection. No candidate is silently skipped or
#' retried with a different ridge. Invalid fits or non-finite scores still
#' raise errors. The small fixed ridge does not guarantee RSS convergence.
#'
#' `converged` and `diagnostics$converged` require RSS and parameter convergence
#' of the selected candidate only. An unconverged winner is returned with
#' `converged = FALSE` and a warning. `diagnostics$all_candidates_converged`
#' separately checks every candidate; `diagnostics$selection` lists the
#' selected L and all nonconverged RSS and parameter candidates. The posterior
#' and optimizer diagnostic blocks each contain selected-candidate convergence,
#' an `all_candidates_converged` flag, and a full candidate table. `scores`
#' includes `rss_converged`, `rss_iterations`, and `rss_last_elbo_change` (NA
#' when fewer than two ELBO values are available). Full candidate objects,
#' including unconverged posteriors and ELBO traces, are retained under
#' `aiw$fits` when `keep_fits = TRUE`.
#'
#' Parameter stationarity failure also produces a warning. Checks refer to
#' the selected estimation criterion: normal profile stationarity with an
#' analytic eta0 update, or joint t stationarity. An unidentified eta0 under
#' the normal model is recorded separately and is not itself nonconvergence.
#' Selection compares finite-iteration scores; an incompletely optimized
#' competitor's score can change with a larger iteration budget even when
#' the selected candidate converges. Every final set undergoes exact purity
#' filtering; there is no SER fallback for AIW.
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
  summary_data <- iw_aiw_prepare_summary_inputs(v = v, R0 = R0, N = N, z = z)
  inputs <- aiw_validate_options(list(
    v = summary_data$v, R0 = summary_data$R0, N = summary_data$effective_N,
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
    purity_matrix = purity_matrix, eta0_min = eta0_min,
    parameter_method = parameter_method))
  method_fit <- aiw_fit(inputs, supplied_call)
  result <- method_fit$selected_fit
  result$method <- "SuSiE-AIW"
  fields <- c("selected_L", "reported_L", "selected_lambda", "eta0", "selected_eta0",
    "selected_gamma", "selected_component_gamma", "selected_active_L", "eta0_min",
    "parameter_method", "selected_Rbar", "selected_Rtilde", "R_rss", "scores")
  for (field in fields) result[[field]] <- method_fit[[field]]
  result$aiw <- method_fit
  result$input <- summary_data$input
  result$supplied_N <- summary_data$supplied_N
  result$effective_N <- summary_data$effective_N
  fields <- c("converged", "diagnostics", "purity_matrix", "purity_R",
    "lambda_fixed", "eta0_fixed", "lambda_estimated", "eta0_estimated")
  for (field in fields) result[[field]] <- method_fit[[field]]
  result$call <- supplied_call
  class(result) <- unique(c("susie_aiw", class(result)))
  result
}

# Data validation and z conversion are shared with IW. Validate only AIW
# options here, returning the same named list with normalized settings.
aiw_validate_options <- function(inputs) {
  J <- length(inputs$v)
  if (!is.null(inputs$lambda_fixed)) {
    iw_aiw_validate_scalar(inputs$lambda_fixed, "lambda_fixed", 0, 1)
    inputs$lambda_min <- inputs$lambda_max <- inputs$lambda_init <- inputs$lambda_fixed
  }
  eta0 <- inputs$eta0_fixed
  if (!is.null(eta0) && (!is.numeric(eta0) || is.complex(eta0) ||
      length(eta0) != 1L || is.na(eta0) || eta0 <= 0)) {
    stop("eta0_fixed must be NULL or one positive number (including Inf)")
  }
  if (inputs$parameter_method == "joint_t" && is.null(eta0)) {
    iw_aiw_validate_scalar(inputs$eta0_min, "eta0_min", .Machine$double.eps)
  } else inputs$eta0_min <- NA_real_
  inputs$purity_matrix <- match.arg(inputs$purity_matrix, c("R0", "Rbar", "Rrss"))
  iw_aiw_validate_scalar(inputs$lambda_min, "lambda_min", 0, 1)
  iw_aiw_validate_scalar(inputs$lambda_max, "lambda_max", inputs$lambda_min, 1)
  if (inputs$lambda_min == inputs$lambda_max) inputs$lambda_fixed <- inputs$lambda_min
  if (!is.null(inputs$lambda_init)) {
    iw_aiw_validate_scalar(inputs$lambda_init, "lambda_init", inputs$lambda_min, inputs$lambda_max)
  }
  iw_aiw_validate_scalar(inputs$rss_ridge, "rss_ridge", 0, 1)
  iw_aiw_validate_scalar(inputs$scaled_prior_variance, "scaled_prior_variance", 0)
  iw_aiw_validate_scalar(inputs$max_iter, "max_iter", 1, integer = TRUE)
  iw_aiw_validate_scalar(inputs$tol, "tol", .Machine$double.eps)
  iw_aiw_validate_scalar(inputs$selection_tolerance, "selection_tolerance", 0)
  iw_aiw_validate_scalar(inputs$coverage, "coverage", .Machine$double.eps, 1 - .Machine$double.eps)
  iw_aiw_validate_scalar(inputs$min_abs_corr, "min_abs_corr", 0, 1)
  iw_aiw_validate_scalar(inputs$optimizer_starts, "optimizer_starts", 1, integer = TRUE)
  control <- inputs$optimizer_control
  if (!is.list(control) || (length(control) &&
      (is.null(names(control)) || any(!nzchar(names(control))))) ||
      length(setdiff(names(control), c("maxit", "factr", "pgtol", "trace", "REPORT")))) {
    stop("optimizer_control may contain maxit, factr, pgtol, trace and REPORT")
  }
  for (flag in c("estimate_prior_variance", "keep_fits", "verbose")) {
    iw_aiw_validate_flag(inputs[[flag]], flag)
  }
  L <- inputs$L
  if (!is.numeric(L) || is.complex(L) || !length(L) || any(!is.finite(L)) ||
      any(L != floor(L)) || any(L < 1 | L >= J) || anyDuplicated(L)) {
    stop("L must contain distinct integer candidates between 1 and J - 1")
  }
  inputs$L <- sort(as.integer(L))
  weights <- inputs$prior_weights
  if (is.null(weights)) weights <- rep(1 / J, J)
  if (!is.numeric(weights) || length(weights) != J || any(!is.finite(weights)) ||
      any(weights < 0) || sum(weights) <= 0 || !is.finite(sum(weights))) {
    stop("prior_weights must have J nonnegative finite entries and positive sum")
  }
  inputs$prior_weights <- weights / sum(weights)
  inputs
}
