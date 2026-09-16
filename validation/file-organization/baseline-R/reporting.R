# Credible-set access and summaries come first. Result assembly and
# deterministic purity filtering follow. Plotting is in plots.R.

#' Extract the final reported credible sets
#'
#' Return sets already stored in the fit, using its chosen purity rule. This
#' accessor does not recompute sets or change the reporting threshold.
#' @param fit A fitted `susie_iw`, `susie_aiw`, or compatible `susie` object.
#' @return An unnamed list of integer variant-index vectors; an empty list when
#'   no sets were retained. Full purity and coverage metadata are in `fit$sets`.
#' @seealso [susie_iw()], [susie_aiw()]
#' @export
credible_sets <- function(fit) {
  if (is.null(fit$sets) || is.null(fit$sets$cs)) return(list())
  iw_cs_list(fit$sets$cs)
}

#' Summarize parameters, credible sets, and convergence
#'
#' @param object A fitted model.
#' @param postprocessed Optional internal IW postprocessing object; usually
#'   leave as `NULL` to summarize the public fit.
#' @param causal Optional vector of known causal variant indices, for simulations.
#' @return A one-row data frame with method, lambda, eta0, model component count,
#'   reported credible-set count, convergence, purity reference, and fallback
#'   status. If `causal` is supplied, also report the fraction of causal variants
#'   in the set union, whether all are covered, and the number of sets containing
#'   no causal variant. Detailed diagnostics remain in `object$diagnostics`.
#' @seealso [summary.susie_iw()], [credible_sets()]
#' @export
summarize_fit <- function(object, postprocessed = NULL, causal = NULL) {
  raw_fit <- iw_unwrap_fit(object)
  sets <- if (is.null(postprocessed)) {
    if (!is.null(object$sets)) iw_cs_list(object$sets) else list()
  } else {
    postprocessed$reported_sets
  }
  result <- data.frame(
    method = iw_method_label(object),
    lambda = if (is.null(object$selected_lambda)) NA_real_ else object$selected_lambda,
    eta0 = if (is.null(object$eta0)) NA_real_ else object$eta0,
    model_L = if (!is.null(object$selected_L)) {
      object$selected_L
    } else if (!is.null(object$L)) {
      object$L
    } else if (!is.null(raw_fit$V)) {
      length(raw_fit$V)
    } else {
      NA_integer_
    },
    reported_L = length(sets),
    converged = isTRUE(object$converged),
    purity_matrix = if (is.null(object$purity_matrix)) NA_character_ else object$purity_matrix,
    fallback = if (is.null(postprocessed)) {
      isTRUE(object$postprocess$fallback_used)
    } else postprocessed$fallback_used,
    partitioned_SER = if (is.null(postprocessed)) {
      isTRUE(object$postprocess$partition_used)
    } else postprocessed$partition_used,
    stringsAsFactors = FALSE
  )
  if (!is.null(causal)) {
    covered <- vapply(as.integer(causal), function(j) {
      any(vapply(sets, function(set) j %in% set, logical(1)))
    }, logical(1))
    result$causal_coverage <- mean(covered)
    result$all_causal_covered <- all(covered)
    result$false_sets <- sum(!vapply(sets, function(set) {
      any(set %in% causal)
    }, logical(1)))
  }
  result
}

# Build the public Collapsed-R object returned by susie_iw(). The fields
# familiar from susieR describe the final, post-processed solution. The exact
# pre-fallback method fit is retained under raw_fit, with raw_alpha and raw_pip
# supplied as convenient aliases.
iw_finalize_public_fit <- function(
    method_fit, v, N, R, method, subclass,
    coverage = 0.95, min_abs_corr = 0.5,
    ser_fallback = TRUE, partition_ser = FALSE, max_partition_sets = 3L,
    min_partition_probability = 0.1,
    prior_variance = 0.2, max_iter = 500L, tol = 1e-3,
    call = NULL, diagnostics = list()) {
  raw_fit <- iw_unwrap_fit(method_fit)
  raw_susie <- iw_as_susie_object(raw_fit)
  raw_credible_sets <- susieR::susie_get_cs(
    raw_susie, Xcorr = R, coverage = coverage,
    min_abs_corr = min_abs_corr, n_purity = ncol(R)
  )
  raw_sets <- iw_cs_list(raw_credible_sets)

  if (isTRUE(ser_fallback)) {
    postprocessed <- iw_apply_ser_fallback(
      method_fit, v = v, N = N, R = R,
      coverage = coverage, min_abs_corr = min_abs_corr,
      partition_ser = partition_ser,
      max_partition_sets = max_partition_sets,
      min_partition_probability = min_partition_probability,
      prior_variance = prior_variance, max_iter = max_iter, tol = tol
    )
  } else {
    postprocessed <- structure(list(
      raw_sets = raw_sets,
      reported_sets = raw_sets,
      fallback_used = FALSE,
      partition_used = FALSE,
      partition = NULL,
      reported_fit = raw_fit,
      pip = as.numeric(raw_susie$pip),
      raw_credible_sets = raw_credible_sets
    ), class = "iw_postprocessed_fit")
  }

  final_fit <- iw_as_susie_object(postprocessed$reported_fit)
  final_fit$pip <- as.numeric(postprocessed$pip)
  final_fit$sets <- if (isTRUE(postprocessed$partition_used)) {
    iw_reported_sets_object(postprocessed$reported_sets, final_fit, R, coverage)
  } else {
    # Preserve the actual component indices and nominal coverage from susieR.
    susieR::susie_get_cs(final_fit, Xcorr = R, coverage = coverage,
      min_abs_corr = min_abs_corr, n_purity = ncol(R))
  }
  postprocessed$reported_sets <- iw_cs_list(final_fit$sets)
  final_fit$method <- method
  final_fit$raw_fit <- raw_fit
  final_fit$raw_alpha <- as.matrix(raw_susie$alpha)
  final_fit$raw_pip <- as.numeric(raw_susie$pip)
  final_fit$raw_sets <- raw_sets
  final_fit$reported_sets <- postprocessed$reported_sets
  final_fit$postprocess <- postprocessed
  final_fit$iw <- diagnostics
  final_fit$diagnostics <- method_fit$diagnostics
  fallback_converged <- if (isTRUE(postprocessed$fallback_used)) {
    isTRUE(postprocessed$reported_fit$converged)
  } else NA
  final_fit$diagnostics$fallback <- list(
    used = isTRUE(postprocessed$fallback_used), converged = fallback_converged,
    status = if (!isTRUE(postprocessed$fallback_used)) "not_used" else
      if (fallback_converged) "converged" else "not_converged",
    iterations = if (isTRUE(postprocessed$fallback_used)) final_fit$niter else NA_integer_)
  final_fit$converged <- isTRUE(method_fit$converged) &&
    (!isTRUE(postprocessed$fallback_used) || isTRUE(fallback_converged))
  final_fit$diagnostics$converged <- final_fit$converged
  final_fit$call <- call
  class(final_fit) <- unique(c(subclass, "susie", class(final_fit)))
  final_fit
}

# The same chosen correlation matrix controls both the fallback trigger and
# filtering of the final set. Rhat is the core IW surrogate, even after SER.
iw_purity_reference <- function(method_fit, R0, purity_matrix = "R0") {
  purity_matrix <- match.arg(purity_matrix, c("R0", "Rbar", "Rhat"))
  R <- switch(purity_matrix,
    R0 = R0,
    Rbar = method_fit$selected_Rbar,
    Rhat = {
      core <- method_fit$fit
      scale <- max(core$eta0, core$N)
      (core$eta0 / scale) * core$Rbar + (core$N / scale) * tcrossprod(core$v)
    })
  if (any(!is.finite(R)) || any(diag(R) <= 0)) {
    stop("The chosen purity matrix must have finite entries and a positive diagonal")
  }
  R <- stats::cov2cor(R)
  (R + t(R)) / 2
}

iw_get_credible_sets <- function(
    object, R = NULL, coverage = 0.95, min_abs_corr = 0.5) {
  iw_require_susieR()
  fit <- iw_unwrap_fit(object)
  R <- iw_selected_ld(object, R)
  if (is.null(R)) {
    stop("Supply R, or use a method object that stores selected_Rbar")
  }
  susieR::susie_get_cs(
    fit, Xcorr = R, coverage = coverage, min_abs_corr = min_abs_corr,
    n_purity = ncol(R)
  )
}

iw_reported_sets_object <- function(sets, fit, R, coverage = 0.95) {
  sets <- iw_cs_list(sets)
  if (!length(sets)) {
    return(list(
      cs = NULL, purity = NULL, cs_index = NULL, coverage = NULL,
      requested_coverage = coverage
    ))
  }
  if (is.null(names(sets)) || any(!nzchar(names(sets)))) {
    names(sets) <- paste0("L", seq_along(sets))
  }
  purity <- t(vapply(sets, function(variants) {
    if (length(variants) <= 1L) return(rep(1, 3L))
    values <- abs(R[variants, variants, drop = FALSE])
    values <- values[upper.tri(values)]
    c(min(values), mean(values), stats::median(values))
  }, numeric(3L)))
  colnames(purity) <- c("min.abs.corr", "mean.abs.corr", "median.abs.corr")
  rownames(purity) <- names(sets)

  alpha <- as.matrix(fit$alpha)
  set_coverage <- vapply(sets, function(variants) {
    if (nrow(alpha) == 1L) return(sum(alpha[1L, variants]))
    max(rowSums(alpha[, variants, drop = FALSE]))
  }, numeric(1L))
  list(
    cs = sets,
    purity = as.data.frame(purity),
    cs_index = seq_along(sets),
    coverage = set_coverage,
    requested_coverage = coverage
  )
}

iw_unwrap_fit <- function(object) {
  if (inherits(object, "collapsed_r_fit")) return(object$fit)
  if (inherits(object, "aiw_fit")) {
    return(object$selected_fit)
  }
  object
}

iw_selected_ld <- function(object, R = NULL) {
  if (!is.null(R)) return(as.matrix(R))
  if (!is.null(object$purity_R)) return(as.matrix(object$purity_R))
  if (!is.null(object$selected_Rtilde)) {
    return(as.matrix(object$selected_Rtilde))
  }
  if (!is.null(object$selected_Rbar)) return(as.matrix(object$selected_Rbar))
  NULL
}

iw_pip <- function(object) {
  fit <- iw_unwrap_fit(object)
  if (!is.null(fit$pip)) return(as.numeric(fit$pip))
  alpha <- as.matrix(fit$alpha)
  if (!length(alpha)) stop("The object does not contain PIPs or alpha")
  1 - apply(1 - alpha, 2L, prod)
}

iw_cs_list <- function(credible_sets) {
  if (is.null(credible_sets)) return(list())
  if (is.list(credible_sets) && "cs" %in% names(credible_sets)) {
    credible_sets <- credible_sets$cs
  }
  if (is.null(credible_sets)) return(list())
  if (!length(credible_sets)) return(list())
  unname(lapply(credible_sets, as.integer))
}

iw_minimum_set_correlation <- function(variants, R) {
  variants <- as.integer(variants)
  if (length(variants) <= 1L) return(1)
  within_set <- abs(R[variants, variants, drop = FALSE])
  min(within_set[upper.tri(within_set)])
}

iw_method_label <- function(object) {
  if (!is.null(object$method)) return(as.character(object$method))
  if (inherits(object, "susie")) return("SuSiE-RSS")
  class(object)[1L]
}
