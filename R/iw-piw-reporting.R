# Shared public credible-set and summary accessors, followed by object helpers.

#' Extract the final reported credible sets
#'
#' Return sets already stored in the fit, using its chosen purity rule. This
#' accessor does not recompute sets or change the reporting threshold.
#' @param fit A fitted `susie_iw`, `susie_piw`, or compatible `susie` object.
#' @return An unnamed list of integer variant-index vectors; an empty list when
#'   no sets were retained. Full purity and coverage metadata are in `fit$sets`.
#' @seealso [susie_iw()], [susie_piw()]
#' @export
credible_sets <- function(fit) {
  if (is.null(fit$sets) || is.null(fit$sets$cs)) return(list())
  iw_piw_cs_list(fit$sets$cs)
}

#' Summarize parameters, credible sets, and convergence
#'
#' @param object A fitted model.
#' @param postprocessed Optional internal IW postprocessing object; usually
#'   leave as `NULL` to summarize the public fit.
#' @param causal Optional vector of known causal variant indices, for simulations.
#' @return A one-row data frame with method, lambda, eta0, model component count,
#'   reported credible-set count, convergence, purity reference, and fallback
#'   status. For IW-bins, `lambda` is a list column containing the vector
#'   of weights. For Mixture, `w_mix` gives the linear weight.
#'   If `causal` is supplied, also report the fraction of causal variants
#'   in the set union, whether all are covered, and the number of sets containing
#'   no causal variant. Detailed diagnostics remain in `object$diagnostics`.
#' @seealso [summary.susie_iw()], [credible_sets()]
#' @export
summarize_fit <- function(object, postprocessed = NULL, causal = NULL) {
  raw_fit <- iw_piw_unwrap_fit(object)
  sets <- if (is.null(postprocessed)) {
    if (!is.null(object$sets)) iw_piw_cs_list(object$sets) else list()
  } else {
    postprocessed$reported_sets
  }
  result <- data.frame(
    method = iw_piw_method_label(object),
    lambda = if (is.null(object$selected_lambda)) NA_real_ else iw_lambda_column(object$selected_lambda),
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
  if (!is.null(object$w_mix)) result$w_mix <- object$w_mix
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

iw_piw_unwrap_fit <- function(object) {
  if (inherits(object, "collapsed_r_fit")) return(object$fit)
  if (inherits(object, "piw_fit")) {
    return(object$selected_fit)
  }
  object
}

iw_piw_selected_ld <- function(object, R = NULL) {
  if (inherits(R, "iw_ld_operator")) return(R)
  if (!is.null(R)) return(as.matrix(R))
  if (!is.null(object$purity_R)) return(as.matrix(object$purity_R))
  if (!is.null(object$selected_Rtilde)) {
    return(as.matrix(object$selected_Rtilde))
  }
  if (!is.null(object$selected_Rbar)) return(as.matrix(object$selected_Rbar))
  NULL
}

iw_piw_pip <- function(object) {
  fit <- iw_piw_unwrap_fit(object)
  if (!is.null(fit$pip)) return(as.numeric(fit$pip))
  alpha <- as.matrix(fit$alpha)
  if (!length(alpha)) stop("The object does not contain PIPs or alpha")
  1 - apply(1 - alpha, 2L, prod)
}

iw_piw_cs_list <- function(credible_sets) {
  if (is.null(credible_sets)) return(list())
  if (is.list(credible_sets) && "cs" %in% names(credible_sets)) {
    credible_sets <- credible_sets$cs
  }
  if (is.null(credible_sets)) return(list())
  if (!length(credible_sets)) return(list())
  unname(lapply(credible_sets, as.integer))
}

iw_piw_method_label <- function(object) {
  if (!is.null(object$method)) return(as.character(object$method))
  if (inherits(object, "susie")) return("SuSiE-RSS")
  class(object)[1L]
}
