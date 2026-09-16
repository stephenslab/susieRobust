# Optional single-effect regression fallback for SuSiE-IW.
# Every final set, including a sole fallback set, undergoes purity filtering.

# Apply the manuscript rule: when a method reports at most one pure CS, refit
# SER-RSS and apply the same purity filter to its 95% set. Partitioning an
# impure SER set is retained as an optional exploratory postprocessing step,
# but is disabled by default.
iw_apply_ser_fallback <- function(
    object, v, N, R = NULL, coverage = 0.95, min_abs_corr = 0.5,
    partition_ser = FALSE,
    max_partition_sets = 3L, min_partition_probability = 0.1,
    prior_variance = 0.2, max_iter = 500L, tol = 1e-3) {
  fit <- iw_unwrap_fit(object)
  R <- iw_selected_ld(object, R)
  if (is.null(R)) stop("Supply the LD matrix R used to assess purity")
  credible_sets <- iw_get_credible_sets(
    object, R = R, coverage = coverage, min_abs_corr = min_abs_corr
  )
  raw_sets <- iw_cs_list(credible_sets)
  if (length(raw_sets) > 1L) {
    return(structure(list(
      raw_sets = raw_sets, reported_sets = raw_sets,
      fallback_used = FALSE, partition_used = FALSE,
      partition = NULL, reported_fit = fit, pip = iw_pip(fit),
      raw_credible_sets = credible_sets
    ), class = "iw_postprocessed_fit"))
  }

  ser <- iw_fit_ser_rss(
    v = v, N = N, coverage = coverage, prior_variance = prior_variance,
    max_iter = max_iter, tol = tol
  )
  partition <- if (isTRUE(partition_ser)) {
    iw_partition_ser_set(
      fit = ser$fit, ser_set = ser$cs[[1L]], R = R,
      min_abs_corr = min_abs_corr, max_sets = max_partition_sets,
      min_probability = min_partition_probability
    )
  } else {
    list(
      sets = ser$cs, partition_used = FALSE, number_of_sets = 1L,
      original_purity = iw_minimum_set_correlation(ser$cs[[1L]], R),
      partition_purity = NULL, partition_probability = NULL,
      representatives = NULL, reason = "partition_disabled"
    )
  }
  reported_sets <- partition$sets[vapply(partition$sets, function(set) {
    iw_minimum_set_correlation(set, R) >= min_abs_corr
  }, logical(1))]
  structure(list(
    raw_sets = raw_sets, reported_sets = reported_sets,
    unfiltered_reported_sets = partition$sets,
    fallback_used = TRUE, partition_used = partition$partition_used,
    partition = partition, reported_fit = ser$fit,
    pip = iw_pip(ser$fit), raw_credible_sets = credible_sets
  ), class = "iw_postprocessed_fit")
}

# Rare rescue for an impure SER set. Complete-linkage clustering is accepted
# only if every child set is pure, carries enough SER probability, and has a
# representative separated from the representatives of the other child sets.
iw_partition_ser_set <- function(
    fit, ser_set, R, min_abs_corr = 0.5, max_sets = 3L,
    min_probability = 0.1) {
  probability <- as.numeric(fit$alpha[1L, ])
  ser_set <- unique(as.integer(ser_set))
  R <- as.matrix(R)
  original_purity <- iw_minimum_set_correlation(ser_set, R)
  no_partition <- function(reason) list(
    sets = list(ser_set), partition_used = FALSE, number_of_sets = 1L,
    original_purity = original_purity, reason = reason
  )
  if (length(ser_set) < 2L) return(no_partition("set_has_fewer_than_two_variants"))
  if (original_purity >= min_abs_corr) {
    return(no_partition("original_set_is_already_pure"))
  }

  absolute_ld <- abs(R[ser_set, ser_set, drop = FALSE])
  absolute_ld[!is.finite(absolute_ld)] <- 0
  diag(absolute_ld) <- 1
  distance <- 1 - absolute_ld
  distance[distance < 0] <- 0
  clustering <- stats::hclust(
    stats::as.dist(distance), method = "complete"
  )
  largest_candidate <- min(as.integer(max_sets), length(ser_set))
  for (number_of_sets in seq.int(2L, largest_candidate)) {
    membership <- stats::cutree(clustering, k = number_of_sets)
    candidate_sets <- unname(split(ser_set, membership))
    candidate_purity <- vapply(
      candidate_sets, iw_minimum_set_correlation, numeric(1), R = R
    )
    if (any(candidate_purity < min_abs_corr)) next
    candidate_probability <- vapply(candidate_sets, function(variants) {
      sum(probability[variants])
    }, numeric(1))
    if (any(candidate_probability < min_probability)) next
    representatives <- vapply(candidate_sets, function(variants) {
      variants[which.max(probability[variants])]
    }, integer(1))
    representative_ld <- abs(R[representatives, representatives, drop = FALSE])
    if (any(representative_ld[upper.tri(representative_ld)] >= min_abs_corr)) {
      next
    }
    names(candidate_sets) <- paste0("SER", seq_along(candidate_sets))
    return(list(
      sets = candidate_sets, partition_used = TRUE,
      number_of_sets = number_of_sets, original_purity = original_purity,
      partition_purity = candidate_purity,
      partition_probability = candidate_probability,
      representatives = representatives,
      reason = "partition_passed_all_checks"
    ))
  }
  no_partition("no_two_or_three_set_partition_passed_all_checks")
}

iw_fit_ser_rss <- function(
    v, N, coverage = 0.95, prior_variance = 0.2,
    max_iter = 500L, tol = 1e-3) {
  fit <- fit_susie_rss(
    v = v, R = diag(length(v)), N = N, L = 1L,
    prior_variance = prior_variance, max_iter = max_iter, tol = tol
  )
  probability <- as.numeric(fit$alpha[1L, ])
  ordered <- order(probability, decreasing = TRUE)
  cutoff <- which(cumsum(probability[ordered]) >= coverage)[1L]
  list(fit = fit, cs = list(ordered[seq_len(cutoff)]))
}
