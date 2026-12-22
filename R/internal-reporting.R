# Internal reporting for the single-effect posteriors used by IW and PIW.
# Match susieR 0.16.6's active-component threshold and reporting conventions.
iw_piw_get_pip <- function(res, prior_tol = 1e-9) {
  alpha <- as.matrix(res$alpha)
  if (is.numeric(res$V)) alpha <- alpha[which(res$V > prior_tol), , drop = FALSE]
  if (!nrow(alpha)) return(rep(0, ncol(alpha)))
  as.vector(1 - apply(1 - alpha, 2L, prod))
}

iw_piw_get_cs <- function(res, Xcorr, coverage = 0.95, min_abs_corr = 0.5,
                          n_purity = ncol(Xcorr), check_symmetric = TRUE) {
  # Retained sets always use all pairwise correlations, including for lazy LD blocks.
  # n_purity is accepted for compatibility with existing internal callers.
  if (check_symmetric && !isSymmetric(Xcorr)) Xcorr <- (Xcorr + t(Xcorr)) / 2
  alpha <- as.matrix(res$alpha)
  cs <- lapply(seq_len(nrow(alpha)), function(l) {
    ranked <- order(alpha[l, ], decreasing = TRUE)
    count <- min(length(ranked), sum(cumsum(alpha[l, ranked]) < coverage) + 1L)
    sort(ranked[seq_len(count)])
  })
  include <- if (is.numeric(res$V)) res$V > 1e-9 else rep(TRUE, nrow(alpha))
  include <- include & !duplicated(cs) & lengths(cs) > 0L
  indices <- which(include)
  empty <- list(cs = NULL, coverage = NULL, requested_coverage = coverage)
  if (!length(indices)) return(empty)
  cs <- cs[indices]
  mass <- vapply(seq_along(cs), function(i) sum(alpha[indices[i], cs[[i]]]), numeric(1))
  purity <- t(vapply(cs, function(set) {
    if (length(set) == 1L) return(c(1, 1, 1))
    # A single failing pair proves impurity. Avoid a large square block for
    # diffuse components when one row of the reference already rules them out.
    if (inherits(Xcorr, "iw_ld_operator") && length(set) > 32L && min_abs_corr > 0 &&
        any(abs(Xcorr[set[1L], set[-1L], drop = FALSE]) < min_abs_corr)) {
      return(c(0, 0, 0))
    }
    block <- abs(Xcorr[set, set, drop = FALSE])
    values <- block[upper.tri(block)]
    c(min(values), sum(values) / length(values), stats::median(values))
  }, numeric(3)))
  colnames(purity) <- c("min.abs.corr", "mean.abs.corr", "median.abs.corr")
  keep <- which(purity[, 1] >= min_abs_corr)
  if (!length(keep)) return(empty)
  cs <- cs[keep]
  indices <- indices[keep]
  mass <- mass[keep]
  purity <- as.data.frame(purity[keep, , drop = FALSE])
  names(cs) <- rownames(purity) <- paste0("L", indices)
  ordering <- order(purity[, 1], decreasing = TRUE)
  list(cs = cs[ordering], purity = purity[ordering, , drop = FALSE],
       cs_index = indices[ordering], coverage = mass[ordering],
       requested_coverage = coverage)
}
