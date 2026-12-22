# IW-bins keeps the reference eigenvectors. The null space has one common
# weight even when the numerical eigenbasis within it is arbitrary.
iw_bin_design <- function(d, vectors, eigen_bins) {
  pos <- which(d > 0)
  if (!length(pos)) stop("R0 must have at least one positive eigenvalue")
  # Use the midpoint of each empirical CDF jump. Equal values share a
  # coefficient, including ties across a quantile boundary.
  bin <- rep.int(1L, length(d))
  # A fixed common weight can preserve small positive values in bin 1.
  above <- which(d >= 1e-9)
  u <- (rank(d[above], ties.method = "average") - 0.5) / length(above)
  bin[above] <- as.integer(2L + floor((eigen_bins - 1L) * u))

  # C = lambda[1] I + U_+ diag(r_+ - lambda[1]) U_+'.
  # Each column of G is the derivative of diag(C) for one bin.
  U <- vectors[, pos, drop = FALSE]
  G <- matrix(0, length(d), eigen_bins)
  diagonal <- numeric(length(d))
  leverage <- numeric(length(d))
  for (b in unique(bin[pos])) {
    where <- which(bin[pos] == b)
    squared <- U[, where, drop = FALSE]^2
    contribution <- drop(squared %*% d[pos[where]])
    mass <- rowSums(squared)
    G[, b] <- mass - contribution
    diagonal <- diagonal + contribution
    leverage <- leverage + mass
  }
  if (length(pos) < length(d)) G[, 1L] <- G[, 1L] + (1 - leverage)
  list(bin = bin, U = U, pos = pos, d = d[pos], diagonal = diagonal,
       G = G, size = tabulate(bin, eigen_bins), active = tabulate(bin[d != 1], eigen_bins) > 0L)
}

iw_bin_weights <- function(bins, lambda) {
  bins$d + (1 - bins$d) * lambda[bins$bin[bins$pos]] - lambda[1L]
}

iw_bin_diagonal <- function(bins, lambda) {
  bins$diagonal + drop(bins$G %*% lambda)
}

# Compute E_q(b' C b) = intercept + sum(lambda * slope) once per sweep.
# Within-effect second moments are diagonal. Cross-effect terms use the
# cached projections, with the missing null-space mass recovered by subtraction.
iw_bin_moments <- function(bins, effects, projected, v) {
  second <- Reduce(`+`, lapply(effects, function(e) e$alpha * e$second_moment))
  H <- do.call(cbind, projected)
  cross <- rowSums(H)^2 - rowSums(H^2)
  intercept <- sum(bins$diagonal * second) + sum(bins$d * cross)
  slope <- drop(crossprod(bins$G, second))
  groups <- bins$bin[bins$pos]
  for (b in unique(groups)) {
    i <- which(groups == b)
    slope[b] <- slope[b] + sum((1 - bins$d[i]) * cross[i])
  }
  if (length(bins$pos) < length(bins$bin)) {
    slope[1L] <- slope[1L] + iw_second_moment_identity(effects) - sum(second) - sum(cross)
  }
  list(intercept = intercept, slope = slope, along_v = iw_second_moment_along_v(effects, v))
}

# Profile q(omega) at fixed q(b). Return derivatives with respect to log eta0
# and the *untransformed* lambdas, so a zero lower bound is admissible.
iw_bin_target <- function(spectrum, N, moments) {
  B <- length(moments$slope)
  bin <- spectrum$bins$bin
  groups <- split(seq_along(bin), factor(bin, levels = seq_len(B)))
  d <- spectrum$eigenvalues
  z <- N * spectrum$projected_v_squared
  p <- length(d)
  constant <- lgamma(p / 2) - p / 2 * (log(pi) - log(N))
  function(eta0, lambda) {
    r <- d + (1 - d) * lambda[bin]
    if (any(r <= 0)) return(list(objective = -Inf))
    w <- z / r
    Q <- sum(w)
    ref <- moments$intercept + sum(lambda * moments$slope)
    chi <- max(0, N * (eta0 * ref + N * moments$along_v))
    shape <- (eta0 + 3) / 2
    gig <- iw_gig_centered(shape, chi)
    log_term <- log1p(Q / eta0)
    factor <- (eta0 + p + 2) / (eta0 + Q)
    objective <- constant - lbeta((eta0 + 2) / 2, p / 2) - p / 2 * log(eta0) -
      0.5 * (sum(log(r)) + (eta0 + p + 2) * log_term) + gig[1L]
    eta_score <- 0.5 * (eta0 * (iw_digamma_diff((eta0 + 2) / 2, p / 2) -
      log_term + gig[3L] - N * ref * gig[2L]) - p + factor * Q)
    # A large null-space score can swamp later bins in a cumulative sum.
    terms <- (factor * w - 1) * (1 - d) / r
    sums <- vapply(groups, function(i) sum(terms[i]), 0, USE.NAMES = FALSE)
    lambda_score <- 0.5 * (sums - N * eta0 * gig[2L] * moments$slope)
    list(objective = objective, eta0 = eta0, lambda = lambda, shape = shape, chi = chi,
         log_integral = gig[1L], inverse_omega_mean = gig[2L],
         gradient = c(eta_score, lambda_score))
  }
}

# psi(x + h) - psi(x), avoiding subtraction of nearly equal values before
# multiplication by eta0. Above 10^4 the omitted x^-4 term is below 1e-18.
iw_digamma_diff <- function(x, h) {
  y <- x + h
  if (x < 1e4) return(digamma(y) - digamma(x))
  log1p(h / x) + (h / x) / y * (0.5 + (1 / x + 1 / y) / 12)
}
