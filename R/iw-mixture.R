# Mixture of the unnormalized nonlinear estimate and linear IW.
# Cache the positive eigenvectors once. All omitted directions have a
# common LW eigenvalue, so no basis for the null space is needed.
iw_mixture_design <- function(d, vectors, projected, v, N0) {
  ord <- order(d, decreasing = TRUE)
  d <- d[ord]
  d[d < 1e-9] <- 0
  pos <- which(d > 0)
  if (length(pos) > N0 - 1) stop("The rank of centered R0 cannot exceed N0 - 1")
  if (!length(pos)) stop("R0 must have positive rank")
  lw <- iw_lw_eigenvalues(d, N0 - 1)
  p <- length(d)
  r <- length(pos)
  U <- vectors[, ord[pos], drop = FALSE]
  anchor <- if (r < p) lw[p] else 0
  diag_lw <- anchor + drop((U^2) %*% (lw[pos] - anchor))
  list(d = d[pos], lw = lw[pos], U = U, anchor = anchor, diag_lw = diag_lw,
       projected = projected[ord[pos]], p = p, N0 = N0, norm2 = sum(v^2))
}

# The profiled likelihood only needs one entry for the null space.
iw_mixture_spectrum <- function(ref, N) {
  z <- N * ref$projected^2
  d <- ref$d
  lw <- ref$lw
  count <- rep(1, length(d))
  if (length(d) < ref$p) {
    count <- c(count, ref$p - length(d))
    z <- c(z, max(0, N * ref$norm2 - sum(z)))
    d <- c(d, 0)
    lw <- c(lw, ref$anchor)
  }
  list(d = d, lw = lw, count = count, z = z, p = ref$p, N = N)
}

# Rbar = anchor * I + U diag(weights) U'. The anchor only represents
# a null-space eigenvalue when the reference is rank deficient.
iw_mixture_operator <- function(ref, w, lambda) {
  list(U = ref$U, anchor = (1 - w) * ref$anchor + w * lambda,
       weights = (1 - w) * (ref$lw - ref$anchor) + w * (1 - lambda) * ref$d,
       diagonal = (1 - w) * ref$diag_lw + w)
}

iw_mixture_moments <- function(ref, effects, projected, v) {
  second <- Reduce("+", lapply(effects, function(e) e$alpha * e$second_moment))
  cross <- rowSums(projected)^2 - rowSums(projected^2)
  id <- iw_second_moment_identity(effects)
  list(raw = sum(second) + sum(ref$d * cross), id = id,
       lw = sum(ref$diag_lw * second) + sum((ref$lw - ref$anchor) * cross) +
         ref$anchor * (id - sum(second)), along = iw_second_moment_along_v(effects, v))
}

# Profile q(omega) at fixed q(b). Derivatives are with respect to log(eta0),
# w and lambda. Counts enter the log determinant only, since z already
# includes the combined squared projection onto the reference null space.
iw_mixture_profile <- function(eta, w, lambda, s, m) {
  p <- s$p
  N <- s$N
  dg <- s$d + lambda * (1 - s$d) - s$lw
  dm <- m$raw + lambda * (m$id - m$raw) - m$lw
  g <- (1 - w) * s$lw + w * ((1 - lambda) * s$d + lambda)
  ref <- (1 - w) * m$lw + w * ((1 - lambda) * m$raw + lambda * m$id)
  chi <- max(0, N * (eta * ref + N * m$along))
  shape <- (eta + 3) / 2
  gig <- iw_gig_centered(shape, chi)
  y <- s$z / g
  Q <- sum(y)
  lt <- log1p(Q / eta)
  obj <- lgamma(p / 2) - p / 2 * log(pi / N) - lbeta((eta + 2) / 2, p / 2) -
    p / 2 * log(eta) - .5 * (sum(s$count * log(g)) + (eta + p + 2) * lt) + gig[1]
  fac <- (eta + p + 2) / (eta + Q)
  score <- (fac * y - s$count) / g
  grad <- .5 * c(
    eta * (iw_digamma_diff((eta + 2) / 2, p / 2) - lt + gig[3] - N * ref * gig[2]) -
      p + fac * Q,
    sum(score * dg) - N * eta * gig[2] * dm,
    w * (sum(score * (1 - s$d)) - N * eta * gig[2] * (m$id - m$raw))
  )
  list(eta0 = eta, w = w, lambda = lambda, objective = obj, gradient = grad,
       shape = shape, chi = chi, log_integral = gig[1], inverse_omega_mean = gig[2])
}
