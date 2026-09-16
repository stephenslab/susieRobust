# Regenerate the IW fixture from the independently maintained earlier engine.
# Arguments: path to that engine's R source file and path for the output RDS.
# Run only deliberately when updating the baseline; package tests never run this.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
source_file <- normalizePath(args[1])
output_file <- args[2]
old <- new.env(parent = globalenv())
sys.source(source_file, old)
set.seed(718)
J <- 14L; N <- 2000
R0 <- toeplitz(.8^(0:(J - 1)))
v <- .12 * R0[, 3] - .09 * R0[, 11] + rnorm(J, sd = .012)
lambda <- .001; eta0 <- 100
Rbar <- (1 - lambda) * R0 + lambda * diag(J)
fit <- old$fit_susie_collapse_r_shared_fixed_nu0(v, Rbar, N, L = 3,
  sigma2 = .2, nu0 = eta0, estimate_sigma2 = TRUE, max_iter = 1)
effects <- fit$fit$effects
if (is.null(effects)) effects <- fit$effects
stopifnot(length(effects) == 3L)
rows <- list()
for (lambda in c(0, 1e-5, .001, .2)) {
  R <- (1 - lambda) * R0 + lambda * diag(J)
  pre <- list(r0 = drop(crossprod(v, solve(R, v))), logdetRbar = old$scr_logdet_spd(R))
  for (eta in c(1, 20, 200, 1e5)) {
    block <- old$scr_profiled_omega_block(eta, v, R, N, effects, pre)
    rows[[length(rows) + 1L]] <- data.frame(lambda = lambda, eta0 = eta,
      null = old$scr_log_p0(v, R, N, eta), chi = block$chi, objective = block$objective)
  }
}
benchmarks <- list()
for (bounds in list(c(0, .2), c(1e-5, .002), c(.05, .2))) {
  best <- -Inf
  lambdas <- unique(c(bounds, exp(seq(log(max(bounds[1], 1e-7)), log(bounds[2]), length.out = 31))))
  for (lambda in lambdas) {
    R <- (1 - lambda) * R0 + lambda * diag(J)
    pre <- list(r0 = drop(crossprod(v, solve(R, v))), logdetRbar = old$scr_logdet_spd(R))
    for (eta in exp(seq(0, log(1e5), length.out = 41))) {
      best <- max(best, old$scr_profiled_omega_block(eta, v, R, N, effects, pre)$objective)
    }
  }
  benchmarks[[length(benchmarks) + 1L]] <- list(bounds = bounds, objective = best)
}
reference <- list(v = v, R0 = R0, N = N, lambda = .001, eta0 = eta0,
  alpha = fit$alpha, prior_variances = fit$sigma2, lower_bound = fit$lower_bound,
  blocks = do.call(rbind, rows), benchmarks = benchmarks)
saveRDS(reference, output_file, version = 2)
