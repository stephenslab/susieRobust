# Compare numerical outputs across the package naming cleanup, excluding timings.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
source_dir <- normalizePath(args[1L])
e <- new.env(parent = globalenv())
for (path in sort(list.files(file.path(source_dir, 'R'), full.names = TRUE,
                            pattern = '\\.[Rr]$'))) sys.source(path, e)
set.seed(20261105)
p <- 12L; N <- 5000
R <- toeplitz(.7^(0:(p - 1L)))
v <- .14 * R[, 3] - .10 * R[, 10] + drop(t(chol(R)) %*% rnorm(p)) / sqrt(N)
X0 <- matrix(rnorm(8 * p), 8, p)
references <- list(full_rank = R, singular = cor(X0))
results <- list()
capture <- function(fit) {
  fields <- c('alpha', 'mu', 'mu2', 'V', 'pip', 'sets', 'converged',
              'selected_L', 'selected_lambda', 'eta0', 'selected_gamma',
              'selected_active_L', 'scores', 'reported_L', 'purity_R')
  out <- fit[intersect(fields, names(fit))]
  if (!is.null(fit$diagnostics$multistart)) {
    history <- fit$diagnostics$multistart$history
    out$starts <- history[, setdiff(names(history), 'elapsed_seconds'), drop = FALSE]
    out$raw_alpha <- fit$raw_alpha
    out$fallback <- fit$postprocess$fallback_used
  }
  out
}
for (name in names(references)) {
  common <- list(v = v, R0 = references[[name]], N = N)
  for (parameter in c('normal', 'joint_t')) for (selection in c('converged', 'all')) {
    fit <- suppressWarnings(do.call(e$susie_piw, c(common, list(
      L = 1:3, parameter_method = parameter, selection = selection))))
    results[[paste(name, 'PIW', parameter, selection, sep = '/')]] <- capture(fit)
  }
  for (mode in c('multiple', 'single', 'fixed')) {
    extra <- switch(mode, multiple = list(), single = list(eta0_init = 100),
                    fixed = list(eta0_fixed = 200, lambda_fixed = .01))
    fit <- suppressWarnings(do.call(e$susie_iw, c(common, list(L = 3), extra)))
    results[[paste(name, 'IW', mode, sep = '/')]] <- capture(fit)
  }
}
saveRDS(results, args[2L])
cat('Saved', length(results), 'numerical comparisons with susieR',
    as.character(packageVersion('susieR')), '\n')
