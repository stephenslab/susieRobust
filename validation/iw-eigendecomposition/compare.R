# Run from the package root with pkgload installed. Reference commit a608d2c
# predates precomputed eigendecompositions and separate public timing fields.
# Optional first argument selects an output directory.
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else file.path('validation', 'iw-eigendecomposition', 'results')
dir.create(out, recursive = TRUE, showWarnings = FALSE)
pkgload::load_all('.', quiet = TRUE)
old <- new.env()
files <- system2('git', c('ls-tree', '-r', '--name-only', 'a608d2c', 'R'), stdout = TRUE)
for (f in files[grepl('[.]R$', files)]) {
  code <- system2('git', c('show', shQuote(paste0('a608d2c:', f))), stdout = TRUE)
  eval(parse(text = code), envir = old)
}
load('data/coalescent_example.rda')
d <- coalescent_example
fit_args <- list(v = d$v, R0 = d$R0, N = d$N, L = 10, max_iter = 100, tol = 1e-6)
reference <- do.call(old$susie_iw, fit_args)
computed <- do.call(susie_iw, fit_args)
eigen_elapsed <- system.time(eig <- eigen(d$R0, symmetric = TRUE))[["elapsed"]]
supplied <- do.call(susie_iw, c(fit_args, list(R0_eigen = eig)))
checked <- do.call(susie_iw, c(fit_args, list(R0_eigen = eig, check_R0_eigen = TRUE)))
fields <- c('alpha', 'mu', 'mu2', 'V', 'pip', 'sets', 'eta0', 'selected_lambda',
            'converged', 'raw_alpha', 'raw_pip')
for (f in list(computed, supplied, checked)) {
  for (name in fields) stopifnot(identical(f[[name]], reference[[name]]))
  stopifnot(identical(f$raw_fit$elbo, reference$raw_fit$elbo))
  t <- f$diagnostics$timing
  stopifnot(t$total_seconds >= t$eigendecomposition_seconds,
            t$projection_seconds >= 0,
            isTRUE(all.equal(t$total_seconds - t$eigendecomposition_seconds,
                             t$without_eigendecomposition_seconds)))
}
stopifnot(supplied$diagnostics$timing$eigendecomposition_seconds == 0,
          checked$diagnostics$timing$eigendecomposition_seconds == 0)
# Check the new default against an explicit 200-iteration fit, using the same
# tolerance as the benchmark above so only the iteration limit changes.
fit_args$max_iter <- NULL
default <- do.call(susie_iw, c(fit_args, list(R0_eigen = eig)))
explicit <- do.call(susie_iw, c(fit_args, list(R0_eigen = eig, max_iter = 200)))
for (name in fields) {
  stopifnot(identical(default[[name]], explicit[[name]]),
            identical(default[[name]], computed[[name]]))
}
fits <- list(computed = computed, supplied = supplied, supplied_checked = checked,
             default_200 = default)
timings <- do.call(rbind, lapply(names(fits), function(name) {
  f <- fits[[name]]
  data.frame(path = name, as.data.frame(f$diagnostics$timing),
             converged = f$converged, n_cs = length(f$sets$cs))
}))
write.csv(timings, file.path(out, 'timings.csv'), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, 'session.txt'))
writeLines(c('All inferential fields and core ELBO match commit a608d2c exactly.',
             'Default max_iter=200 matches explicit 200 on this converged locus.',
             paste('Separately measured external eigen() time:', eigen_elapsed, 'seconds'),
             'Single-run timings are validation observations, not speedup estimates.'),
           file.path(out, 'results.txt'))
print(timings, row.names = FALSE)
cat('Output:', out, '\n')
