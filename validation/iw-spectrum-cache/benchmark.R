# Run from the research project root; source both implementations in separate
# environments to keep the same R session, dependency, CPU and timer boundary.
# Rscript susieRobust/validation/iw-spectrum-cache/benchmark.R BASELINE_SOURCE OUTPUT
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
baseline <- normalizePath(args[1L])
out <- args[2L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
.libPaths(c('experiments/01-understand-RSparsePro/r-library', .libPaths()))
stopifnot(as.character(packageVersion('susieR')) == '0.14.2')
load_source <- function(path) {
  e <- new.env(parent = globalenv())
  for (file in sort(list.files(file.path(path, 'R'), full.names = TRUE, pattern = '\\.R$'))) {
    sys.source(file, envir = e)
  }
  e
}
old <- load_source(baseline)
new <- load_source('susieRobust')
starts <- c(100, 1000, 5000, 10000)
stopifnot(identical(eval(formals(new$susie_iw)$eta0_init), starts))

fields <- function(f) {
  h <- f$diagnostics$multistart$history
  h$elapsed_seconds <- NULL
  list(alpha=f$alpha, mu=f$mu, mu2=f$mu2, V=f$V, pip=f$pip,
       raw_alpha=f$raw_alpha, raw_pip=f$raw_pip,
       elbo=f$raw_fit$elbo, eta0=f$eta0, lambda=f$selected_lambda,
       sets=f$sets, raw_sets=f$raw_sets, fallback=f$postprocess$fallback_used,
       converged=f$converged, history=h, traces=f$diagnostics$multistart$traces)
}
fit_args <- function(x, init=starts) list(v=x$v, R0=x$R0, N=x$N, L=10L,
  eta0_init=init, max_iter=200L, tol=1e-4, track_fit=TRUE)
warm <- list(v=.15*.6^abs(seq_len(12)-3), R0=toeplitz(.6^(0:11)), N=2000)
invisible(lapply(list(old,new), function(e) do.call(e$susie_iw, fit_args(warm))))

root <- 'experiments/13-aiw-convergence-t250/results/t250_fresh_r2perlength_d10_L13_h003_01_aiw100_selection'
input_files <- character()
cases <- list()
for (region in 1:4) {
  rdir <- file.path(root,'regions',sprintf('region_%03d',region))
  task <- (region-1L)*20L+2L
  tfile <- file.path(root,'tasks',sprintf('task_%04d',task),'truth','h2_0p01.tsv')
  mfile <- file.path(rdir,'metadata.json')
  meta <- jsonlite::fromJSON(mfile)
  p <- meta$p
  bfile <- file.path(rdir,'B_250.bin')
  bytes <- readBin(bfile,'double',n=as.double(p)*p,size=8,endian='little')
  stopifnot(length(bytes)==p*p)
  truth <- read.delim(tfile)
  cases[[paste0('T250_',meta$length_mb,'Mb')]] <- list(
    v=truth$v,R0=matrix(bytes,p,p,byrow=TRUE),N=meta$N,
    length_mb=meta$length_mb,p=p,region=region,T=250,L_true=3,h2=.01)
  input_files <- c(input_files,mfile,bfile,tfile)
}
example_file <- 'susieRobust-workflowr/data/iw-eta-profile/example.rds'
x <- readRDS(example_file)
cases[['workflowr_T200']] <- list(v=x$v,R0=x$R0,N=x$N,p=length(x$v),
                                 length_mb=1,region=NA,T=200,L_true=3,h2=.01)
input_files <- c(input_files,example_file)
rows <- list(); checks <- list()
for (name in names(cases)) {
  x <- cases[[name]]; a <- fit_args(x)
  for (rep in 1:3) {
    fits <- list()
    order <- if (rep %% 2L) c('before','cached') else c('cached','before')
    for (version in order) {
      e <- if (version=='before') old else new
      gc(verbose=FALSE); set.seed(20261103)
      elapsed <- system.time(f <- do.call(e$susie_iw,a))['elapsed']
      fits[[version]] <- fields(f)
      d <- f$diagnostics$multistart
      rows[[length(rows)+1L]] <- data.frame(case=name,p=x$p,length_mb=x$length_mb,
        T=x$T,replicate=rep,version=version,elapsed_seconds=unname(elapsed),
        total_iterations=d$total_iterations,selected_initial_eta0=d$selected_initial_eta0,
        selected_elbo=tail(f$raw_fit$elbo,1),n_cs=length(f$sets$cs),
        fallback=f$postprocess$fallback_used,converged=f$converged,
        spectrum_seconds=if(is.null(d$spectrum_elapsed_seconds)) NA_real_ else d$spectrum_elapsed_seconds)
      cat(name,'rep',rep,version,unname(elapsed),'s\n');flush.console()
      rm(f)
    }
    exact <- identical(fits$before,fits$cached)
    stopifnot(exact)
    checks[[length(checks)+1L]] <- data.frame(case=name,replicate=rep,
        identical_numerical_results=exact,max_abs_pip_difference=max(abs(fits$before$pip-fits$cached$pip)),
        max_abs_elbo_difference=max(abs(fits$before$elbo-fits$cached$elbo)))
    write.csv(do.call(rbind,rows),file.path(out,'timings.csv'),row.names=FALSE)
    write.csv(do.call(rbind,checks),file.path(out,'equivalence.csv'),row.names=FALSE)
  }
}
# Explicitly preserve the former starting grid as well, independently of the
# intentional change in the public default from 50 to 100.
x <- cases[['workflowr_T200']]
a <- fit_args(x,c(50,1000,5000,10000))
legacy_old <- fields(do.call(old$susie_iw,a))
legacy_new <- fields(do.call(new$susie_iw,a))
stopifnot(identical(legacy_old,legacy_new))
timings <- do.call(rbind,rows)
medians <- aggregate(elapsed_seconds ~ case+p+length_mb+T+version,timings,median)
wide <- reshape(medians,idvar=c('case','p','length_mb','T'),timevar='version',direction='wide')
wide$speedup <- wide$elapsed_seconds.before/wide$elapsed_seconds.cached
wide$percent_faster <- 100*(1-wide$elapsed_seconds.cached/wide$elapsed_seconds.before)
write.csv(wide,file.path(out,'summary.csv'),row.names=FALSE)
provenance <- list(baseline_commit='5a73455f937953ae65910d320114f1a021989ed7',
  starts=starts,tol=1e-4,max_iter=200,L=10,repeats=3,upstream=as.character(packageVersion('susieR')),
  comparison='Same explicit starts and inputs for both versions; default change is not included in speed ratio.',
  timing='Full public call, including shared spectrum, all starts, reporting and fallback; excludes input loading and comparison. Alternating execution order; one CPU thread requested; small-case warm-up.',
  legacy_grid_identical=TRUE,all_comparisons_identical=all(do.call(rbind,checks)$identical_numerical_results),
  inputs_sha256=as.list(setNames(vapply(input_files,function(f)digest::digest(file=f,algo='sha256',serialize=FALSE),character(1)),input_files)),
  thread_env=as.list(Sys.getenv(c('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'))),
  source_sha256=as.list(setNames(vapply(list.files('susieRobust/R',full.names=TRUE),function(f)digest::digest(file=f,algo='sha256',serialize=FALSE),character(1)),list.files('susieRobust/R',full.names=TRUE))))
writeLines(jsonlite::toJSON(provenance,pretty=TRUE,auto_unbox=TRUE,digits=16),file.path(out,'provenance.json'))
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
print(wide)
