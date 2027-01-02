# Run from the package root with the reference susieR 0.16.6 installed.
# This is a developer comparison script, not a package dependency or test.
stopifnot(as.character(utils::packageVersion("susieR")) == "0.16.6")
root <- tempfile("iw-reference-")
dir.create(root)
old <- new.env()
files <- system2("git", c("ls-tree", "-r", "--name-only", "46973a3", "R"), stdout = TRUE)
for (file in files[grepl("[.]R$", files)]) {
  source <- system2("git", c("show", paste0("46973a3:", file)), stdout = TRUE)
  eval(parse(text = source), envir = old)
}
new <- new.env()
for (file in list.files("R", full.names = TRUE)) sys.source(file, new)
registerS3method("[", "iw_ld_operator", old$`[.iw_ld_operator`)
registerS3method("dim", "iw_ld_operator", old$dim.iw_ld_operator)
compare <- function(a,b,fields,tol=1e-6) for (field in fields) {
 d <- all.equal(a[[field]],b[[field]],tolerance=tol)
 if(!isTRUE(d)) stop(field, ': ',paste(d,collapse='; '))
}
set.seed(1108)
ser_cases <- list(rep(0,40),rep(.005,40),rep(.08,200),c(.2,rep(.01,39)),rnorm(40,sd=.05))
for(i in seq_along(ser_cases)) {
 v <- ser_cases[[i]]
 a <- suppressWarnings(old$iw_fit_ser_rss(v,2000)$fit)
 b <- suppressWarnings(new$iw_fit_ser_rss(v,2000)$fit)
 compare(a,b,c('alpha','mu','mu2','V','KL','pip','elbo','converged','niter'))
 cat('SER case',i,'passed; niter=',b$niter,'\n')
}
R <- toeplitz(.8^(0:39)); v <- .15*R[,5]-.1*R[,30]
fixtures <- list()
for(purity in c('R0','Rbar','Rhat')) for(fallback in c(FALSE,TRUE)) for(signal in c('strong','null')) {
 args <- list(v=if(signal=='null') rep(0,40) else v,R0=R,N=2000,L=3,
              eta0_fixed=200,lambda_fixed=.02,ser_fallback=fallback,purity_matrix=purity,
              max_iter=100,return_R=TRUE,partition_ser=TRUE)
 a <- suppressWarnings(do.call(old$susie_iw,args)); b <- suppressWarnings(do.call(new$susie_iw,args))
 fields <- c('alpha','mu','mu2','V','pip','sets','raw_alpha','raw_pip','converged','reported_L')
 compare(a,b,fields)
 stopifnot(identical(a$postprocess$fallback_used,b$postprocess$fallback_used),identical(a$postprocess$partition_used,b$postprocess$partition_used))
 fixtures[[length(fixtures)+1L]] <- list(args=args,expected=a[fields])
 cat('IW',purity,fallback,signal,'passed\n')
}
saveRDS(fixtures,file.path(root,'iw-reference.rds'),version=2)
# Null components, duplicate sets, tied probabilities, exact purity threshold.
for(i in 1:100) {
 alpha <- matrix(runif(5*15),5);alpha <- alpha/rowSums(alpha)
 if(i %% 2==0) alpha[2,] <- alpha[1,]
 f <- structure(list(alpha=alpha,V=c(0,1e-10,1e-9,1e-8,.2)),class='susie')
 R <- cov2cor(crossprod(matrix(rnorm(40*15),40)))
 R <- (R + t(R)) / 2
 for(cov in c(.5,.95)) for(purity in c(0,.5,1)) {
  a <- susieR::susie_get_cs(f,Xcorr=R,coverage=cov,min_abs_corr=purity,n_purity=15)
  b <- new$iw_get_cs(f,Xcorr=R,coverage=cov,min_abs_corr=purity)
  stopifnot(isTRUE(all.equal(a,b,tolerance=1e-14)),identical(new$iw_get_pip(f),susieR::susie_get_pip(f)))
 }
}
cat('600 reporting comparisons passed\n')

cat("Reference artifacts:", root, "\n")
