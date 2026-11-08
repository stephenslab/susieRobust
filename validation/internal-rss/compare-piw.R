# Run from the package root with the reference susieR 0.16.6 installed.
# This is a developer comparison script, not a package dependency or test.
stopifnot(as.character(utils::packageVersion("susieR")) == "0.16.6")
root <- tempfile("internal-rss-reference-")
dir.create(root)
old <- new.env()
files <- system2("git", c("ls-tree", "-r", "--name-only", "46973a3", "R"), stdout = TRUE)
for (file in files[grepl("[.]R$", files)]) {
  source <- system2("git", c("show", paste0("46973a3:", file)), stdout = TRUE)
  eval(parse(text = source), envir = old)
}
new <- new.env()
for (file in list.files("R", full.names = TRUE)) sys.source(file, new)
set.seed(1109)
p<-30;R<-toeplitz(.85^(0:(p-1)));X<-matrix(rnorm(10*p),10);singular<-cov2cor(crossprod(X));weights<-seq_len(p)/sum(seq_len(p))
scenarios<-list(null=list(v=rep(0,p),R=R),strong=list(v=.15*R[,5]-.1*R[,25],R=R),weak=list(v=rnorm(p,sd=.015),R=diag(p)),singular=list(v=.1*singular[,4],R=singular),diffuse=list(v=rep(.08,p),R=matrix(.8,p,p)+diag(.2,p)))
fixtures<-list();metrics<-list()
for(scenario in names(scenarios))for(L in c(1,3))for(estimate in c(FALSE,TRUE))for(it in c(1,300)) {
 args<-c(scenarios[[scenario]],list(N=2000,L=L,estimate_prior_variance=estimate,prior_weights=weights,max_iter=it))
 a<-suppressWarnings(do.call(old$fit_rss,args));b<-suppressWarnings(do.call(new$fit_rss,args))
 fields<-c('alpha','mu','mu2','V','KL','pip','elbo','niter','converged')
 label<-paste(scenario,L,estimate,it)
 for(field in fields){
  d<-all.equal(a[[field]],b[[field]],tolerance=2e-6)
  if(!isTRUE(d))stop(label,' ',field,': ',paste(d,collapse='; '))
 }
 fixtures[[length(fixtures)+1L]]<-list(args=args,expected=a[fields])
 metrics[[length(metrics)+1L]]<-data.frame(case=label,pip=max(abs(a$pip-b$pip)),V=max(abs(a$V-b$V)),elbo=max(abs(a$elbo-b$elbo)))
 cat('RSS',label,'passed\n')
}
saveRDS(fixtures,file.path(root,'rss-reference.rds'),version=2)
fixtures<-list()
for(scenario in names(scenarios))for(method in c('normal','joint_t')) {
 args<-list(v=scenarios[[scenario]]$v,R0=scenarios[[scenario]]$R,N=2000,L=1:3,prior_weights=weights,max_iter=300,parameter_method=method)
 a<-suppressWarnings(do.call(old$susie_piw,args));b<-suppressWarnings(do.call(new$susie_piw,args))
 fields<-c('alpha','mu','mu2','V','pip','sets','selected_L','converged','scores')
 for(field in fields){
  d<-all.equal(a[[field]],b[[field]],tolerance=2e-6)
  if(!isTRUE(d))stop(scenario,' ',method,' ',field,': ',paste(d,collapse='; '))
 }
 fixtures[[length(fixtures)+1L]]<-list(args=args,expected=a[fields])
 cat('PIW',scenario,method,'passed\n')
}
saveRDS(fixtures,file.path(root,'piw-reference.rds'),version=2)
write.csv(do.call(rbind,metrics),file.path(root,'rss-comparisons.csv'),row.names=FALSE)

cat("Reference artifacts:", root, "\n")
