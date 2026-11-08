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
registerS3method('[','iw_ld_operator',old$`[.iw_ld_operator`);registerS3method('dim','iw_ld_operator',old$dim.iw_ld_operator)
load('data/coalescent_example.rda');d<-coalescent_example
for(method in c('susie_iw','susie_piw')) {
 args<-list(v=d$v,R0=d$R0,N=d$N,L=if(method=='susie_iw') 5 else 1:5,max_iter=500)
 a<-suppressWarnings(do.call(old[[method]],args));b<-suppressWarnings(do.call(new[[method]],args))
 for(field in c('alpha','mu','mu2','V','pip','sets','converged','selected_L')) {
  z<-all.equal(a[[field]],b[[field]],tolerance=2e-6)
  if(!isTRUE(z))stop(method,' ',field,': ',paste(z,collapse='; '))
 }
 cat(method,'1000-SNP locus matched, maximum PIP difference:',max(abs(a$pip-b$pip)),'\n')
 if(method=='susie_piw') {
  cat('Max score difference:',max(abs(a$scores$objective-b$scores$objective)),' selected L:',b$selected_L,'\n')
  stopifnot(isTRUE(all.equal(a$scores,b$scores,tolerance=2e-6)))
 }
}

cat("Reference artifacts:", root, "\n")
