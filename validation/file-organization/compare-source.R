# Compare function definitions after identifier renaming; comments are ignored.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])
p <- dirname(normalizePath(script))
old <- new.env(); for (f in list.files(file.path(p,"baseline-R"),"[.]R$", full.names=TRUE)) sys.source(f,old)
now <- new.env(); for (f in list.files(file.path(p,"../../R"),"[.]R$",full.names=TRUE)) sys.source(f,now)
map <- read.csv(file.path(p,"function-map.csv"))
canonical <- function(fn, rename=FALSE) {
  s <- paste(deparse(fn),collapse="\n")
  if (rename) for (i in seq_len(nrow(map))) if (map$old_function[i] != map$new_function[i]) {
    s <- gsub(map$old_function[i],map$new_function[i],s,fixed=TRUE)
  }
  parse(text=s,keep.source=FALSE)[[1]]
}
map$body_unchanged <- vapply(seq_len(nrow(map)),function(i)
  identical(canonical(old[[map$old_function[i]]],TRUE),canonical(now[[map$new_function[i]]])),logical(1))
print(map[!map$body_unchanged,c("old_function","new_function")])
stopifnot(setequal(map$new_function[!map$body_unchanged],c("iw_optimize_parameters","susie_aiw")))
write.csv(map,file.path(p,"source-comparison.csv"),row.names=FALSE)
cat(sum(map$body_unchanged),"function definitions preserved after identifier renaming.\n")
