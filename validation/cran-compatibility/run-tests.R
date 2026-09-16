# Run in a fresh session from the package root. Select the upstream library
# through R_LIBS_USER; pass the expected susieR version and an output label.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L,
          as.character(utils::packageVersion("susieR")) == args[1])
directory <- file.path("validation", "cran-compatibility")
cat("susieR version:", args[1], "\n")
cat("susieR location:", find.package("susieR"), "\n")
results <- devtools::test()
table <- as.data.frame(results)
# The result column contains expectation objects, not CSV values.
utils::write.csv(table[!vapply(table, is.list, logical(1))],
  file.path(directory, paste0(args[2], "-test-results.csv")), row.names = FALSE)
writeLines(capture.output(sessionInfo()),
  file.path(directory, paste0(args[2], "-session-info.txt")))
stopifnot(all(table$failed == 0), !any(table$error), all(table$warning == 0),
          all(table$skipped == 0))
cat("Passed expectations:", sum(table$passed), "\n")
