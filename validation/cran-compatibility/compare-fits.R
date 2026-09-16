# Compare the compact outputs written by installed-fits.R.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
directory <- dirname(normalizePath(script))
cran <- readRDS(file.path(directory, "cran-fits.rds"))
github <- readRDS(file.path(directory, "github-fits.rds"))
stopifnot(identical(names(cran), names(github)))
maximum_difference <- function(x, y) {
  stopifnot(length(x) == length(y), identical(dim(x), dim(y)),
    identical(is.finite(x), is.finite(y)),
    identical(x[!is.finite(x)], y[!is.finite(y)]))
  max(c(0, abs(x[is.finite(x)] - y[is.finite(y)])))
}
rows <- lapply(names(cran), function(id) {
  a <- cran[[id]]; b <- github[[id]]
  result <- data.frame(case = id,
    maximum_posterior_difference = max(vapply(c("alpha", "mu", "mu2", "V"),
      function(field) maximum_difference(a[[field]], b[[field]]), numeric(1))),
    maximum_pip_difference = maximum_difference(a$pip, b$pip),
    eta0_difference = maximum_difference(a$eta0, b$eta0),
    lambda_difference = maximum_difference(a$selected_lambda, b$selected_lambda),
    maximum_candidate_eta0_difference = maximum_difference(a$scores$eta0, b$scores$eta0),
    maximum_candidate_lambda_difference = maximum_difference(a$scores$lambda, b$scores$lambda),
    maximum_score_difference = maximum_difference(a$scores$objective, b$scores$objective),
    selected_L_identical = identical(a$selected_L, b$selected_L),
    reported_L_identical = identical(a$reported_L, b$reported_L),
    credible_sets_identical = identical(a$cs, b$cs),
    both_converged = isTRUE(a$converged) && isTRUE(b$converged))
  stopifnot(result$maximum_posterior_difference < 1e-7,
    result$maximum_pip_difference < 1e-7, result$eta0_difference == 0,
    result$lambda_difference == 0, result$maximum_candidate_eta0_difference == 0,
    result$maximum_candidate_lambda_difference == 0,
    result$maximum_score_difference < 1e-6, result$selected_L_identical,
    result$reported_L_identical, result$credible_sets_identical, result$both_converged)
  result
})
comparison <- do.call(rbind, rows)
write.csv(comparison, file.path(directory, "installed-comparison.csv"), row.names = FALSE)
cat("PASS:", nrow(comparison), "paired installed-package comparisons.\n")
cat("Maximum PIP difference:", max(comparison$maximum_pip_difference), "\n")
cat("Maximum posterior-field difference:", max(comparison$maximum_posterior_difference), "\n")
cat("Maximum candidate-score difference:", max(comparison$maximum_score_difference), "\n")
