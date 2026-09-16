# Development-only audit against the source saved immediately before refactoring.
# Run in a fresh R session: Rscript installed-audit.R <installed-library>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
directory <- dirname(normalizePath(script))
library(susieRobust, lib.loc = args[1])
stopifnot(isNamespace(environment(susie_iw)), !"pkgload" %in% loadedNamespaces())
old <- new.env(parent = globalenv())
for (file in list.files(file.path(directory, "baseline-R"), "[.]R$", full.names = TRUE)) {
  sys.source(file, old)
}
set.seed(718)
R0 <- toeplitz(.8^(0:13)); N <- 2000
v <- .12 * R0[,3] - .09 * R0[,11] + rnorm(14, sd = .012)
z <- v * sqrt((N - 2) / (1 - v^2))
settings <- list(estimated = list(), fixed_lambda = list(lambda_fixed = .03),
  fixed_eta = list(eta0_fixed = 200),
  fixed_both = list(lambda_fixed = .03, eta0_fixed = 200),
  purity_Rbar = list(purity_matrix = "Rbar"),
  z_estimated = list(z = z), z_fixed = list(z = z, lambda_fixed = .03, eta0_fixed = 200))
rows <- list()
for (method in c("susie_iw", "susie_aiw")) {
  method_settings <- settings
  method_settings$purity_surrogate <- list(purity_matrix = if (method == "susie_iw") "Rhat" else "Rrss")
  method_settings$null <- list(v = rep(0, length(v)), lambda_fixed = .001, eta0_fixed = 200)
  if (method == "susie_aiw") method_settings$infinite_eta <- list(eta0_fixed = Inf)
  for (name in names(method_settings)) {
    inputs <- utils::modifyList(list(v = v, R0 = R0, N = N,
      L = if (method == "susie_iw") 3 else 1:3, max_iter = 500), method_settings[[name]])
    if (!is.null(inputs$z)) inputs$v <- NULL
    before <- do.call(old[[method]], inputs)
    after <- do.call(get(method), inputs)
    fields <- c("alpha", "pip", "mu", "mu2", "V", "eta0", "selected_lambda",
                "reported_L", "selected_L", "converged", "sets", "purity_R",
                "lambda_estimated", "eta0_estimated")
    # Consolidating AIW's ordinary z arithmetic can change the last bits.
    tolerance <- if (method == "susie_aiw" && !is.null(inputs$z)) 1e-8 else 0
    differences <- vapply(fields, function(field)
      isTRUE(all.equal(before[[field]], after[[field]], tolerance = tolerance, scale = 1)), logical(1))
    if (!all(differences)) stop(method, "/", name, ": changed ", paste(fields[!differences], collapse = ", "))
    score_difference <- if (method == "susie_aiw") max(abs(before$scores$objective - after$scores$objective)) else
      max(abs(before$raw_fit$elbo - after$raw_fit$elbo))
    stopifnot(score_difference <= max(tolerance, 1e-14))
    rows[[length(rows) + 1L]] <- data.frame(method = method, case = name,
      max_pip_difference = max(abs(before$pip - after$pip)),
      max_score_difference = score_difference, tolerance = tolerance, matched = TRUE)
  }
}

# Verify the installed upstream implementation, without a private production dependency.
# Keep these private API lookups confined to this dated developer audit.
ns <- asNamespace("susieR")
upstream_z <- get("apply_pve_adjustment", ns)(z, N, "wald")$z
upstream <- get("summary_stats_working_quantities", ns)(upstream_z, n = N)
converted <- get("iw_aiw_prepare_summary_inputs", asNamespace("susieRobust"))(z = z, R0 = R0, N = N)
stopifnot(isTRUE(all.equal(converted$adjusted_z, upstream_z, tolerance = 0)),
  isTRUE(all.equal(converted$effective_N * converted$v, upstream$Xty, tolerance = 1e-14)),
  identical(converted$effective_N, upstream$yty))
null <- susieR::susie_rss(z = rep(0, 10), R = diag(10), n = 2000, L = 3, max_iter = 100)
stopifnot(null$converged, all(null$V == 0))
writeLines(c(paste("susieR version:", packageVersion("susieR")),
  paste("Maximum adjusted-z difference:", max(abs(converted$adjusted_z - upstream_z))),
  paste("Maximum Xty difference:", max(abs(converted$effective_N * converted$v - upstream$Xty))),
  paste("Null-fit V:", paste(null$V, collapse = ", "))), file.path(directory, "susier-comparison.txt"))
write.csv(do.call(rbind, rows), file.path(directory, "installed-comparison.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(directory, "session-info.txt"))
cat("PASS:", length(rows), "installed-package comparisons and upstream checks.\n")
