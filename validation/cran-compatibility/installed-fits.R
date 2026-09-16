# Fresh-session comparisons of the installed package across susieR versions.
# Arguments: package library, output label, completed Section 5.1 experiment.
# R_LIBS_USER selects the upstream dependency library before R starts.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
directory <- dirname(normalizePath(script))
library(susieRobust, lib.loc = args[1])
stopifnot(isNamespace(environment(susie_aiw)), !"pkgload" %in% loadedNamespaces())
cat("Installed package:", find.package("susieRobust"), "\n")
cat("susieR:", as.character(packageVersion("susieR")),
    "from", find.package("susieR"), "\n")
results <- list()
record <- function(id, method, inputs) {
  warnings <- character()
  fit <- withCallingHandlers(
    if (method == "iw") do.call(susie_iw, inputs) else {
      if (method == "joint_t") inputs$parameter_method <- "joint_t"
      do.call(susie_aiw, inputs)
    }, warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  stopifnot(fit$converged, length(warnings) == 0L)
  keep <- c("alpha", "mu", "mu2", "V", "pip", "eta0", "selected_lambda",
            "selected_L", "reported_L", "converged", "scores")
  result <- fit[keep]
  result$cs <- fit$sets$cs
  results[[paste(id, method, sep = "/")]] <<- result
  cat("PASS", id, method, "reported L", fit$reported_L, "\n")
}

set.seed(718)
R0 <- toeplitz(.8^(0:13)); N <- 2000
v <- .12 * R0[, 3] - .09 * R0[, 11] + rnorm(14, sd = .012)
settings <- list(estimated = list(), fixed_lambda = list(lambda_fixed = .03),
  fixed_eta = list(eta0_fixed = 200),
  fixed_both = list(lambda_fixed = .03, eta0_fixed = 200),
  infinite_eta = list(eta0_fixed = Inf))
for (name in names(settings)) for (method in c("iw", "normal", "joint_t")) {
  if (method == "iw" && name == "infinite_eta") next
  inputs <- c(list(v = v, R0 = R0, N = N,
                   L = if (method == "iw") 3 else 1:3, max_iter = 500),
              settings[[name]])
  record(name, method, inputs)
}
record("ser_fallback", "iw", list(v = rep(.005, 14), R0 = diag(14),
  N = N, L = 1, lambda_fixed = .01, eta0_fixed = 100, max_iter = 500))

# Refit the RSS candidates, rather than reusing the saved candidate posteriors.
experiment <- normalizePath(args[3])
original <- file.path(experiment, "../09-v2-section-5-1-final-design")
R0 <- readRDS(file.path(original, "reference/R0-J1000-seed8101.rds"))$R0
for (generator in c("cor", "cov")) for (eta in c(200, 1000)) {
  id <- sprintf("J1000-p8101-e%d-%s-L2-h2", eta, generator)
  frozen <- readRDS(file.path(experiment, "frozen-rss", paste0(id, ".rds")))
  for (method in c("normal", "joint_t")) {
    record(id, method, list(v = frozen$v, R0 = R0, N = 200000,
      L = 1:5, max_iter = 500))
  }
}
saveRDS(results, file.path(directory, paste0(args[2], "-fits.rds")))
writeLines(capture.output(sessionInfo()),
  file.path(directory, paste0(args[2], "-installed-session-info.txt")))
cat("PASS:", length(results), "installed-package fits.\n")
