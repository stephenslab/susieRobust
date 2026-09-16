# Fresh-session audit: installed library and the completed joint-t experiment.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
directory <- dirname(normalizePath(script))
experiment <- normalizePath(args[2])
library(susieRobust, lib.loc = args[1])
stopifnot(isNamespace(environment(susie_aiw)), !"pkgload" %in% loadedNamespaces())
old <- new.env(parent = globalenv())
for (file in list.files(file.path(directory, "../file-organization/baseline-R"), "[.]R$", full.names = TRUE)) {
  sys.source(file, old)
}
rows <- list()
set.seed(718)
R0 <- toeplitz(.8^(0:13)); N <- 2000
v <- .12 * R0[, 3] - .09 * R0[, 11] + rnorm(14, sd = .012)
settings <- list(estimated = list(), fixed_lambda = list(lambda_fixed = .03),
  fixed_eta = list(eta0_fixed = 200), fixed_both = list(lambda_fixed = .03, eta0_fixed = 200),
  infinite_eta = list(eta0_fixed = Inf))
for (name in names(settings)) {
  inputs <- c(list(v = v, R0 = R0, N = N, L = 1:3, max_iter = 500), settings[[name]])
  before <- do.call(old$susie_aiw, inputs)
  after <- do.call(susie_aiw, c(inputs, list(parameter_method = "joint_t")))
  fields <- c("alpha", "pip", "mu", "mu2", "V", "eta0", "selected_lambda",
              "reported_L", "selected_L", "converged", "sets")
  stopifnot(all(vapply(fields, function(field)
    isTRUE(all.equal(before[[field]], after[[field]], tolerance = 0)), logical(1))),
    identical(before$scores$objective, after$scores$objective))
  rows[[length(rows) + 1L]] <- data.frame(method = "joint_t", case = name,
    maximum_score_difference = 0, maximum_relative_eta_difference = 0,
    legacy_joint_exact = TRUE, matched = TRUE)
}

# Replay public fits against both recorded strategies. The original RSS fits,
# parameter estimates, and t scores were saved before exposing this option.
original <- file.path(experiment, "../09-v2-section-5-1-final-design")
R0 <- readRDS(file.path(original, "reference/R0-J1000-seed8101.rds"))$R0
saved <- read.csv(file.path(experiment, "results/fits-J1000-seed8101.csv"))
scores <- read.csv(file.path(experiment, "results/candidates-J1000-seed8101.csv"))
for (generator in c("cor", "cov")) for (eta in c(200, 1000)) {
  id <- sprintf("J1000-p8101-e%d-%s-L2-h2", eta, generator)
  frozen <- readRDS(file.path(experiment, "frozen-rss", paste0(id, ".rds")))
  for (method in c("normal", "joint_t")) {
    inputs <- list(v = frozen$v, R0 = R0, N = 200000, L = 1:5, max_iter = 500)
    # Leave the normal argument omitted to test the actual public default.
    if (method == "joint_t") inputs$parameter_method <- method
    fit <- do.call(susie_aiw, inputs)
    label <- if (method == "normal") "AIW normal (aggregated)" else "AIW t (aggregated)"
    reference <- saved[saved$case_id == id & saved$method == label, ]
    candidate <- scores[scores$case_id == id & scores$method == label, ]
    difference <- max(abs(fit$scores$objective - candidate$objective))
    # Replays of the earlier cached experiment can settle at slightly different
    # parameter values on an almost-flat t objective. Require exact agreement
    # with the previous public implementation under the same inputs as well.
    legacy_joint_exact <- NA
    if (method == "joint_t") {
      before <- old$susie_aiw(v = frozen$v, R0 = R0, N = 200000, L = 1:5, max_iter = 500)
      legacy_joint_exact <- identical(before$scores$eta0, fit$scores$eta0) &&
        identical(before$scores$lambda, fit$scores$lambda) &&
        identical(before$scores$objective, fit$scores$objective) &&
        identical(before$pip, fit$pip) && identical(before$sets, fit$sets)
      stopifnot(legacy_joint_exact)
    }
    finite <- is.finite(candidate$eta0)
    relative_eta_difference <- max(c(0, abs(fit$scores$eta0[finite] /
                                           candidate$eta0[finite] - 1)))
    parameter_tolerance <- if (method == "normal") 1e-7 else 2e-6
    stopifnot(nrow(reference) == 1, nrow(candidate) == 5,
      difference < 1e-7, fit$reported_L == reference$reported_L,
      fit$selected_L == reference$selected_L, fit$converged,
      identical(fit$parameter_method, method),
      isTRUE(all.equal(fit$scores$eta0, candidate$eta0, tolerance = parameter_tolerance)),
      isTRUE(all.equal(fit$scores$lambda, candidate$lambda, tolerance = parameter_tolerance)),
      isTRUE(all.equal(fit$eta0, reference$eta0, tolerance = parameter_tolerance)),
      abs(fit$selected_lambda - reference$lambda) < 1e-8,
      isTRUE(all.equal(fit$pip, susieR::susie_get_pip(frozen$fits[[fit$selected_L]]))))
    rows[[length(rows) + 1L]] <- data.frame(method = method, case = id,
      maximum_score_difference = difference,
      maximum_relative_eta_difference = relative_eta_difference,
      legacy_joint_exact = legacy_joint_exact, matched = TRUE)
    cat("PASS", method, id, "score difference", difference, "\n")
  }
}
write.csv(do.call(rbind, rows), file.path(directory, "installed-comparison.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(directory, "session-info.txt"))
cat("PASS:", length(rows), "installed-package comparisons.\n")
