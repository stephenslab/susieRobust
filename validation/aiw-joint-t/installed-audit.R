# Developer-only, fresh-session audit. Arguments: installed library, experiment.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
directory <- dirname(normalizePath(script))
experiment <- normalizePath(args[2])
library(susieRobust, lib.loc = args[1])
stopifnot(isNamespace(environment(susie_iw)), !"pkgload" %in% loadedNamespaces())
old <- new.env(parent = globalenv())
for (file in list.files(file.path(directory, "baseline-R"), "[.]R$", full.names = TRUE)) {
  sys.source(file, old)
}
set.seed(718)
R0 <- toeplitz(.8^(0:13)); N <- 2000
v <- .12 * R0[,3] - .09 * R0[,11] + rnorm(14, sd = .012)
settings <- list(estimated = list(), fixed_lambda = list(lambda_fixed = .03),
  fixed_eta = list(eta0_fixed = 200),
  fixed_both = list(lambda_fixed = .03, eta0_fixed = 200),
  purity_Rbar = list(purity_matrix = "Rbar"),
  purity_Rhat = list(purity_matrix = "Rhat"))
rows <- list()
for (name in names(settings)) {
  inputs <- c(list(v = v, R0 = R0, N = N, L = 3, max_iter = 500), settings[[name]])
  before <- do.call(old$susie_iw, inputs)
  after <- do.call(susie_iw, inputs)
  fields <- c("alpha", "pip", "mu", "mu2", "V", "eta0", "selected_lambda",
              "reported_L", "converged", "sets")
  stopifnot(all(vapply(fields, function(field)
    isTRUE(all.equal(before[[field]], after[[field]], tolerance = 0)), logical(1))))
  rows[[length(rows) + 1L]] <- data.frame(method = "IW", case = name,
    maximum_score_difference = 0, matched = TRUE)
}

# The public entry point must reproduce the frozen experiment engine, including
# selection and reporting. The current optimizer adds only an extreme-floor
# roundoff guard; that branch cannot be reached with the experiment's 1e-6 floor.
original <- file.path(experiment, "../09-v2-section-5-1-final-design")
R0 <- readRDS(file.path(original, "reference/R0-J1000-seed8101.rds"))$R0
saved <- read.csv(file.path(experiment, "results/fits-J1000-seed8101.csv"))
scores <- read.csv(file.path(experiment, "results/candidates-J1000-seed8101.csv"))
for (eta in c(200, 1000)) {
  id <- sprintf("J1000-p8101-e%d-cor-L2-h2", eta)
  frozen <- readRDS(file.path(experiment, "frozen-rss", paste0(id, ".rds")))
  fit <- susie_aiw(v = frozen$v, R0 = R0, N = 200000, L = 1:5, max_iter = 500)
  reference <- saved[saved$case_id == id & saved$method == "AIW t (aggregated)", ]
  candidate <- scores[scores$case_id == id & scores$method == "AIW t (aggregated)", ]
  difference <- max(abs(fit$scores$objective - candidate$objective))
  stopifnot(difference < 1e-7, fit$reported_L == reference$reported_L,
    fit$selected_L == reference$selected_L, fit$converged,
    isTRUE(all.equal(fit$eta0, reference$eta0, tolerance = 1e-7)),
    abs(fit$selected_lambda - reference$lambda) < 1e-9,
    isTRUE(all.equal(fit$pip, susieR::susie_get_pip(frozen$fits[[fit$selected_L]]))))
  rows[[length(rows) + 1L]] <- data.frame(method = "AIW", case = id,
    maximum_score_difference = difference, matched = TRUE)
  print(summary(fit))
  stopifnot(length(credible_sets(fit)) == fit$reported_L)
}
write.csv(do.call(rbind, rows), file.path(directory, "installed-comparison.csv"),
          row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(directory, "session-info.txt"))
cat("PASS:", length(rows), "installed-package comparisons.\n")
