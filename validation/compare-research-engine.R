# Run in a fresh R session. Arguments: research source directory, installed
# package library, output directory, and optionally the Section 5.1 experiment.
# This developer-only audit is excluded from the built package. Package tests
# have no dependency on this script or on the research repository.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 3L)
source_dir <- normalizePath(args[1])
package_library <- normalizePath(args[2])
output_dir <- normalizePath(args[3])
library(susieRobust, lib.loc = package_library)
stopifnot(isNamespace(environment(susie_iw)), !"pkgload" %in% loadedNamespaces())
before <- new.env(parent = globalenv())
source_files <- list.files(source_dir, pattern = "[.]R$", full.names = TRUE)
for (file in source_files) sys.source(file, before)

entry_point <- function(method) {
  name <- ls(before, pattern = paste0("^susie_", tolower(method), "(_v[[:digit:]]+)?$"))
  stopifnot(length(name) == 1L)
  before[[name]]
}
max_difference <- function(x, y) {
  if (is.null(x) && is.null(y)) return(0)
  if (length(x) != length(y)) return(Inf)
  if (!length(x)) return(0)
  differences <- abs(as.numeric(x) - as.numeric(y))
  differences[is.infinite(x) & is.infinite(y) & sign(x) == sign(y)] <- 0
  max(differences)
}
canonical_sets <- function(fit) {
  sort(vapply(fit$sets$cs, function(set) paste(sort(set), collapse = ","), ""))
}
rows <- list()
compare_fit <- function(case, method, arguments, saved = NULL) {
  old <- do.call(entry_point(method), arguments)
  current <- do.call(if (method == "IW") susie_iw else susie_aiw, arguments)
  row <- data.frame(case = case, method = method, J = ncol(arguments$R0),
    alpha = max_difference(old$alpha, current$alpha),
    core_alpha = max_difference(old$raw_alpha, current$raw_alpha),
    pip = max_difference(old$pip, current$pip),
    mu = max_difference(old$mu, current$mu),
    mu2 = max_difference(old$mu2, current$mu2),
    prior_variances = max_difference(old$V, current$V),
    lambda = max_difference(old$selected_lambda, current$selected_lambda),
    eta0 = max_difference(old$eta0, current$eta0),
    score = max_difference(old$scores$objective, current$scores$objective),
    sets_identical = identical(canonical_sets(old), canonical_sets(current)),
    reported_L = current$reported_L,
    convergence_identical = identical(old$converged, current$converged),
    converged = current$converged,
    saved_eta0_difference = if (is.null(saved)) NA_real_ else current$eta0 - saved$eta0,
    saved_lambda_difference = if (is.null(saved)) NA_real_ else
      current$selected_lambda - saved$lambda)
  print(row)
  stopifnot(all(unlist(row[c("alpha", "core_alpha", "pip", "mu", "mu2", "prior_variances",
                             "lambda", "eta0", "score")]) < 1e-7),
            row$sets_identical, row$convergence_identical)
  if (!is.null(saved)) stopifnot(abs(row$saved_eta0_difference) < 1e-3,
                                abs(row$saved_lambda_difference) < 1e-8)
  rows[[length(rows) + 1L]] <<- row
  invisible(current)
}

set.seed(718)
R0 <- toeplitz(.8^(0:13)); N <- 2000
v <- .12 * R0[, 3] - .09 * R0[, 11] + rnorm(14, sd = .012)
modes <- list(estimated = list(), fixed_lambda = list(lambda_fixed = .03),
              fixed_eta = list(eta0_fixed = 200),
              fixed_both = list(lambda_fixed = .03, eta0_fixed = 200),
              normal_limit = list(lambda_fixed = .03, eta0_fixed = Inf))
for (method in c("IW", "AIW")) {
  base <- list(v = v, R0 = R0, N = N, L = if (method == "IW") 3 else 1:3,
               max_iter = 500)
  for (mode in names(modes)) {
    if (method == "IW" && mode == "normal_limit") next
    compare_fit(paste0("small-", mode), method, c(base, modes[[mode]]))
  }
  choices <- if (method == "IW") c("R0", "Rbar", "Rhat") else c("R0", "Rbar", "Rrss")
  for (choice in choices) {
    compare_fit(paste0("purity-", choice), method,
                c(base, list(purity_matrix = choice, lambda_fixed = .2, eta0_fixed = 100)))
  }
  weak <- base; weak$v <- rep(.005, 14); weak$R0 <- diag(14); weak$L <- 1
  compare_fit("weak-single-effect", method, weak)
  z_args <- base; z_args$v <- NULL; z_args$z <- v * sqrt((N - 2) / (1 - v^2))
  compare_fit("z-input", method, c(z_args, list(lambda_fixed = .03, eta0_fixed = 200)))
}

# IW now delegates its infinite-concentration limit to direct SuSiE-RSS use.
rejected <- tryCatch(susie_iw(v = v, R0 = R0, N = N, L = 1, eta0_fixed = Inf),
                     error = identity)
stopifnot(inherits(rejected, "error"),
          grepl("positive finite", conditionMessage(rejected), fixed = TRUE))

if (length(args) >= 4L) {
  experiment <- normalizePath(args[4])
  simulation <- new.env(parent = globalenv())
  sys.source(file.path(experiment, "config.R"), simulation)
  sys.source(file.path(experiment, "simulation.R"), simulation)
  config <- simulation$experiment_config
  R0 <- readRDS(file.path(experiment, "reference/R0-J1000-seed8101.rds"))$R0
  J <- ncol(R0); panel_seed <- 8101L
  Rbar <- (1 - config$true_lambda) * R0 + config$true_lambda * diag(J)
  saved <- read.csv(file.path(experiment, "results/all-fits.csv"))
  for (eta0 in c(200, 1000)) {
    matrix_seed <- as.integer(10000000 + 1000 * panel_seed + match(eta0, sort(config$eta_grid)))
    set.seed(matrix_seed)
    raw_R <- simulation$sample_inverse_wishart(eta0 + J + 1, eta0 * Rbar)
    causal <- simulation$choose_causal_pair(raw_R)
    R <- simulation$standardize_correlation(raw_R)
    set.seed(matrix_seed + 100000L)
    noise <- drop(t(chol(R)) %*% rnorm(J)) / sqrt(config$N)
    beta <- numeric(J)
    beta[causal] <- config$effect_weights * sqrt(.005 /
      drop(crossprod(config$effect_weights, R[causal, causal] %*% config$effect_weights)))
    v <- drop(R %*% beta + noise)
    case_id <- sprintf("J%d-p%d-e%d-cor-L2-h2", J, panel_seed, eta0)
    for (method in c("IW", "AIW")) {
      selected <- saved$case_id == case_id &
        grepl(if (method == "IW") "^Collapsed-R" else "^AIW", saved$method)
      stopifnot(sum(selected) == 1L)
      compare_fit(case_id, method,
        list(v = v, R0 = R0, N = config$N, max_iter = config$max_iter,
             L = if (method == "AIW") 1:5 else 5L), saved[selected, ])
    }
  }
}
write.csv(do.call(rbind, rows), file.path(output_dir, "migration-comparison.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "session-info.txt"))
cat("PASS:", length(rows), "installed-package comparisons against the research engine.\n")
