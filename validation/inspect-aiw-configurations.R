# Developer audit only; no AIW fitting or selection rules are changed.
# Arguments: package source directory, completed Section 5.1 experiment,
# and output CSV path. Run with Rscript --vanilla.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
pkgload::load_all(normalizePath(args[1]), quiet = TRUE)
experiment <- normalizePath(args[2])
simulation <- new.env(parent = globalenv())
sys.source(file.path(experiment, "config.R"), simulation)
sys.source(file.path(experiment, "simulation.R"), simulation)
rows <- list()
inspect <- function(label, v, R0, N) {
  fit <- susie_aiw(v, R0, N, L = 1:5, max_iter = 500)
  for (name in names(fit$aiw$fits)) {
    rss <- fit$aiw$fits[[name]]
    modes <- max.col(rss$alpha, ties.method = "first")
    positive <- rss$V > 0
    assigned <- susieRobust:::aiw_dominant_configuration(rss$alpha)
    changed <- which(modes != assigned$gamma)
    mode_log_probability <- sum(log(rss$alpha[cbind(seq_along(modes), modes)]))
    rows[[length(rows) + 1L]] <<- data.frame(
      case = label, J = ncol(R0), L = as.integer(name),
      selected = as.integer(name) == fit$selected_L,
      selected_reported_L = if (as.integer(name) == fit$selected_L) fit$reported_L else NA_integer_,
      zero_variance = sum(!positive), duplicated_modes = anyDuplicated(modes) > 0L,
      duplicated_positive_modes = anyDuplicated(modes[positive]) > 0L,
      changed_coordinates = length(changed),
      log_probability_loss = mode_log_probability - assigned$log_probability,
      prior_variances = paste(format(rss$V, digits = 8), collapse = ","),
      row_modes = paste(modes, collapse = ","),
      distinct_configuration = paste(assigned$gamma, collapse = ","),
      changed_reference_correlations = paste(format(
        R0[cbind(modes[changed], assigned$gamma[changed])], digits = 8), collapse = ","))
  }
}

set.seed(718)
R0 <- toeplitz(.8^(0:13)); N <- 2000
v <- .12 * R0[, 3] - .09 * R0[, 11] + rnorm(14, sd = .012)
inspect("existing-small-test", v, R0, N)
config <- simulation$experiment_config
J <- 1000L; panel_seed <- 8101L
R0 <- readRDS(file.path(experiment, "reference/R0-J1000-seed8101.rds"))$R0
Rbar <- (1 - config$true_lambda) * R0 + config$true_lambda * diag(J)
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
  inspect(paste0("Section-5.1-eta", eta0), v, R0, config$N)
}
result <- do.call(rbind, rows)
write.csv(result, args[3], row.names = FALSE)
print(result[result$duplicated_modes, ], row.names = FALSE)
