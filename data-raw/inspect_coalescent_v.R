# Explore alternative Gaussian association vectors with FIXED R and R0.
# Requires susieR (exporting susie_ss) and susieRobust. No Python needed.
# This is an illustrative-example screen, not a performance benchmark.
# It never changes the packaged dataset. Retain screen.csv for all draws.
#
# From the package root:
# source("data-raw/inspect_coalescent_v.R")
# original <- read_coalescent_example(
#   "../experiments/32-coalescent-example-t200-j500/candidate_example.rda")
# current <- read_coalescent_example("data/coalescent_example.rda")
# out <- "../experiments/32-coalescent-example-t200-j500/v-screen"
# tab <- screen_v_candidates(original, seeds = 1:20, mode = "noise",
#                            baselines = list(original = original, current = current),
#                            out_dir = out)
# tab[tab$rss_mismatch_overselection, ]
# inspect_v_candidate("original", out)       # Four panels, including IW
# inspect_v_candidate("noise_000001", out)   # Choose any id from tab$id
# chosen <- readRDS(file.path(out, "noise_000001.rds"))$candidate
# v <- chosen$v; beta <- chosen$beta; causal <- chosen$causal
#
# mode = "noise": keep beta and causal SNPs; change association noise only.
# mode = "architecture": redraw causal SNPs, effects, and association noise.
# Optional causal_pool restricts locations ONLY in architecture mode.
# R seeds here use Mersenne-Twister/Inversion/Rejection; they do not correspond
# to NumPy seeds in the coalescent-generation script.

read_coalescent_example <- function(path) {
  e <- new.env(parent = emptyenv())
  load(path, envir = e)
  if (!exists("coalescent_example", envir = e, inherits = FALSE))
    stop("File must contain coalescent_example")
  e$coalescent_example
}

.check_inspection_packages <- function() {
  if (!requireNamespace("susieR", quietly = TRUE) ||
      !"susie_ss" %in% getNamespaceExports("susieR"))
    stop("Install a version of susieR exporting susie_ss().")
  if (!requireNamespace("susieRobust", quietly = TRUE))
    stop("Install susieRobust, or load the source with pkgload::load_all().")
}

.with_inspection_seed <- function(seed, fun) {
  kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    do.call(RNGkind, as.list(kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv)
  })
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)
  fun()
}

.fit_inspection_model <- function(fun, causal) {
  warnings <- character()
  elapsed <- system.time(fit <- tryCatch(withCallingHandlers(fun(), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  }), error = identity))[["elapsed"]]
  failed <- inherits(fit, "error")
  sets <- if (failed) NULL else fit$sets$cs
  metrics <- list(converged = if (failed) FALSE else isTRUE(fit$converged),
    n_cs = if (failed) NA_integer_ else length(sets),
    excess_cs = if (failed) NA_integer_ else max(0L, length(sets) - length(causal)),
    false_cs = if (failed) NA_integer_ else sum(vapply(sets,
      function(s) !any(s %in% causal), logical(1))),
    causal_covered = if (failed) NA_integer_ else sum(causal %in% unlist(sets)),
    min_causal_pip = if (failed) NA_real_ else min(fit$pip[causal]),
    elapsed_seconds = elapsed, warnings = paste(unique(warnings), collapse = " | "),
    error = if (failed) conditionMessage(fit) else "")
  # Retain reporting data, not duplicated dense LD matrices or optimizer state.
  reported <- if (failed) NULL else fit[c("pip", "sets", "converged")]
  list(fit = reported, metrics = metrics)
}

.inspection_rss <- function(candidate, R, N, settings) {
  .fit_inspection_model(function() susieR::susie_ss(
    XtX = N * R, Xty = N * candidate$v, yty = N, n = N,
    L = settings$L, standardize = FALSE, residual_variance = 1,
    estimate_residual_variance = FALSE, estimate_prior_variance = TRUE,
    coverage = settings$coverage, min_abs_corr = settings$min_abs_corr,
    n_purity = ncol(R), max_iter = settings$max_iter, tol = settings$rss_tol),
    candidate$causal)
}

.draw_inspection_panel <- function(result, causal, title, legend_position) {
  if (is.null(result$fit)) {
    plot.new(); title(main = title)
    text(.5, .5, paste(strwrap(result$metrics$error, width = 40), collapse = "\n"))
  } else {
    args <- list(object = result$fit, causal = causal, main = title)
    if ("legend_position" %in% names(formals(susieRobust::plot_pip)))
      args$legend_position <- legend_position
    do.call(susieRobust::plot_pip, args)
  }
}

screen_v_candidates <- function(base, seeds = 1:20, mode = c("noise", "architecture"),
                                out_dir, baselines = list(base = base),
                                causal_pool = seq_along(base$v),
                                L = 10L, max_iter = 1000L,
                                coverage = .95, min_abs_corr = .5,
                                legend_position = "topleft") {
  .check_inspection_packages()
  mode <- match.arg(mode)
  p <- length(base$v); n_true <- length(base$causal)
  stopifnot(identical(dim(base$R), c(p, p)), identical(dim(base$R0), c(p, p)),
            length(base$beta) == p, all(is.finite(base$R)), all(is.finite(base$R0)),
            all(is.finite(base$beta)), is.finite(base$N), base$N > 0,
            L >= n_true, L <= p, length(seeds) > 0, !anyDuplicated(seeds),
            all(is.finite(seeds)), all(seeds == as.integer(seeds)),
            all(seeds >= 0 & seeds <= 1e9), length(causal_pool) >= n_true,
            !anyDuplicated(causal_pool), all(causal_pool %in% seq_len(p)))
  if (dir.exists(out_dir) && length(list.files(out_dir, all.files = TRUE, no.. = TRUE)))
    stop("Use a new/empty out_dir so an earlier screen is not overwritten.")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  spectrum <- eigen(base$R, symmetric = TRUE)
  stopifnot(min(spectrum$values) > -1e-8)
  genetic_variance <- drop(crossprod(base$beta, base$R %*% base$beta))
  stopifnot(genetic_variance > 0)
  settings <- list(L = L, max_iter = max_iter, coverage = coverage,
                   min_abs_corr = min_abs_corr, rss_tol = 1e-4, iw_tol = 1e-6,
                   mode = mode, seeds = seeds, causal_pool = causal_pool,
                   h2 = genetic_variance / (1 + genetic_variance),
                   R_version = R.version.string,
                   susieR_version = as.character(utils::packageVersion("susieR")),
                   susieRobust_version = as.character(utils::packageVersion("susieRobust")))
  saveRDS(list(base = base, settings = settings), file.path(out_dir, "base.rds"))
  writeLines(capture.output(sessionInfo()), file.path(out_dir, "session.txt"))
  candidates <- list()
  if (length(baselines)) {
    if (is.null(names(baselines)) || any(!nzchar(names(baselines))) ||
        anyDuplicated(names(baselines))) stop("Give each baseline a unique name.")
    for (id in names(baselines)) {
      d <- baselines[[id]]
      stopifnot(identical(d$R, base$R), identical(d$R0, base$R0),
                identical(d$position, base$position), d$N == base$N,
                length(d$causal) == n_true, length(d$v) == p,
                abs(drop(crossprod(d$beta, base$R %*% d$beta)) - genetic_variance) < 1e-10)
      candidates[[id]] <- list(v = d$v, beta = d$beta, causal = d$causal,
                               seed = NA_integer_, architecture_seed = NA_integer_, mode = "baseline")
    }
  }
  for (seed in seeds) {
    id <- sprintf("%s_%06d", mode, seed)
    if (id %in% names(candidates)) stop("Baseline id collides with a generated id: ", id)
    architecture_seed <- if (mode == "noise") NA_integer_ else seed + 100000L
    architecture <- if (mode == "noise") list(beta = base$beta, causal = base$causal) else
      .with_inspection_seed(architecture_seed, function() {
        causal <- sort(causal_pool[sample.int(length(causal_pool), n_true)])
        beta <- numeric(p); beta[causal] <- rnorm(n_true)
        beta <- beta * sqrt(genetic_variance / drop(crossprod(beta, base$R %*% beta)))
        list(beta = beta, causal = causal)
      })
    noise <- .with_inspection_seed(seed, function() drop(spectrum$vectors %*%
      (sqrt(pmax(spectrum$values, 0) / base$N) * rnorm(p))))
    candidates[[id]] <- c(architecture, list(v = drop(base$R %*% architecture$beta) + noise,
      seed = seed, architecture_seed = architecture_seed, mode = mode))
  }
  if (any(!grepl("^[A-Za-z0-9_-]+$", names(candidates))) ||
      any(names(candidates) %in% c("base", "screen", "session")))
    stop("Candidate ids must be safe filenames and cannot be base, screen or session.")
  grDevices::pdf(file.path(out_dir, "rss-screen.pdf"), width = 10, height = 4.6)
  on.exit(grDevices::dev.off(), add = TRUE)
  rows <- list()
  for (id in names(candidates)) {
    d <- candidates[[id]]
    stopifnot(all(is.finite(d$v)), identical(which(d$beta != 0), as.integer(d$causal)))
    rss <- list(study = .inspection_rss(d, base$R, base$N, settings),
                reference = .inspection_rss(d, base$R0, base$N, settings))
    saveRDS(list(candidate = d, rss = rss), file.path(out_dir, paste0(id, ".rds")))
    row <- list(id = id, mode = d$mode, noise_seed = d$seed,
                architecture_seed = d$architecture_seed,
                causal = paste(d$causal, collapse = ";"), L_true = n_true)
    for (panel in names(rss)) {
      m <- rss[[panel]]$metrics
      names(m) <- paste0("rss_", panel, "_", names(m)); row <- c(row, m)
    }
    row <- as.data.frame(row, stringsAsFactors = FALSE)
    row$rss_mismatch_overselection <- with(row,
      rss_study_converged & rss_reference_converged &
      rss_study_n_cs == L_true & rss_study_false_cs == 0 &
      rss_study_causal_covered == L_true & rss_reference_n_cs > L_true &
      rss_reference_false_cs > 0 & rss_reference_causal_covered == L_true)
    row$rss_mismatch_overselection[is.na(row$rss_mismatch_overselection)] <- FALSE
    rows[[id]] <- row
    table <- do.call(rbind, rows); rownames(table) <- NULL
    write.csv(table, file.path(out_dir, "screen.csv"), row.names = FALSE)
    par(mfrow = c(1, 2), mar = c(4.2, 4.2, 3.1, .8), oma = c(0, 0, 2, 0))
    .draw_inspection_panel(rss$study, d$causal, "RSS: study LD", legend_position)
    .draw_inspection_panel(rss$reference, d$causal, "RSS: reference LD", legend_position)
    mtext(paste(id, "| causal SNPs:", row$causal), outer = TRUE, cex = .9)
    message(id, ": CS study/reference = ", row$rss_study_n_cs, "/", row$rss_reference_n_cs,
            "; false CS = ", row$rss_study_false_cs, "/", row$rss_reference_false_cs)
  }
  table[order(!table$rss_mismatch_overselection, -table$rss_reference_false_cs,
              table$id, na.last = TRUE), , drop = FALSE]
}

inspect_v_candidate <- function(id, out_dir, legend_position = "topleft") {
  .check_inspection_packages()
  if (length(id) != 1L || !grepl("^[A-Za-z0-9_-]+$", id)) stop("Invalid candidate id")
  common <- readRDS(file.path(out_dir, "base.rds"))
  saved <- readRDS(file.path(out_dir, paste0(id, ".rds")))
  base <- common$base; settings <- common$settings; d <- saved$candidate
  fits <- list("RSS: study LD" = saved$rss$study,
                "RSS: reference LD" = saved$rss$reference)
  for (panel in c("study", "reference")) {
    ld <- if (panel == "study") base$R else base$R0
    fits[[paste0("IW: ", panel, " LD")]] <- .fit_inspection_model(function()
      susieRobust::susie_iw(v = d$v, R0 = ld, N = base$N, L = settings$L,
        max_iter = settings$max_iter, tol = settings$iw_tol,
        coverage = settings$coverage, min_abs_corr = settings$min_abs_corr), d$causal)
  }
  rows <- lapply(names(fits), function(name)
    as.data.frame(c(list(method = name), fits[[name]]$metrics), stringsAsFactors = FALSE))
  summary <- do.call(rbind, rows)
  write.csv(summary, file.path(out_dir, paste0(id, "-comparison.csv")), row.names = FALSE)
  saveRDS(list(candidate = d, fits = fits), file.path(out_dir, paste0(id, "-comparison.rds")))
  draw <- function() {
    par(mfrow = c(2, 2), mar = c(4.2, 4.2, 3.1, .8), oma = c(0, 0, 2, 0))
    for (name in names(fits)) .draw_inspection_panel(fits[[name]], d$causal, name, legend_position)
    mtext(paste(id, "| causal SNPs:", paste(d$causal, collapse = ", ")),
          outer = TRUE, cex = .9)
  }
  grDevices::png(file.path(out_dir, paste0(id, "-comparison.png")),
                width = 1400, height = 1050, res = 150, bg = "white")
  tryCatch(draw(), finally = grDevices::dev.off())
  grDevices::pdf(file.path(out_dir, paste0(id, "-comparison.pdf")), width = 9.33, height = 7)
  tryCatch(draw(), finally = grDevices::dev.off())
  print(summary, row.names = FALSE)
  invisible(list(candidate = d, summary = summary, fits = fits))
}
