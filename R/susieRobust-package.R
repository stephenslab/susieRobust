#' Fine-mapping with uncertain linkage disequilibrium
#'
#' SuSiE-IW accounts for uncertainty in reference linkage disequilibrium
#' when fine-mapping with GWAS summary statistics. Fit the model with
#' [susie_iw()] and inspect convergence and the reported [credible_sets()].
#'
#' @section Saved SuSiE-PIW fits:
#' Use [credible_sets()] and [summarize_fit()] on the full object saved from
#' `susie_piw()`. The internal `fit$piw` object can give incomplete summaries.
#' To refit PIW or use its original print, summary and plot methods, install
#' the archived version in a separate R library with
#' `remotes::install_github("stephenslab/susieRobust@pre-piw-removal")`.
#' @keywords internal
"_PACKAGE"
