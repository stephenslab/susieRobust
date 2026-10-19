#' Simulated fine-mapping locus with reference LD mismatch
#'
#' A coalescent simulation of a GWAS cohort and a reference population that
#' split 20 generations ago, with 1,000 shared variants and three causal effects.
#' All vectors and both LD matrices use the same variant order.
#'
#' @format A list with eight elements:
#' \describe{
#'   \item{R}{1,000-by-1,000 study LD correlation matrix.}
#'   \item{R0}{1,000-by-1,000 reference LD correlation matrix.}
#'   \item{v}{Numeric vector of 1,000 marginal associations, simulated as
#'     \eqn{v \sim N(R\beta, R/N)}. The residual variance is one.}
#'   \item{N}{GWAS sample size: 200,000 diploid individuals.}
#'   \item{causal}{Indices of the three causal variants.}
#'   \item{beta}{True effects, zero at noncausal variants.}
#'   \item{position}{Variant positions in base pairs within the simulated region.}
#'   \item{simulation}{Simulation settings: reference size \code{N0 = 5000},
#'     split time \code{T = 20}, population size \code{Ne = 10000}, variant count
#'     \code{J = 1000}, causal count \code{L_true = 3}, local heritability
#'     \code{h2 = 0.01}, seed 1, region length 500,000 bp, recombination rate
#'     \code{2e-9}, and mutation rate \code{2.36e-8} per base per generation.}
#' }
#' @details The genealogy is generated with \pkg{stdpopsim} and \pkg{msprime},
#' using an isolation-with-migration model with zero migration. Variants have
#' study minor allele frequency at least 1% and are polymorphic in both cohorts.
#' Effects are scaled so that \eqn{\beta^T R\beta = h^2/(1-h^2)}.
#' \code{sqrt(N) * v} gives Gaussian working z-scores, rather than separately
#' simulated marginal Wald statistics. Use the \code{v} interface in
#' \code{susie_aiw()} and \code{susie_iw()}, or omit \code{n} when passing these
#' working z-scores to \code{susieR::susie_rss()}.
#'
#' The reference LD \code{R0} is the input for practical comparisons;
#' \code{R} is included as a study-LD benchmark. The simulation recipe is in
#' \code{data-raw/coalescent_example.R} in the source repository. Python is
#' required only to regenerate the data.
#' @source The workflowr analysis \code{01-get-started.Rmd}, seed 1.
#' @examples
#' data("coalescent_example")
#' names(coalescent_example)
#' coalescent_example$causal
"coalescent_example"
