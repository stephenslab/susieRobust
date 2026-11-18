#' @name coalescent_example
#'
#' @docType data
#'
#' @title Simulated fine-mapping locus with reference LD mismatch
#'
#' @description A 1 Mb shared-growth coalescent simulation with 1,000 SNPs,
#' three causal variants, and 1% local heritability. The study and reference
#' populations split 200 generations ago. All vectors and LD matrices use
#' the same variant order.
#'
#' @format A list with eight elements:
#' \describe{
#'   \item{R}{1,000-by-1,000 study LD correlation matrix.}
#'   \item{R0}{1,000-by-1,000 reference LD correlation matrix.}
#'   \item{v}{Vector of 1,000 marginal associations, simulated as
#'     \eqn{v \sim N(R\beta, R/N)} with residual variance one.}
#'   \item{N}{GWAS sample size: 200,000 diploid individuals.}
#'   \item{causal}{Indices of the three causal variants: 178, 518 and 835.}
#'   \item{beta}{True effects, zero at noncausal variants.}
#'   \item{position}{Variant positions in base pairs within the region.}
#'   \item{simulation}{Demographic model \code{OutOfAfrica_2T12},
#'     \code{shared_growth} reference branch, split time \code{T = 200},
#'     reference size \code{N0 = 5000}, \code{J = 1000}, \code{L_true = 3},
#'     \code{h2 = 0.01}, region length 1,000,000 bp, recombination rate
#'     \code{5e-9}, mutation rate \code{2.36e-8}, and named random seeds.}
#' }
#' @details The genealogy uses the EUR lineage of the \pkg{stdpopsim}
#' \code{OutOfAfrica_2T12} model. Migration is removed; the reference branch
#' copies the study population's size and growth history until their split.
#' \pkg{msprime} simulates 100 generations of discrete-time Wright-Fisher
#' ancestry followed by the standard coalescent, with JC69 mutations.
#'
#' This is the dataset used for manuscript Figure 1 (LD pair 4, draw 3).
#' It retains 1,000 variants from 1,998 shared candidates after study minor
#' allele frequency filtering at 1% and checking polymorphism in both cohorts.
#' Causal variants are sampled without replacement. Their effect magnitudes
#' are a random permutation of \eqn{\sqrt{1}, \sqrt{2}, \sqrt{3}}, with
#' random signs, rescaled so that \eqn{\beta^T R\beta = h^2/(1-h^2)}.
#' Negative study-LD eigenvalues are clipped at zero only when generating
#' Gaussian noise; the stored LD matrices are not regularized.
#'
#' Seeds are 4 for ancestry, 5 for mutations, 6 for SNP selection, and 5003
#' for the R causal architecture and association noise. The R RNG uses
#' Mersenne-Twister, Inversion and Rejection. The stored arrays are imported
#' directly from the Figure 1 cache, including the actual study and reference
#' LD used in fitting, rather than the figure's illustrative LD thumbnails.
#' This is an illustrative example, not a performance benchmark.
#' \code{sqrt(N) * v} gives Gaussian working z-scores, not marginal Wald
#' statistics. Supply \code{v} directly to \code{susie_iw()}.
#'
#' \code{R0} is the reference input; \code{R} provides a study-LD benchmark.
#' The regeneration recipe is \code{data-raw/coalescent_example.R} in the
#' source repository. It can import the exact Figure 1 cache, or regenerate
#' LD with Python and effects and associations with R. Regeneration may differ
#' at floating-point precision across numerical libraries.
#'
#' @examples
#' data(coalescent_example)
#' names(coalescent_example)
#' coalescent_example$causal
NULL
