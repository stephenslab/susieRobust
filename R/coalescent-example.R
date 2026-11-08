#' @name coalescent_example
#'
#' @docType data
#'
#' @title Simulated fine-mapping locus with reference LD mismatch
#'
#' @description A 1 Mb shared-growth coalescent simulation with 500 SNPs,
#' two causal variants, and 0.5% local heritability. The study and reference
#' populations split 200 generations ago. All vectors and LD matrices use
#' the same variant order.
#'
#' @format A list with eight elements:
#' \describe{
#'   \item{R}{500-by-500 study LD correlation matrix.}
#'   \item{R0}{500-by-500 reference LD correlation matrix.}
#'   \item{v}{Vector of 500 marginal associations, simulated as
#'     \eqn{v \sim N(R\beta, R/N)} with residual variance one.}
#'   \item{N}{GWAS sample size: 200,000 diploid individuals.}
#'   \item{causal}{Indices of the two causal variants: 363 and 472.}
#'   \item{beta}{True effects, zero at noncausal variants.}
#'   \item{position}{Variant positions in base pairs within the region.}
#'   \item{simulation}{Demographic model \code{OutOfAfrica_2T12},
#'     \code{shared_growth} reference branch, split time \code{T = 200},
#'     reference size \code{N0 = 5000}, \code{J = 500}, \code{L_true = 2},
#'     \code{h2 = 0.005}, region length 1,000,000 bp, recombination rate
#'     \code{1e-8}, mutation rate \code{2.36e-8}, and named random seeds.}
#' }
#' @details The genealogy uses the EUR lineage of the \pkg{stdpopsim}
#' \code{OutOfAfrica_2T12} model. Migration is removed; the reference branch
#' copies the study population's size and growth history until their split.
#' \pkg{msprime} simulates 100 generations of discrete-time Wright-Fisher
#' ancestry followed by the standard coalescent, with JC69 mutations.
#'
#' The example randomly retains 500 of 2,170 eligible shared SNPs. Eligible
#' sites have one non-silent mutation, study minor allele frequency at least
#' 1%, and are polymorphic in both cohorts. Causal variants are sampled
#' without replacement, and independent normal effects are rescaled so that
#' \eqn{\beta^T R\beta = h^2/(1-h^2)}. Only rounding-level negative study-LD
#' eigenvalues are clipped when generating the Gaussian summary statistics.
#'
#' Seeds are 1 for ancestry, 2 for mutations, 3 for SNP thinning, 4 for the
#' causal architecture, 5 for association noise, and 6 for sample ordering.
#' This draw is used as an illustrative example of extra RSS credible sets
#' under reference-LD mismatch; it is not a performance benchmark.
#' The generation environment used NumPy 2.2.6, msprime 1.3.4 and stdpopsim 0.3.0.
#' \code{sqrt(N) * v} gives Gaussian working z-scores, not marginal Wald
#' statistics. Supply \code{v} directly to \code{susie_iw()}.
#'
#' \code{R0} is the reference input; \code{R} provides a study-LD benchmark.
#' The regeneration recipe is \code{data-raw/coalescent_example.R} in the
#' source repository. Python is needed only to regenerate the data.
#'
#' @examples
#' data(coalescent_example)
#' names(coalescent_example)
#' coalescent_example$causal
NULL
