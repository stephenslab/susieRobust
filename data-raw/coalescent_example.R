# Regenerate the packaged example from the workflowr getting-started simulation.
# Run from the susieRobust package root. Requires reticulate and the Python
# packages stdpopsim, msprime, and numpy; these are not needed to use the data.
# Source: susieRobust-workflowr/analysis/01-get-started.Rmd (seed 1).
# Python packages are installed in /usr/bin/python3's user site-packages.
library(reticulate)
use_python("/usr/bin/python3", required = TRUE)
sp <- import("stdpopsim", convert = FALSE)

# 1. Settings: one study, one reference, one split time (no migration).
N <- 200000L
N0 <- 5000L
T <- 20L
Ne <- 10000
J <- 1000L
L_true <- 3L; L_max <- 10L; h2 <- 0.01
seed <- 1L; length_bp <- 500000L
recombination_rate <- 2e-9; mutation_rate <- 2.36e-8
coverage <- 0.95; min_abs_corr <- 0.5

# 2. Coalescent simulation through stdpopsim, followed by shared-SNP LD.
# The genealogy itself is 5 lines; the rest handles diploid dosages and LD.
# Binary mutations, study MAF >=1%, polymorphic in BOTH cohorts, common SNP order.
# This single-pair illustration does not condition on the paper's other T panels.
py_run_string("
import numpy as np, msprime

def simulate_ld(sp, N, N0, T, Ne, J, length_bp, rec, mut, seed):
    model = sp.IsolationWithMigration(Ne, Ne, Ne, T, 0, 0)
    contig = sp.Contig.basic_contig(length=length_bp, ploidy=2, recombination_rate=rec)
    ts = sp.get_engine('msprime').simulate(model, contig, {'pop1': N, 'pop2': N0},
        seed=seed, msprime_model='dtwf', msprime_change_model=[(100, 'hudson')])
    ts = msprime.sim_mutations(ts, rate=mut, model=msprime.BinaryMutationModel(), random_seed=seed+1)
    study, reference = ts.samples(population=0), ts.samples(population=1)
    nodes = np.r_[study, reference]
    ids = ts.tables.nodes.individual[nodes]
    assert np.all(ids >= 0) and np.array_equal(ids[::2], ids[1::2])
    rng = np.random.default_rng(seed+2)
    sites = [s.id for tree in ts.trees(tracked_samples=study) for s in tree.sites()
        if len(s.mutations)==1 and 0.01 <= tree.num_tracked_samples(s.mutations[0].node)/len(study) <= 0.99]
    sites = rng.choice(sites, min(len(sites), max(1000, 2*J)), replace=False)
    ts = ts.delete_sites(np.setdiff1d(np.arange(ts.num_sites), sites))
    dosage, positions = [], []
    for variant in ts.variants(samples=nodes, isolated_as_missing=False):
        g = variant.genotypes.reshape(-1, 2).sum(axis=1, dtype=np.int8)
        if np.ptp(g[:N]) > 0 and np.ptp(g[N:]) > 0:
            dosage.append(g); positions.append(variant.site.position)
    if len(dosage) < J:
        raise ValueError('Too few shared SNPs: increase length_bp or reduce J.')
    ix = np.sort(rng.choice(len(dosage), J, replace=False))
    G = np.asarray(dosage, dtype=np.int8)[ix].T
    def ld(g):
        sums = g.sum(axis=0, dtype=float); cross = np.zeros((J,J))
        for start in range(0, len(g), 2000):
            x = g[start:start+2000].astype(float); cross += np.dot(x.T, x)
        cross -= np.outer(sums, sums)/len(g)
        sd = np.sqrt(np.diag(cross)); return cross/sd[:,None]/sd[None,:]
    return {'R': ld(G[:N]), 'R0': ld(G[N:]), 'position': np.asarray(positions)[ix]}
")
ld <- py$simulate_ld(sp, N, N0, T, Ne, J, length_bp,
                     recombination_rate, mutation_rate, seed)
R <- ld$R; R0 <- ld$R0; position <- ld$position

# 3. Simulate marginal associations: residual variance 1, local heritability h2.
set.seed(1)
causal <- sort(sample.int(J, L_true))
beta <- numeric(J)
beta[causal] <- sample(sqrt(seq_len(L_true))) * sample(c(-1, 1), L_true, replace=TRUE)
beta <- beta * sqrt(h2 / ((1-h2) * drop(crossprod(beta, R %*% beta))))
e <- eigen(R, symmetric=TRUE)  # Clip only rounding-level negative eigenvalues.
stopifnot(min(e$values) > -1e-8)
v <- drop(R %*% beta + e$vectors %*% (sqrt(pmax(e$values, 0)/N) * rnorm(J)))
z <- sqrt(N)*v  # Working Gaussian z, not a separately simulated marginal t statistic.

# Keep simulation truth for benchmarking and marking causal variants in plots.
coalescent_example <- list(
  R = R, R0 = R0, v = v, N = N, causal = causal,
  beta = beta, position = position,
  simulation = list(N0 = N0, T = T, Ne = Ne, J = J, L_true = L_true,
                    h2 = h2, seed = seed, length_bp = length_bp,
                    recombination_rate = recombination_rate,
                    mutation_rate = mutation_rate)
)
dir.create("data", showWarnings = FALSE)
save(coalescent_example, file = "data/coalescent_example.rda", compress = "xz")
