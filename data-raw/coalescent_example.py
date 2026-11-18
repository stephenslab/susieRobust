"""Regenerate the LD matrices used in manuscript Figure 1 (LD seed 4).

Dependencies: numpy, msprime, stdpopsim. The R companion generates effects
and association noise. This recipe is copied from the Figure 1 simulation.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"
from pathlib import Path
import argparse
import stdpopsim
import numpy as np, msprime, json

def make_demography(sp, T):
    assert 0 < T < 2040
    dem = sp.get_species('HomSap').get_demographic_model('OutOfAfrica_2T12').model.copy()
    dem.migration_matrix[:] = 0
    dem.events = [e for e in dem.events if not isinstance(e, msprime.MigrationRateChange)]
    eur = dem['EUR']
    changes = [e for e in dem.events if isinstance(e, msprime.PopulationParametersChange)
               and e.population in ('EUR', eur.id)]
    dem.add_population(name='REF', initial_size=eur.initial_size, growth_rate=eur.growth_rate)
    for e in changes:
        if e.time < T:
            dem.add_population_parameters_change(time=e.time, population='REF',
                initial_size=e.initial_size, growth_rate=e.growth_rate)
    dem.add_population_split(time=T, derived=['REF'], ancestral='EUR')
    dem['EUR'].initially_active = True
    dem['EUR'].default_sampling_time = 0
    dem.sort_events(); dem.validate()
    for epoch in dem.debug().epochs:
        eur, ref = [next(p for p in epoch.populations if p.name==name) for name in ('EUR','REF')]
        if epoch.start_time < T:
            assert eur.active and ref.active
            assert np.isclose(eur.start_size, ref.start_size) and np.isclose(eur.growth_rate, ref.growth_rate)
        else:
            assert not ref.active
    assert not np.any(dem.migration_matrix)
    return dem

def simulate_ld(sp, N, N0, T, J, length_bp, rec, mut, seed):
    dem = make_demography(sp, T)
    assert N <= dem['EUR'].initial_size and N0 <= dem['REF'].initial_size
    ts = msprime.sim_ancestry(samples={'EUR': N, 'REF': N0}, demography=dem,
        sequence_length=length_bp, recombination_rate=rec, ploidy=2,
        model=[msprime.DiscreteTimeWrightFisher(duration=100), msprime.StandardCoalescent()], random_seed=seed)
    ts = msprime.sim_mutations(ts, rate=mut, model=msprime.JC69(), random_seed=seed+1)
    study, reference = ts.samples(population=dem['EUR'].id), ts.samples(population=dem['REF'].id)
    assert len(study)==2*N and len(reference)==2*N0
    nodes = np.r_[study, reference]
    ids = ts.tables.nodes.individual[nodes]
    assert np.all(ids >= 0) and np.array_equal(ids[::2], ids[1::2])
    rng = np.random.default_rng(seed+2)
    sites = [s.id for tree in ts.trees(tracked_samples=study) for s in tree.sites()
        if len(s.mutations)==1 and 0.01 <= tree.num_tracked_samples(s.mutations[0].node)/len(study) <= 0.99]
    n_candidates = len(sites)
    sites = rng.choice(sites, min(len(sites), max(1000, 2*J)), replace=False)
    ts = ts.delete_sites(np.setdiff1d(np.arange(ts.num_sites), sites))
    dosage, positions = [], []
    for variant in ts.variants(samples=nodes, isolated_as_missing=False):
        assert len(variant.alleles)==2 and np.all(variant.genotypes>=0)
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
        sd = np.sqrt(np.diag(cross)); R = cross/sd[:,None]/sd[None,:]
        R = (R+R.T)/2; np.fill_diagonal(R, 1); return R
    return {'R': ld(G[:N]), 'R0': ld(G[N:]), 'position': np.asarray(positions)[ix],
            'n_MAF_candidates': n_candidates, 'n_shared_candidates': len(dosage),
            'eur_present_size': dem['EUR'].initial_size, 'eur_present_growth': dem['EUR'].growth_rate,
            'demography_json': json.dumps(dem.asdict()), 'demography_audit': str(dem.debug())}

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    out = parser.parse_args().output
    out.mkdir(parents=True, exist_ok=True)
    result = simulate_ld(stdpopsim, N=200000, N0=5000, T=200, J=1000,
                         length_bp=1000000, rec=5e-9, mut=2.36e-8, seed=4)
    for name in ("R", "R0"):
        result[name].astype("<f8").tofile(out / (name + ".bin"))
    np.savetxt(out / "position.txt", result["position"], fmt="%.17g")
    (out / "demography.json").write_text(result["demography_json"])
    (out / "demography.txt").write_text(result["demography_audit"])
    print("Retained 1000 SNPs from", result["n_shared_candidates"], "shared candidates")
