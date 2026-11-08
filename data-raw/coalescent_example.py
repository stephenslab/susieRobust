"""Shared-growth locus used as an illustrative LD-mismatch example."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[key]='1'
import json,time,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import msprime,stdpopsim


def make_demography(times, branch='shared_growth'):
    if not times or list(times) != sorted(set(times)) or min(times) <= 0 or max(times) >= 2040:
        raise ValueError('Use sorted distinct split times strictly between 0 and 2040')
    if branch not in ('shared_growth', 'small_constant'):
        raise ValueError('Unknown reference-branch design')
    source = stdpopsim.get_species('HomSap').get_demographic_model('OutOfAfrica_2T12')
    dem = source.model.copy()
    dem.migration_matrix[:] = 0
    dem.events = [e for e in dem.events if not isinstance(e, msprime.MigrationRateChange)]
    eur = dem['EUR']
    # Freeze this list before adding branch events. Only EUR-specific parameter
    # changes are copied; the old EUR -> AFR merger remains on the trunk.
    changes = [e for e in dem.events if isinstance(e, msprime.PopulationParametersChange)
               and e.population in ('EUR', eur.id)]
    for T in times:
        name = f'B_{T}'
        dem.add_population(name=name,
                           initial_size=eur.initial_size if branch == 'shared_growth' else 10000,
                           growth_rate=eur.growth_rate if branch == 'shared_growth' else 0)
        if branch == 'shared_growth':
            for e in changes:
                if e.time < T:
                    dem.add_population_parameters_change(time=e.time, population=name,
                        initial_size=e.initial_size, growth_rate=e.growth_rate)
        dem.add_population_split(time=T, derived=[name], ancestral='EUR')
    # EUR is a sampled continuing lineage, not an inactive ancestor awaiting a split.
    dem['EUR'].initially_active = True
    dem['EUR'].default_sampling_time = 0
    dem.sort_events()
    dem.validate()
    return dem


def audit_demography(dem, times, branch):
    epochs = dem.debug().epochs
    for epoch in epochs:
        eur = next(p for p in epoch.populations if p.name == 'EUR')
        for T in times:
            b = next(p for p in epoch.populations if p.name == f'B_{T}')
            if epoch.start_time < T:
                assert b.active and eur.active
                if branch == 'shared_growth':
                    assert np.isclose(b.start_size, eur.start_size)
                    assert np.isclose(b.growth_rate, eur.growth_rate)
                else:
                    assert b.start_size == 10000 and b.growth_rate == 0
            else:
                assert not b.active
    assert not np.any(dem.migration_matrix)
    assert not any(isinstance(e, msprime.MigrationRateChange) for e in dem.events)


def groups_from_ts(ts, n_gwas, n_reference, times, seed):
    def pairs(name):
        pop = next(p.id for p in ts.populations() if p.metadata['name'] == name)
        nodes = ts.samples(population=pop)
        ids = ts.nodes_individual[nodes]
        order = np.argsort(ids, kind='stable')
        nodes, ids = nodes[order], ids[order]
        assert np.all(ids >= 0) and np.array_equal(ids[::2], ids[1::2])
        assert len(np.unique(ids)) == len(ids)//2
        return nodes.reshape(-1, 2)
    a = pairs('EUR')
    a = a[np.random.default_rng(seed).permutation(len(a))]
    assert len(a)==n_gwas
    groups = {'study': a}
    groups.update({f'B_{T}': pairs(f'B_{T}') for T in times})
    assert groups['study'].shape == (n_gwas, 2)
    assert all(g.shape == (n_reference, 2) for k, g in groups.items() if k != 'study')
    nodes = np.concatenate(list(groups.values())).ravel()
    assert len(np.unique(nodes)) == len(nodes) == ts.num_samples
    return groups


def correlation(G,block):
    p=G.shape[1];s=np.zeros(p);cross=np.zeros((p,p))
    for start in range(0,len(G),block):
        x=G[start:start+block].astype(float);s+=x.sum(axis=0);cross+=np.dot(x.T,x)
    cross-=np.outer(s,s)/len(G);norm=np.sqrt(cross.diagonal())
    if not (norm>0).all():raise ValueError('Monomorphic site survived filtering')
    R=cross/norm[:,None]/norm[None,:];R=(R+R.T)/2
    if not np.isfinite(R).all():raise ValueError("Nonfinite genotype correlation")
    np.fill_diagonal(R,1.)
    return R


def select_genotypes(ts,groups,maf_min):
    # Tracked study descendants avoid materializing rare variants in the cohort.
    candidates=[];study=groups['study'].ravel()
    for tree in ts.trees(tracked_samples=study):
        for site in tree.sites():
            if len(site.mutations)!=1:continue
            mut=site.mutations[0]
            if mut.derived_state==site.ancestral_state:continue
            f=tree.num_tracked_samples(mut.node)/len(study)
            if min(f,1-f)>=maf_min:candidates.append(site.id)
    reduced=ts.delete_sites(np.setdiff1d(np.arange(ts.num_sites),candidates))
    nodes=np.concatenate(list(groups.values())).ravel()
    genotype=np.empty((len(nodes)//2,len(candidates)),dtype=np.int8);records=[]
    for j,v in enumerate(reduced.variants(samples=nodes,isolated_as_missing=False)):
        if len(v.alleles)!=2 or (v.genotypes<0).any():raise ValueError('Incomplete biallelic genotype')
        genotype[:,j]=v.genotypes.reshape(-1,2).sum(axis=1)
        records.append({'position':v.site.position,'reference':v.alleles[0],'alternate':v.alleles[1]})
    panels={};start=0;keep=np.ones(len(candidates),bool);fixed={}
    for label,g in groups.items():
        x=genotype[start:start+len(g)];start+=len(g);panels[label]=x
        variable=x.max(axis=0)>x.min(axis=0) if x.shape[1] else np.zeros(0,bool)
        fixed[label]=int((~variable).sum());keep&=variable
    variants=pd.DataFrame(records,columns=['position','reference','alternate']).loc[keep].reset_index(drop=True)
    variants.insert(0,'variant_index',np.arange(len(variants)))
    variants['variant_id']=['sim:'+str(x) for x in variants.position]
    return {label:x[:,keep] for label,x in panels.items()},variants,{'n_study_common_candidates':len(candidates),'n_shared_snps':int(keep.sum()),'fixed_counts':fixed,'thinning_applied':False}


import argparse
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--output", type=Path, required=True)
HERE = parser.parse_args().output
HERE.mkdir(parents=True, exist_ok=True)
settings=dict(model='OutOfAfrica_2T12',branch='shared_growth',T=200,N=200000,N0=5000,
              sequence_length=1000000,J=500,L_true=2,h2=.005,maf_min=.01,
              recombination_rate=1e-8,mutation_rate=2.36e-8,dtwf_generations=100,
              seeds=dict(ancestry=1,mutations=2,thinning=3,architecture=4,noise=5,groups=6))
(HERE/'settings.json').write_text(json.dumps(settings,indent=2)+'\n')
start=time.monotonic()
def status(text):print(f'{time.monotonic()-start:.1f}s: {text}',flush=True)
dem=make_demography([settings['T']],'shared_growth');audit_demography(dem,[200],'shared_growth')
(HERE/'demography.txt').write_text(str(dem.debug()))
(HERE/'demography.json').write_text(json.dumps(dem.asdict(),indent=2))
status('Simulating the joint genealogy')
ts=msprime.sim_ancestry(samples={'EUR':settings['N'],'B_200':settings['N0']},ploidy=2,
 demography=dem,sequence_length=settings['sequence_length'],recombination_rate=settings['recombination_rate'],
 model=[msprime.DiscreteTimeWrightFisher(duration=100),msprime.StandardCoalescent()],random_seed=1)
ts=msprime.sim_mutations(ts,rate=settings['mutation_rate'],model=msprime.JC69(),random_seed=2)
status(f'Extracting eligible SNPs from {ts.num_sites} sites')
groups=groups_from_ts(ts,settings['N'],settings['N0'],[200],6)
genotypes,variants,audit=select_genotypes(ts,groups,.01)
assert len(variants)>=500, f'Only {len(variants)} eligible sites; no redraw'
ix=np.sort(np.random.default_rng(3).choice(len(variants),500,replace=False))
variants=variants.iloc[ix].copy();variants['original_variant_index']=variants['variant_index'];variants['variant_index']=np.arange(1,501)
status(f'Selected 500 of {audit["n_shared_snps"]} eligible shared SNPs; computing LD')
R=correlation(genotypes['study'][:,ix],2000);R0=correlation(genotypes['B_200'][:,ix],2000)
e,U=np.linalg.eigh(R);e0=np.linalg.eigvalsh(R0)
assert e.min()>-1e-8 and e0.min()>-1e-8
negative=int((e<0).sum());clip=float(np.linalg.norm(np.minimum(e,0)))
e=np.maximum(e,0);R=np.dot(U*e,U.T);R=(R+R.T)/2
assert np.max(abs(np.diag(R)-1))<1e-8
# Seed 4 reproduces the original candidate used in the vignette.
rng=np.random.default_rng(settings['seeds']['architecture']);causal=np.sort(rng.choice(500,2,replace=False));a=np.zeros(500);a[causal]=rng.standard_normal(2)
q=float(np.einsum("i,ij,j->",a,R,a,optimize=False));beta=a*np.sqrt(.005/(.995*q))
noise=np.einsum('ij,j->i',U,np.sqrt(e/settings['N'])*np.random.default_rng(5).standard_normal(500),optimize=False)
v=np.einsum('ij,j->i',R,beta,optimize=False)+noise;gv=float(np.einsum('i,ij,j->',beta,R,beta,optimize=False))
assert all(np.isfinite(x).all() for x in [R,R0,v,beta,noise])
assert np.isclose(gv/(1+gv),.005,rtol=1e-10)
variants['causal']=np.isin(np.arange(500),causal).astype(int);variants['beta']=beta;variants['v']=v;variants['z']=np.sqrt(settings['N'])*v
variants.to_csv(HERE/'variants.tsv',sep='\t',index=False,float_format='%.17g')
np.savez_compressed(HERE/'simulation.npz',R=R,R0=R0,beta=beta,v=v,noise=noise,causal=causal+1,position=variants.position.to_numpy())
R.astype('<f8').tofile(HERE/'R.bin');R0.astype('<f8').tofile(HERE/'R0.bin')
audit['thinning_applied']=True
meta=dict(**settings,**audit,causal_indices=(causal+1).tolist(),causal_positions=variants.position.to_numpy()[causal].tolist(),
 realized_h2=gv/(1+gv),min_eigenvalue_R=float(e.min()),min_eigenvalue_R0=float(e0.min()),
 study_negative_eigenvalues_clipped=negative,clip_frobenius=clip,
 relative_LD_difference=float(np.linalg.norm(R0-R)/np.linalg.norm(R)),
 causal_study_correlation=float(R[causal[0],causal[1]]),causal_reference_correlation=float(R0[causal[0],causal[1]]),
 elapsed_seconds=time.monotonic()-start,versions=dict(numpy=np.__version__,msprime=msprime.__version__,stdpopsim=stdpopsim.__version__),
 script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(HERE/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
status('Done; causal indices '+str(meta['causal_indices']))
