# Shared IW spectrum: equivalence and runtime

Version 0.0.0.9004, validated on 2026-11-03 on macOS arm64 with R 4.6.1.
The comparison baseline is version 0.0.0.9003 at commit
`5a73455f937953ae65910d320114f1a021989ed7`.

## Changes

`susie_iw()` computes the eigendecomposition of normalized reference LD and
the squared projections of v once per call. All starts reuse the same two
spectral vectors; posterior factors and optimizer state remain independent.
The cache is call-local and is not reused for another LD matrix or v.
Direct internal `iw_fit()` calls without a cache retain their original behavior.

The public default starts change from `{50,1000,5000,10000}` to
`{100,1000,5000,10000}`. Relative tolerance remains 1e-4, with at most 200
iterations per start. Shared decomposition time is recorded separately in
`diagnostics$multistart$spectrum_elapsed_seconds`; the diagnostic total
includes that setup plus all core times. Per-start times exclude shared setup.

## Equivalence

The full test suite passes with both susieR 0.14.2 and 0.16.6. New tests count
one actual spectral preparation per public call, cover scalar and fixed eta0,
changed LD and association inputs, singular references with positive shrinkage,
invalid PSD inputs, and the z interface. Cached and independently decomposed
fits have identical numerical posteriors, candidate histories excluding
timings, optimization traces, selected parameters, credible sets and flags.
Historical test transcripts are retained in Git history at commit
`698be091de49547c50eb552a0c8e022f84433d68`.

`R CMD build` succeeds, including both vignettes. The source tarball passes
`R CMD check --no-manual` with status OK under susieR 0.16.6, including
installation, examples, documentation, installed tests and vignette rebuilding.
The installed test run passes 2,191 assertions with zero failures, warnings
or skips. PDF manual generation is not checked. The CRAN index query is
unavailable in the network-restricted environment; required dependencies are
installed locally. Logs and the tarball SHA-256 are retained in this directory.

The benchmark also compares the old and new source implementations on five
previously simulated datasets, each repeated three times. All 15 paired fits
match exactly for public posterior arrays and PIPs, raw alpha and PIPs, ELBO
trajectories, eta0 and lambda, credible sets, candidate histories excluding
timings, all per-start traces, selected initialization, convergence and fallback.
Maximum PIP and ELBO-trajectory differences are zero. An additional workflowr
replay with the former `{50,1000,5000,10000}` grid also matches exactly.
See `equivalence.csv` and `provenance.json`.

These equivalence claims hold at identical explicit starts. The intentional
default change from 50 to 100 can change the optimization path or winner in
other datasets; this audit does not claim equivalence between different grids.

## Local end-to-end benchmark

Both implementations use explicit starts `{100,1000,5000,10000}`, ten fitted
effects, tol=1e-4 and max_iter=200. The measured interval is the entire public
call, including shared preparation, all starts, purity filtering and possible
SER fallback. It excludes input loading and result comparisons. The initial
small-case warm-up is untimed. Execution order alternates between repetitions,
with a garbage collection before each fit and one BLAS/OpenMP thread requested.
No other package tests or builds ran during the timed comparisons.

The four T=250 datasets use locus lengths 0.5, 1, 1.5 and 2 Mb, N=200,000,
three true causal variants and h2=1%. The workflowr dataset uses T=200,
N=200,000, three causal variants and h2=1%. These are five examples, not a
complete RCC timing study or a new coverage/power experiment.

| Dataset | SNPs | Before, median seconds | Cached, median seconds | Speedup | Time reduction |
|---|---:|---:|---:|---:|---:|
| T=250, 0.5 Mb | 791 | 2.588 | 1.723 | 1.50x | 33.4% |
| Workflowr, T=200 | 1,752 | 18.348 | 7.764 | 2.36x | 57.7% |
| T=250, 1 Mb | 2,024 | 94.211 | 77.881 | 1.21x | 17.3% |
| T=250, 1.5 Mb | 2,088 | 27.563 | 8.519 | 3.24x | 69.1% |
| T=250, 2 Mb | 3,534 | 126.170 | 34.817 | 3.62x | 72.4% |

Each median uses three complete fits. The 1 Mb example needs 231 outer
iterations across its starts and spends more time in optimization, reducing
the fractional benefit of caching. Timings depend on hardware, BLAS and the
dataset; these percentages are not guaranteed RCC speedups.

Raw observations are in `timings.csv`; aggregate medians are in `summary.csv`.
The [historical provenance record](https://github.com/stephenslab/susieRobust/blob/698be091de49547c50eb552a0c8e022f84433d68/validation/iw-spectrum-cache/provenance.json)
records input and R-source SHA-256 hashes, controls, and thread
settings. `sessionInfo.txt` records the R and upstream environment. The
benchmark uses susieR 0.14.2 for both implementations.

## Reproduce

The benchmark runs from the separate research project root. It requires its
existing saved simulation inputs, whose relative paths and hashes are listed
in that historical provenance record. It does not simulate or save additional LD matrices.

Export the baseline commit into a source directory, then run:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 \
Rscript --vanilla susieRobust/validation/iw-spectrum-cache/benchmark.R \
  /path/to/baseline-source /path/to/benchmark-output /path/to/saved-experiment-results
```

The script loads the two source trees into separate environments in the same R
session and compares numerical results after every pair. Ordinary package tests
have no dependency on these external datasets. Build/check logs are archived
alongside this report; PDF manual generation is omitted by `--no-manual`.
