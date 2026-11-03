# Package validation

The [shared IW spectrum audit](iw-spectrum-cache/README.md) records the
version 0.0.0.9004 regression checks and local end-to-end speed benchmark.

The [IW initialization audit](iw-multistart/README.md) records the multi-start
selection tests and replay of the workflowr example for version 0.0.0.9003.

The current AIW default is the normal profile, with joint Student-t optimization
available through `parameter_method = "joint_t"`. Both methods retain duplicate
aggregation and zero-variance exclusion and use t densities for final scoring.
The latest checks against CRAN and GitHub susieR are in
[cran-compatibility/](cran-compatibility/README.md). The earlier default-method
checks and experiment replays are in
[normal-profile-default/](normal-profile-default/README.md).

The [file-organization audit](file-organization/README.md) records the earlier
refactor and susieR-convention checks. The [joint-t audit](aiw-joint-t/README.md)
records the introduction of aggregation and joint estimation. These audits
refer to their historical defaults; the results below describe the original
package migration with the earlier distinct-configuration normal method.

## Historical package migration validation

Validated on 2026-09-13 with R 4.5.2, susieR 0.16.6, and macOS on Apple Silicon.

## Results

- **R CMD check: OK**, including installation, namespace/dependency checks,
  S3 consistency, documentation, examples, tests, and the PDF manual.
  Zero errors, warnings, or notes. See [R-CMD-check.log](R-CMD-check.log).
- **1,574 test assertions passed** in nine test blocks across five files.
  See [test-results.csv](test-results.csv).
- **23 comparisons with the research implementation matched exactly** for
  all compared posterior arrays, effect moments, prior variances, parameter
  estimates, and AIW scores. Credible sets and convergence flags also agreed.
  All compared fits converged. See [migration-comparison.csv](migration-comparison.csv).
- The README example was run successfully from a fresh R session using the
  installed package outside the source directory, including summaries, set
  extraction, and a comparison plot.

The small-case comparisons cover both methods with both parameters estimated,
each parameter fixed separately, both fixed, AIW's infinite-eta0 limit, every
supported purity reference, a weak single-effect case, and the z interface.
IW's removed infinite-concentration option is checked for a clear rejection
at both public and core fitting boundaries, with free or fixed lambda.

Four additional comparisons replay two existing Section 5.1 correlation
datasets using the saved coalescent panel at J = 1000, panel seed 8101,
N = 200000, true eta0 = 200 or 1000, h2 = 0.005, lambda = 0.001, and
two causal effects with relative weights 2:1. Both methods match the research
engine exactly. Differences from the saved experiment CSV are at most
2.28e-13 for eta0 and 3.26e-18 for lambda, consistent with CSV rounding.
This is a regression replay, not a new run of the complete simulation study.

After removing IW's infinite-concentration option, the source tarball was
rebuilt, reinstalled, and passed the full package check. All remaining
comparisons matched the research implementation; finite IW inference and
AIW inference are unchanged.

A separate [AIW configuration audit](aiw-configuration-audit.md) documents
duplicated row modes in three existing datasets. It is an exploratory check
for discussion and makes no changes to AIW's configuration-selection rule.

## Reproduce the package checks

From the package root in R:

```r
devtools::document()
devtools::test()
```

For a source-tarball check, run in a separate build directory in a terminal:

```sh
R CMD build /path/to/susieRobust
R CMD check susieRobust_0.0.0.9000.tar.gz
mkdir -p /path/to/test-library
R CMD INSTALL --library=/path/to/test-library susieRobust_0.0.0.9000.tar.gz
```

These terminal commands do not require the optional `rcmdcheck` R package.

## Reproduce the migration audit

`compare-research-engine.R` deliberately runs outside the package tests. It
audits the pre-joint-optimization package version archived under
`aiw-joint-t/baseline-R/`; its AIW equality checks are not expected to pass for
the current, deliberately changed method. It
accepts the research source directory, installed-package library, output
directory, and optionally the completed Section 5.1 experiment directory.
It loads the original fitter into a separate environment and compares it to
the installed package namespace in a fresh R session.

For this workspace, the research sources are in
`../../susie-IW-v2/code_v2` relative to this directory, and the experiment is
`../../susie-IW-v2/experiments/main-text/09-v2-section-5-1-final-design`.
These archival paths identify the migration source; they are not runtime or
test dependencies of the package.

```sh
Rscript --vanilla compare-research-engine.R \
  /path/to/research/source \
  /path/to/test-library \
  /path/to/audit-output \
  /path/to/completed-experiment
```

The optional experiment argument is needed only for the four J = 1000
comparisons. Omitting it runs the nineteen small-case comparisons.

## Reference fixture and provenance

`tests/testthat/fixtures/iw-reference.rds` contains small input data and saved
results from the earlier independently maintained IW implementation: the
first effect sweep, prior variances, ELBO, null likelihood and profiled
objective values, and maxima over dense validation grids. The ordinary tests
read this file directly. They do not source the earlier engine.

`create-iw-reference.R` can regenerate it deliberately, given the earlier
engine's source file and an output path. Do not refresh a reference fixture
merely because a test fails; first determine why the numerical result changed.

The independent GIG quadrature tests distinguish the documented small-chi
approximation error from numerical Bessel/integration error. They do not
assume an approximation is an exact identity.

`source-checksums.csv` records the research files used to establish the
references. Those files were confirmed unchanged after the migration.
`package-checksums.csv` records the validated package source, documentation,
and tests. `session-info.txt` records the installed audit environment.

The `validation` directory is excluded from source package builds. No
cross-platform CI or complete simulation rerun is claimed by these checks.
