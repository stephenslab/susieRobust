# Joint Student-t AIW validation

Validated on 2026-09-15 with R 4.5.2 and susieR 0.16.6 on macOS/Apple Silicon.
This is the current algorithm; the parent directory's migration comparisons
describe the earlier normal plug-in algorithm.

## Package checks

- `R CMD check`: **OK**, including examples, tests, and the PDF manual; zero
  errors, warnings, or notes. See [R-CMD-check.log](R-CMD-check.log).
- The expanded suite passed **1,742 assertions**, with no warnings or skips.
  See [tests.log](tests.log). It covers aggregation, exact-zero exclusion,
  empty active sets, finite and infinite concentration derivatives, joint
  optimization against independent dense-matrix likelihood grids, fixed
  parameters, and a user-specified concentration floor near machine precision.
- Six installed-package IW comparisons against the archived package engine
  match exactly for posterior arrays, parameters, credible sets, and convergence.
- Two installed-package AIW replays match the frozen new experiment engine
  for all candidate scores, selected parameters, final set counts, and PIPs.
  See [installed-comparison.csv](installed-comparison.csv) and
  [installed-audit.log](installed-audit.log).

`installed-audit.R` takes two arguments: an installed-package library and the
`13-aiw-joint-t` experiment directory. It deliberately runs outside ordinary
package tests; neither the research repository nor its datasets are package
runtime dependencies. `baseline-R/` preserves the package engine immediately
before this change. The experiment separately freezes both comparison engines.

## Simulation comparison

The matched Section 5.1 comparison is at
[the experiment report](../../../susie-IW-v2/experiments/main-text/13-aiw-joint-t/README.md).
All 60 panels completed: 2,880 datasets, 8,640 method-dataset scores, and
43,200 candidate scores, with zero failures or convergence flags.
It compares the previous distinct-configuration normal
method, aggregation with normal estimates, and aggregation with joint t
estimates on the same 2,880 datasets and RSS posteriors. The original study
outputs are retained, and every old-method replay is checked against them.

The installed package and frozen new experiment engine differ only in comments,
one diagnostic label, and a guard for concentration floors near machine
precision. The guard is unreachable at the experiment's default floor: the
internal concentration scale is at most 1e5, so rho stays below one when
eta0_min is 1e-6. The installed replays check the default numerical equivalence.

`package-checksums.csv` identifies the current validated source, documentation,
and tests. The historical checksum file in the parent directory is preserved.
No cross-platform CI or global-optimization certificate is claimed.
