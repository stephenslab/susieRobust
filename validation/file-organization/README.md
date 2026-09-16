# File organization and upstream conventions audit

Validated on 2026-09-15 with R 4.5.2 and the installed susieR 0.16.6.

## Changes

- Public interfaces stay in `susie-iw.R` and `susie-aiw.R`. The main algorithms
  are the first functions in `iw-fit.R` and `aiw-fit.R`.
- Method-specific modules use `iw-` or `aiw-`; `iw-aiw-` marks shared code.
  Likelihood evaluation, numerical optimization, validation, and result assembly
  have separate responsibilities. Public exports and object classes are preserved.
- The IW profiled objective is now `iw_profiled_objective()` with ordinary
  eta0/lambda arguments and cached posterior moments. The optimizer still
  controls transforms, bounds, starts, and stationarity.
- Both methods use one summary-statistic conversion. It preserves IW's previous
  arithmetic, including overflow protection. Ordinary AIW z conversion can
  change its last bits; direct-v fitting uses the same arithmetic as before.
- The joint t and normal-profile optimizers are both retained. The public AIW
  default remains the joint t method; this refactor adds no new method selector.

## Evidence

- **1,801 assertions passed**, with no failures, test warnings, or skips.
  See [tests.log](tests.log). The new tests compare Wald conversion with
  individual-level regressions and exported `susieR::compute_suff_stat()`, and
  exercise exact zero prior variances from actual RSS fits.
- **R CMD check --no-manual: OK**, with zero errors, warnings, or notes.
  Installation, namespace/dependency checks, documentation, examples, and
  installed tests passed. This run did not build the PDF manual.
  See [R-CMD-check.log](R-CMD-check.log).
- **19 fresh-session installed-package comparisons passed** against the saved
  pre-refactor implementation. Every IW case and AIW direct-v case matched
  exactly for the compared posterior, parameters, scores, and reporting fields.
  For the two AIW z cases, maximum PIP difference was 1.32e-9 and maximum score
  difference was 3.40e-9 after unifying floating-point arithmetic. Selected
  component counts and credible-set memberships agreed. These comparisons
  cover free/fixed parameters, purity choices, null data, z input, and AIW's
  infinite-eta boundary. See [installed-comparison.csv](installed-comparison.csv).
- **76 of 78 existing function definitions are unchanged after renaming**.
  The two exceptions are extraction of IW's mathematical objective and use
  of the shared input converter in the AIW wrapper. The new standalone
  objective is checked against the existing independent IW reference fixture.
  See [source-comparison.csv](source-comparison.csv).
- Direct inspection of installed susieR confirmed the exact-zero null comparison.
  `susie_rss(z = rep(0, 10), R = diag(10), n = 2000, L = 3, max_iter = 100)`
  converged with `V = c(0, 0, 0)`. Adjusted z matched our converter exactly;
  the maximum working-Xty discrepancy was 2.84e-14, from multiplication order.
  See [susier-comparison.txt](susier-comparison.txt).

The source snapshot in `baseline-R/` was saved before any edits in this refactor,
including the user's existing comments. `function-map.csv` gives old and new
names and locations. `package-checksums.csv` identifies the validated current
source, documentation, and tests. This directory is excluded from package builds.
The full Section 5.1 experiment was not rerun for this organizational change.

## Reproduce

From the package root, run `devtools::document()` and `devtools::test()` in R.
Build a source tarball, install it into a temporary library, and run:

```sh
R CMD check --no-manual susieRobust_0.0.0.9000.tar.gz
Rscript validation/file-organization/compare-source.R
Rscript validation/file-organization/installed-audit.R /path/to/test-library
```

The installed audit uses private susieR helpers only to inspect this installed
version's conversion. Production code depends exclusively on exported susieR
interfaces. Upstream refactoring may require updating the developer audit.
