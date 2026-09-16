# CRAN susieR compatibility

Validated on 2026-09-15 with R 4.5.2 on macOS/Apple Silicon.

susieRobust now requires **susieR >= 0.14.2**. The CRAN release is sufficient;
no GitHub dependency is needed. The two directly tested installations were:

| Upstream installation | Version | Provenance |
|---|---|---|
| CRAN, isolated library | 0.14.2 | Official source archive; MD5 matched the downloaded CRAN package index |
| Existing GitHub installation | 0.16.6 | stephenslab/susieR commit `ef213feed2cb82419677661a8c986e1504df2c73` |

The installed GitHub copy was not replaced. CRAN susieR and both fresh
susieRobust installations used temporary libraries. Other installed
dependencies were shared; this was an upstream-version compatibility check,
not a test of every dependency at its minimum version. Older, intermediate,
and future susieR releases were not independently tested. Cross-platform
validation remains for GitHub Actions.

## Compatibility fix

The initial CRAN run passed 1,884 of 1,885 assertions. The only failure was
the requirement that fitting leave the random-number state unchanged for a
large diffuse credible set. See [initial-cran-tests.log](initial-cran-tests.log).

CRAN susieR 0.14.2 defaults to sampling 100 variants when it calculates
preliminary credible-set purity. Although susieRobust subsequently calculated
its own final purity exactly, the preliminary calculation had already
consumed random numbers.

Both RSS adapters now pass `coverage = NULL` to skip preliminary credible
sets and explicitly populate PIPs through the exported `susie_get_pip()`.
The explicit PIP calculation is necessary because 0.14.2 also skips that
field when coverage is null. Final reporting still calculates exact purity
using the user's chosen reference matrix. Candidate RSS objects retain their
posteriors and PIPs; final credible sets are attached to the selected/public
fit. The selected posterior, scoring formula, and purity rule are unchanged.

The new `test-iw-aiw-susier.R` exercises both adapters on 200 variants with a
diffuse non-null effect. It checks the random-number state and compares every
posterior field used downstream against an ordinary upstream fit with exact
purity calculation. This catches both accidental subsampling and loss of
PIPs without requiring a particular upstream interface name.

## Results

| Check | CRAN 0.14.2 | GitHub 0.16.6 |
|---|---|---|
| Test assertions | 1,911 passed | 1,911 passed |
| Failed, warning, or skipped assertions | 0 | 0 |
| Source-tarball `R CMD check --no-manual` | OK | OK |
| Check errors, warnings, notes | 0, 0, 0 | 0, 0, 0 |
| Fresh installed-package fits | 23 converged, no warnings | 23 converged, no warnings |

The final package checks had network access for dependency-index checks.
PDF manual generation was omitted. Logs and session information are retained
alongside this document:

- [CRAN test results](cran-test-results.csv) and
  [GitHub test results](github-test-results.csv).
- [CRAN package check](cran-R-CMD-check.log) and
  [GitHub package check](github-R-CMD-check.log).
- [CRAN installed-session information](cran-installed-session-info.txt) and
  [GitHub installed-session information](github-installed-session-info.txt).
- [Paired numerical comparisons](installed-comparison.csv).

The 23 paired fits cover 14 small examples with free/fixed parameters for IW
and both AIW parameter methods, one IW single-effect fallback, and eight AIW
fits on four saved Section 5.1 datasets. The latter use J = 1000, panel seed
8101, true eta0 = 200 or 1000, correlation or covariance simulation, N = 200000,
h2 = 0.005, and two causal effects. RSS candidates L = 1:5 were refitted under
each susieR version; frozen posterior objects were not used as fit inputs.
These are regression replays, not a rerun of the full simulation study.

Across all 23 pairs:

- Selected L, reported L, and final credible-set membership are identical.
- All selected and candidate lambda and eta0 values are identical, including
  infinite eta0 indicators.
- The largest absolute PIP difference is **7.93443e-9**.
- The largest difference in alpha, mu, mu2, or prior variance is **9.46715e-9**.
- The largest candidate-score difference is **2.08627e-7**.

Thus the tested upstream versions produce the same selections and parameter
estimates with small numerical differences in posterior calculations and
scores. Compatibility does not imply bitwise identity between upstream
implementations or guarantee identical fits on every possible dataset.

## Reproduction

The tested CRAN source was downloaded from:

- <https://cloud.r-project.org/src/contrib/PACKAGES.gz>
- <https://cloud.r-project.org/src/contrib/susieR_0.14.2.tar.gz>

Its official MD5 is `8468afad08e4d77201a8f547da4f2d60`; the corresponding
index entry is saved in [susieR-CRAN.dcf](susieR-CRAN.dcf). After CRAN advances,
the source should be available under
<https://cran.r-project.org/src/contrib/Archive/susieR/susieR_0.14.2.tar.gz>.
[archives-sha256.txt](archives-sha256.txt) records SHA-256 hashes of the
downloaded upstream archive and the tested package tarball.
[source-md5.txt](source-md5.txt) records the tested package metadata, source,
help files, tests, and fixtures. Archives themselves are kept outside the repo.

Create an empty temporary library and install the upstream source there:

```sh
mkdir -p /tmp/susieRobust-cran-library
R CMD INSTALL --library=/tmp/susieRobust-cran-library /path/to/susieR_0.14.2.tar.gz
```

From the susieRobust package root, run each suite in a fresh R process:

```sh
R_LIBS_USER=/tmp/susieRobust-cran-library Rscript --vanilla \
  validation/cran-compatibility/run-tests.R 0.14.2 cran

# Uses the existing 0.16.6 installation in the default library.
Rscript --vanilla validation/cran-compatibility/run-tests.R 0.16.6 github
```

Build once, then check the tarball with each dependency in a separate process
and output directory. For example, from a separate build directory:

```sh
R CMD build /path/to/susieRobust
mkdir -p cran-check
R_LIBS_USER=/tmp/susieRobust-cran-library R CMD check --no-manual \
  --output=cran-check susieRobust_0.0.0.9000.tar.gz
```

For the installed-fit audit, first install that tarball in a separate library
for each upstream version. In a fresh process, set `R_LIBS_USER` to select
the appropriate susieR installation, then run `installed-fits.R` with three
arguments: the susieRobust installation library, the label `cran` or `github`,
and the completed `13-aiw-joint-t` experiment directory. The script records
the actual dependency version and location before fitting. Run
`compare-fits.R` after both fits have completed. The scripts and their logs
are stored here; ordinary package tests do not require the research datasets.
