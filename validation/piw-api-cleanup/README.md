# PIW interface cleanup

Validated version 0.0.0.9008 on 2026-11-05 with R 4.6.1, susieR 0.16.6,
and macOS arm64. The comparison baseline is commit
`698be091de49547c50eb552a0c8e022f84433d68`.

- The full source test suite passed, including public exports, canonical
  classes, the sole `$piw` candidate-result field, printing, summaries, plots,
  candidate selection, and IW reporting.
- All 14 numerical comparisons in `comparison.csv` match the baseline at
  tolerance zero. They cover full-rank and singular reference LD; both PIW
  parameter methods and selection rules; and multiple-start, single-start,
  and fixed-parameter IW. Compared fields include posterior moments, PIPs,
  credible sets, candidate scores, parameters, convergence, and IW histories.
  Runtime measurements and renamed classes are deliberately excluded.
- `R CMD build` succeeded, including both vignettes.
- `R CMD check --no-manual` returned **Status: OK**, including installation,
  examples, tests, documentation, and vignette rebuilding. PDF manual generation
  was not checked. The check log is in `R-CMD-check.log`.
- Current source files and the built source archive contain only the canonical
  IW and PIW names. Old public-function, S3-class, and result-field aliases have
  been removed. This is a breaking interface change.

`compare-fits.R` takes a package source directory and an output RDS path.
Run it in the same R environment on an export of the baseline commit and on
the current source, then compare the resulting lists with
`all.equal(before, after, tolerance = 0)`.

Historical validation source snapshots and transcripts remain intact in Git
history. They were also archived outside this package in the local research
workspace before their obsolete copies were removed from the current tree.
