# IW initialization selection

Validated version 0.0.0.9003 on 2026-11-01 with R 4.6.1 on macOS arm64.

The full test suite passed 2,174 assertions with zero failures, warnings, or
skips under each of susieR 0.14.2 and 0.16.6. New tests cover independent
starts, highest-ELBO converged selection, ties, numerical failures, the
highest-ELBO nonconverged return, scalar/fixed eta0, and post-selection SER
fallback. A successful fallback cannot conceal core nonconvergence.

`R CMD build` succeeded, including both vignettes. The resulting source tarball
passed `R CMD check --no-manual` with status OK under susieR 0.16.6, including
installation, examples, tests, documentation, and vignette rebuilding. The
PDF manual was not checked. Network-restricted repository-index queries were
unavailable; all required dependencies were already installed locally.

## Workflowr example replay

The existing synthetic example uses T = 200, three causal variants, regional
heritability 1%, N = 200,000, N0 = 5,000, and J = 1,752. Its RDS SHA-256 is
`80f77789db638f459673745782d704a85e2cf46eb6d22f154ae41bd273af38b6`.
The dataset remains in the separate workflowr project at
`data/iw-eta-profile/example.rds`; it is not a package dependency or fixture.

Running `susie_iw(v = x$v, R0 = x$R0, N = x$N, track_fit = TRUE)` under
susieR 0.14.2 uses all new defaults: four starts, relative tolerance 1e-4,
200 iterations per start, and the default ten fitted effects.

| Initial eta0 | Learned eta0 | Core ELBO | Iterations | Converged | Selected |
|---:|---:|---:|---:|:---:|:---:|
| 50 | 281.497 | 9875.075 | 36 | Yes | No |
| 1000 | 284.107 | 9875.577 | 15 | Yes | No |
| 5000 | 338.789 | 9880.982 | 4 | Yes | No |
| 10000 | 348.709 | 9883.043 | 4 | Yes | Yes |

The selected solution retains two credible sets of sizes 1 and 2 without
SER fallback. The 1000, 5000, and 10000 starts reproduce the saved version
0.0.0.9002 scalar fits at tolerance 1e-4 exactly: identical iteration counts
and zero maximum ELBO-trajectory difference. The selected solution has
identical PIPs and credible sets. This is a regression replay of one example,
not a new coverage/power experiment.
