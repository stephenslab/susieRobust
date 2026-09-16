# AIW configuration selection: discussion audit

This audit leaves the AIW algorithm unchanged. It compares unconstrained
componentwise posterior modes with the current distinct assignment.

## Scope and observations

`inspect-aiw-configurations.R` fits candidates L = 1:5 for three existing
datasets: the J = 14 regression-test example and the two saved Section 5.1
correlation cases at J = 1000, panel seed 8101, true eta0 = 200 or 1000,
h2 = 0.005, and true effects in the ratio 2:1. Settings are unchanged and
`max_iter = 500`. This is a small audit, not a prevalence estimate.

Full results are in [aiw-configuration-audit.csv](aiw-configuration-audit.csv).

The J = 1000, eta0 = 1000 case has a duplicated mode in its selected L = 5
candidate:

```text
Unconstrained modes:   250, 776, 56, 951, 951
Distinct assignment:   250, 776, 56, 951, 415
```

All five components have positive prior variance. Components 4 and 5 have
variances approximately 1.7043e-5 and 1.6655e-5. The log posterior probability
of the distinct assignment is 0.22744 below that of the unconstrained mode;
this is not an exact tie. R0[951, 415] is approximately 0.02717.
The selected fit still reports two credible sets after filtering.

In the J = 14 example, components 3 onward have zero prior variance.
Their identical diffuse assignment rows lead to repeated modes at variant 1.
The distinct assignment relocates them even though their effect sizes are
degenerate at zero. With L = 5, the modes `(3,11,1,1,1)` become `(3,11,1,2,4)`.
Here the assignment probabilities tie, but the conditioning block contains
additional arbitrary variants. The current selected fit reports two sets.

None of the ten J = 1000 candidates has zero prior variance; one has duplicated
modes among positive-variance components. These observations do not measure
the rate across the full simulation design or the effect of changing the rule.

## Mathematical interpretation

The frozen mean-field RSS configuration distribution factorizes as

\[
\widehat q_{\mathrm{RSS},L}(\gamma)
=\prod_{\ell=1}^{L}\alpha_{\ell,\gamma_\ell}.
\]

Its unrestricted ordered mode is obtained by taking the largest alpha in
each component. The current assignment algorithm instead maximizes that
same product subject to distinct locations. Both are well-defined choices,
but they can yield different configurations.

The supplement's duplicated-effects remark defines unique locations
\(\widetilde\gamma\), their count \(L_\gamma\), and the aggregation matrix
\(A_\gamma\). Effects and prior covariance transform as

\[
\widetilde\beta=A_\gamma\beta,
\qquad
\widetilde\Sigma_{0,\gamma}=A_\gamma\Sigma_0A_\gamma^\top.
\]

For independent component priors, each aggregate prior variance is the sum
of the variances assigned to that variant. This supports duplicated locations
without repeating rows in the active LD block.

For the current frozen-q evidence approximation, implementation would also
need to aggregate the conditional posterior means and variances. Since that
q factorizes over components, those means and variances sum within each group.
The full original variational KL should remain in the score; replacing it
with a KL for the aggregated effects alone changes the objective.

The active likelihood and inactive conditioning block would use the unique
positive-variance locations. In particular, the inactive dimension becomes
J - L_gamma and the Student-t degrees of freedom become eta0 + L_gamma + 2.
Exactly zero prior variances should be removed before building this block,
as stated in the supplement. The empty-block case would need an explicit rule.

## Proposed direction, not implemented

Use ordinary componentwise modes, exclude zero-variance components from
conditioning, and aggregate any repeated locations. This follows the general
model and avoids assigning a component to an alternative variant solely to
enforce distinctness. Retain the complete frozen-q KL and the final RSS PIPs.

Before adopting that rule, compare the complete candidate scores, fitted
eta0/lambda, selected L, and reported sets with the current procedure. The
present audit establishes that the two rules can differ; it does not establish
whether the difference changes conclusions in the complete simulation study.

Reproduce from a terminal with:

```sh
Rscript --vanilla inspect-aiw-configurations.R \
  /path/to/susieRobust \
  /path/to/completed-experiment \
  /path/to/aiw-configuration-audit.csv
```

The supplement source is `S1_Appendix.tex`, especially the duplicated-effects
remark, the general AIW model, and the statement about excluding zero prior
variances. No manuscript text was changed during this audit.
