# Verification record — graph-level theorem extension

**Date:** 12 December 2026
**Workstream:** MATH463-GRAPH-MOMENT-THEOREM-20261212

## 1. Exact finite-state audit

Command:

    /tmp/math463-venv/bin/python theory/validate_graph_moment_theorems.py

Method: explicitly enumerate the \(2^n\) binary configurations, construct the sparse CTMC generator from the per-cell transition rates, and compute state probabilities using sparse matrix exponentials. No Monte Carlo simulation is used in this audit.

Graphs:
- path on 6 vertices;
- cycle on 6 vertices;
- star on 6 vertices;
- complete graph on 6 vertices;
- cycle with one chord on 6 vertices;
- periodic \(3\times3\) triangular/hexagonal torus on 9 vertices.

Interaction values: \(\beta\in\{-1,0,0.75,1.5\}\).
Calendar times: 0, 1, 60, 180, and 360 months.
Initial survival probability: 0.789.
Reference rate: 0.0064 month\(^{-1}\).

All checks passed:
- exact mean matching at every graph, beta, and time;
- every factorial-moment lower and upper bound in Theorem A;
- nonnegative pairwise covariances for beta >= 0 on every graph family;
- equal marginals on the three vertex-transitive graph families;
- variance and endpoint probability inequalities from Theorem B on those vertex-transitive families.

Artifacts:
- exact_graph_moment_validation.csv
- exact_graph_threshold_cdf_comparison.csv
- exact_graph_moment_validation.json

## 2. Independent dense-matrix cross-check

A second implementation was written separately using a dense generator and scipy.linalg.expm for the six-cycle at beta=1.5. It independently reproduced the sparse-audit values to numerical precision.

| Calendar time | Operational time | Mean | \(P(N\le1)\), interacting | Independent \(P(N\le1)\) | Difference |
|---:|---:|---:|---:|---:|---:|
| 1 month | 0.00417992465 | 4.70379914582 | 0.002650304032 | 0.002315024505 | +0.000335279527 |
| 360 months | 0.99360765939 | 0.47273065666 | 0.870456815180 | 0.924786879669 | -0.054330064489 |

The sign change in this interior-threshold CDF is a direct counterexample to any blanket claim that positive beta always increases or always decreases every low-count threshold probability. The endpoint inequalities remain the claims proved by Theorem B.

## 3. Representative vertex-transitive example

At 360 months for the exact 3x3 triangular torus and beta=1.5:
- variance ratio, interacting / independent: 1.87675;
- all-dead probability: 0.59517 versus 0.47779;
- all-alive probability: 0.00003268 versus 0.000000000117.

These figures are finite-state mathematical examples under the selected model and parameters. They are not patient estimates or clinical forecasts.

## 4. Existing project verification

The repository's existing test suite:

    /tmp/math463-venv/bin/python -m pytest -q

Result: **34 passed**.

The existing manuscript audit:

    /tmp/math463-venv/bin/python scripts/audit_manuscript.py

Result: all assertions passed, including:
- three boundary-specific median/width checks;
- 84 full-trajectory figure points;
- four CDF comparison rows;
- seed collision audit;
- 25 independent matrix-exponential/root-inversion checks;
- independent-model CDF maximum discrepancy 0.0041600391;
- aggregate CDF, quantile, and mean-residual reconstruction.

The new theorem work does not edit the existing manuscript, its archived simulation results, the shared model implementation, or the parallel uncertainty/morphometry workstream.

## 5. Scope and limitations

- Exact finite-state checks validate the implementation for the listed small graphs; they do not replace the proofs.
- The proof of association depends on the classical Harris/Liggett result for attractive spin systems.
- Theorem B requires beta >= 0 and independent Bernoulli initial survival; comparison to a homogeneous binomial reference additionally requires vertex transitivity and identical initial marginals.
- No ordering of interior thresholds is claimed.
- Beta remains a sensitivity parameter, not an empirically estimated parameter.
- No patient-level clinical prediction is made.
