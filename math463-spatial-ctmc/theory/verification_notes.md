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
- convex-order stop-loss and expected-shortfall inequalities versus the matched Poisson-binomial law for beta >= 0 on every graph family;
- the exact identity between expected shortfall and the sum of lower-threshold first-passage CDFs;
- sitewise variance and endpoint probability inequalities versus the product of matched marginals;
- equal marginals on the three vertex-transitive graph families;
- homogeneous binomial variance and endpoint inequalities from Theorem B on those vertex-transitive families.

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

## 6. 600-cell graph-family robustness experiment

Run command:

    /tmp/math463-venv/bin/python theory/run_graph_family_robustness.py \
      --output-dir theory/results/graph_family_robustness \
      --calibration-replicates 400 --validation-replicates 800 \
      --bootstrap-replicates 1000 --s-max 16 --s-grid-points 801 \
      --seed 2026121602

Four connected 600-vertex graphs were tested: regular hexagonal lattice,
degree-preserving rewiring, jittered periodic Voronoi/Delaunay graph
(33.0% degree six), and clustered periodic Voronoi/Delaunay stress test
(19.17% degree six). The two irregular graph targets are close to central
OSF 75KMU Krachmer grade-2 (32.23%) and grade-5 (18.34%) median HEX values.
These are synthetic graph stress tests, not image-derived patient graphs.

- 24 graph-beta experiments across beta = -1, -0.5, 0, 0.5, 1, 1.5.
- 400 independent calibration trajectories for each nonzero beta/graph.
- 800 independent validation trajectories per graph-beta.
- 1,000 validation-resampling bootstrap replicates for first-passage summaries.
- 54,400 globally unique seed values; seed-plan SHA-256:
  83a673a5fa866425680ea13e210435be1cf67dbe4c9b08923fbfb4e12952bf9d.
- All graph families are connected and have mean degree exactly six.
- Maximum absolute standardized mean residual using combined calibration
  and validation standard errors: 2.53.
- At 500 cells/mm², beta=1.5 / beta=0 p10-p90 width ratios range from
  1.341 to 1.448 across graph families; all conditional bootstrap 95%
  intervals exclude one.
- At beta=1.5, graph-family width-ratio intervals relative to the regular
  lattice mostly include one, so the tested graph-family effect is less
  precisely resolved than the interaction effect.
- On the regular vertex-transitive lattice, estimated excess expected
  shortfall at beta=1.5 is 1.90 cells (95% CI 1.17–2.68) below the
  700-cells/mm² threshold at 180 months, 1.68 cells (0.97–2.48) below
  the 500 threshold at 240 months, and 0.98 cells (0.74–1.23) below
  the 400 threshold at 240 months.

The graph-family bootstrap intervals condition on the estimated calibration
curves; they do not include calibration-curve uncertainty. The primary
regular-lattice nested bootstrap remains the source for full calibration
and validation uncertainty decomposition.

All 16 output SHA-256 entries in graph_family_robustness_metadata.json
were rechecked successfully after figure generation.
