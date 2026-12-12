# Core results summary — v0.4

All values below are outputs from the current mathematical sensitivity study on a synthetic 600-node periodic degree-six graph. They are not patient-level clinical estimates.

## Calibration

Each β scenario is calibrated to the independent reference model's expected survivor count at month 60:
- Target: approximately 322.448 surviving nodes out of 600.
- Final 400-replicate means were within 1.18 cells of the target across β values.
- This v0.4 baseline matches one endpoint only; the full-trajectory experiment is reported separately below.

## First-passage time to the 500 cells/mm² scenario boundary

| β | Median first-passage time |
|---:|---:|
| −1.0 | 293.4 months |
| 0.0 | 224.5 months |
| +1.5 | 169.7 months |

The +1.5 scenario crosses approximately 54.8 months earlier than the independent baseline. These are long-horizon Monte Carlo scenario outputs.

## Spatial organization at matched surviving-cell count

| Metric | β = 0 | β = +1.5 |
|---|---:|---:|
| Mean dead-edge ratio | 0.998 | 1.093 |
| Largest dead-component share | 0.819 | 0.840 |

A dead-edge ratio above one indicates more adjacent dead-dead pairs than expected under the independent-placement reference at the same dead fraction.

## Independent-model check

The β = 0 simulated mean first-passage time was 225.03 months, compared with a conditional analytical benchmark of 224.56 months.

## Interpretation limits

- β is hypothetical and not estimated from patient data.
- The graph is synthetic; no real OSF-derived centroids have been analyzed.
- Only the 60-month expected ECD endpoint is matched.
- 500 cells/mm² is an illustrative low-density boundary, not a graft-failure definition.
- Long-horizon results are scenarios, not clinical forecasts.

## Full-trajectory mean-matching extension — analytical and numerical results

The deterministic inverse-mean clock theta_beta(t)=M_beta^{-1}(m0 exp(-mu t)) makes each interacting CTMC match the independent reference expected survivor count at every calendar time. The exact two-node edge-graph witness proves that this does not identify first-passage distributions. The state probabilities and matched-mean identity were independently cross-checked against a 3-by-3 matrix exponential.

Two independent 600-cell calibration/validation replications were completed (5,000 calibration trajectories and 10,000 separate validation trajectories per nonzero beta, with analytic calibration at beta=0). The largest absolute validation mean residual was 0.522 cells; the largest standardized residual using combined calibration-plus-validation uncertainty was 2.679. All validation paths crossed all three scenario boundaries by 360 months.

The first-passage medians are nearly invariant across beta, while distributional dispersion changes materially:

| ECD boundary | Median range across beta | p10–p90 width at beta=-1 | p10–p90 width at beta=+1.5 | Width increase |
|---:|---:|---:|---:|---:|
| 700 cells/mm² | 0.39 months | 22.99 months | 38.92 months | 69.3% |
| 500 cells/mm² | 0.57 months | 29.24 months | 48.59 months | 66.2% |
| 400 cells/mm² | 0.67 months | 33.48 months | 55.06 months | 64.4% |

Thus the large median shifts in the v0.4 endpoint-only experiment are largely removed by matching the entire mean trajectory. However, local dependence still changes the shape and spread of the first-passage distribution, with threshold-dependent CDF differences. Positive beta does not uniformly increase or decrease risk at every boundary.

Full derivation: ../docs/full_trajectory_mean_matching.md. Numerical report: full_trajectory_mean_matching.md. Aggregate CSVs and figures: full_trajectory_mean_matching_aggregate/. The original endpoint-matched v0.4 outputs above are retained unchanged.
