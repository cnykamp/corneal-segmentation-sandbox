# Core results summary — v0.4

All values below are outputs from the current mathematical sensitivity study on a synthetic 600-node periodic degree-six graph. They are not patient-level clinical estimates.

## Calibration

Each β scenario is calibrated to the independent reference model's expected survivor count at month 60:
- Target: approximately 322.448 surviving nodes out of 600.
- Final 400-replicate means were within 1.18 cells of the target across β values.
- Matching is at one endpoint only; the full mean trajectory is not matched.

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