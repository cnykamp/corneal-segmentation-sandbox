# Full-trajectory mean matching: numerical results

**Date:** 12 December 2026
**Status:** Two independent calibration/validation replications completed; exact two-node theorem and independent matrix-exponential cross-check passed.

## Executive result

Matching the entire expected survivor-count trajectory substantially changes the interpretation of the v0.4 endpoint-matched experiment.

- The old v0.4 experiment matched only the 60-month mean and reported 500-cells/mm² median first-passage times from 169.7 to 293.4 months across beta=-1 and beta=+1.5.
- Under full-trajectory mean matching, the 500-cells/mm² median is approximately 224 months for every beta; the median range across beta is only 0.57 months.
- The first-passage distributions nevertheless remain different. Their p10-to-p90 widths increase monotonically with beta, by approximately 64–69% from beta=-1 to beta=+1.5 across all three density boundaries.
- Thus the dominant residual effect in this experiment is distributional dispersion and threshold-dependent tail shape, not a large shift in the median.

The exact two-node result proves that matching the entire mean trajectory does not determine first-passage distributions. The 600-cell experiment shows that this distinction is quantitatively material on the project's synthetic degree-six lattice.

## 1. Calibration theorem and exact witness

For each finite graph and interaction parameter beta, let M_beta(s) be the expected survivor count under the unit-baseline CTMC in operational time s. Since M_beta is strictly decreasing from m0 to zero, the unique clock

\[
\theta_\beta(t)=M_\beta^{-1}(m_0e^{-\mu t})
\]

makes the time-changed process have exactly the independent reference mean at every calendar time. The corresponding deterministic baseline multiplier is theta_beta'(t). It is beta-specific and is constructed from the model law; it is not a patient-level fitted hazard.

For the two-node edge graph, conditional on both nodes being alive after the initial postoperative-loss step, write a=exp(beta). In operational time,

\[
P_2(s)=e^{-2s},\qquad
P_1(s)=\frac{2(e^{-2s}-e^{-as})}{a-2},\qquad
P_0(s)=1-P_1(s)-P_2(s),
\]

with P_1(s)=2s e^{-2s} at a=2. After full-trajectory mean matching,

\[
F_1^\beta(t)-F_1^0(t)
=(1-e^\beta)\mu^2t^2+O(t^3)
\]

for first passage to at most one live node, while

\[
F_0^\beta(t)-F_0^0(t)
=(e^\beta-1)\mu^2t^2+O(t^3)
\]

for extinction. Positive beta therefore lowers early first-death probability but raises early extinction probability. The sign depends on the attachment threshold.

The closed-form state probabilities and matched clock were independently checked against a 3-by-3 matrix exponential for five beta values and four operational times. The mean-matching identity was checked at five calendar times for each beta; maximum absolute discrepancies were below 2e-12.

## 2. 600-cell simulation design

The experiment uses the existing periodic degree-six lattice and the v0.4 reference assumptions:

| Parameter | Value |
|---|---:|
| Graph size | 600 cells |
| Initial postoperative loss fraction | 0.211 |
| Initial expected live count | 473.4 |
| Reference net-loss rate mu | 0.0064 per month |
| Interaction beta | -1.0, -0.5, 0, 0.5, 1.0, 1.5 |
| ECD scenario boundaries | 700, 500, 400 cells/mm² |
| Operational-time grid | 0 to 12, 1,201 points |
| Calendar-time validation grid | 0 to 360 months, every 6 months (61 points) |
| Calibration sample | 5,000 trajectories per nonzero beta |
| Validation sample | 10,000 independent trajectories per beta |
| Independent repetitions | 2 (seeds 20261212 and 20261213) |

For beta=0, the analytic independent mean curve is used. For beta not equal to zero, a separate calibration sample estimates the operational-time mean curve. The curve is normalized at time zero to the known initial expectation, then inverted against the target reference trajectory. The validation sample is independent of this calibration sample.

The unit-baseline CTMC is simulated in operational time. Evaluating it at theta_beta(t) is exactly equivalent to simulating the time-inhomogeneous calendar-time CTMC with baseline multiplier theta_beta'(t). The reported baseline rates are numerical derivatives of the estimated clock.

## 3. Mean-trajectory validation

Across both independent repetitions:

- The largest absolute validation mean residual at any beta/time point was 0.522 cells.
- The largest standardized residual using the combined calibration-plus-validation standard error was 2.679.
- The maximum beta-specific standardized residual after averaging the two repetitions was 1.88.
- The calibration standard error uses a delta-method approximation and treats the initial normalization factor as fixed.

The mean trajectory is matched to sub-cell accuracy at the 61 configured observation times. Standardized residuals are descriptive, not a simultaneous coverage test; the uncertainty approximation treats the initial normalization as fixed. This is not a claim of exact finite-sample matching; the exact identity belongs to the population-level time-change proposition.

## 4. First-passage distribution results

### Median stability and widening dispersion

The table reports the average of the two independent runs. Width is p90 minus p10 among paths crossing the boundary within the 360-month simulation horizon.

| ECD boundary | beta | Median (months) | p10–p90 width (months) |
|---:|---:|---:|---:|
| 700 | -1.0 | 172.01 | 22.99 |
| 700 | -0.5 | 171.94 | 25.23 |
| 700 | 0.0 | 171.80 | 27.55 |
| 700 | +0.5 | 171.85 | 30.66 |
| 700 | +1.0 | 171.64 | 34.50 |
| 700 | +1.5 | 171.62 | 38.92 |
| 500 | -1.0 | 224.49 | 29.24 |
| 500 | -0.5 | 224.39 | 31.16 |
| 500 | 0.0 | 224.41 | 33.89 |
| 500 | +0.5 | 224.43 | 37.71 |
| 500 | +1.0 | 224.26 | 43.12 |
| 500 | +1.5 | 223.92 | 48.59 |
| 400 | -1.0 | 258.51 | 33.48 |
| 400 | -0.5 | 258.43 | 35.99 |
| 400 | 0.0 | 258.48 | 38.89 |
| 400 | +0.5 | 258.43 | 42.88 |
| 400 | +1.0 | 258.07 | 48.37 |
| 400 | +1.5 | 257.84 | 55.06 |

The median varies by only 0.39, 0.57, and 0.67 months across beta for the 700, 500, and 400 boundaries, respectively. In contrast, the p10–p90 width increases monotonically with beta:

- 700 boundary: 22.99 to 38.92 months (+69.3%).
- 500 boundary: 29.24 to 48.59 months (+66.2%).
- 400 boundary: 33.48 to 55.06 months (+64.4%).

The width ranges across the two independent runs are narrow; for the 500 boundary, for example, beta=-1 has widths 29.15–29.33 months, while beta=+1.5 has widths 48.26–48.91 months.

### Threshold-dependent CDF differences

All 10,000 validation paths in each run crossed each of the three scenario boundaries by 360 months, so the reported p10 and p90 quantiles are not based on a subset selected by crossing. The full CDFs are in full_trajectory_mean_matching_aggregate/first_passage_cdf_aggregate.csv. At representative horizons, the average pointwise risk differences relative to beta=0 are:

| Boundary and horizon | beta=-1.0 | beta=+1.5 |
|---|---:|---:|
| 700 cells/mm² at 180 months | +3.92 percentage points | -6.54 percentage points |
| 500 cells/mm² at 240 months | +3.37 percentage points | -8.05 percentage points |
| 400 cells/mm² at 240 months | -3.29 percentage points | +8.80 percentage points |

The signs are stable across the two independent calibration/validation runs. The corresponding minimum absolute pointwise z-scores across the two runs are 6.70 and 9.20 for the 700 boundary, 7.55 and 15.10 for the 500 boundary, and 7.59 and 16.60 for the 400 boundary, respectively.

These are pointwise conditional comparisons, not multiplicity-adjusted simultaneous tests. The CDF intervals and run-to-run ranges are reported in the aggregate CSVs. The direction reverses across attachment thresholds, so it would be inaccurate to summarize positive interaction as uniformly increasing or decreasing first-passage risk.

## 5. Implied baseline-rate schedules

The beta-specific deterministic baseline multiplier required to maintain the common mean trajectory changes materially over time:

| beta | lambda0(60m) | lambda0(180m) | lambda0(360m) |
|---:|---:|---:|---:|
| -1.0 | 0.010105 | 0.013893 | 0.016004 |
| -0.5 | 0.008124 | 0.009176 | 0.010230 |
| 0.0 | 0.006396 | 0.006397 | 0.006402 |
| +0.5 | 0.005075 | 0.004420 | 0.004116 |
| +1.0 | 0.004041 | 0.003176 | 0.002617 |
| +1.5 | 0.003215 | 0.002259 | 0.001819 |

Units are per month. Negative interaction requires an increasing baseline multiplier to maintain the same expected density; positive interaction requires a decreasing multiplier. This is a model-law calibration schedule, not an estimated biological hazard.

## 6. Interpretation

The new experiment separates two effects that were confounded in the v0.4 endpoint-only comparison:

1. Much of the large median shift in the endpoint-only experiment came from allowing the mean trajectories to diverge between the 60-month calibration point and later times.
2. Even after the entire mean trajectory is matched, local dependence still changes the distributional shape of first-passage times. In this lattice experiment, the median is nearly unchanged while the central 80% interval widens or narrows substantially with beta.

The exact two-node calculation explains why this is possible: the mean is only one moment and does not determine threshold-crossing distributions. It also shows why the direction depends on the attachment threshold.

## 7. Limitations

- The full-trajectory baseline is beta-specific and derived from the model's own mean curve. It is a controlled comparison device, not a clinical calibration.
- The numerical time-change is estimated from a finite calibration sample and linearly interpolated. The validation sample is independent, but finite-sample mean residuals remain.
- The reported CDF uncertainty is conditional on the estimated clock; the two independent repetitions provide a separate stability check, not a full nested bootstrap or simultaneous confidence band.
- The 600-node graph is synthetic. No patient-level image or longitudinal clinical event data are used.
- The density boundaries are scenario thresholds, not validated graft-failure cutoffs. The 360-month horizon extends well beyond the 60-month calibration horizon.
- These results do not establish clinical prognostic performance.

## 8. Reproduction

From the math463-spatial-ctmc directory:

    python scripts/run_full_trajectory_mean_matching.py --calibration-replicates 5000 --validation-replicates 10000 --s-max 12 --s-grid-points 1201 --seed 20261212 --output-dir results/full_trajectory_mean_matching_2026-12-12_v2

    python scripts/run_full_trajectory_mean_matching.py --calibration-replicates 5000 --validation-replicates 10000 --s-max 12 --s-grid-points 1201 --seed 20261213 --output-dir results/full_trajectory_mean_matching_2026-12-13

    python scripts/summarize_full_trajectory_mean_matching.py

The full project test suite passed 29/29 tests after the extension was added. The aggregate CSVs and figures are in full_trajectory_mean_matching_aggregate/. Raw per-run CSVs and metadata are retained in the two replicate directories.

## 9. Figures

- [Mean-match validation residuals](full_trajectory_mean_matching_aggregate/figures/mean_match_residuals.png)
- [Beta-specific baseline-rate schedules](full_trajectory_mean_matching_aggregate/figures/baseline_hazard_schedule.png)
- [First-passage CDF, 700 cells/mm²](full_trajectory_mean_matching_aggregate/figures/first_passage_cdf_700.png)
- [First-passage CDF, 500 cells/mm²](full_trajectory_mean_matching_aggregate/figures/first_passage_cdf_500.png)
- [First-passage CDF, 400 cells/mm²](full_trajectory_mean_matching_aggregate/figures/first_passage_cdf_400.png)
- [First-passage p10–p90 widths](full_trajectory_mean_matching_aggregate/figures/first_passage_quantile_widths.png)
