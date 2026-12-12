# Graph-family robustness experiment

**Status:** completed exploratory robustness experiment; results are not yet integrated into the manuscript.
**Run:** 12 December 2026
**Reproducibility:** see run_graph_family_robustness.py and graph_family_robustness_metadata.json.

## 1. Question

Does the conclusion that local neighbor-dependent loss changes first-passage dispersion depend critically on the regular degree-six hexagonal torus?

To separate degree distribution from topology, the experiment compares:
1. a regular periodic hexagonal lattice;
2. a degree-preserving random rewiring of that lattice (same six-regular degree sequence, different topology);
3. a periodic Voronoi/Delaunay graph with exact-six degree fraction close to central FECD Krachmer grade 2;
4. a clustered periodic Voronoi/Delaunay stress-test graph with exact-six degree fraction close to central FECD Krachmer grade 5.

All graphs contain 600 vertices, are connected, and have mean degree exactly six.

## 2. Empirical morphology targets

The OSF 75KMU regional summary reports central AI-derived median HEX:
- Krachmer grade 2: 32.23% (20 eyes);
- Krachmer grade 5: 18.34% (14 eyes).

The synthetic periodic Delaunay graphs have:
- jittered grade-2 analogue: 33.00% degree six;
- clustered grade-5 analogue: 19.17% degree six.

The regular and degree-preserving rewired graphs both have 100% degree-six vertices.

**Important:** HEX is the percentage of cells with exactly six neighbors, so it is a useful scalar target for the synthetic degree sequence. The OSF deposit has no cell centroids or adjacency coordinates. These graphs are therefore morphology-informed synthetic stress tests, not reconstructed patient graphs. The clustered point process is deliberately a heterogeneity stress test, not a claim that FECD mosaics follow a clustered Poisson process.

## 3. Experiment design

- 4 graph families × 6 interaction values \(\beta\in\{-1,-0.5,0,0.5,1,1.5\}\).
- 400 independent calibration trajectories for each nonzero beta and graph.
- 800 independent validation trajectories for every graph-beta pair.
- 1,000 bootstrap resamples of validation trajectories for first-passage summary intervals.
- 600 cells; initial postoperative loss fraction 0.211.
- Reference net-loss rate 0.0064 month\(^{-1}\); sensitivity interval 0.0053–0.0076 month\(^{-1}\) remains a separate parameter-sensitivity analysis.
- Threshold densities 700, 500, and 400 cells/mm² (count thresholds 157, 112, and 90).
- Mean calibration is performed separately for each graph and beta; validation first-passage times are mapped through that graph-beta-specific inverse-mean clock.
- All random seeds are globally unique across calibration and validation experiments. Seed-plan SHA-256: 83a673a5fa866425680ea13e210435be1cf67dbe4c9b08923fbfb4e12952bf9d.

The bootstrap confidence intervals below resample validation trajectories while holding each estimated calibration clock fixed. They do not include calibration-curve uncertainty. The primary regular-lattice nested-bootstrap analysis remains the source for the full calibration-plus-validation uncertainty decomposition.

## 4. Main findings

### Interaction sensitivity dominates the tested graph-family effect

At the 500 cells/mm² threshold, the p10–p90 first-passage width increases under positive interaction in every graph family:

| Graph family | Width at beta=0 (months) | Width at beta=1.5 (months) | Ratio |
|---|---:|---:|---:|
| Regular hexagonal lattice | 34.89 | 50.50 | 1.448 |
| Rewired degree-six | 34.67 | 47.74 | 1.377 |
| Voronoi, grade-2-like HEX | 32.15 | 45.99 | 1.430 |
| Voronoi, clustered grade-5-like HEX | 35.73 | 47.92 | 1.341 |

The conditional validation-bootstrap 95% intervals for the beta=1.5 / beta=0 width ratio are:
- regular hexagonal lattice: 1.347–1.590;
- rewired degree-six: 1.245–1.529;
- grade-2-like Voronoi: 1.312–1.549;
- clustered grade-5-like Voronoi: 1.222–1.493.

All four intervals exclude one. Under these tested conditions, positive local amplification produces a materially wider first-passage distribution than the independent benchmark, even when the graph degree distribution and topology are varied.

### Graph-family effects are smaller and less precisely resolved

At beta=1.5 and the 500 cells/mm² threshold, p10–p90 widths relative to the regular lattice are:
- rewired degree-six: ratio 0.945; 95% bootstrap interval 0.850–1.044;
- grade-2-like Voronoi: ratio 0.911; interval 0.839–1.000;
- clustered grade-5-like Voronoi: ratio 0.949; interval 0.867–1.047.

Most graph-family intervals include one. The grade-2-like Voronoi comparison is marginally below one at the displayed precision; it should not be treated as decisive, particularly given the multiple graph/threshold/beta comparisons.

Across all graph families and thresholds, median first-passage times typically differ from the regular-lattice median by only a few months. The p10–p90 widths are more sensitive than the medians. This is consistent with the mean-matching design: the first moment constrains central timing, while interaction and topology act more strongly on dispersion and tail shape.

### Exact independent control behaves as expected

At beta=0, the graph is mathematically irrelevant. The largest absolute difference between the simulated first-passage CDF and the analytic binomial CDF across the four graphs was 0.037, consistent with finite validation-sample error at 800 replicates.

The largest standardized mean-matching residual, using the quadrature sum of validation and interpolated calibration standard errors, was 2.53. The mean trajectory is therefore matched within the estimated Monte Carlo uncertainty in these runs, although it is not an exact population-level equality because the calibration curve is estimated.

## 5. Interpretation

The regular hexagonal torus is not obviously driving the qualitative result that positive neighbor-amplified loss broadens first-passage distributions. The result persists on:
- a degree-preserving topology randomization;
- a heterogeneous-degree Voronoi graph with approximately one-third six-neighbor cells;
- a more heterogeneous clustered Voronoi stress-test graph with approximately one-fifth six-neighbor cells.

This improves the project's robustness argument. It suggests that, over the tested graph families and interaction range, the presence and strength of local dependence matter more than the precise graph realization.

It does **not** establish that all realistic endothelial graphs behave similarly. The two Voronoi graphs are synthetic and match only the scalar exact-six-neighbor fraction. They do not reproduce patient-specific geometry, cell areas, anisotropy, guttae, or spatial correlations measured from images. The beta parameter remains unestimated.

## 6. Distributional risk beyond crossing probabilities

For beta >= 0, the attractive-spin-system argument plus the classical
association-to-supermodular-order result gives a stronger mathematical
statement than a variance bound: on any finite graph with independent
initial survival, the interacting survivor count is larger in convex order
than the Poisson-binomial count with the same site-specific survival
marginals. Consequently, for every threshold r, its expected shortfall
E[(r-N)+] is at least the independent-marginal benchmark. For integer r,
E[(r-N)+] equals the sum of first-passage CDFs over all count thresholds
0 through r-1. Thus the theorem orders this integrated first-passage risk
even though it does not order each threshold CDF individually. On the
regular vertex-transitive hexagonal lattice, the independent-marginal
benchmark specializes to the homogeneous binomial benchmark.

This does not mean the probability of being below r is always larger.
Convex order compares all convex risk functionals, not pointwise CDF values;
the exact six-cycle example demonstrates an interior-threshold CDF
difference that changes sign over time. For non-transitive graph families,
the theorem's independent comparator is Poisson-binomial with matched
site marginals, not automatically a homogeneous binomial distribution.

On the regular vertex-transitive 600-cell lattice at beta=1.5, selected
validation-bootstrap estimates of excess expected shortfall are:

| Clinical scenario | Calendar time | Excess expected shortfall | Conditional 95% bootstrap interval |
|---|---:|---:|---:|
| 700 cells/mm² | 180 months | 1.90 cells | 1.17–2.68 |
| 500 cells/mm² | 240 months | 1.68 cells | 0.97–2.48 |
| 400 cells/mm² | 240 months | 0.98 cells | 0.74–1.23 |

The intervals exclude zero at these selected windows. Later, when the
mean population is well below all three thresholds, the expected-shortfall
difference approaches zero. These are modest effects in this reduced
600-cell model, not patient-level estimates. The intervals resample
validation trajectories while holding the calibration clock fixed.

The corresponding plot is
figures/expected_shortfall_excess_beta15.png.

## 7. Biological significance and guardrails

A positive beta represents a hypothesized local feedback: surviving cells become more likely to be lost when a larger fraction of their neighbors have already been lost. The graph-family experiment asks whether the resulting threshold-time dispersion is an artifact of a perfectly regular lattice.

The answer is reassuring but qualified: the qualitative widening persists across the tested degree distributions and topologies. However, the absolute graph-family differences are modest and their bootstrap intervals usually include the regular-lattice value.

This is not evidence that local neighbor feedback is present in human grafts. The OSF 75KMU dataset is cross-sectional FECD morphometry, not longitudinal post-keratoplasty follow-up; it cannot estimate beta or identify the temporal loss mechanism. The model also omits cell migration, proliferation, guttae dynamics, immune rejection, and other clinical causes of graft failure.

## 8. Files and verification

Outputs under theory/results/graph_family_robustness/:
- graph_metadata.csv
- graph_calibration_curves.csv
- graph_mean_validation.csv
- graph_first_passage_summary.csv
- graph_first_passage_cdf.csv
- graph_first_passage_bootstrap_ci.csv
- graph_family_comparison.csv
- graph_family_comparison_bootstrap_ci.csv
- graph_beta_effect_bootstrap_ci.csv
- graph_expected_shortfall_hexagonal_lattice.csv
- first_passage_calendar_replicates.npz
- validation_count_trajectories.npz
- figures/first_passage_width_by_beta_500.png
- figures/first_passage_cdf_beta15_threshold500.png
- figures/expected_shortfall_excess_beta15.png
- figures/graph_degree_distributions.png
- graph_family_robustness_metadata.json

The metadata records all graph constructions, degree histograms, seed hashes, parameter values, and output SHA-256 hashes.

## 9. Manuscript recommendation

Use this experiment as a robustness subsection or supplementary appendix, not as the central novelty claim. It supports the claim that the distributional effect of positive local interaction is not confined to the regular hexagonal lattice. The mathematical theorems remain the principal contribution; this simulation is supporting evidence.

Before submission, extend the calibration-plus-validation nested bootstrap to all graph families if graph robustness is promoted to a central result. Also obtain image-level centroid data and a clear reuse license before describing any graph as empirically reconstructed.
