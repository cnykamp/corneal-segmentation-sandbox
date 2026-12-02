# MATH 463 presentation v0.4 — speaker notes

**Target:** 16–17 minutes. The PowerPoint deck includes detailed slide notes; this Markdown file records the teaching narrative for version control.

## 1. Title
Introduce the question: can two tissues with the same average endothelial cell density have different future behavior if nearby vacancies influence later cell loss? State clearly that this is a preliminary mathematical sensitivity study, not a clinical prediction model.

## 2. Research journey
At Stanford's Kornberg Lab, work with Sf9 and High Five insect-cell cultures involved screening 21 additives and response-surface experimental design. The research record reports peak cell density +25%, viability +3 percentage points, media costs −30%, and CellProfiler counting 70% faster. At Michigan Medicine × Sling Health, the work moved to corneal endothelial microscopy: the project record reports a 1,000-image benchmark with CellProfiler Dice 0.90 versus U-Net 0.76 and a 60% reduction in analysis time. Michigan AI Lab multimodal modeling provides methodological context on validation and data quality, not the biological motivation.

## 3. What segmentation revealed
Segmentation makes cell counts, density, and morphology measurable, but overlays exposed merges, splits, missed low-contrast boundaries, and false detections around artifacts or guttae. Distinguish the 1,000-image team benchmark from the separate 12-image public pilot (8 development, 4 holdout; holdout interior Dice 0.448 and boundary F1 0.471). They are different evaluations and must not be compared directly.

## 4. Why move beyond segmentation?
Segmentation answers where candidate cells are in a snapshot. It does not describe how loss events unfold or whether nearby vacancies change subsequent event rates. The stochastic model complements segmentation: imaging supplies geometry; the CTMC studies what that geometry could imply for dynamics.

## 5. Why look beyond ECD?
ECD is useful as a population summary, but it does not encode where surviving cells are located. Dispersed and clustered loss can produce the same count. The model asks whether local arrangement matters under a specified interaction hypothesis.

## 6. Existing literature
Do not claim to invent spatial corneal modeling. Prior work includes corneal endothelial digital twins, spatial point-process descriptions, spatial correlations in corneal epithelium, clinical ECD context, and Gillespie's simulation method. The narrow contribution is the controlled first-passage comparison after matching one mean-ECD endpoint.

## 7. Research question
Ask how local dependence changes the time-to-boundary distribution after matching expected ECD at 60 months. β=0 is independent loss; β>0 is local amplification; β<0 is local dampening. β is a sensitivity parameter, not estimated from patient data.

## 8. Graph representation
Each cell is a node and each edge connects neighbors. Xᵢ(t)=1 means alive and 0 means lost. qᵢ is the fraction of neighbors already lost. The current simulation uses a synthetic 600-node periodic degree-six lattice, not an image-derived graph.

## 9. What Markov means
The state vector records the current alive/lost status of every cell. Given that current state, the model determines the next transition rates without storing the entire path history. This is a modeling assumption, not a claim that real cells have no biological memory. A mean-only ODE would discard individual cell states and neighborhoods.

## 10. CTMC and Gillespie
The cell-specific intensity is hᵢ(x)=xᵢ λ₀ exp(βqᵢ(x)). Sum rates to obtain the total event intensity; draw the next waiting time from an exponential distribution; choose a cell proportional to its rate; update its state and neighbor rates. This is exact event-driven simulation for the specified finite-state process.

## 11. Numerical hazard example
If two of six neighbors are lost, qᵢ=1/3. With β=+1.5, exp(0.5)≈1.65, so the instantaneous intensity is about 65% above baseline. With β=−1.5, exp(−0.5)≈0.61. With β=0, the multiplier is one. λ₀ is an effective net-loss reference, not a direct apoptosis rate.

## 12. Parameterization
Reference values: donor ECD 2,664.7 cells/mm²; early postoperative loss fraction 0.211; effective net-loss reference 0.0064 per month (reported interval 0.0053–0.0076). The reduced model omits proliferation and guttae, so this is not a separately identified cell-death rate. The β=0 simulation is checked against an analytical independent-loss benchmark.

## 13. Why match 60 months?
If λ₀ is fixed while β changes, both average density and local arrangement can change. Recalibrating λ₀ separately for each β makes expected survivors agree at 60 months. Only one point is matched; the full trajectory is not. Later divergence is the outcome of interest.

## 14. Mean trajectories
The curves agree at 60 months by construction and diverge afterward. This shows that one matched population-level endpoint does not uniquely determine later trajectories within the model family. It is not evidence that real corneal tissue follows the local-interaction mechanism.

## 15. First-passage time
For boundary c, τ_c is the first time ECD(t)≤c. Repeating the simulation gives a distribution of crossing times, not one deterministic date. c=500 cells/mm² is illustrative, not a graft-failure definition.

## 16. First-passage results
Median τ₅₀₀ is approximately 293.4 months for β=−1.0, 224.5 months for β=0, and 169.7 months for β=+1.5. These are long-horizon Monte Carlo scenarios on a synthetic graph, not patient-level clinical risk estimates.

## 17. Spatial clustering
At matched surviving-cell count, mean dead-edge ratio is about 0.998 for β=0 and 1.093 for β=1.5. Largest dead-component share is about 0.819 versus 0.840. These are modest model differences; image-derived graph validation is still required.

## 18. What is established and open
Established within the model: β=0 matches the independent analytic benchmark; local interaction changes spatial clustering; and β changes first-passage distributions after one endpoint is matched. Not established: β from patient data, clinical validity, full-trajectory matching, or real image-derived graph behavior.

## 19. Empirical roadmap
OSF 75KMU is described as 90 in-vivo images from 66 patients, 271 expert-labelled patches, and 1,719 unlabelled patches. It is cross-sectional, not longitudinal. Inspect TIFF channels and ROI, validate initial masks against expert patches, extract centroids, build irregular graphs, test topology sensitivity, then revisit identifiability. Do not estimate β unless the data support it.

## 20. Conclusion
The project moves from measuring cells, to representing neighborhoods, to testing how local dependence could change future population behavior. One average does not determine one future-risk distribution within this model family.

## 21. References
Point to the clinical ECD source, spatial organization literature, CTMC simulation method, corneal digital-twin preprint, and OSF image cohort. Prior project metrics are drawn from the user's research records and refer to separate projects, not validation of the present CTMC.

## Guardrails
- β is hypothetical and not estimated.
- λ₀ is effective net ECD loss, not apoptosis.
- Only the 60-month expected endpoint is matched.
- Density thresholds are illustrative, not graft-failure cutoffs.
- Simulation results are scenarios, not clinical forecasts.
- OSF images are cross-sectional; raw TIFFs have not yet been processed.
