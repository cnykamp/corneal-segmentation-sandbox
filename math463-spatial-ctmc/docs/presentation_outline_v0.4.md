# MATH 463 presentation v0.4 — 21-slide teaching narrative

**Target duration:** 16–17 minutes, followed by Q&A.

The presentation is organized as a research story rather than a compressed technical pitch. It begins with the user's earlier cell-measurement work, explains why segmentation leads to a spatial question, and then introduces the mathematics in layers: graph, state, hazard, event simulation, calibration, and first-passage risk.

## Slide sequence

1. **Title:** Spatial dependence and low-density risk in corneal endothelial cell loss.
2. **Research journey:** Stanford cell-culture measurement, Michigan Medicine × Sling Health corneal image analysis, and Michigan AI Lab computational-validation experience.
3. **Segmentation experience:** The 1,000-image team benchmark (CellProfiler Dice 0.90 vs U-Net 0.76; analysis time reduced 60%) alongside qualitative failure modes. A separate 12-image public pilot is explicitly distinguished: holdout interior Dice 0.448 and boundary F1 0.471; these are different evaluations and are not directly comparable.
4. **Why move beyond segmentation:** From measuring cells, to representing neighborhoods, to modeling possible dynamics.
5. **Why average ECD is incomplete:** Same surviving-cell count can arise from dispersed or clustered loss.
6. **Existing literature:** Position the contribution narrowly; spatial modeling already exists.
7. **Research question:** Compare independent, local-amplification, and local-dampening hypotheses after matching expected ECD at 60 months.
8. **Graph representation:** Nodes are cells; edges encode neighborhoods; current simulation uses a synthetic periodic degree-six lattice.
9. **Markov explanation:** Binary cell states, current-state dependence, continuous-time event structure, and why an ODE for average density alone loses local information.
10. **CTMC hazard and Gillespie:** Define the cell-specific transition intensity and explain the direct method.
11. **Numerical hazard example:** For qᵢ = 2/6 and β = +1.5, the multiplier is exp(0.5) ≈ 1.65; for β = −1.5 it is exp(−0.5) ≈ 0.61.
12. **Parameterization:** Published aggregate reference values, synthetic graph, replicate count, and independent-model check.
13. **Why match 60 months:** Recalibrate λ₀ for each β to match one expected endpoint; the full mean trajectory is not matched.
14. **Result 1:** Mean trajectories diverge after the matched endpoint.
15. **First-passage definition:** The first time a trajectory crosses an illustrative low-density boundary.
16. **Result 2:** β changes the simulated first-passage distribution; these are scenarios, not clinical forecasts.
17. **Result 3:** Local interaction changes spatial clustering at matched cell count.
18. **Limitations:** β is not estimated, graph is synthetic, OSF data are cross-sectional, and the model omits important biology.
19. **Empirical roadmap:** Inspect OSF TIFFs, validate masks against expert patches, extract centroids, build irregular graphs, test topology, and revisit identifiability.
20. **Conclusion:** One average does not determine one future-risk distribution within this model family.
21. **References:** Clinical context, spatial analysis, CTMC simulation, and public image cohort.

## Key narrative transition

The central transition is not “I built a segmentation model, so now I built another model.” It is:

**Segmentation provides a cell map → the cell map defines neighborhoods → neighborhoods allow a spatial stochastic hypothesis → the CTMC tests whether local dependence can change future low-density risk.**

## Interpretation boundaries

- β is a sensitivity parameter, not estimated from patient data.
- λ₀ is an effective net-loss reference, not a direct apoptosis rate.
- Expected ECD is matched at 60 months, not across the full trajectory.
- 400, 500, and 700 cells/mm² are illustrative scenario boundaries, not graft-failure cutoffs.
- First-passage times are Monte Carlo scenarios, not patient-level clinical forecasts.
- OSF 75KMU is cross-sectional image data; it can support geometry and QA, not individual longitudinal loss timing.
