# Assumptions and current limitations

## Assumptions currently used

1. The project focuses on post-keratoplasty corneal endothelial cell loss.
2. The 2026 Chuter et al. preprint supplies reference values: 2,664.7 cells/mm² baseline donor ECD, 0.211 early postoperative loss fraction, and 0.0064 month⁻¹ net long-term ECD-loss rate (95% interval 0.0053–0.0076).
3. A cell is represented by one node on a fixed degree-six hexagonal graph.
4. Long-term cell loss is irreversible in the reduced model.
5. Neighbor effects are phenomenological; positive β amplifies the hazard near vacancies, while negative β dampens it as a simplified compensation hypothesis.
6. Thresholds 400, 500, and 700 cells/mm² are scenario boundaries, not exact clinical failure rules.

## Current limitations

- No patient-level CPTS/CDS records have been imported.
- No real endothelial image centroids have yet been used to construct adjacency graphs; the public source is selected but raw TIFFs have not been imported.
- The interaction parameter β is not empirically estimated.
- The model omits cell migration, proliferation, mechanical rearrangement, guttae, rejection, and other clinical causes of graft failure.
- The fixed hexagonal graph is a first approximation and should be replaced or stress-tested with irregular Voronoi/Delaunay graphs.
- First-passage estimates over decades extrapolate beyond the available calibration follow-up and must be labelled accordingly.
- The code has not been independently validated against an external implementation or raw clinical cohort.

## Public image data boundary

The primary source is the OSF 75KMU cohort: 90 in-vivo images from 66 patients, 271 expert-labelled patches, and 1,719 unlabelled patches. The full images are two-channel TIFFs with an initial CellCount segmentation, which may misclassify guttae. The related acquisition paper reports a 0.25 × 0.5 mm field of view, but the actual ROI and image calibration must be verified before converting counts into cells/mm². The cohort is cross-sectional, not longitudinal; it cannot identify β or individual cell-loss timing.

The OSF project-specific license metadata has not been independently confirmed, so raw files are not redistributed. The separate 160-image GitHub semantic-mask repository is retained as a secondary pipeline smoke-test source; its patient/acquisition provenance and data-specific license scope are less clearly documented.

## Interpretation guardrails

- β is a sensitivity parameter, not estimated from patient data.
- λ₀ is an effective net-loss reference, not a direct apoptosis rate.
- The expected ECD is matched at 60 months, not across the full trajectory.
- The 400–700 cells/mm² values are illustrative boundaries, not graft-failure cutoffs.
- Long-horizon first-passage times are simulation scenarios, not clinical forecasts.