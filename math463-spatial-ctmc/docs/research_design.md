# Research design: spatial dependence and low-density first-passage risk

## Working title

**Spatially dependent endothelial cell loss and low-density first-passage risk after corneal transplantation**

## Primary question

After matching expected ECD at the 60-month observation endpoint, how does local dependence between cell-loss events alter the subsequent distribution of time to a low-density boundary?

## Hypothesis

A model with local dependence can produce a different distribution of low-density first-passage times from an independent-loss model, even when both are calibrated to the same mean ECD at the 60-month follow-up endpoint. The direction and magnitude of this difference are model-dependent and must be measured, not assumed.

## Mathematical model

Let G=(V,E) be a fixed degree-six graph of endothelial-cell neighborhoods. Cell i has state X_i(t) in {0,1}, where 1 denotes alive. Define

q_i(t) = (1/6) Σ_{j~i} (1 - X_j(t)).

The loss transition for cell i has intensity

h_i(X(t)) = X_i(t) λ₀ exp(β q_i(t)).

The generator is

L f(x) = Σ_i x_i λ₀ exp(β q_i(x)) [f(x^(i)) - f(x)],

where x^(i) changes cell i from alive to lost. The total event intensity is H(x)=Σ_i h_i(x). Gillespie simulation draws the next waiting time from Exp(H(x)) and chooses the cell to lose with probability h_i(x)/H(x).

For β=0, cells lose independently with exponential hazard λ₀, and

N(t) ~ Binomial(N₀, (1-f) exp(-λ₀t)).

Thus E[N(t)] = N₀(1-f) exp(-λ₀t), and Var[N(t)] = N₀ p(t)(1-p(t)).

Conditional on m surviving cells immediately after surgery, the mean time to reach n_c survivors in the independent model is

E[τ_n_c | N(0)=m] = (1/λ₀) Σ_{k=n_c+1}^{m} 1/k.

For β ≠ 0, the total hazard depends on spatial configuration, and first-passage distributions are estimated by Monte Carlo simulation.

## Parameterization and units

Starting reference values are drawn from the uploaded 2026 Chuter et al. preprint: donor ECD 2,664.7 cells/mm², early postoperative loss fraction 0.211, and net long-term ECD-loss rate 0.0064 month⁻¹ (reported 95% interval 0.0053–0.0076). Because the reduced model omits proliferation and guttae formation, 0.0064 month⁻¹ is treated as an effective net-loss hazard, not a separately identified cell-death rate.

The spatial coefficient β is varied over negative and positive values as competing local-dampening versus local-amplification hypotheses. It is not estimated from aggregate ECD; spatial dependence is not identifiable from a one-dimensional mean-density trajectory alone.

## Primary outcomes

- Mean and variance of ECD over time.
- First-passage time to 700, 500, and 400 cells/mm².
- Probability of crossing each boundary by 5, 10, 15, and 30 years.
- Dead-dead edge ratio and largest connected dead component in simulated loss states at matched global density.
- Change in long-horizon first-passage distribution after matching mean ECD at 60 months.

## Interpretation of thresholds

The 400–700 cells/mm² range is used as a low-density boundary for scenario analysis, not a deterministic graft-failure threshold. Lass et al. (2010) reported that some grafts remained clear with ECD below 500 cells/mm², so threshold crossing must not be equated with clinical failure.

## Novelty positioning

A 2026 mechanistic digital-twin preprint already implements an off-lattice corneal endothelial agent-based model with independent long-term cell loss and a spatially varying radial intervention field. A November 2026 GEOCEM doctoral research program also proposes spatiotemporal stochastic geometry for the human corneal endothelium. Therefore, the project should not claim to be the first spatial stochastic endothelial model. Its narrower target is a risk-focused comparison of independent versus locally dependent loss and the effect on first-passage distributions, including mean-matched comparisons.

## Data plan

Phase 1 uses published aggregate parameters to build and verify the mathematical simulator. The primary public spatial source is OSF 75KMU: the associated papers describe 90 in-vivo images from 66 patients, 271 expert-labelled patches, and 1,719 unlabelled patches. The full images are two-channel TIFFs; the related acquisition paper reports a 0.25 × 0.5 mm field of view. TIFF channel/page structure, expert-patch file layout, actual segmented ROI, and physical calibration must be verified before extracting cell centroids or converting to cells/mm². The initial CellCount segmentation can misclassify guttae, so expert-labelled patches are required for QA.

The OSF cohort is cross-sectional and does not contain longitudinal individual cell-loss events. It can provide real cell geometry, image-level morphometry, and healthy-versus-dystrophic comparisons, but cannot identify β or validate individual time-to-threshold predictions. Public CPTS/CDS ECD tables may still be useful for aggregate calibration/validation if their data-use terms and downloadable files are obtained.

A separate 160-image GitHub semantic-mask corpus is retained as a secondary smoke-test dataset, not as the primary scientific cohort.

## Limitations

- Fixed graph topology; no movement, proliferation, or tissue relaxation.
- β is hypothetical and not identified from ECD alone.
- Hexagonal periodic graph is an idealization.
- Long-horizon threshold projections exceed the short clinical calibration horizon and are scenario analyses.
- Density alone is an imperfect proxy for endothelial function and clinical graft clarity.