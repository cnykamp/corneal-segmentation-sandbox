# MATH 463 research handoff — 12 December 2026

## Project identity

This handoff is for the **corneal endothelial-cell-loss / MATH 463 project**, not the separate network-credit-contagion SIAM project.

Working research identity:

> First-passage non-identifiability under full-trajectory mean matching in interacting pure-death systems on finite graphs.

The project is a probability / stochastic-processes study motivated by corneal endothelial loss. It is not a clinically validated digital twin and does not estimate patient-specific neighbor feedback.

## Repository state

- Repository: `cnykamp/corneal-segmentation-sandbox`
- Local project: `~/Projects/corneal-segmentation-sandbox/math463-spatial-ctmc`
- Branch: `research/full-trajectory-mean-match-2026-12-12`
- Latest pushed commit at handoff: `8889e49` — Add current research handoff checkpoint.
- Previous literature-positioning update: `cce04d9` — Expand corneal model literature positioning.
- Remote branch was confirmed to match the pushed commit.
- Local working tree still contains uncommitted code, data manifests, and results; do not overwrite or discard them.

The latest literature-positioning audit was committed and pushed separately. Other local changes remain uncommitted.

## Mathematical model

For a finite simple undirected graph \(G=(V,E)\), let \(X_i=1\) denote a surviving cell and define the fraction of lost neighbors by

\[
q_i(x)=\frac{1}{d_i}\sum_{j\sim i}(1-x_j),
\]

with \(q_i=0\) for isolated vertices. In operational time, the pure-death generator is

\[
\mathcal L_\beta f(x)=
\sum_i x_i e^{\beta q_i(x)}
[f(x-e_i)-f(x)].
\]

For each \(\beta\), a deterministic inverse-mean clock \(\theta_\beta\) is selected so that

\[
\mathbb E[N(X(\theta_\beta(t)))]=m_0e^{-\mu t}.
\]

The interacting and independent processes therefore have the same entire expected survivor-count trajectory. The central question is what this does not identify about count distributions and threshold first-passage laws.

Reference scenario: 600-cell patch; early postoperative loss fraction \(f=0.211\); reference net ECD-loss rate \(\mu=0.0064\) month\(^{-1}\); threshold densities 700, 500, and 400 cells/mm². These reference values are taken from Chuter et al. (2026), not estimated from OSF 75KMU.

## Mathematical results

### Established and committed

1. **Full-trajectory mean matching.** The inverse-mean clock exists uniquely for the finite pure-death process and matches the full mean curve.
2. **Exact two-node witness.** An exact finite-graph example separates first-passage distributions despite matched means.
3. **Theorem A: graph-uniform factorial-moment hierarchy.** For every finite graph, real \(\beta\), and initial law with positive expected count:
   \[
   F_k'(t)=-k\mu R_k(t)F_k(t),\qquad
   e^{-|\beta|}\le R_k(t)\le e^{|\beta|}.
   \]
   This gives all-order falling-factorial moment bounds.
4. **Theorem B: association and endpoint polarization.** For \(\beta\ge0\), independent Bernoulli initial survival and a vertex-transitive graph imply variance, all-dead, and all-alive endpoint comparisons with the homogeneous binomial benchmark.
5. **General convex-order corollary.** For any finite graph and independent (possibly heterogeneous) Bernoulli initial survival, the interacting survivor count dominates the independent Poisson-binomial count with the same site marginals in convex order. This gives expected-shortfall and upper stop-loss inequalities and an integrated first-passage CDF inequality. It does not order each intermediate-threshold CDF.
6. **Exact six-cycle counterexample.** An intermediate-threshold CDF difference changes sign over time; this prevents a false pointwise-ordering claim.

Theorem A is self-contained but its novelty relative to general moment-bound literature is not yet fully established. Theorem B uses classical Harris association and Christofides–Vaggelatou supermodular-order results; the candidate contribution is the model-specific attractiveness verification and first-passage consequences.

## Computational validation

- Automated tests: **34/34 passed** on the current local tree.
- Exact finite-state theorem audit: passed. Six graph families, including a 3×3 periodic hexagonal/triangular torus; beta values \(-1,0,0.75,1.5\); calendar times 0, 1, 60, 180, 360 months. The audit checks mean matching, all factorial-moment bounds, association, convex-order stop-loss inequalities, endpoint inequalities, and records all threshold CDF differences.
- The exact-state audit is an implementation check, not a substitute for proof review.
- The legacy `scripts/audit_manuscript.py` and `scripts/audit_unique_seed_replay.py` still audit the earlier two-slot experiment and must be updated before they can certify the new analysis.

## Eight-slot nested calibration/validation experiment

The newer experiment is present locally but has not yet been integrated into the report or committed.

- 8 preallocated experiment slots.
- 2,500 calibration trajectories per nonzero beta per slot.
- 5,000 validation trajectories per beta per slot.
- 6 beta values: \(-1,-0.5,0,0.5,1,1.5\).
- 3 first-passage thresholds: 700, 500, 400 cells/mm².
- Total: 340,000 trajectories (100,000 calibration + 240,000 validation).
- 680,000 globally unique RNG seed values.
- Seed-plan master: `2026121501`.
- Seed-plan SHA-256: `4bad0822283eba4305be5911037182bfd4d03c4841ef4284ee0edb8c22cd5277`.
- 500 hierarchical bootstrap replicates in each of combined, calibration-only, and validation-only modes.
- Every bootstrap draw resamples run slots and whole trajectories; calibration resamples recompute initial-count normalization and the inverse-mean clock.
- Input-file hashes and the reconstructed seed-plan digest were checked against all eight slots.

At 500 cells/mm² and \(\beta=1.5\):
- independent benchmark p10–p90 width: 34.001 months;
- interacting p10–p90 width: 47.995 months;
- width ratio: 1.4116;
- combined hierarchical-bootstrap 95% interval for the ratio: [1.3891, 1.4352];
- excess width: 13.994 months, interval [13.324, 14.678].

At all three thresholds, all nonzero-beta combined-bootstrap width-ratio intervals exclude one. Median first-passage times remain close across beta values, consistent with the mean-matching design.

Across the 2,928 mean-validation rows, the largest absolute mean error is 0.8873 cells. The largest absolute standardized error is 3.489 combined standard errors; this is one maximum over thousands of comparisons, not evidence that every residual is within three standard errors.

**Important statistical caveat:** the eight slots are partitions of one globally unique seed plan generated from a shared master. The seed values are collision-free, but the slots are not independent master-seed replications in the strictest sense. For a final paper, consider a 16–20-slot design using independent child streams (e.g. NumPy SeedSequence spawning), with a predeclared allocation and uniqueness audit. Eight clusters are also a small number for a cluster bootstrap. The current bootstrap is a substantial improvement, but should not be described as the final word on Monte Carlo uncertainty.

The current bootstrap run uses only \(\mu=0.0064\). Since \(\mu\) enters the matched calendar clock as a common time-scale factor, sensitivity over 0.0053–0.0076 month\(^{-1}\) can be derived by exact rescaling; the width ratios are invariant under this rescaling. This should be stated and checked in the final analysis.

## Graph-family robustness experiment

Committed exploratory experiment:
- 4 connected 600-node graph families: regular hexagonal lattice, degree-preserving rewiring, grade-2-like Voronoi/Delaunay, clustered grade-5-like Voronoi/Delaunay.
- All have mean degree six.
- 400 calibration trajectories per nonzero beta and 800 validation trajectories per graph-beta pair.
- 1,000 validation-only bootstrap replicates; calibration clocks held fixed.

At 500 cells/mm², p10–p90 width ratios for beta 1.5 versus beta 0:
- regular lattice: 1.448;
- rewired degree-six: 1.377;
- grade-2-like Voronoi: 1.430;
- clustered grade-5-like Voronoi: 1.341.

All four conditional validation-bootstrap intervals exclude one. Most graph-family comparisons include one. The Voronoi graphs match only the scalar fraction of degree-six cells; they are synthetic stress tests, not patient-reconstructed geometries.

## OSF 75KMU morphology analysis

Present locally, not yet committed:
- Source: OSF 75KMU, linked to Prada et al., *Cornea* (2024).
- 1,352 image rows; 337 eye-region records; 76 eyes; 41 pseudonymous patient codes.
- 2,000 patient-clustered bootstrap replicates.
- Central-region patient-clustered Spearman estimates: ECD −0.621, HEX −0.637, CV +0.619, GAR +0.729.
- In the multivariable mixed model, GAR remained associated with grade; ECD, HEX, and CV did not independently remain significant.
- Central AI-derived ECD mean 1,304 versus microscope density mean 2,172 cells/mm²; mean difference −868, 95% interval [−1,006, −727]. Do not treat these measurements as interchangeable.

The OSF deposit contains regional CSV summaries, not raw images or cell-centroid coordinates. It is cross-sectional FECD morphometry, not longitudinal post-keratoplasty follow-up. It can inform morphology context and synthetic graph stress tests, but cannot estimate \(\beta\) or validate temporal first-passage risk.

## Literature positioning

The updated `theory/literature_positioning.md` is pushed in commit `cce04d9`.

Important precedents:
- Blumenthal–Getoor–McKean (1962): time changes and hitting distributions.
- Harris (1977), Liggett (2006): attractiveness and association.
- Christofides–Vaggelatou (2004): association to supermodular/convex order.
- Barzel–Biham (2011), Rathinam (2015): factorial-moment / moment-growth methods.
- Rannou (2015/2016): spatial endothelial mosaic tessellations and morphometry.
- Thuret et al. (2021): Voronoi birth/death simulation of human corneal endothelial cells.
- Chuter et al. (2026) preprint: clinically calibrated off-lattice endothelial digital twin with independent Bernoulli cell loss, migration, proliferation, guttae, and patient-level forecasting.
- GEOCEM (2026) doctoral programme: planned spatiotemporal stochastic geometry of the human endothelium.
- Ham et al. (2024): first-passage timing in stochastic cellular systems.
- Strinkovsky et al. (2021): spatial stochastic corneal **epithelium**, not endothelium.

Do not claim the first spatial stochastic endothelial model, a new general Markov time-change theorem, or clinical validation. The defensible candidate contribution is the local-neighbor pure-death CTMC analysis under exact full-trajectory mean matching.

## Current uncommitted local changes

At handoff, these remain uncommitted:
- Modified: `data/public_dataset_card.md`, `requirements.txt`, `scripts/run_full_trajectory_mean_matching.py`, `src/corneal_ctmc/seed_plan.py`, `tests/test_seed_plan.py`.
- Untracked: `.gitignore`, `data/manifests/osf_75kmu_analysis_manifest.json`, `results/osf_75kmu_geometry/`, `results/uncertainty_nested_bootstrap/aggregate/`, `scripts/analyze_osf_morphometry.py`, `scripts/run_nested_uncertainty_bootstrap.py`.
- The eight raw run folders under `results/uncertainty_nested_bootstrap/runs/` are currently ignored by `.gitignore`; each is about 4.4 MB (roughly 35 MB total). Decide whether to include these compact bootstrap inputs in Git for reproducibility.
- `data/raw/` is intentionally ignored; preserve raw source data outside Git and commit the source manifest / hashes / retrieval instructions.

Do not use `git add .` until each local change has been reviewed. Stage explicit paths.

## Manuscript state and priority plan

The current `docs/math463_research_report.tex` is a six-page custom two-column draft with four figures and six references. It predates the eight-slot nested bootstrap, the full theorem family, graph-family results, and the OSF analysis. It still reports older two-slot Monte Carlo results and older test counts. It is not the latest complete research state.

The MATH 463 course report is due 21 December 2026 at 6 PM; minimum 4.5 pages; PNAS research-report two-column format; no Significance Statement; code is not submitted. Keep this deliverable distinct from a fuller journal manuscript.

### Immediate next steps

1. **Freeze and audit the current eight-slot analysis.** Extend the audit scripts to validate all eight slot metadata, seed-plan hash, uniqueness, bootstrap-input hashes, mean-match residuals, bootstrap summaries, and the exact number of calibration/validation trajectories. Add tests for the nested-bootstrap and OSF scripts.
2. **Strengthen the uncertainty design.** Consider 16–20 independent SeedSequence child streams with the same total trajectory budget; increase final bootstrap repetitions to at least 2,000; report the exact \(\mu\)-rescaling sensitivity.
3. **Integrate results into the manuscript.** Replace stale two-slot figures/tables, add Theorems A/B and the integrated first-passage inequality, incorporate graph-family and OSF context, and explicitly state limitations.
4. **Run an independent blind proof review.** Ask reviewers to re-derive Theorem A, verify the attractiveness condition and Harris application, check the Christofides–Vaggelatou convex-order step, verify the integrated first-passage identity, and challenge every assumption and edge case.
5. **Complete novelty review.** Read the complete Rannou thesis and Thuret contribution; inspect the Chuter supplement and any released code; search for closer mean-matched first-passage results and sharper moment bounds.
6. **Prepare two outputs.** A concise course-compliant MATH 463 report, and a separate publication manuscript with full theorem proofs, literature comparison, reproducibility artifacts, and supplementary material.
7. **Only then finalize layout and submission positioning.** Migrate to the required PNAS research-report style, complete references and AI-use disclosure, and conduct a page-by-page visual audit.

## Verification cautions

- 34/34 tests passed locally, but tests do not certify scientific novelty.
- The exact finite-state theorem audit passed, but it does not replace an independent proof review.
- The legacy manuscript audit still targets the old two-slot output and must be updated.
- The current report is stale relative to the latest local research results.
- The nested bootstrap is conditional on the model and chosen parameters; it is not a clinical population confidence interval.
- The beta parameter remains a sensitivity parameter, not an empirically estimated biological effect.
