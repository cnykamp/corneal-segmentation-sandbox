# Literature positioning: first-passage risk under full-trajectory mean matching

**Updated:** 12 December 2026
**Status:** targeted literature audit with direct inspection of key full texts; not a systematic review.
**Purpose:** set defensible novelty claims before manuscript integration.

## 1. Recommended research identity

The most defensible identity is a probability / stochastic-processes paper motivated by corneal endothelial cell loss:

> **First-passage non-identifiability under full-trajectory mean matching in interacting pure-death systems on finite graphs.**

The paper studies a finite-graph pure-death CTMC with local loss intensity
\[
c_i(\eta)=\eta_i\exp\{\beta q_i(\eta)\},
\]
where \(q_i\) is the fraction of lost neighbours. A deterministic inverse-mean clock forces the interacting process to share the complete expected survivor-count trajectory of an independent reference. The question is what this first-moment constraint does—and does not—identify about higher-order count statistics and threshold-hitting distributions.

Do **not** identify the project as the first spatial stochastic model of the corneal endothelium, a new general theory of Markov time changes, or a clinically validated digital twin.

## 2. Mathematical precedents and claim discipline

| Precedent | Established result | Relation to this project | Claim discipline |
|---|---|---|---|
| Blumenthal, Getoor & McKean (1962) | General relationship between Markov processes and continuous time changes under matching hitting-distribution conditions. | Time changes are classical. Our clock instead inverts one scalar population mean; it does not equate transition functions or hitting laws. | The inverse-mean clock is a model-specific construction, not a new general time-change principle. |
| Glover (1983) | Generalizes time-change equivalence results for processes with identical hitting probabilities. | Reinforces the classical status of time-change methods. | Cite in the mathematical background if the time-change literature is discussed. |
| Davis & Pistorius (2015) | Solves a randomized/inverse first-passage problem for Lévy processes by choosing an initial law and time change to achieve a target first-passage distribution. | Close methodological neighbor, but solves the inverse FPT problem; we match a population mean and study the resulting FPT differences. | Explain the difference in the objective, not merely the process class. |
| Harris (1977); Liggett (2006) | Attractive Markov processes / spin systems preserve association under suitable hypotheses. | Supplies the classical dependence-preservation tool for \(\beta\geq0\). | Association preservation is not new. Verify the death-rate attractiveness convention explicitly. |
| Christofides & Vaggelatou (2004) | A positively associated vector dominates its independent marginal duplicate in supermodular order; the corresponding sum comparison is in convex order. | Converts association for this process into Poisson-binomial convex-order, expected-shortfall, and integrated first-passage inequalities. | The stochastic-order theorem is classical; the generator-specific application and consequences are the candidate contribution. |
| Barzel & Biham (2011); Rathinam (2015) | Binomial/factorial-moment equations and moment-growth bounds for stochastic reaction / Markov systems. | Establishes that factorial-moment methods and moment bounds are standard. | Theorem A's candidate contribution is its exact graph-local hazard representation and graph-uniform all-order bounds under inverse-mean matching—not the use of factorial moments itself. |
| Schapira & Valesin (2017) | Extinction-time analysis for contact processes on finite general graphs. | Adjacent interacting-particle-system and extinction-time literature; their process has births/infections and a different asymptotic focus. | Cite as adjacent graph-process work, not as a direct model match. |
| Ham et al. (2024) | Shows that stochastic noise can materially change first-passage timing in cellular / molecular systems, even where deterministic mean trajectories are informative. | Establishes first-passage analysis as an active cellular-stochasticity topic. It does not study this graph-local pure-death model under exact full-mean matching. | Do not claim that first-passage analysis in cellular systems is new. |

### Theorem-specific positioning

**Theorem A — all-order factorial-moment bounds.** The generator gives
\[
F_k'(t)=-k\mu R_k(t)F_k(t),\qquad
e^{-|\beta|}\leq R_k(t)\leq e^{|\beta|}.
\]
This is valid for every finite graph, every real \(\beta\), and every initial law with positive expected survivor count. It provides a graph-uniform hierarchy for the higher factorial moments left unconstrained by matching \(F_1\).

The calculation is elementary once the generator is written down. The paper should emphasize the exact effective-rate representation, the all-order graph-uniform bounds, and any genuinely useful first-passage consequence—not oversell the algebra as a new general moment method. A deeper search for sharper graph-structural bounds remains necessary.

**Theorem B — association, convex order, and endpoint events.** For \(\beta\geq0\), the death-rate monotonicity condition makes the finite-state process attractive. Starting from independent Bernoulli survival indicators, Harris's theorem gives association. Christofides–Vaggelatou then supplies the supermodular / convex-order comparison with the independent Poisson-binomial count having the same site marginals. This yields expected-shortfall and stop-loss inequalities and, by summing lower-threshold indicators, an integrated first-passage CDF inequality.

On vertex-transitive graphs with iid initial survival, the independent marginal benchmark is homogeneous binomial. The theorem does **not** order individual intermediate-threshold CDFs, and it does not extend by this argument to \(\beta<0\). The exact six-cycle sign change is an important guardrail, not an inconvenience to hide.

## 3. Closest corneal endothelial precedents

### 3.1 Clinical ECD trajectory models

- **Bates, Hiorns & Cheng (1992), British Journal of Ophthalmology.** Models long-term endothelial cell-density changes after cataract surgery and penetrating keratoplasty with exponential decay toward an asymptote. This is an early phenomenological trajectory model.
- **Armitage, Dick & Bourne (2003), Investigative Ophthalmology & Visual Science.** Uses a biexponential decay model to describe age-related and postsurgical endothelial cell loss and graft survival.
- **Riddlesworth et al. (2014), IOVS.** Fits longitudinal post-keratoplasty ECD trajectories and models selective dropout from graft failure.
- **Viola et al. (2024), Journal of Clinical Medicine.** Develops a biexponential ECD-decay model for preloaded DMEK in FECD, separating early and later postoperative phases.
- **Chuter et al. (2026), Research Square preprint.** A direct and substantially more clinically detailed competitor; see Section 4.

These models establish that postoperative ECD trajectories, early/late loss phases, and graft-related density thresholds are not new topics. The present project differs by studying a local-dependence CTMC and the distribution of first-passage times under exact population-mean matching.

### 3.2 Spatial and stochastic endothelial models

- **Rannou et al. (2015), Proceedings of SPIE.** Characterizes manually segmented corneal endothelial mosaics using spatial point-process and morphometric statistics, and compares them with tessellations simulated from Gaussian random fields.
- **Rannou (2016), doctoral thesis.** *Tessellations à base de champs aléatoires gaussiens. Application à la modélisation spatiale et temporelle de l'endothélium cornéen humain.* Develops random tessellation models based on Gaussian random fields and analyzes 500 specular images from 50 subjects aged 4–95. It is a direct precedent for spatial/temporal endothelial morphology modelling, but its focus is mosaic geometry, morphometry, and corneal-age estimation—not a graph CTMC with neighbor-dependent death hazards or first-passage risk.
- **Thuret et al. (2021), ECSIA conference contribution.** *Birth and death simulation of human corneal endothelium cells.* Uses centered Voronoi tessellations, cycles of cell death/birth, and cell-centering steps to study endothelial mosaic reorganization. This is a direct endothelial birth/death simulation precedent. It does not present the present mean-matched first-passage question or the graph-local CTMC theorems.
- **Díaz et al. (2001), Statistics in Medicine.** Uses spatial point processes to test abnormality in the spatial arrangement of corneal endothelial cells.
- **GEOCEM (2026), [doctoral research-program description](https://emploi.abg.asso.fr/fr/candidatOffres/show/id_offre/141044/job/geocem-spatio-temporal-stochastic-modelling-of-the-human-corneal-endothelium).** The proposed project at École des Mines de Saint-Étienne targets spatiotemporal stochastic geometry of the human endothelium, with Voronoi-type geometry, Gaussian random fields, central cell death, peripheral birth, FECD/guttae dynamics, and inference from clinical images. This is an advertised research programme with a planned 2027 start, not a completed peer-reviewed result. It is evidence of an emerging research direction and a reason to avoid broad “first spatiotemporal stochastic model” claims.
- **Strinkovsky et al. (2021), eLife.** Models spatially correlated cell replication and removal in the corneal **epithelium**. It is relevant tissue-level spatial stochastic modelling, but the epithelium is anatomically and biologically distinct from the endothelial monolayer after keratoplasty.

### 3.3 Morphometry and clinical significance

- **Benetz et al. (2013), JAMA Ophthalmology.** Evaluates endothelial morphometric measures as predictors of graft failure.
- **Prada et al. (2024), Cornea; OSF 75KMU.** Reports AI-derived endothelial morphometric parameters in FECD, including ECD, hexagonality, cell-area variation, and guttae-area measures. The public OSF deposit used here contains regional summary CSVs; it does not provide cell-centroid coordinates or longitudinal post-keratoplasty trajectories.
- The current OSF analysis is therefore evidence that endothelial morphology varies with disease grade and a basis for morphology-informed synthetic graph stress tests. It does not identify the temporal interaction parameter \(\beta\), establish neighbor-dependent loss in patients, or validate patient-specific first-passage probabilities.

## 4. Direct competitor: Chuter et al. (2026)

**Source:** Chuter, B. et al., *A mechanistic digital twin of the corneal endothelium separates early postoperative and long-term endothelial cell loss after keratoplasty*, Research Square, posted 13 November 2026, DOI [10.21203/rs.3.rs-11570113/v1](https://doi.org/10.21203/rs.3.rs-11570113/v1). The authors' [lab page](https://chuterlab.com/) lists the work as submitted to *npj Systems Biology and Applications*; it is still a preprint, not a peer-reviewed publication.

It is the closest current clinical/mechanistic comparator:
- off-lattice center-dynamics agent-based monolayer;
- CPTS calibration (995 subjects) and CDS testing (469 subjects);
- one-time early postoperative loss and per-cell loss, migration, proliferation, and guttae processes;
- ECD identifies an early loss fraction near 0.211 and a net long-term ECD-loss rate near 0.0064 month\(^{-1}\), with a reported 95% interval 0.0053–0.0076;
- long-term per-cell loss events are drawn independently (Bernoulli) for live cells; the inspected rule does not use a neighbor-vacancy-dependent death intensity;
- substantial work on identifiability, held-out forecasting, conformal uncertainty, image-to-ECD, and bounded in-silico ROCK-inhibitor counterfactuals.

**Relationship to our project.** Our reference values \(f=0.211\) and \(\mu=0.0064\) are taken from this recent clinical modelling literature, not independently estimated from OSF 75KMU. We replace the independent per-cell death rule with a hypothetical graph-local hazard \(\exp(\beta q_i)\), then choose a deterministic interaction-specific clock to match the complete reference mean trajectory. The target is the resulting first-passage law and its mathematical bounds—not a more detailed clinical digital twin.

**Claim discipline.** Chuter et al. are more biologically detailed, clinically calibrated, and externally tested than this reduced CTMC. We should not claim clinical superiority, parameter identification of \(\beta\), or patient-level predictive validity. Our defensible distinction is the controlled mathematical study of what local dependence can change in first-passage risk after the full expected count trajectory has been fixed.

## 5. Novelty claim matrix

| Candidate claim | Status | Safe formulation |
|---|---|---|
| A deterministic inverse-mean clock matches the entire expected count trajectory. | Construction is elementary and time changes are classical. | “We construct an interaction-specific deterministic clock that enforces full-trajectory mean matching.” |
| Matching the full mean does not identify first-passage distributions. | Exact two-node witness is established; broader novelty still requires further search. | “We exhibit an exact finite-graph counterexample and quantify the resulting separation.” |
| Graph-uniform all-order factorial-moment bounds. | Self-contained proof; novelty relative to moment-equation literature not yet established. | “We derive a graph-uniform effective-rate identity and bounds for every falling-factorial moment.” |
| Association and convex-order risk inequalities. | Depends on classical Harris and Christofides–Vaggelatou results. | “We verify attractiveness for this generator and derive model-specific Poisson-binomial/binomial risk consequences.” |
| Integrated first-passage CDF inequality. | Exact corollary of convex order and the monotone-count identity; candidate application contribution. | State the integrated inequality, and explicitly disclaim pointwise intermediate-CDF ordering. |
| Effect persists across four graph families. | Supported by exploratory simulation and conditional validation bootstrap. | “The qualitative dispersion effect persists across the four tested synthetic graph families.” |
| Biological local feedback is present in human grafts. | Not established. | Do not claim. \(\beta\) remains a sensitivity parameter. |
| First spatial / stochastic corneal endothelial model. | False or indefensible given Rannou, Thuret, and the GEOCEM programme. | Do not claim. |

## 6. Current evidence and limits

1. Exact finite-state checks cover six graph families from 6 to 9 vertices, including 64- and 512-state generators, four beta values, and five calendar times. These verify implementation-level identities and inequalities; they do not replace the analytic proofs.
2. The 600-cell graph-family study tests a regular hexagonal torus, a degree-preserving rewiring, and two synthetic Voronoi/Delaunay graphs matched only on the scalar fraction of degree-six vertices. These are morphology-informed synthetic graphs, not patient-reconstructed graphs.
3. The newer eight-slot experiment has 100,000 calibration and 240,000 validation trajectories, with 680,000 globally unique RNG seed values and a hierarchical calibration/validation bootstrap. Its intervals are conditional on the model, graph, early-loss fraction, beta values, and reference-rate choice; they are not clinical population intervals.
4. The OSF 75KMU analysis is cross-sectional FECD morphometry, not longitudinal post-keratoplasty follow-up. It cannot estimate beta or temporal hazards.
5. The manuscript still needs to integrate the newer theorems, graph-family experiment, nested bootstrap, and OSF results. The current report text predates these additions and must not be described as the latest complete research state.

## 7. Recommended manuscript structure

1. **Introduction:** mean ECD trajectories and threshold risk; why a mean curve may be insufficient.
2. **Model:** finite graph pure-death CTMC, local loss hazard, initial postoperative loss, and deterministic inverse-mean clock.
3. **Main theorem I:** full-trajectory mean matching and the exact two-node first-passage witness.
4. **Main theorem II:** all-order factorial-moment identity and graph-uniform bounds.
5. **Main theorem III:** attractiveness, association, convex-order comparison, and integrated first-passage inequality; state the assumptions prominently.
6. **Exact finite-state verification:** small graphs, including the interior-threshold sign-change counterexample.
7. **Simulation study:** 600-cell full-trajectory experiment, graph-family robustness, and nested uncertainty analysis.
8. **Empirical morphology context:** OSF 75KMU results, strictly as geometry/disease context rather than beta calibration.
9. **Discussion:** mathematical implications, relation to Chuter et al., limitations, and what longitudinal cell-level data would be needed.

The course report may need a shorter subset of this structure to meet the assignment and deadline. The publication manuscript should carry the full theorem and reproducibility package.

## 8. Remaining literature work

1. Search for sharper results on extinction / threshold laws in attractive finite-graph death processes and on factorial-moment bounds specific to interacting pure-death systems.
2. Check whether any recent preprint directly studies first-passage non-identifiability under deterministic full-mean matching.
3. Read the complete Chuter supplement and compare its model assumptions and released code where available.
4. Check the full Rannou thesis and Thuret conference contribution for any time-evolution or stochastic transition details not captured in the abstracts.
5. Ask an independent probability researcher to judge whether the graph-uniform factorial-moment theorem and integrated first-passage inequality are publishable increments over their classical ingredients.

## References

1. Bates, A. K., Hiorns, R. W., & Cheng, H. (1992). Modelling of changes in the corneal endothelium after cataract surgery and penetrating keratoplasty. *British Journal of Ophthalmology*, 76(1), 32–35. [PMC full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC504145/).
2. Armitage, W. J., Dick, A. D., & Bourne, W. M. (2003). Predicting endothelial cell loss and long-term corneal graft survival. *Investigative Ophthalmology & Visual Science*, 44(8), 3326. [DOI](https://doi.org/10.1167/iovs.02-1255).
3. Díaz, M. E., Ayala, G., Quesada, S., & Martínez-Costa, L. (2001). Testing abnormality in the spatial arrangement of cells in the corneal endothelium using spatial point processes. *Statistics in Medicine*, 20, 3429–3439. [DOI](https://doi.org/10.1002/sim.931).
4. Rannou, K., Gavet, Y., & Pinoli, J.-C. (2015). Characterization of the corneal endothelial mosaic and comparison with simulated tessellations modeled with Gaussian random fields. *Proceedings of SPIE*. [DOI](https://doi.org/10.1117/12.2182828).
5. Rannou, K. (2016). *Tessellations à base de champs aléatoires gaussiens. Application à la modélisation spatiale et temporelle de l'endothélium cornéen humain.* Doctoral thesis. [Record](https://doi.org/10.70675/ffbee01fz6cd6z4cf0zb51cz7a229c2778dc).
6. Thuret, G., He, Z., Vaitinadapoulle, H., et al. (2021). Birth and death simulation of human corneal endothelium cells. ECSIA 2021 conference contribution. [HAL record](https://hal.science/emse-03543132v1).
7. Riddlesworth, T. D., Kollman, C., Lass, J. H., et al. (2014). A mathematical model to predict endothelial cell density following penetrating keratoplasty with selective dropout from graft failure. *IOVS*. [DOI](https://doi.org/10.1167/iovs.14-15683).
8. Viola, P., Neri, E., Occhipinti, T., et al. (2024). Predicting long-term endothelial cell loss after preloaded DMEK in FECD: a mathematical model. *Journal of Clinical Medicine*, 13(3), 877. [DOI](https://doi.org/10.3390/jcm13030877).
9. Benetz, B. A., Lass, J. H., Gal, R. L., et al. (2013). Endothelial morphometric measures to predict endothelial graft failure after penetrating keratoplasty. *JAMA Ophthalmology*, 131, 601–608. [DOI](https://doi.org/10.1001/jamaophthalmol.2013.1693).
10. Prada, A. M., Quintero, F., Mendoza, K., et al. (2024). Assessing Fuchs corneal endothelial dystrophy using AI-derived morphometric parameters from specular microscopy images. *Cornea*, 43(9), 1080–1087. [DOI](https://doi.org/10.1097/ICO.0000000000003460); [OSF data](https://doi.org/10.17605/OSF.IO/75KMU).
11. Strinkovsky, L., Havkin, E., Shalom-Feuerstein, R., & Savir, Y. (2021). Spatial correlations constrain cellular lifespan and pattern formation in corneal epithelium homeostasis. *eLife*, 10, e56404. [DOI](https://doi.org/10.7554/eLife.56404).
12. Ham, L., Coomer, M. A., Öcal, K., Grima, R., & Stumpf, M. P. H. (2024). A stochastic vs deterministic perspective on the timing of cellular events. *Nature Communications*, 15, 5286. [DOI](https://doi.org/10.1038/s41467-024-49624-z).
13. Chuter, B., Kayarian, F. B., Hassan, S., et al. (2026). A mechanistic digital twin of the corneal endothelium separates early postoperative and long-term endothelial cell loss after keratoplasty. Research Square preprint. [DOI](https://doi.org/10.21203/rs.3.rs-11570113/v1).
14. Harris, T. E. (1977). A correlation inequality for Markov processes in partially ordered state spaces. *The Annals of Probability*, 5(3), 451–454. [DOI](https://doi.org/10.1214/aop/1176995804).
15. Liggett, T. M. (2006). Conditional association and spin systems. *ALEA*, 1, 1–19. [arXiv](https://arxiv.org/abs/math/0507392).
16. Christofides, T. C., & Vaggelatou, E. (2004). A connection between supermodular ordering and positive/negative association. *Journal of Multivariate Analysis*, 88(1), 138–151. [DOI](https://doi.org/10.1016/S0047-259X(03)00064-2).
17. Blumenthal, R. M., Getoor, R. K., & McKean, H. P. (1962). Markov processes with identical hitting distributions. *Illinois Journal of Mathematics*, 6(3), 402–420. [DOI](https://doi.org/10.1215/ijm/1255632501).
18. Glover, J. (1983). Markov processes with identical hitting probabilities. *Transactions of the American Mathematical Society*. [DOI](https://doi.org/10.1090/S0002-9947-1983-0678339-9).
19. Davis, M. H., & Pistorius, M. R. (2015). Explicit solution of an inverse first-passage time problem for Lévy processes and counterparty credit risk. *The Annals of Applied Probability*. [DOI](https://doi.org/10.1214/14-AAP1051).
20. Barzel, B., & Biham, O. (2011). Binomial moment equations for stochastic reaction systems. *Physical Review Letters*, 106, 150602. [DOI](https://doi.org/10.1103/PhysRevLett.106.150602).
21. Rathinam, M. (2015). Moment growth bounds on continuous time Markov processes on non-negative integer lattices. *Quarterly of Applied Mathematics*, 73(2), 347–364. [DOI](https://doi.org/10.1090/S0033-569X-2015-01372-7).
22. Schapira, B., & Valesin, D. (2017). Extinction time of the contact process on general graphs. *Probability Theory and Related Fields*, 169, 871–899. [DOI](https://doi.org/10.1007/s00440-016-0742-0).
23. GEOCEM (2026). Spatio-temporal stochastic modelling of the human corneal endothelium. Doctoral research-program description, École des Mines de Saint-Étienne; posted 23 November 2026. [Project description](https://emploi.abg.asso.fr/fr/candidatOffres/show/id_offre/141044/job/geocem-spatio-temporal-stochastic-modelling-of-the-human-corneal-endothelium).

## Audit trail and sources

The Chuter preprint was read through its Methods sections, including the independent Bernoulli loss rule. The GEOCEM item was inspected as a doctoral-project description, not a paper. The Rannou thesis and Thuret conference record were inspected to distinguish endothelial morphology / birth-death simulation from the present first-passage CTMC question. This update remains a targeted audit, not a systematic review.
