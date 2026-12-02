# Research journey and motivation for the MATH 463 project

## The research question did not start with a Markov chain

The project developed from a practical sequence of cell-measurement problems: measuring cell populations, analyzing corneal endothelial microscopy, and then asking whether a population average leaves out spatial information that could matter for future dynamics. These projects are distinct; they are not one continuous dataset or direct validation of the current stochastic model.

## 1. Stanford Kornberg Lab: quantitative cell-population measurement

**Role and period:** Undergraduate Researcher / Computational Lead, May–August 2025, Stanford School of Medicine Kornberg Lab.

The work involved Sf9 and High Five insect-cell cultures. The project screened 21 additives in duplicate and tested combinations using response-surface experimental design. The research record reports:
- 25% higher peak cell density;
- a 3-percentage-point improvement in viability;
- 30% lower media costs relative to commercial formulations;
- cell counting 70% faster with a CellProfiler pipeline benchmarked against manual counts.

This contributed experience with cell-population measurement, automated counting, experimental design, and the dependence of population summaries on measurement quality.

**Boundary:** this was insect-cell culture research, not corneal endothelial biology. It motivates quantitative cell-population analysis; it is not evidence about corneal cell-loss mechanisms.

## 2. Michigan Medicine × Sling Health: corneal endothelial image analysis

**Role and period:** Machine Learning Lead, Software Team, May 2026–present.

This work moved the measurement problem into corneal endothelial microscopy. The project record reports a benchmark on 1,000 corneal cell images:
- CellProfiler Dice: 0.90;
- U-Net Dice: 0.76;
- automated density and morphology workflow associated with a 60% reduction in analysis time.

Visual review of segmentation overlays also made failure modes concrete: merged neighboring cells, split single cells, missed low-contrast boundaries, false detections around artifacts or guttae, and downstream count or morphology errors.

A separate public-data pilot in the corneal-segmentation sandbox used 12 images (8 development, 4 holdout). On the four holdout images, the fixed baseline had interior Dice 0.448, interior recall 37.9%, and boundary F1 at a two-pixel tolerance of 0.471. This is a separate cohort and evaluation from the 1,000-image team benchmark. The metrics must not be compared directly.

The segmentation work created a measurable cell map, but also exposed uncertainty in boundaries and neighborhood assignments. That raised a downstream question: once a tissue is represented as cells and their neighbors, can the arrangement contain information that an average density does not capture?

## 3. Michigan AI Laboratory: computational validation practices

The user's Michigan AI Laboratory research involves five-modality cognitive-load modeling. The research record reports late-fusion macro-F1 of 0.80 under participant-held-out validation and development of synchronized review, signal-quality-control, and export tooling.

This work is not the biological motivation for the corneal model. It is methodological context: it reinforces held-out validation, data alignment, quality control, and distinguishing model performance from data quality.

## 4. The conceptual transition

The current MATH 463 project takes the corneal imaging problem one level downstream:

1. Image measurement: identify candidate cells and estimate counts, density, and morphology.
2. Spatial representation: represent each cell as a node and neighborhood relations as graph edges.
3. Stochastic dynamics: define a continuous-time Markov chain in which a living cell's loss intensity can depend on the fraction of its neighbors already lost.
4. Risk-focused comparison: compare first-passage-time distributions after matching expected ECD at one 60-month endpoint.

The central question is:

> After matching expected endothelial cell density at 60 months, how does local dependence between cell-loss events alter the distribution of time to a low-density boundary?

The model is a mathematical sensitivity study. The interaction parameter β is varied as a hypothesis parameter; it is not estimated from patient data. The current graph is a synthetic 600-node periodic degree-six lattice, not a graph extracted from patient images.

## 5. Why this is a natural next question

The imaging project asks whether we can reliably measure individual cells. The mathematical project asks what we could learn if we retain the spatial relationships between those cells rather than reducing everything to a single density.

The key intellectual move is: **from measuring cells, to representing neighborhoods, to testing how local dependence could change future population behavior.**

The selected OSF 75KMU image collection is the next empirical source for image-derived geometry and segmentation quality assurance. It is cross-sectional, so it can support realistic spatial graphs and comparisons of spatial organization, but it cannot by itself identify β or validate individual cell-loss timing.

## Presentation wording guardrails

- Describe the Stanford project as insect-cell culture and quantitative cell-population measurement, not corneal research.
- Describe the 1,000-image CellProfiler/U-Net benchmark and the 12-image public pilot as separate evaluations.
- Do not describe β as estimated or biologically established.
- Do not describe synthetic-graph simulation results as patient-level clinical predictions.
- Say the mean ECD is matched at 60 months, not across the full trajectory.
- Describe the OSF cohort as cross-sectional image data, not longitudinal cell-loss data.