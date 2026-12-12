# Literature positioning: graph-dependent first passage under mean matching

**Prepared:** 12 December 2026
**Purpose:** narrow the paper's novelty claims before manuscript integration.
**Review status:** targeted search and source inspection, not a systematic review.

## 1. Proposed central question

For a finite graph-based pure-death CTMC whose local cell-loss rates depend on the fraction of lost neighbors, what can be said about higher-order survivor-count statistics and threshold-hitting distributions after a deterministic, interaction-specific time change forces the entire expected survivor-count trajectory to match a common reference?

This is narrower and more defensible than claiming to introduce spatial stochastic modeling of the cornea, a new general theory of Markov time changes, or a new general theory of first-passage times.

## 2. Closest mathematical precedents

| Literature | Established contribution | Relationship to this project | Claim discipline |
|---|---|---|---|
| Blumenthal, Getoor & McKean (1962) | General Markov-process time-change results under equality of hitting distributions. | Establishes that time changes are classical; our clock instead inverts a scalar population mean and does not equate transition functions or hitting laws. | Do not claim the general time-change principle is new. |
| Harris (1977); Liggett (2006) | Attractive spin systems preserve association of probability measures. | Supplies the classical probability tool used to prove positive dependence for beta >= 0. | Do not claim association preservation is new. |
| Christofides & Vaggelatou (2004) | A positively associated vector is larger than its independent marginal copy in supermodular order; sums are consequently larger in convex order. | Converts our association result into a full convex-order comparison with a matched Poisson-binomial count, and into expected-shortfall inequalities. | The order theorem is classical; the application to this mean-matched graph death model is the candidate contribution. |
| Ham et al. (2024) | First-passage-time analysis for stochastic cellular/molecular models; shows stochastic noise can shift threshold timing relative to deterministic predictions. | Establishes first passage as a well-developed cellular stochastic-modeling question. It does not study this graph-local pure-death process under exact full-mean matching. | Do not claim first-passage analysis in cellular models is new. |
| Schapira & Valesin (2017) | Extinction-time behavior of the contact process on finite general graphs, including large-graph asymptotics. | Related graph-based interacting Markov processes and extinction times, but the contact process has births/infections and addresses a different regime from irreversible pure death under mean matching. | Position as adjacent interacting-particle-system literature, not a direct model competitor. |
| Standard factorial-moment/generating-function methods | Falling-factorial moments and their generating functions are classical tools for count distributions. | Theorem A applies a generator identity to this local-loss process and obtains a graph-uniform effective-rate representation and bounds under the inverse-mean clock. | The moment method is not new; the specialized identity/bounds are a candidate contribution requiring a deeper search. |

### Precise bibliographic records

1. Blumenthal, R. M., Getoor, R. K., & McKean, H. P. (1962). Markov processes with identical hitting distributions. *Illinois Journal of Mathematics*, 6(3), 402–420. DOI: 10.1215/ijm/1255632501.
2. Harris, T. E. (1977). A correlation inequality for Markov processes in partially ordered state spaces. *The Annals of Probability*, 5(3), 451–454. DOI: 10.1214/aop/1176995804.
3. Liggett, T. M. (2006). Conditional association and spin systems. *ALEA*, 1, 1–19. arXiv:math/0507392.
4. Christofides, T. C., & Vaggelatou, E. (2004). A connection between supermodular ordering and positive/negative association. *Journal of Multivariate Analysis*, 88(1), 138–151. DOI: 10.1016/S0047-259X(03)00064-2.
5. Ham, L., Coomer, M. A., Öcal, K., Grima, R., & Stumpf, M. P. H. (2024). A stochastic vs deterministic perspective on the timing of cellular events. *Nature Communications*, 15, 5286. DOI: 10.1038/s41467-024-49624-z.
6. Schapira, B., & Valesin, D. (2017). Extinction time of the contact process on general graphs. *Probability Theory and Related Fields*, 169, 871–899. DOI: 10.1007/s00440-016-0742-0.

## 3. Closest corneal precedents and current competitors

### Chuter et al. (2026) — direct endothelial modeling competitor

The Research Square preprint *A mechanistic digital twin of the corneal endothelium separates early postoperative and long-term endothelial cell loss after keratoplasty* (posted 13 November 2026; DOI 10.21203/rs.3.rs-11570113/v1) is a direct, highly relevant precedent.

It builds an off-lattice center-dynamics agent-based endothelial monolayer, calibrates against CPTS (995 subjects) and tests against CDS (469 subjects). It includes an early postoperative loss fraction and per-cell loss, migration, proliferation, and guttae processes. It reports that longitudinal ECD constrains early loss and net long-term ECD loss, while migration, proliferation, and some other rates remain non-identifiable from ECD alone.

The inspected Methods specify that long-term cell-loss events are drawn independently (Bernoulli) for each live cell. The spatial representation supports cell motion and a spatially non-uniform intervention field; it does not, in the inspected loss rule, make a cell's loss intensity depend on its neighbors' vacancy fraction.

**Implication:** this preprint is more biologically detailed and more directly clinically calibrated than our reduced CTMC. We should not present our work as a superior clinical digital twin. A defensible distinction is that we isolate the mathematical effect of hypothetical local neighbor-dependent death on the full first-passage distribution while holding the entire expected count trajectory fixed. The beta interaction remains a sensitivity parameter; it is not estimated by the public cross-sectional morphometry data or by the current ECD calibration.

### GEOCEM (2026) — emerging endothelial stochastic-geometry program

The GEOCEM doctoral research description at École des Mines de Saint-Étienne explicitly proposes spatiotemporal stochastic geometry for the human corneal endothelium, including Voronoi-type cell geometry, birth/death dynamics, spatial heterogeneity, FECD/guttae processes, and inference from clinical images. This is a research-program description, not a peer-reviewed paper or completed result.

**Implication:** avoid any “first spatiotemporal stochastic model of the human corneal endothelium” claim. It also identifies likely future competition and a potential literature community for the project.

### Strinkovsky et al. (2021) — spatial stochastic corneal epithelium

Strinkovsky et al. model spatial correlations between cell replication and removal in corneal epithelium homeostasis. This is relevant tissue-level spatial stochastic modeling, but the epithelial layer has stem/progenitor renewal and migration and is not the corneal endothelium after keratoplasty.

**Implication:** cite it as adjacent corneal tissue modeling, while making the anatomical and biological distinction explicit.

### Prada et al. (2024) and OSF 75KMU — morphology, not longitudinal dynamics

The public OSF deposit contains regional AI-derived endothelial morphometry (ECD, hexagonality, cell-size coefficient of variation, guttae area ratio) and paired microscope measurements. It is cross-sectional FECD data, with no current deposited cell-centroid graph or longitudinal post-keratoplasty trajectories.

**Implication:** it supports morphology-informed graph stress tests and empirical characterization of irregularity. It cannot identify beta, a temporal death hazard, or patient-specific first-passage distributions. Synthetic graphs conditioned on scalar HEX/CV summaries must be labelled morphology-informed, not image-derived patient graphs.

## 4. What the current theorems add — and do not add

### Theorem A: graph-uniform all-order factorial-moment bounds

The generator identity for the falling factorial \((N)_k\) yields an exact equation
\[
F_k'(t)=-k\mu R_k(t)F_k(t),\qquad
e^{-|\beta|}\le R_k(t)\le e^{|\beta|}.
\]
This holds for every finite graph, every real beta, and any initial law with positive expected survivor count. It makes explicit how a first-moment-matched clock leaves all higher factorial moments free to respond to the graph-state dependence of total hazard.

**Caveat:** the falling-factorial generator calculation is elementary and moment methods are standard. Novelty is not established merely by writing it down. A stronger paper would need a sharper consequence, e.g. a graph-structural bound, an asymptotic regime, or a useful first-passage bound that is not an immediate restatement of the generator.

### Theorem B: association and endpoint polarization

For beta >= 0, the loss dynamics are attractive. Starting from independent Bernoulli initial survival, the process remains associated on any finite graph. By the classical Christofides–Vaggelatou result, the count is larger in convex order than the Poisson-binomial sum of independent Bernoulli variables with the same site-specific marginals. This implies higher expected shortfall below every count threshold and higher stop-loss risk. On a vertex-transitive graph, the matched marginals are equal, so the comparison specializes to a homogeneous binomial benchmark. Association also gives endpoint inequalities: the all-dead probability (extinction CDF) is at least the product-marginal benchmark, while the all-alive probability is at least its independent counterpart, so the first-loss CDF is at most the independent counterpart.

This extends the two-vertex endpoint comparison to arbitrary finite graphs at the Poisson-binomial level and to vertex-transitive graphs at the homogeneous binomial level. Convex order also yields an integrated first-passage CDF inequality: the sum of crossing probabilities over all thresholds below r is larger. It still does not order any one intermediate-threshold CDF pointwise, and it provides no corresponding theorem for beta < 0.

**Caveat:** association preservation and the association-to-convex-order implication are classical. The specialized result is the verification that this local-death generator is attractive for beta >= 0, followed by the Poisson-binomial/binomial convex-order, expected-shortfall, and integrated first-passage CDF consequences under deterministic mean matching. A rigorous publication claim should state both classical dependencies and avoid attributing the general correlation or order principles to this project.

## 5. Computational evidence and its proper role

The exact finite-state audit enumerates 64 states for six-vertex examples and 512 states for a 3x3 periodic triangular torus. It checks the full factorial-moment inequalities, exact mean matching, pairwise association, sitewise variance/endpoint inequalities, and convex-order stop-loss/shortfall inequalities against matched Poisson-binomial laws for beta >= 0. It also checks the homogeneous binomial specialization on vertex-transitive examples.

For the six-cycle at beta=1.5, the exact CDF difference for the interior threshold r=1 is:
- at 1 month: +0.0003352795;
- at 360 months: -0.0543300645.

Thus even on a vertex-transitive graph, an interior-threshold CDF difference can change sign over time. This is why the theorem is deliberately restricted to the two endpoint events and variance.

At 360 months in the exact 3x3 torus example with beta=1.5, the variance is about 1.88 times the independent benchmark; the all-dead probability is 0.595 versus 0.478, and the all-alive probability is 3.27e-5 versus 1.17e-10. These are small-graph, model-defined examples, not estimates for human corneas.

## 6. Recommended paper positioning

A possible mathematical title is:

**First-passage non-identifiability under full-trajectory mean matching in interacting pure-death systems on finite graphs**

The corneal endothelium can remain the motivating application and parameter source. The abstract should lead with:
1. a deterministic inverse-mean clock for a finite graph death process;
2. a graph-uniform all-order factorial-moment identity and bounds;
3. an association-based convex-order and endpoint theorem for nonnegative neighbor amplification, with a homogeneous binomial specialization on vertex-transitive graphs;
4. exact finite-state checks and separate large-graph simulation;
5. a clear statement that the interaction coefficient is not estimated from patient data.

The manuscript should not claim:
- first use of time changes in Markov processes;
- first application of stochastic first-passage analysis to cellular systems;
- first spatial or agent-based corneal endothelial model;
- empirical identification of beta;
- clinical prediction or validation of long-horizon graft-failure probabilities.

## 7. Remaining literature work

1. Search more deeply for factorial-moment differential inequalities in interacting pure-death and attractive spin systems.
2. Search for sharper convex-order or stochastic-order comparisons for attractive spin systems beyond the general association-to-supermodular-order theorem. Do not infer pointwise CDF ordering from convex order.
3. Search for exact/approximate extinction and threshold laws in graph-dependent irreversible loss processes.
4. Read the complete Chuter preprint and its supplementary material before writing a definitive comparison paragraph.
5. Check whether GEOCEM or related preprints have appeared as formal papers after the advertisement date.
6. Ask an independent stochastic-process researcher to judge whether Theorems A and B constitute a publishable increment over their classical ingredients.
