# MATH 463 manuscript review — 2026-12-12

Reviewed draft: 2546434d321e76861bbb8f73ff009400308910c6. Pinned simulation evidence: 7b866a9a470ae9a265a3be2cf3a26ef2832061fa. This is an AI-assisted review, not an independent human or faculty endorsement.

## Pass 1: mathematical derivations

- The graph loss generator preserves irreversibility. The density boundary uses floor(n b / D0) and includes a time-zero crossing. Consequently the first-passage CDF equals the lower-tail count probability.
- For independent loss, the unconditional count is binomial with probability (1-f) exp(-mu t). The pure-death holding times conditional on m survivors have means 1/(j mu) and variances 1/(j mu)^2. Total expectation and variance require averaging over the postoperative count. The conditional benchmark at m=473 is 224.56181010782316 months; the unconditional benchmark is 224.65895080496475 months. The latter is the directly comparable benchmark for the earlier unconditional simulation.
- Population time-change theorem: with a_minus=exp(min(0,beta)) and a_plus=exp(max(0,beta)), the finite-state generator yields -a_plus M <= M' <= -a_minus M. Integration and m0>0 establish positivity for finite time, strict decrease, convergence to zero and invertibility. Differentiation of the matching identity establishes a positive deterministic baseline, mu/a_plus <= theta' <= mu/a_minus. Integration gives the corresponding clock bounds.
- Two-node theorem: the transition 2->1 has rate 2 and 1->0 has rate a=exp(beta). The integral for P1 is strictly decreasing in a at fixed operational time; the matched clock is smaller than the independent clock for a>1 and larger for a<1. Therefore P2 increases for positive beta at every finite positive matched time. At a common mean P0=1-M+P2, and the first-loss CDF is 1-P2. The inequalities reverse for negative beta. The expansions and variance coefficient follow directly. The exact variance difference is 2*(P2_matched-P2_independent), so its sign is the sign of beta for every finite positive time. The initial state is conditional on both cells being alive.
- The exact matching theorem and comparison require a beta-dependent baseline function. They do not establish nonidentification under a common known constant hazard or monotone dispersion for arbitrary graphs.

## Pass 2: numerical provenance and reproducibility

Run from math463-spatial-ctmc:

    python scripts/audit_manuscript.py
    python -m pytest -q

The audit independently reconstructs the binomial CDF, conditional/unconditional benchmark, 25 two-node matrix-exponential and root-inversion checks, 84 embedded full-trajectory plot coordinates, four CDF difference rows, 1,098 aggregated CDF values, 18 aggregate quantile summaries, and 732 validation mean residual rows from the committed per-run summaries. All assertions passed; 29 software tests passed.

Largest absolute observed mean residual: 0.522 cells (rounded). Largest absolute standardized residual: 2.679 (rounded). Maximum absolute independent CDF discrepancy on the 183 boundary/time combinations: 0.0041600390912437946. The three median ranges and width increases agree with the report. All recorded validation trajectories crossed all three thresholds by the configured horizon.

Seed issue: the original simulator samples 31-bit positive seeds with replacement. Reconstructing the 340,000 initial/event draws for 170,000 trajectories reveals 12 repeated seeds within a generator role, but no identical complete initial/event seed pair. The report now says separately seeded rather than mutually independent streams. This is a limitation of the existing simulation, not a reason to discard the exact theorem. Its effect on the numerical estimates has not been quantified by a collision-free rerun. No new Monte Carlo experiment was executed and no committed simulation outputs were overwritten.

The three endpoint-only plot points and the endpoint-only residual and simulated mean are drawn from the historical v0.4 summary, not raw trajectories independently replayed here. Removed the preliminary spatial-edge ratio from the manuscript: the full-trajectory study has not validated that metric against the exact fixed-count null. Retain spatial metrics as future work.

## Citation review

- Lass et al. (2010), DOI 10.1001/archophthalmol.2010.128.63: PubMed/PMC confirm 40 of 277 participants with clear grafts at five years had ECD below 500 cells/mm².
- Riddlesworth et al. (2014), DOI 10.1167/iovs.14-15683: PubMed/PMC bibliographic record and accessible abstract confirm nonlinear longitudinal modeling and selective dropout context.
- Díaz et al. (2001), DOI 10.1002/sim.931: PubMed abstract confirms bivariate spatial point processes on centroids and triple junctions.
- Benetz et al. (2013), DOI 10.1001/jamaophthalmol.2013.1693: PubMed abstract confirms postoperative six-month ECD predicted graft failure, but CV and HEX were not significant predictors. Clarified this negative result in the manuscript.
- Chuter et al. (2026), DOI 10.21203/rs.3.rs-11570113/v1: user-provided Research Square preprint, pp. 4–5, confirms donor density 2664.7, mean early loss 0.211, net rate 0.0064 and interval 0.0053–0.0076. Do not treat this effective net rate as apoptosis or the estimates as independently fitted by this project.
- Gillespie (1976), DOI 10.1016/0021-9991(76)90041-3: publisher abstract confirms exact stochastic event simulation.

This is a bibliographic and claim-level check against accessible source records, not a full-text systematic review of all six articles.

## Format and remaining gates

The revised source compiled twice with pdfLaTeX, produced six pages, four figures, two tables, six references and no overfull boxes or undefined citations/references. All six rendered pages were inspected. The draft uses a custom two-column research-report class rather than the official PNAS template. The course calls for the official research-report template, at least 4.5 pages, at least three figures, at least five synergistic citations, and omission of the Significance Statement. The last four criteria are satisfied; official-class migration and reinspection remain pending. No Gradescope submission, publication submission, external email or paid API call was made.

Remaining gates: author verification and course AI-use policy confirmation; official PNAS template migration; if strictly non-overlapping random streams are required, allocate unique role-specific seeds across batches and rerun the simulation with updated provenance; independent human review. The previously frozen review packets are tied to older research revisions and should not be silently reused as a review of this manuscript revision.

Revised source SHA-256: 998cd6a4b6a5296e692ef38ec396a383f0347995dfe37ddae8a6ab149f806cff.
