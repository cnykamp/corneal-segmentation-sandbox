# MATH 463 — Spatially dependent corneal endothelial cell loss

This folder contains the mathematical modeling project, reproducible sensitivity experiments, image-to-graph pipeline, and class-presentation materials.

## Research question

Can local dependence alter low-density first-passage distributions even when the independent and interacting models have the same entire expected-ECD trajectory?

The original v0.4 experiment matches the 60-month endpoint. A new extension uses a deterministic, beta-specific time change to match the full reference mean curve at every calendar time. An exact two-node counterexample shows that first-passage distributions can still differ. The project does not claim to be the first spatial corneal model; its contribution is a controlled mathematical comparison of independent and locally dependent loss processes under increasingly strong mean-matching constraints.

## Model

The tissue is represented by a graph. Each node is one endothelial cell; edges encode neighborhood relationships. A cell is alive (1) or lost (0). If q_i is the fraction of cell i's neighbors already lost, its transition intensity is

h_i(x) = x_i λ₀ exp(β q_i(x)).

- β = 0: independent exponential cell loss.
- β > 0: hypothesized local amplification near vacancies.
- β < 0: hypothesized local dampening near vacancies.
- λ₀: effective net-loss reference, not a separately identified apoptosis rate.

The process is simulated with Gillespie's direct method. β is a sensitivity parameter, not estimated from patient data.

## Current results and interpretation

The original v0.4 simulation uses a synthetic 600-node periodic degree-six graph and calibrates a constant λ₀ at month 60. A separate full-trajectory extension estimates each β-specific operational-time clock and matches the expected survivor count at all calendar observation times. The endpoint-only and full-trajectory experiments are kept separate.

For the 500-cells/mm² scenario boundary, median first-passage times are approximately:
- β = −1.0: 293.4 months
- β = 0: 224.5 months
- β = +1.5: 169.7 months

These are Monte Carlo scenario outputs, not clinical forecasts. The boundary is illustrative, not a graft-failure definition.

## Full-trajectory extension

The deterministic time-change theorem and exact two-node counterexample are documented in docs/full_trajectory_mean_matching.md. The reproducible runner is scripts/run_full_trajectory_mean_matching.py; scripts/summarize_full_trajectory_mean_matching.py aggregates independent runs and generates figures. Two independent 5,000-calibration/10,000-validation replications show that full mean matching nearly fixes the median while local interaction changes first-passage dispersion by 64–69%. Full numerical results are in results/full_trajectory_mean_matching.md, with aggregate CSVs and figures under results/full_trajectory_mean_matching_aggregate/. This is a model-comparison calibration, not a patient-level fit.

## Data plan

The primary public image source selected is OSF 75KMU: 90 in-vivo images from 66 patients, 271 expert-labelled patches, and 1,719 unlabelled patches. It is cross-sectional and can support image geometry and segmentation QA, but cannot identify β or individual cell-loss timing. Raw OSF files have not yet been downloaded or processed.

A separate 160-image GitHub semantic-mask corpus is retained as a secondary segmentation-pipeline smoke-test source.

## Research journey and class presentation

The expanded 21-slide presentation connects prior cell-culture measurement, corneal segmentation, and computational validation experience to the current mathematical question. See:
- docs/research_journey_and_project_motivation.md
- docs/presentation_outline_v0.4.md
- docs/assumptions_and_current_limitations.md
- data/public_dataset_card.md

The editable PowerPoint and PDF are delivered separately in ChatGPT; this repository contains the reproducible text narrative and research materials.

## Reproduction

Install dependencies from requirements.txt, then run scripts/run_experiments.py or scripts/run_full_trajectory_mean_matching.py and execute pytest -q (29 tests currently pass). Do not include raw patient or microscopy files in Git.