# MATH 463 — Spatially dependent corneal endothelial cell loss

This folder contains the mathematical modeling project, reproducible sensitivity experiments, image-to-graph pipeline, and class-presentation materials.

## Research question

After matching expected endothelial cell density (ECD) at the 60-month endpoint, how does local dependence between cell-loss events alter the subsequent distribution of time to a low-density boundary?

The project does not claim to be the first spatial corneal model. Its narrow contribution is a controlled comparison of independent and locally dependent loss processes, including first-passage distributions after matching one mean-ECD endpoint.

## Model

The tissue is represented by a graph. Each node is one endothelial cell; edges encode neighborhood relationships. A cell is alive (1) or lost (0). If q_i is the fraction of cell i's neighbors already lost, its transition intensity is

h_i(x) = x_i λ₀ exp(β q_i(x)).

- β = 0: independent exponential cell loss.
- β > 0: hypothesized local amplification near vacancies.
- β < 0: hypothesized local dampening near vacancies.
- λ₀: effective net-loss reference, not a separately identified apoptosis rate.

The process is simulated with Gillespie's direct method. β is a sensitivity parameter, not estimated from patient data.

## Current results and interpretation

The current simulation uses a synthetic 600-node periodic degree-six graph. For each β, λ₀ is calibrated to match the independent reference model's expected survivor count at month 60. The full trajectory is not matched.

For the 500-cells/mm² scenario boundary, median first-passage times are approximately:
- β = −1.0: 293.4 months
- β = 0: 224.5 months
- β = +1.5: 169.7 months

These are Monte Carlo scenario outputs, not clinical forecasts. The boundary is illustrative, not a graft-failure definition.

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

Install dependencies from requirements.txt, then run the experiment script and test suite. Do not include raw patient or microscopy files in Git.