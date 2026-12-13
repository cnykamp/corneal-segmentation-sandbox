# Corneal Image Analysis and Spatial Cell-Loss Modeling

A research repository containing two related but distinct computational workstreams: a corneal endothelial image-segmentation pilot and a graph-based stochastic model of spatially dependent endothelial cell loss.

The segmentation pipeline and the stochastic model answer different questions. Segmentation outputs are not used to estimate the CTMC interaction parameter, and the CTMC outputs are not clinical forecasts.

## Workstream 1 — Image-segmentation pilot

The **pilot-002/** directory contains a fixed CellProfiler 4.2.8 baseline and Python evaluation scripts for corneal endothelial microscopy images.

The pilot includes:
- A public input manifest with source URLs, SHA-256 hashes, and development/holdout assignments.
- A reproducible CellProfiler pipeline.
- Pixel-overlap and boundary-tolerance metrics.
- Separate development and small holdout reporting.

The fixed public rerun reproduced all 12 prediction masks byte for byte. On the four holdout images, the recorded interior recall was 37.9%, interior Dice was 0.448, and boundary F1 at a two-pixel tolerance was 0.471. **These are pilot results on a very small holdout, not evidence of generalizable clinical segmentation performance.**

### Run the baseline

Install CellProfiler 4.2.8 and make its executable available as **cellprofiler**, or set the **CELLPROFILER** environment variable to its absolute path. Provide an input directory containing only the unsegmented TIFF images and an empty output directory.

~~~bash
bash pilot-002/run_baseline.sh /path/to/images /path/to/predictions
~~~

### Score the baseline

Install the Python scoring dependencies and provide matching image, label, and prediction directories:

~~~bash
python3 -m pip install numpy pillow
python3 pilot-002/evaluate_baseline.py \
  --images /path/to/images --labels /path/to/labels \
  --predictions /path/to/predictions --report /path/to/report \
  --manifest pilot-002/input_manifest.json
~~~

The default label codes are 1 for boundaries, 2 for interiors, and 3 for background. See the script help for alternate label conventions and unlabeled-pixel handling.

## Workstream 2 — MATH 463 spatial CTMC

The **math463-spatial-ctmc/** directory contains a graph-based continuous-time Markov chain (CTMC), Gillespie simulation code, sensitivity analysis, tests, and presentation materials.

The research question is whether local dependence between cell-loss events changes the distribution of first-passage times to an illustrative low-density boundary after matching expected endothelial cell density at a 60-month calibration point.

The current model:
- Represents cells as vertices on a synthetic 600-node periodic degree-six graph.
- Uses a state-dependent loss intensity of the form h_i(x) = x_i λ₀ exp(β q_i(x)), where q_i(x) is the fraction of neighboring cells already lost.
- Uses β as a sensitivity parameter, not an estimate fitted to patient data.
- Calibrates λ₀ to match expected survivor count at 60 months; it does not match the full mean trajectory.
- Reports Monte Carlo first-passage scenarios for illustrative thresholds, not patient-specific predictions.

### Run the CTMC experiment

~~~bash
cd math463-spatial-ctmc
python3 -m pip install -r requirements.txt
pytest -q
python3 scripts/run_experiments.py --output-dir /tmp/corneal-ctmc-results
~~~

See the [MATH 463 project README](math463-spatial-ctmc/README.md), [assumptions and limitations](math463-spatial-ctmc/docs/assumptions_and_current_limitations.md), and [public dataset card](math463-spatial-ctmc/data/public_dataset_card.md).

## Data, interpretation, and privacy boundaries

- The primary OSF endothelial microscopy cohort is selected for future geometry and segmentation work, but raw OSF images have not yet been downloaded or processed in this repository.
- The OSF project-specific license metadata has not been independently confirmed. Do not redistribute raw files until its terms are verified.
- The secondary segmentation pilot uses a public GitHub dataset whose source manifest records an MIT repository license; provenance and suitability beyond the pilot remain limited.
- No patient-level longitudinal records are included. The selected primary image cohort is cross-sectional and cannot identify the CTMC interaction parameter β or individual cell-loss timing.
- The current CTMC omits cell migration, proliferation, mechanical rearrangement, guttae dynamics, rejection, and other clinical causes of graft failure.
- Thresholds are scenario boundaries, not validated graft-failure criteria. Long-horizon first-passage estimates are simulation outputs, not clinical forecasts.
- Keep raw microscopy images, labels, patient identifiers, email attachments, and credentials outside Git and in approved storage.

## Verification and project status

The MATH 463 test suite runs through GitHub Actions using Python 3.11. The segmentation pilot has a separate reproducibility script and evaluation workflow; its small holdout results should be interpreted conservatively.

This repository is research code, not a medical device or clinical decision-support system. No clinical use is supported.
