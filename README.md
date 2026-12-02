# Corneal segmentation sandbox

Reproducible CellProfiler 4.2.8 baseline and semantic segmentation scoring. This is a separate experimental code workspace.

## Run the baseline

Install CellProfiler 4.2.8 and make its executable available as `cellprofiler`, or set `CELLPROFILER` to its absolute path. Set `JAVA_HOME` for the CellProfiler bundle if your installation requires it. Give the runner a directory containing only the unsegmented TIFF images and an empty output directory.

```bash
bash pilot-002/run_baseline.sh /path/to/images /path/to/predictions
```

The public input manifest lists the source URLs, SHA-256 hashes, and original development and holdout assignments. Put the images and label TIFFs in separate directories with matching names.

## Score the public baseline

```bash
python3 -m pip install numpy pillow
python3 pilot-002/evaluate_baseline.py \
  --images /path/to/images --labels /path/to/labels \
  --predictions /path/to/predictions --report /path/to/report \
  --manifest pilot-002/input_manifest.json
```

Defaults are label 1 for boundaries, 2 for interiors, and 3 for background. For masks where 0 means unlabeled, 1 means interior, and 2 means boundary, omit the public manifest and add `--interior 1 --boundary 2 --background 0 --exclude-background`. Keep these results in a separate cohort. Scores use pixel overlap and a two-pixel boundary tolerance. The object counts are model candidates.

The fixed public rerun reproduced all 12 prediction masks byte for byte. On the four holdout images, interior recall was 37.9%, interior Dice was 0.448, and boundary F1 at two pixels was 0.471.

## Test illumination correction

Run the same fixed pipeline on matching raw and corrected inputs. The correction subtracts a Gaussian-smoothed background with a default sigma of 60 pixels, then stretches the residual between its first and 99th percentiles. It keeps filenames and pixel coordinates aligned and uses only the input intensities.

```bash
python3 -m pip install numpy pillow scipy
work_dir="$(mktemp -d)/illumination-trial"
python3 pilot-002/flatten_illumination.py /path/to/public/images "$work_dir" \
  --development-manifest pilot-002/input_manifest.json

for variant in raw corrected; do
  bash pilot-002/run_baseline.sh "$work_dir/$variant" "$work_dir/${variant}_predictions"
  python3 pilot-002/evaluate_baseline.py \
    --images "$work_dir/$variant" --labels /path/to/public/labels \
    --predictions "$work_dir/${variant}_predictions" --report "$work_dir/${variant}_report"
done
```

Compare per-image interior recall, precision, and boundary F1. Count a missing boundary match as zero F1 when the reference contains boundaries, including when the scorer reports `NaN` for that case. Review overlays for new false detections around glare and for merged cells. Choose settings on the development split, then freeze them for the holdout and score partially labeled images separately over the same annotated regions for both runs.

Keep images, email attachments, annotations, overlays, identifiers, and credentials in their approved storage. Commit source code and public-data reproducibility metadata only.


## MATH 463 spatial CTMC project

The related mathematical biology project is maintained in [math463-spatial-ctmc](math463-spatial-ctmc/README.md). It contains the graph-based continuous-time Markov chain, public-image acquisition/inspection tools, research design, dataset documentation, and expanded class-presentation narrative. The project is a preliminary mathematical sensitivity study; raw OSF images have not yet been downloaded or analyzed.
