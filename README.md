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

Keep images, email attachments, annotations, overlays, identifiers, and credentials in their approved storage. Commit source code and public-data reproducibility metadata only.
