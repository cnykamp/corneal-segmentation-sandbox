#!/usr/bin/env python3
"""Score a fixed CellProfiler run, with optional exclusion of unlabeled pixels."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from PIL import Image

from evaluate_results import (
    aggregate,
    binary_dilation_3x3,
    binary_erosion_3x3,
    metrics,
    safe_div,
)


def score_roi(predicted, label, valid):
    """Keep real prediction edges and exclude edges outside the scored region."""
    truth = label == 2
    tp = np.count_nonzero(predicted & truth & valid)
    fp = np.count_nonzero(predicted & ~truth & valid)
    fn = np.count_nonzero(~predicted & truth & valid)
    tn = np.count_nonzero(~predicted & ~truth & valid)
    predicted_edge = (predicted ^ binary_erosion_3x3(predicted)) & valid
    truth_edge = (label == 1) & valid
    edge_precision = safe_div(
        np.count_nonzero(predicted_edge & binary_dilation_3x3(truth_edge, 2)),
        np.count_nonzero(predicted_edge),
    )
    edge_recall = safe_div(
        np.count_nonzero(truth_edge & binary_dilation_3x3(predicted_edge, 2)),
        np.count_nonzero(truth_edge),
    )
    edge_f1 = 0.0 if edge_recall == 0 else safe_div(
        2 * edge_precision * edge_recall, edge_precision + edge_recall
    )
    return {
        "tp": int(tp), "fp": int(fp), "fn": int(fn), "tn": int(tn),
        "precision": safe_div(tp, tp + fp), "recall": safe_div(tp, tp + fn),
        "dice": safe_div(2 * tp, 2 * tp + fp + fn), "iou": safe_div(tp, tp + fp + fn),
        "boundary_precision_t2": edge_precision, "boundary_recall_t2": edge_recall,
        "boundary_f1_t2": edge_f1,
        "predicted_fraction": safe_div(tp + fp, np.count_nonzero(valid)),
        "truth_fraction": safe_div(tp + fn, np.count_nonzero(valid)),
    }


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--images", required=True, type=Path)
    parser.add_argument("--labels", required=True, type=Path)
    parser.add_argument("--predictions", required=True, type=Path)
    parser.add_argument("--report", required=True, type=Path)
    parser.add_argument("--manifest", type=Path, help="Pilot 002 manifest for development/holdout splits")
    parser.add_argument("--interior", type=int, default=2)
    parser.add_argument("--boundary", type=int, default=1)
    parser.add_argument("--background", type=int, default=3)
    parser.add_argument("--exclude-background", action="store_true", help="Exclude unlabeled pixels from scoring")
    args = parser.parse_args()
    codes = {args.interior, args.boundary, args.background}
    if len(codes) != 3:
        parser.error("Interior, boundary, and background codes must be distinct.")

    if args.manifest:
        files = json.loads(args.manifest.read_text(encoding="utf-8"))["files"]
    else:
        files = [{"name": path.name, "split": "batch"} for path in sorted(args.images.glob("*.tif"))]
    if not files:
        parser.error("No TIFF images found.")

    image_csv = args.predictions / "pilot002_baseline_Image.csv"
    with image_csv.open(newline="", encoding="utf-8") as handle:
        counts = {
            row["FileName_Original"]: int(float(row["Count_Cells"]))
            for row in csv.DictReader(handle)
        }
    rows = []
    for item in files:
        name = item["name"]
        with Image.open(args.images / name) as original:
            size = original.size
        with Image.open(args.labels / name) as reference:
            label = np.asarray(reference)
        with Image.open(args.predictions / f"{Path(name).stem}_predicted_mask.png") as mask:
            raw_prediction = np.asarray(mask.convert("L"))
        if label.shape != (size[1], size[0]) or label.shape != raw_prediction.shape:
            parser.error(f"Image and masks must be aligned and single-channel for {name}.")
        if not set(np.unique(label)) <= codes or not set(np.unique(raw_prediction)) <= {0, 1, 255}:
            parser.error(f"Unexpected mask values for {name}.")
        normalized = np.full(label.shape, 3, dtype=np.uint8)
        normalized[label == args.interior] = 2
        normalized[label == args.boundary] = 1
        valid = label != args.background if args.exclude_background else np.ones(label.shape, dtype=bool)
        if not np.any(normalized == 2) or not np.any(normalized == 1):
            parser.error(f"Missing reference interior or boundary for {name}.")
        predicted = raw_prediction != 0
        result = score_roi(predicted, normalized, valid) if args.exclude_background else metrics(predicted, normalized)
        rows.append({
            "image": name,
            "split": item["split"],
            "candidate_objects_full_frame": counts[name],
            "scored_fraction": float(valid.mean()),
            **result,
        })

    summaries = [
        aggregate(rows, split)
        for split in dict.fromkeys(row["split"] for row in rows)
    ]
    for summary in summaries:
        selected = [row for row in rows if row["split"] == summary["split"]]
        summary["candidate_objects_full_frame"] = sum(row["candidate_objects_full_frame"] for row in selected)
        summary["scored_fraction_mean"] = sum(row["scored_fraction"] for row in selected) / len(selected)
    args.report.mkdir(parents=True, exist_ok=True)
    write_csv(args.report / "per_image_metrics.csv", rows)
    write_csv(args.report / "summary_metrics.csv", summaries)


if __name__ == "__main__":
    main()
