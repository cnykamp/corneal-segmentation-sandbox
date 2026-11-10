#!/usr/bin/env python3
"""Evaluate Pilot 002 CellProfiler masks against public semantic labels."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from PIL import Image


HERE = Path(__file__).resolve().parent
MANIFEST = HERE / "input_manifest.json"
LABELS = HERE / "inputs" / "public" / "labels"
OUTPUTS = HERE / "outputs"
REPORT = HERE / "report"


def binary_erosion_3x3(mask: np.ndarray) -> np.ndarray:
    """Return an eight-connected one-pixel erosion without a SciPy dependency."""
    padded = np.pad(mask, 1, mode="constant", constant_values=False)
    views = [
        padded[row : row + mask.shape[0], col : col + mask.shape[1]]
        for row in range(3)
        for col in range(3)
    ]
    return np.logical_and.reduce(views)


def binary_dilation_3x3(mask: np.ndarray, iterations: int) -> np.ndarray:
    """Return an eight-connected dilation implemented with NumPy only."""
    result = mask.copy()
    for _ in range(iterations):
        padded = np.pad(result, 1, mode="constant", constant_values=False)
        views = [
            padded[row : row + mask.shape[0], col : col + mask.shape[1]]
            for row in range(3)
            for col in range(3)
        ]
        result = np.logical_or.reduce(views)
    return result


def safe_div(numerator: int | float, denominator: int | float) -> float:
    return float(numerator / denominator) if denominator else float("nan")


def harmonic_mean(left: float, right: float) -> float:
    return safe_div(2 * left * right, left + right)


def metrics(predicted: np.ndarray, label: np.ndarray) -> dict[str, float | int]:
    truth = label == 2
    tp = int(np.count_nonzero(predicted & truth))
    fp = int(np.count_nonzero(predicted & ~truth))
    fn = int(np.count_nonzero(~predicted & truth))
    tn = int(np.count_nonzero(~predicted & ~truth))

    predicted_boundary = predicted ^ binary_erosion_3x3(predicted)
    truth_boundary = label == 1
    truth_tolerance = binary_dilation_3x3(truth_boundary, iterations=2)
    predicted_tolerance = binary_dilation_3x3(predicted_boundary, iterations=2)
    boundary_precision = safe_div(np.count_nonzero(predicted_boundary & truth_tolerance), np.count_nonzero(predicted_boundary))
    boundary_recall = safe_div(np.count_nonzero(truth_boundary & predicted_tolerance), np.count_nonzero(truth_boundary))
    boundary_f1 = safe_div(2 * boundary_precision * boundary_recall, boundary_precision + boundary_recall)

    return {
        "tp": tp,
        "fp": fp,
        "fn": fn,
        "tn": tn,
        "precision": safe_div(tp, tp + fp),
        "recall": safe_div(tp, tp + fn),
        "dice": safe_div(2 * tp, 2 * tp + fp + fn),
        "iou": safe_div(tp, tp + fp + fn),
        "boundary_precision_t2": boundary_precision,
        "boundary_recall_t2": boundary_recall,
        "boundary_f1_t2": boundary_f1,
        "predicted_fraction": float(predicted.mean()),
        "truth_fraction": float(truth.mean()),
    }


def save_comparison(image_path: Path, predicted: np.ndarray, label: np.ndarray, destination: Path) -> None:
    raw = np.asarray(Image.open(image_path).convert("L"), dtype=np.float32) / 255.0
    base = np.stack([raw, raw, raw], axis=-1) * 0.45
    truth = label == 2
    tp = predicted & truth
    fp = predicted & ~truth
    fn = ~predicted & truth
    base[tp] = [0.10, 0.80, 0.25]
    base[fp] = [0.95, 0.20, 0.15]
    base[fn] = [0.15, 0.40, 1.00]
    destination.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(np.uint8(np.clip(base, 0, 1) * 255)).save(destination)


def aggregate(rows: list[dict[str, object]], split: str) -> dict[str, object]:
    selected = [row for row in rows if row["split"] == split]
    totals = {key: sum(int(row[key]) for row in selected) for key in ["tp", "fp", "fn", "tn"]}
    dice = safe_div(2 * totals["tp"], 2 * totals["tp"] + totals["fp"] + totals["fn"])
    boundary_f1 = float(np.nanmean([float(row["boundary_f1_t2"]) for row in selected]))
    totals.update(
        {
            "split": split,
            "image_count": len(selected),
            "precision": safe_div(totals["tp"], totals["tp"] + totals["fp"]),
            "recall": safe_div(totals["tp"], totals["tp"] + totals["fn"]),
            "dice": dice,
            "iou": safe_div(totals["tp"], totals["tp"] + totals["fp"] + totals["fn"]),
            "boundary_f1_t2_mean": boundary_f1,
            "balanced_score": harmonic_mean(dice, boundary_f1),
        }
    )
    return totals


def main() -> int:
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    configurations = manifest["configurations"]
    rows: list[dict[str, object]] = []
    summaries: list[dict[str, object]] = []

    for config in configurations:
        for item in manifest["files"]:
            name = item["name"]
            stem = Path(name).stem
            prediction_path = OUTPUTS / config / f"{stem}_predicted_mask.png"
            if not prediction_path.exists():
                raise SystemExit(f"Missing prediction: {prediction_path}")
            predicted = np.asarray(Image.open(prediction_path).convert("L")) > 0
            label = np.asarray(Image.open(LABELS / name))
            row: dict[str, object] = {"configuration": config, "image": name, "split": item["split"]}
            row.update(metrics(predicted, label))
            rows.append(row)
            save_comparison(
                HERE / "inputs" / "public" / "images" / name,
                predicted,
                label,
                OUTPUTS / config / "comparisons" / f"{stem}_comparison.png",
            )
        for split in ["development", "holdout", "all"]:
            if split == "all":
                config_rows = [row for row in rows if row["configuration"] == config]
                for row in config_rows:
                    row["split"] = row["split"]
                total = {key: sum(int(row[key]) for row in config_rows) for key in ["tp", "fp", "fn", "tn"]}
                dice = safe_div(2 * total["tp"], 2 * total["tp"] + total["fp"] + total["fn"])
                boundary_f1 = float(np.nanmean([float(row["boundary_f1_t2"]) for row in config_rows]))
                summaries.append(
                    {
                        "configuration": config,
                        "split": "all",
                        "image_count": len(config_rows),
                        "precision": safe_div(total["tp"], total["tp"] + total["fp"]),
                        "recall": safe_div(total["tp"], total["tp"] + total["fn"]),
                        "dice": dice,
                        "iou": safe_div(total["tp"], total["tp"] + total["fp"] + total["fn"]),
                        "boundary_f1_t2_mean": boundary_f1,
                        "balanced_score": harmonic_mean(dice, boundary_f1),
                    }
                )
            else:
                subset = [row for row in rows if row["configuration"] == config]
                summary = aggregate(subset, split)
                summary["configuration"] = config
                summaries.append(summary)

    REPORT.mkdir(parents=True, exist_ok=True)
    with (REPORT / "per_image_metrics.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    summary_fields = [
        "configuration",
        "split",
        "image_count",
        "precision",
        "recall",
        "dice",
        "iou",
        "boundary_f1_t2_mean",
        "balanced_score",
    ]
    with (REPORT / "summary_metrics.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary_fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(summaries)

    development = [row for row in summaries if row["split"] == "development"]
    winner = max(development, key=lambda row: float(row["balanced_score"]))
    highest_dice = max(development, key=lambda row: float(row["dice"]))
    holdout = next(row for row in summaries if row["configuration"] == winner["configuration"] and row["split"] == "holdout")
    report = [
        "# Pilot 002 quantitative result",
        "",
        "## Result",
        "",
        f"Best balanced development configuration: **{winner['configuration']}**. The balanced score is the harmonic mean of cell-interior Dice and boundary F1, so neither part of the stated segmentation question can dominate selection.",
        "",
        "| Split | Images | Dice | IoU | Precision | Recall | Boundary F1 (2 px) | Balanced score |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
        f"| Development | {winner['image_count']} | {float(winner['dice']):.3f} | {float(winner['iou']):.3f} | {float(winner['precision']):.3f} | {float(winner['recall']):.3f} | {float(winner['boundary_f1_t2_mean']):.3f} | {float(winner['balanced_score']):.3f} |",
        f"| Holdout | {holdout['image_count']} | {float(holdout['dice']):.3f} | {float(holdout['iou']):.3f} | {float(holdout['precision']):.3f} | {float(holdout['recall']):.3f} | {float(holdout['boundary_f1_t2_mean']):.3f} | {float(holdout['balanced_score']):.3f} |",
        "",
        f"The highest-interior-Dice configuration was **{highest_dice['configuration']}** (Dice {float(highest_dice['dice']):.3f}), but its development boundary F1 fell to {float(highest_dice['boundary_f1_t2_mean']):.3f}. This is a sensitivity result, not a better overall delineation.",
        "",
        "## Interpretation",
        "",
        "The held-out result does not support a claim that individual cells are reliably delineated. The baseline preserves boundaries better than the permissive threshold, while the permissive threshold recovers more reference interior at the cost of extensive false-positive area. No tested configuration is ready to support density or morphology measurements.",
        "",
        "Green comparison pixels are true-positive cell interiors, red are predicted-only, and blue are reference-only.",
        "",
        "These semantic-overlap scores are a technical validation against public repository labels whose clinical annotation provenance is not yet verified. They are not clinical validation and do not establish accurate cell counts, density, morphology, or transfer to project slit-lamp images.",
        "",
        "## Next decision",
        "",
        "Before Pilot 003, obtain a clinician or imaging-team review of the four held-out comparisons and confirm the reference-label provenance. If the team agrees the labels are fit for purpose, the next small experiment should add a field-of-view or tissue mask before threshold refinement; otherwise, create a small expert-reviewed annotation set first.",
    ]
    (REPORT / "RESULTS.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    print("\n".join(report))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
