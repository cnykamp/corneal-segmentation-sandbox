#!/usr/bin/env python3
"""Aggregate independent full-trajectory mean-matching runs and make figures."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from corneal_ctmc.seed_plan import validate_two_slot_metadata
RESULTS = ROOT / "results"
RUN_DIRS = [
    RESULTS / "full_trajectory_mean_matching_2026-12-12_v2",
    RESULTS / "full_trajectory_mean_matching_2026-12-13",
]
OUT = RESULTS / "full_trajectory_mean_matching_aggregate"


def load_runs():
    frames = {name: [] for name in (
        "mean_match_validation",
        "first_passage_cdf",
        "first_passage_summary",
        "baseline_hazard",
        "calibration_mean_curves",
    )}
    metadata = []
    for run_dir in RUN_DIRS:
        if not run_dir.is_dir():
            raise FileNotFoundError(run_dir)
        meta = json.loads((run_dir / "metadata.json").read_text(encoding="utf-8"))
        seed = int(meta["seed"])
        metadata.append(meta)
        for name in frames:
            frame = pd.read_csv(run_dir / f"{name}.csv")
            frame["replicate_seed"] = seed
            frames[name].append(frame)
    validate_two_slot_metadata(metadata)
    return {name: pd.concat(parts, ignore_index=True) for name, parts in frames.items()}, metadata


def aggregate(frames):
    mean = frames["mean_match_validation"]
    mean_agg = (
        mean.groupby(["beta", "calendar_time_months"], as_index=False)
        .agg(
            target_mean_cells=("target_mean_cells", "mean"),
            validation_mean_cells=("validation_mean_cells", "mean"),
            mean_validation_se_cells=("validation_mean_se_cells", "mean"),
            mean_calibration_se_cells=("calibration_mean_se_cells", "mean"),
            mean_combined_se_cells=("combined_mean_se_cells", "mean"),
            mean_error_cells=("mean_error_cells", "mean"),
            max_abs_error_cells=("mean_error_cells", lambda x: float(np.max(np.abs(x)))),
            mean_baseline_rate=("estimated_baseline_rate_per_month", "mean"),
            baseline_rate_min=("estimated_baseline_rate_per_month", "min"),
            baseline_rate_max=("estimated_baseline_rate_per_month", "max"),
        )
    )
    mean_agg["mean_error_in_combined_se"] = (
        mean_agg["mean_error_cells"] / mean_agg["mean_combined_se_cells"]
    )

    summary = frames["first_passage_summary"].copy()
    summary["p10_p90_width_months"] = (
        summary["p90_calendar_months_among_crossed"]
        - summary["p10_calendar_months_among_crossed"]
    )
    summary_agg = (
        summary.groupby(["beta", "threshold_cells_per_mm2"], as_index=False)
        .agg(
            mean_crossing_fraction=("fraction_crossed_by_360m", "mean"),
            median_months=("median_calendar_months_among_crossed", "mean"),
            median_min=("median_calendar_months_among_crossed", "min"),
            median_max=("median_calendar_months_among_crossed", "max"),
            p10_months=("p10_calendar_months_among_crossed", "mean"),
            p90_months=("p90_calendar_months_among_crossed", "mean"),
            p10_p90_width_months=("p10_p90_width_months", "mean"),
            width_min=("p10_p90_width_months", "min"),
            width_max=("p10_p90_width_months", "max"),
        )
    )

    cdf = frames["first_passage_cdf"].copy()
    cdf_agg = (
        cdf.groupby(
            ["beta", "threshold_cells_per_mm2", "calendar_time_months"],
            as_index=False,
        )
        .agg(
            mean_risk=("first_passage_probability", "mean"),
            min_risk=("first_passage_probability", "min"),
            max_risk=("first_passage_probability", "max"),
            mean_crossings=("crossings", "mean"),
            validation_replicates=("validation_replicates", "mean"),
        )
    )
    # Two independent validation runs are averaged. The displayed uncertainty
    # combines conditional binomial variance and observed run-to-run spread;
    # it remains conditional on the estimated time-change procedure.
    cdf_se_rows = []
    for keys, group in cdf.groupby(
        ["beta", "threshold_cells_per_mm2", "calendar_time_months"]
    ):
        ps = group["first_passage_probability"].to_numpy(float)
        ns = group["validation_replicates"].to_numpy(float)
        within = np.mean(ps * (1.0 - ps) / ns)
        between = np.var(ps, ddof=1) if len(ps) > 1 else 0.0
        se_mean = np.sqrt(within / len(ps) + between / len(ps))
        cdf_se_rows.append((*keys, se_mean))
    cdf_se = pd.DataFrame(
        cdf_se_rows,
        columns=[
            "beta", "threshold_cells_per_mm2", "calendar_time_months",
            "risk_se_across_runs",
        ],
    )
    cdf_agg = cdf_agg.merge(
        cdf_se,
        on=["beta", "threshold_cells_per_mm2", "calendar_time_months"],
        how="left",
    )
    cdf_agg["risk_95_lower"] = np.maximum(
        0.0, cdf_agg["mean_risk"] - 1.96 * cdf_agg["risk_se_across_runs"]
    )
    cdf_agg["risk_95_upper"] = np.minimum(
        1.0, cdf_agg["mean_risk"] + 1.96 * cdf_agg["risk_se_across_runs"]
    )

    # Compare each beta with the independent reference within each replicate,
    # then average the two replicate-specific differences.
    differences = []
    for seed, seed_frame in cdf.groupby("replicate_seed"):
        for (threshold, time), group in seed_frame.groupby(
            ["threshold_cells_per_mm2", "calendar_time_months"]
        ):
            reference = group.loc[group.beta == 0.0].iloc[0]
            for _, row in group.loc[group.beta != 0.0].iterrows():
                p1 = float(row.first_passage_probability)
                p0 = float(reference.first_passage_probability)
                n1 = float(row.validation_replicates)
                n0 = float(reference.validation_replicates)
                se = np.sqrt(p1 * (1.0 - p1) / n1 + p0 * (1.0 - p0) / n0)
                delta = p1 - p0
                differences.append(
                    {
                        "replicate_seed": int(seed),
                        "beta": float(row.beta),
                        "threshold_cells_per_mm2": float(threshold),
                        "calendar_time_months": float(time),
                        "risk_difference_vs_beta0": delta,
                        "conditional_difference_se": se,
                        "conditional_difference_z": delta / se if se > 0.0 else np.nan,
                    }
                )
    diff = pd.DataFrame(differences)
    diff_agg = (
        diff.groupby(["beta", "threshold_cells_per_mm2", "calendar_time_months"], as_index=False)
        .agg(
            mean_risk_difference_vs_beta0=("risk_difference_vs_beta0", "mean"),
            min_risk_difference_across_runs=("risk_difference_vs_beta0", "min"),
            max_risk_difference_across_runs=("risk_difference_vs_beta0", "max"),
            mean_conditional_se=("conditional_difference_se", "mean"),
            min_abs_z_across_runs=("conditional_difference_z", lambda x: float(np.min(np.abs(x)))),
        )
    )

    hazard = frames["baseline_hazard"]
    hazard_agg = (
        hazard.groupby(["beta", "calendar_time_months"], as_index=False)
        .agg(
            mean_baseline_rate=("estimated_baseline_rate_per_month", "mean"),
            min_baseline_rate=("estimated_baseline_rate_per_month", "min"),
            max_baseline_rate=("estimated_baseline_rate_per_month", "max"),
        )
    )
    return mean_agg, summary_agg, cdf_agg, diff_agg, hazard_agg


def make_figures(mean, summary, cdf, hazard):
    figures = OUT / "figures"
    figures.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(9, 5))
    for beta, group in mean.groupby("beta"):
        group = group.sort_values("calendar_time_months")
        center = group.mean_error_cells.to_numpy(float)
        half = 1.96 * group.mean_combined_se_cells.to_numpy(float)
        x = group.calendar_time_months.to_numpy(float)
        ax.plot(x, center, linewidth=1.3, label=f"beta={beta:g}")
        ax.fill_between(x, center - half, center + half, alpha=0.12)
    ax.axhline(0.0, linewidth=1.0)
    ax.set_xlabel("Calendar time (months)")
    ax.set_ylabel("Validation mean minus target (cells)")
    ax.set_title("Full-trajectory mean-match validation")
    ax.legend(ncol=3, frameon=False)
    fig.tight_layout()
    fig.savefig(figures / "mean_match_residuals.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(9, 5))
    for beta, group in hazard.groupby("beta"):
        ax.plot(
            group.calendar_time_months,
            group.mean_baseline_rate,
            linewidth=1.5,
            label=f"beta={beta:g}",
        )
    ax.set_xlabel("Calendar time (months)")
    ax.set_ylabel("Estimated baseline hazard multiplier per month")
    ax.set_title("Beta-specific deterministic baseline schedule")
    ax.legend(ncol=3, frameon=False)
    fig.tight_layout()
    fig.savefig(figures / "baseline_hazard_schedule.png", dpi=180)
    plt.close(fig)

    for threshold in sorted(cdf.threshold_cells_per_mm2.unique()):
        fig, ax = plt.subplots(figsize=(9, 5))
        selected = cdf[cdf.threshold_cells_per_mm2 == threshold]
        for beta, group in selected.groupby("beta"):
            group = group.sort_values("calendar_time_months")
            ax.plot(
                group.calendar_time_months,
                group.mean_risk,
                linewidth=1.4,
                label=f"beta={beta:g}",
            )
            ax.fill_between(
                group.calendar_time_months,
                group.risk_95_lower,
                group.risk_95_upper,
                alpha=0.10,
            )
        ax.set_xlabel("Calendar time (months)")
        ax.set_ylabel("First-passage probability")
        ax.set_ylim(0.0, 1.0)
        ax.set_title(f"First-passage CDF: {threshold:.0f} cells/mm² boundary")
        ax.legend(ncol=3, frameon=False)
        fig.tight_layout()
        fig.savefig(figures / f"first_passage_cdf_{int(threshold)}.png", dpi=180)
        plt.close(fig)

    fig, ax = plt.subplots(figsize=(9, 5))
    for threshold, group in summary.groupby("threshold_cells_per_mm2"):
        group = group.sort_values("beta")
        ax.plot(
            group.beta,
            group.p10_p90_width_months,
            marker="o",
            linewidth=1.5,
            label=f"{threshold:.0f} cells/mm²",
        )
        ax.fill_between(
            group.beta,
            group.width_min,
            group.width_max,
            alpha=0.15,
        )
    ax.set_xlabel("Interaction parameter beta")
    ax.set_ylabel("p90 - p10 first-passage width (months)")
    ax.set_title("First-passage dispersion under full mean matching")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(figures / "first_passage_quantile_widths.png", dpi=180)
    plt.close(fig)


def main():
    import argparse
    global RUN_DIRS, OUT
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dirs", nargs=2, type=Path)
    parser.add_argument("--output-dir", type=Path)
    args=parser.parse_args()
    if args.run_dirs:
        RUN_DIRS=args.run_dirs
    if args.output_dir:
        OUT=args.output_dir
    OUT.mkdir(parents=True, exist_ok=True)
    frames, metadata = load_runs()
    mean, summary, cdf, differences, hazard = aggregate(frames)
    mean.to_csv(OUT / "mean_match_validation_aggregate.csv", index=False)
    summary.to_csv(OUT / "first_passage_summary_aggregate.csv", index=False)
    cdf.to_csv(OUT / "first_passage_cdf_aggregate.csv", index=False)
    differences.to_csv(OUT / "first_passage_cdf_differences_vs_beta0.csv", index=False)
    hazard.to_csv(OUT / "baseline_hazard_aggregate.csv", index=False)
    (OUT / "replicate_metadata.json").write_text(
        json.dumps(metadata, indent=2), encoding="utf-8"
    )
    make_figures(mean, summary, cdf, hazard)
    print(f"Aggregated {len(metadata)} independent runs into {OUT}")
    print("\n500 cells/mm^2 first-passage quantile summary:")
    print(
        summary[summary.threshold_cells_per_mm2 == 500.0][
            ["beta", "median_months", "p10_months", "p90_months", "p10_p90_width_months"]
        ].to_string(index=False)
    )
    print("\nMean-match validation: maximum absolute residual in combined SEs")
    for beta, group in mean.groupby("beta"):
        print(
            f"beta={beta:+.1f}: "
            f"{np.max(np.abs(group.mean_error_in_combined_se)):.2f}"
        )


if __name__ == "__main__":
    main()
