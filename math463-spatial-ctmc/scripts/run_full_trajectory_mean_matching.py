#!/usr/bin/env python3
"""Validate full-trajectory mean matching with independent CTMC samples.

The calibration sample estimates the unit-baseline mean curve for each beta.
A deterministic inverse-mean clock maps the reference exponential trajectory
onto that curve. A separate validation sample then estimates the matched mean
and first-passage distributions. No patient-level data are used.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from corneal_ctmc.mean_matching import MeanMatchedClock  # noqa: E402
from corneal_ctmc.seed_plan import build_seed_plan
from corneal_ctmc.model import hexagonal_torus, simulate_many  # noqa: E402


def wilson_interval(successes: int, trials: int, z: float = 1.959963984540054):
    if trials <= 0:
        return float("nan"), float("nan"), float("nan")
    p = successes / trials
    denom = 1.0 + z * z / trials
    center = (p + z * z / (2.0 * trials)) / denom
    half = (
        z
        * math.sqrt(p * (1.0 - p) / trials + z * z / (4.0 * trials * trials))
        / denom
    )
    return p, max(0.0, center - half), min(1.0, center + half)


def write_csv(path: Path, rows: list[dict]):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--config",
        default=str(ROOT / "config" / "default.json"),
        help="Existing MATH 463 model configuration.",
    )
    parser.add_argument(
        "--output-dir",
        default=None,
    )
    parser.add_argument("--calibration-replicates", type=int, default=400)
    parser.add_argument("--validation-replicates", type=int, default=800)
    parser.add_argument("--s-max", type=float, default=12.0)
    parser.add_argument("--s-grid-points", type=int, default=1201)
    parser.add_argument("--seed", type=int, default=20261212)
    parser.add_argument("--seed-plan-master", type=int, default=2026121401)
    parser.add_argument("--seed-plan-slot", type=int, default=None)
    parser.add_argument("--seed-plan-slots", type=int, default=8)
    parser.add_argument("--save-bootstrap-inputs", action="store_true",
                        help="Save trajectory-level calibration counts and validation passage times.")
    parser.add_argument("--legacy-seeds", action="store_true")
    args = parser.parse_args()
    if args.output_dir is None:
        parser.error("Specify --output-dir explicitly to preserve archived runs")
    if Path(args.output_dir).exists() and any(Path(args.output_dir).iterdir()):
        parser.error("Output directory must be empty to avoid overwriting research evidence")
    if args.seed_plan_slots < 2:
        parser.error("--seed-plan-slots must be at least 2")
    if args.seed_plan_slot is not None and not (0 <= args.seed_plan_slot < args.seed_plan_slots):
        parser.error("--seed-plan-slot must lie in [0, seed-plan-slots)")
    if args.legacy_seeds == (args.seed_plan_slot is not None):
        parser.error("Choose exactly one: --seed-plan-slot or --legacy-seeds")

    if args.calibration_replicates < 2 or args.validation_replicates < 2:
        raise ValueError("Use at least two calibration and validation replicates.")
    if args.s_max <= 0.0 or args.s_grid_points < 101:
        raise ValueError("Use s_max > 0 and at least 101 operational grid points.")

    cfg = json.loads(Path(args.config).read_text(encoding="utf-8"))
    neighbours, _, degrees = hexagonal_torus(
        int(cfg["n_rows"]), int(cfg["n_cols"])
    )
    n_cells = int(neighbours.shape[0])
    initial_ecd = float(cfg["initial_ecd_cells_per_mm2"])
    early_loss = float(cfg["early_postoperative_loss_fraction"])
    mu = float(cfg["effective_net_loss_rate_per_month"])
    initial_mean = n_cells * (1.0 - early_loss)
    betas = [float(value) for value in cfg["interaction_betas"]]
    plan, plan_hash = (None,None) if args.legacy_seeds else build_seed_plan(
        args.seed_plan_master, betas, args.calibration_replicates,
        args.validation_replicates, slots=args.seed_plan_slots)
    def planned(k, role):
        return None if plan is None else plan[args.seed_plan_slot,k,role]
    threshold_density = [
        float(value) for value in cfg["density_thresholds_cells_per_mm2"]
    ]
    threshold_counts = [
        int(math.floor(value * n_cells / initial_ecd))
        for value in threshold_density
    ]
    configured_times = np.asarray(
        [float(value) for value in cfg["observation_times_months"]],
        dtype=float,
    )
    max_calendar_time = float(np.max(configured_times))
    six_month_grid = np.arange(0.0, max_calendar_time + 1e-9, 6.0)
    calendar_times = np.unique(
        np.concatenate(([0.0], configured_times, six_month_grid))
    )
    if calendar_times[0] != 0.0:
        raise ValueError("The observation schedule must include calendar time zero.")

    s_grid = np.linspace(0.0, args.s_max, args.s_grid_points)
    target_means = initial_mean * np.exp(-mu * calendar_times)
    minimum_target = float(target_means[-1])
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    mean_rows = []
    passage_rows = []
    passage_summary_rows = []
    calibration_rows = []
    hazard_rows = []
    bootstrap_inputs = {}
    dense_calendar = np.linspace(0.0, float(calendar_times[-1]), 361)
    for beta_index, beta in enumerate(betas):
        calibration_counts_for_bootstrap = None
        if beta == 0.0:
            # The independent reference curve is known exactly, so no
            # calibration Monte Carlo is needed for this control.
            calibration_mean = initial_mean * np.exp(-s_grid)
            calibration_se_curve = np.zeros_like(s_grid)
            calibration_source = "analytic_independent_control"
        else:
            calibration_counts, _, _, _ = simulate_many(
                neighbours,
                degrees,
                beta=beta,
                lambda0=1.0,
                early_loss_fraction=early_loss,
                thresholds=[0],
                observation_times=s_grid,
                tmax=float(args.s_max),
                n_replicates=int(args.calibration_replicates),
                seed=int(args.seed + 100000 + 10000 * beta_index),
                seed_pairs=planned(beta_index,"cal"),
            )
            calibration_counts_for_bootstrap = calibration_counts
            calibration_mean = np.mean(calibration_counts, axis=0)
            if calibration_mean[0] <= 0.0:
                raise ArithmeticError("Calibration sample has zero initial survivors.")
            # Normalize only the initial empirical count to its known
            # expectation. This removes initial-binomial sampling noise while
            # preserving the empirical shape and monotonicity of m_beta(s).
            initial_scale = initial_mean / calibration_mean[0]
            calibration_mean *= initial_scale
            # Delta-method approximation to calibration-curve uncertainty.
            # It treats the initial normalization factor as fixed; the omitted
            # ratio uncertainty is small for the large calibration samples used.
            calibration_se_curve = (
                np.std(calibration_counts, axis=0, ddof=1)
                / math.sqrt(args.calibration_replicates)
                * initial_scale
            )
            calibration_source = "independent_calibration_sample"

        if np.any(np.diff(calibration_mean) > 1e-8):
            raise ArithmeticError(f"Non-monotone calibration mean for beta={beta}.")
        if calibration_mean[-1] > minimum_target:
            raise ValueError(
                f"Operational horizon s_max={args.s_max} is too short for beta={beta}: "
                f"estimated terminal mean {calibration_mean[-1]:.3f} exceeds "
                f"the minimum target {minimum_target:.3f}. Increase --s-max."
            )

        clock = MeanMatchedClock(
            operational_times=s_grid,
            mean_counts=calibration_mean,
            initial_mean=initial_mean,
            reference_hazard_per_month=mu,
        )
        operational_observation_times = np.asarray(
            clock.operational_time(calendar_times), dtype=float
        )
        if np.any(np.diff(operational_observation_times) < -1e-10):
            raise ArithmeticError("The calibrated operational clock is not monotone.")

        validation_counts, validation_taus, _, _ = simulate_many(
            neighbours,
            degrees,
            beta=beta,
            lambda0=1.0,
            early_loss_fraction=early_loss,
            thresholds=threshold_counts,
            observation_times=operational_observation_times,
            tmax=float(operational_observation_times[-1]),
            n_replicates=int(args.validation_replicates),
            seed=int(args.seed + 200000 + 10000 * beta_index),
            seed_pairs=planned(beta_index,"val"),
        )
        if args.save_bootstrap_inputs:
            beta_tag = f"{beta:+.1f}".replace("+", "p").replace("-", "m").replace(".", "_")
            bootstrap_inputs[f"validation_tau_{beta_tag}"] = np.asarray(validation_taus, dtype=np.float64)
            if calibration_counts_for_bootstrap is not None:
                bootstrap_inputs[f"calibration_counts_{beta_tag}"] = np.rint(
                    calibration_counts_for_bootstrap
                ).astype(np.uint16)
        validation_mean = np.mean(validation_counts, axis=0)
        validation_se = np.std(validation_counts, axis=0, ddof=1) / math.sqrt(
            args.validation_replicates
        )
        validation_ecd = validation_mean * (initial_ecd / n_cells)
        validation_ecd_se = validation_se * (initial_ecd / n_cells)
        calibration_se_at_observations = np.interp(
            operational_observation_times, s_grid, calibration_se_curve
        )
        combined_mean_se = np.sqrt(
            validation_se**2 + calibration_se_at_observations**2
        )

        dense_rate = np.asarray(clock.baseline_rate(dense_calendar))
        rate_at_observations = np.interp(
            calendar_times, dense_calendar, dense_rate
        )

        for i, calendar_time in enumerate(calendar_times):
            target = float(target_means[i])
            observed = float(validation_mean[i])
            se = float(validation_se[i])
            mean_rows.append(
                {
                    "beta": beta,
                    "calendar_time_months": float(calendar_time),
                    "operational_time": float(operational_observation_times[i]),
                    "estimated_baseline_rate_per_month": float(rate_at_observations[i]),
                    "target_mean_cells": target,
                    "validation_mean_cells": observed,
                    "validation_mean_se_cells": se,
                    "calibration_mean_se_cells": float(calibration_se_at_observations[i]),
                    "combined_mean_se_cells": float(combined_mean_se[i]),
                    "mean_error_cells": observed - target,
                    "mean_error_in_combined_se": (
                        (observed - target) / combined_mean_se[i]
                        if combined_mean_se[i] > 0.0 else 0.0
                    ),
                    "relative_mean_error": (observed - target) / target,
                    "target_ecd_cells_per_mm2": target * initial_ecd / n_cells,
                    "validation_mean_ecd_cells_per_mm2": float(validation_ecd[i]),
                    "validation_mean_ecd_se": float(validation_ecd_se[i]),
                    "calibration_source": calibration_source,
                }
            )
            hazard_rows.append(
                {
                    "beta": beta,
                    "calendar_time_months": float(calendar_time),
                    "operational_time": float(operational_observation_times[i]),
                    "estimated_baseline_rate_per_month": float(rate_at_observations[i]),
                }
            )

        for j, density_threshold in enumerate(threshold_density):
            tau_operational = validation_taus[:, j]
            tau_calendar = np.asarray(
                clock.first_passage_calendar_times(tau_operational), dtype=float
            )
            finite_calendar = tau_calendar[np.isfinite(tau_calendar)]
            n_crossed = int(finite_calendar.size)
            passage_summary_rows.append(
                {
                    "beta": beta,
                    "threshold_cells_per_mm2": density_threshold,
                    "threshold_count": threshold_counts[j],
                    "validation_replicates": int(args.validation_replicates),
                    "crossed_by_360m": n_crossed,
                    "fraction_crossed_by_360m": n_crossed / args.validation_replicates,
                    "median_calendar_months_among_crossed": (
                        float(np.median(finite_calendar)) if n_crossed else float("nan")
                    ),
                    "mean_calendar_months_among_crossed": (
                        float(np.mean(finite_calendar)) if n_crossed else float("nan")
                    ),
                    "p10_calendar_months_among_crossed": (
                        float(np.quantile(finite_calendar, 0.10)) if n_crossed else float("nan")
                    ),
                    "p90_calendar_months_among_crossed": (
                        float(np.quantile(finite_calendar, 0.90)) if n_crossed else float("nan")
                    ),
                }
            )
            for i, calendar_time in enumerate(calendar_times):
                op_time = float(operational_observation_times[i])
                successes = int(
                    np.sum(np.isfinite(tau_operational) & (tau_operational <= op_time))
                )
                risk, lower, upper = wilson_interval(
                    successes, int(args.validation_replicates)
                )
                passage_rows.append(
                    {
                        "beta": beta,
                        "threshold_cells_per_mm2": density_threshold,
                        "threshold_count": threshold_counts[j],
                        "calendar_time_months": float(calendar_time),
                        "operational_time": op_time,
                        "crossings": successes,
                        "validation_replicates": int(args.validation_replicates),
                        "first_passage_probability": risk,
                        "wilson_95_lower": lower,
                        "wilson_95_upper": upper,
                    }
                )

        for grid_index, (s_value, mean_value) in enumerate(zip(s_grid, calibration_mean)):
            calibration_rows.append(
                {
                    "beta": beta,
                    "operational_time": float(s_value),
                    "calibration_mean_cells": float(mean_value),
                    "calibration_mean_se_cells": float(calibration_se_curve[grid_index]),
                    "calibration_source": calibration_source,
                }
            )

    bootstrap_inputs_path = None
    bootstrap_inputs_sha256 = None
    if args.save_bootstrap_inputs:
        bootstrap_inputs_path = output_dir / "bootstrap_inputs.npz"
        np.savez_compressed(bootstrap_inputs_path, **bootstrap_inputs)
        bootstrap_inputs_sha256 = hashlib.sha256(bootstrap_inputs_path.read_bytes()).hexdigest()

    write_csv(output_dir / "mean_match_validation.csv", mean_rows)
    write_csv(output_dir / "first_passage_cdf.csv", passage_rows)
    write_csv(output_dir / "first_passage_summary.csv", passage_summary_rows)
    write_csv(output_dir / "baseline_hazard.csv", hazard_rows)
    write_csv(output_dir / "calibration_mean_curves.csv", calibration_rows)

    metadata = {
        "experiment": "full_trajectory_mean_matching",
        "date": "2026-12-12",
        "graph": "periodic degree-six hexagonal lattice",
        "n_cells": n_cells,
        "initial_mean_cells": initial_mean,
        "early_postoperative_loss_fraction": early_loss,
        "reference_hazard_per_month": mu,
        "target_mean_curve": "m_star(t) = n_cells * (1 - early_loss) * exp(-mu*t)",
        "betas": betas,
        "threshold_densities_cells_per_mm2": threshold_density,
        "threshold_counts": threshold_counts,
        "calendar_observation_times_months": calendar_times.tolist(),
        "calendar_grid_step_months": 6.0,
        "calibration_replicates_per_interacting_beta": int(args.calibration_replicates),
        "validation_replicates_per_beta": int(args.validation_replicates),
        "operational_time_grid": {
            "minimum": 0.0,
            "maximum": float(args.s_max),
            "points": int(args.s_grid_points),
        },
        "seed": int(args.seed),
        "seed_allocation": "legacy_with_replacement" if plan is None else "shared_without_replacement_PCG64",
        "seed_plan_master": None if plan is None else args.seed_plan_master,
        "seed_plan_slot": args.seed_plan_slot,
        "seed_plan_slots": None if args.legacy_seeds else int(args.seed_plan_slots),
        "seed_plan_sha256": plan_hash,
        "bootstrap_inputs_saved": bool(args.save_bootstrap_inputs),
        "bootstrap_inputs_file": None if bootstrap_inputs_path is None else bootstrap_inputs_path.name,
        "bootstrap_inputs_sha256": bootstrap_inputs_sha256,
        "numpy_version": np.__version__,
        "calibration_method": (
            "Independent unit-baseline CTMC sample; empirical mean curve normalized "
            "at s=0 to the known initial expectation. Beta=0 uses the exact "
            "independent exponential mean curve."
        ),
        "validation_method": (
            "Independent CTMC sample evaluated at the inverse-mean operational "
            "times. First-passage CDFs are computed by comparing operational "
            "threshold times with the calibrated clock."
        ),
        "interpretation": (
            "The beta-specific deterministic time change is a model-comparison "
            "device that matches the entire expected-count trajectory. It is not "
            "a patient-level parameter estimate or a clinical prediction."
        ),
    }
    (output_dir / "metadata.json").write_text(
        json.dumps(metadata, indent=2), encoding="utf-8"
    )

    print("Full-trajectory mean-matching experiment complete.")
    print(f"Output directory: {output_dir}")
    print("\nValidation mean errors (cells):")
    for row in mean_rows:
        if row["calendar_time_months"] in (60.0, 180.0, 360.0):
            print(
                f"beta={row['beta']:>4.1f}, t={row['calendar_time_months']:>5.0f}m, "
                f"error={row['mean_error_cells']:>8.3f}, "
                f"combined_SE={row['combined_mean_se_cells']:>7.3f}, "
                f"lambda0={row['estimated_baseline_rate_per_month']:.6f}"
            )
    print("\nFirst-passage summary:")
    for row in passage_summary_rows:
        print(
            f"beta={row['beta']:>4.1f}, threshold={row['threshold_cells_per_mm2']:>4.0f}, "
            f"crossed={row['fraction_crossed_by_360m']:.3f}, "
            f"median among crossed={row['median_calendar_months_among_crossed']:.2f}m"
        )


if __name__ == "__main__":
    main()
