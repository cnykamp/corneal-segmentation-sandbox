#!/usr/bin/env python3
"""Run the core mean-matched spatial CTMC sensitivity experiment.

This compact runner writes mean-density trajectories, lambda calibration, and
first-passage summaries. Extended figure and equal-density snapshot analyses
are documented in the full local project package.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from corneal_ctmc.model import (  # noqa: E402
    hexagonal_torus,
    simulate_many,
    independent_expected_count,
    density_from_count,
)


def calibrate_lambda(neighbours, degrees, cfg, beta, target_mean_count):
    t_cal = float(cfg["calibration_time_months"])
    reps = int(cfg["n_calibration_replicates"])
    iterations = int(cfg["calibration_iterations"])
    lam_ref = float(cfg["effective_net_loss_rate_per_month"])
    lo, hi = (0.001, lam_ref) if beta >= 0.0 else (lam_ref, 0.03)
    for it in range(iterations):
        mid = 0.5 * (lo + hi)
        counts, _, _, _ = simulate_many(
            neighbours, degrees, beta, mid,
            cfg["early_postoperative_loss_fraction"],
            [0], [t_cal], t_cal, reps,
            seed=int(cfg["random_seed"]) + 10000 + it,
        )
        mean_count = float(np.nanmean(counts[:, 0]))
        if mean_count > target_mean_count:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=str(ROOT / "config" / "default.json"))
    parser.add_argument("--output-dir", default=str(ROOT / "results"))
    args = parser.parse_args()
    cfg = json.loads(Path(args.config).read_text(encoding="utf-8"))
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    neighbours, _, degrees = hexagonal_torus(int(cfg["n_rows"]), int(cfg["n_cols"]))
    n_cells = len(neighbours)
    initial_ecd = float(cfg["initial_ecd_cells_per_mm2"])
    early_loss = float(cfg["early_postoperative_loss_fraction"])
    lambda_ref = float(cfg["effective_net_loss_rate_per_month"])
    betas = [float(x) for x in cfg["interaction_betas"]]
    thresholds_density = [float(x) for x in cfg["density_thresholds_cells_per_mm2"]]
    thresholds_count = [int(math.floor(x * n_cells / initial_ecd)) for x in thresholds_density]
    obs_times = [float(x) for x in cfg["observation_times_months"]]
    tmax = float(cfg["simulation_horizon_months"])
    n_reps = int(cfg["n_replicates"])
    seed0 = int(cfg["random_seed"])
    t_cal = float(cfg["calibration_time_months"])

    target_count = independent_expected_count(n_cells, early_loss, lambda_ref, t_cal)
    lambdas = {
        beta: (lambda_ref if beta == 0.0 else calibrate_lambda(neighbours, degrees, cfg, beta, target_count))
        for beta in betas
    }

    lambda_rows, trajectory_rows, passage_rows = [], [], []
    horizons = [60, 120, 180, 240, 360]
    for beta in betas:
        lam = lambdas[beta]
        counts, taus, _, _ = simulate_many(
            neighbours, degrees, beta, lam, early_loss, thresholds_count,
            obs_times, tmax, n_reps,
            seed=seed0 + int(beta * 1000) + 50000,
        )
        ecd = density_from_count(counts, n_cells, initial_ecd)
        lambda_rows.append({
            "beta": beta,
            "lambda0_per_month": lam,
            "target_mean_count_at_60m": target_count,
            "mean_count_at_60m": float(np.nanmean(counts[:, obs_times.index(60.0)])),
        })
        for k, t in enumerate(obs_times):
            vals = ecd[:, k]
            trajectory_rows.append({
                "beta": beta,
                "lambda0_per_month": lam,
                "time_months": t,
                "mean_ecd": float(np.nanmean(vals)),
                "sd_ecd": float(np.nanstd(vals, ddof=1)),
                "p2_5_ecd": float(np.nanquantile(vals, 0.025)),
                "p97_5_ecd": float(np.nanquantile(vals, 0.975)),
            })
        for j, threshold in enumerate(thresholds_density):
            vals = taus[:, j]
            finite = vals[np.isfinite(vals)]
            row = {
                "beta": beta,
                "threshold_cells_per_mm2": threshold,
                "n_replicates": len(vals),
                "fraction_crossed_by_360m": len(finite) / len(vals),
                "mean_first_passage_months_among_crossed": float(np.mean(finite)) if len(finite) else np.nan,
                "median_first_passage_months": float(np.median(finite)) if len(finite) else np.nan,
                "p10_first_passage_months": float(np.quantile(finite, 0.10)) if len(finite) else np.nan,
                "p90_first_passage_months": float(np.quantile(finite, 0.90)) if len(finite) else np.nan,
            }
            for horizon in horizons:
                row[f"prob_crossed_by_{horizon}m"] = float(np.mean(np.isfinite(vals) & (vals <= horizon)))
            passage_rows.append(row)

    pd.DataFrame(lambda_rows).to_csv(out / "lambda_calibration.csv", index=False)
    pd.DataFrame(trajectory_rows).to_csv(out / "mean_density_trajectories.csv", index=False)
    pd.DataFrame(passage_rows).to_csv(out / "first_passage_summary.csv", index=False)
    metadata = {
        "graph": "periodic degree-six hexagonal lattice",
        "n_cells": n_cells,
        "betas": betas,
        "n_replicates": n_reps,
        "horizon_months": tmax,
        "calibration_time_months": t_cal,
        "matched_expected_survivors_at_60m": target_count,
        "interpretation": "simulation scenarios; beta is not estimated from clinical data",
    }
    (out / "experiment_metadata.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print("Core mean-matched CTMC experiments complete.")
    print(pd.DataFrame(lambda_rows).to_string(index=False))


if __name__ == "__main__":
    main()
