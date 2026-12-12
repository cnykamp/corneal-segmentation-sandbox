#!/usr/bin/env python3
"""Graph-family robustness experiment for the mean-matched endothelial CTMC.

The experiment compares a regular hexagonal torus, a degree-preserving
rewiring of that torus, and two periodic Voronoi graphs whose exact-six
neighbor fractions are close to central FECD morphometry summaries.

The Voronoi graphs are synthetic morphology-informed stress tests. They are
not reconstructed from patient images and do not estimate beta.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import Delaunay
from scipy.stats import binom

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from corneal_ctmc.mean_matching import MeanMatchedClock
from corneal_ctmc.model import hexagonal_torus, simulate_many


def write_csv(path: Path, rows: list[dict]):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(rows[0]), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def wrap_to_periodic_domain(points, n_rows, n_cols):
    a1 = np.array([float(n_cols), 0.0])
    a2 = np.array([0.5 * n_rows, math.sqrt(3.0) * 0.5 * n_rows])
    basis = np.column_stack((a1, a2))
    fractional = np.linalg.solve(basis, np.asarray(points).T).T
    fractional %= 1.0
    return fractional @ basis.T


def triangular_lattice_points(n_rows, n_cols, jitter, seed):
    rng = np.random.default_rng(seed)
    points = np.array([
        [q + 0.5 * r, math.sqrt(3.0) * 0.5 * r]
        for r in range(n_rows)
        for q in range(n_cols)
    ], dtype=float)
    if jitter:
        points += rng.uniform(-jitter, jitter, size=points.shape)
    return wrap_to_periodic_domain(points, n_rows, n_cols)


def clustered_periodic_points(n_rows, n_cols, n_clusters, points_per_cluster,
                              sigma, seed):
    n = n_rows * n_cols
    if n_clusters * points_per_cluster != n:
        raise ValueError("Cluster count times points per cluster must equal n.")
    rng = np.random.default_rng(seed)
    a1 = np.array([float(n_cols), 0.0])
    a2 = np.array([0.5 * n_rows, math.sqrt(3.0) * 0.5 * n_rows])
    basis = np.column_stack((a1, a2))
    centers_uv = rng.random((n_clusters, 2))
    centers = centers_uv @ basis.T
    points = np.repeat(centers, points_per_cluster, axis=0)
    points += rng.normal(0.0, sigma, size=(n, 2))
    return wrap_to_periodic_domain(points, n_rows, n_cols)


def periodic_delaunay_adjacency(points, n_rows, n_cols):
    """Delaunay adjacency on a flat torus using a 3x3 periodic tiling."""
    n = len(points)
    a1 = np.array([float(n_cols), 0.0])
    a2 = np.array([0.5 * n_rows, math.sqrt(3.0) * 0.5 * n_rows])
    tiled_points = []
    original_ids = []
    central_tile = []
    for u in (-1, 0, 1):
        for v in (-1, 0, 1):
            shift = u * a1 + v * a2
            tiled_points.extend(points + shift)
            original_ids.extend(range(n))
            central_tile.extend([u == 0 and v == 0] * n)
    tiled_points = np.asarray(tiled_points, dtype=float)
    original_ids = np.asarray(original_ids, dtype=np.int64)
    central_tile = np.asarray(central_tile, dtype=bool)
    triangulation = Delaunay(tiled_points)

    adjacency = [set() for _ in range(n)]
    for simplex in triangulation.simplices:
        for a, b in (
            (int(simplex[0]), int(simplex[1])),
            (int(simplex[1]), int(simplex[2])),
            (int(simplex[2]), int(simplex[0])),
        ):
            ia, ib = int(original_ids[a]), int(original_ids[b])
            if ia == ib:
                continue
            if central_tile[a]:
                adjacency[ia].add(ib)
            if central_tile[b]:
                adjacency[ib].add(ia)
    return adjacency


def degree_preserving_rewire(adjacency, swaps, seed):
    """Randomize a simple graph by double-edge swaps, preserving every degree."""
    rng = np.random.default_rng(seed)
    adjacency = [set(row) for row in adjacency]
    edges = [
        (i, j)
        for i in range(len(adjacency))
        for j in adjacency[i]
        if i < j
    ]
    edge_set = set(edges)
    accepted = 0
    attempts = 0
    max_attempts = max(100 * swaps, 1000)
    while accepted < swaps and attempts < max_attempts:
        attempts += 1
        i, j = rng.choice(len(edges), size=2, replace=False)
        a, b = edges[int(i)]
        c, d = edges[int(j)]
        if len({a, b, c, d}) < 4:
            continue
        if rng.random() < 0.5:
            e1 = tuple(sorted((a, d)))
            e2 = tuple(sorted((c, b)))
        else:
            e1 = tuple(sorted((a, c)))
            e2 = tuple(sorted((b, d)))
        if e1 == e2 or e1 in edge_set or e2 in edge_set:
            continue

        old1, old2 = edges[int(i)], edges[int(j)]
        edge_set.remove(old1)
        edge_set.remove(old2)
        for u, v in (old1, old2):
            adjacency[u].remove(v)
            adjacency[v].remove(u)
        edge_set.add(e1)
        edge_set.add(e2)
        for u, v in (e1, e2):
            adjacency[u].add(v)
            adjacency[v].add(u)
        edges[int(i)] = e1
        edges[int(j)] = e2
        accepted += 1

    if accepted < swaps:
        raise RuntimeError(
            f"Only {accepted}/{swaps} degree-preserving edge swaps succeeded."
        )
    return adjacency, accepted


def component_count(adjacency):
    seen = set()
    components = 0
    for start in range(len(adjacency)):
        if start in seen:
            continue
        components += 1
        seen.add(start)
        stack = [start]
        while stack:
            u = stack.pop()
            for v in adjacency[u]:
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
    return components


def validate_adjacency(adjacency):
    n = len(adjacency)
    for i, row in enumerate(adjacency):
        if i in row:
            raise ValueError("Self-loop in graph.")
        for j in row:
            if i not in adjacency[j]:
                raise ValueError("Graph adjacency is not symmetric.")
    degrees = np.asarray([len(row) for row in adjacency], dtype=np.int64)
    if int(degrees.sum()) != 6 * n:
        raise ValueError("Periodic graph must have mean degree six.")
    components = component_count(adjacency)
    if components != 1:
        raise ValueError(f"Graph is disconnected: {components} components.")
    return degrees


def adjacency_arrays(adjacency):
    degrees = np.asarray([len(row) for row in adjacency], dtype=np.int64)
    max_degree = int(degrees.max())
    neighbors = np.full((len(adjacency), max_degree), -1, dtype=np.int64)
    for i, row in enumerate(adjacency):
        neighbors[i, :len(row)] = np.asarray(sorted(row), dtype=np.int64)
    return neighbors, degrees


def graph_metadata(name, adjacency, target_hex=None, target_grade=None,
                   construction="", construction_seed=None):
    degrees = validate_adjacency(adjacency)
    values, counts = np.unique(degrees, return_counts=True)
    return {
        "graph": name,
        "n_cells": int(len(adjacency)),
        "mean_degree": float(degrees.mean()),
        "minimum_degree": int(degrees.min()),
        "maximum_degree": int(degrees.max()),
        "fraction_exactly_six_neighbors": float(np.mean(degrees == 6)),
        "degree_histogram": json.dumps({
            str(int(k)): int(v) for k, v in zip(values, counts)
        }, sort_keys=True),
        "connected_components": component_count(adjacency),
        "target_central_hex_fraction": target_hex,
        "target_krachmer_grade": target_grade,
        "construction": construction,
        "construction_seed": construction_seed,
    }


def build_graph_families(n_rows, n_cols):
    regular_neighbors, _, _ = hexagonal_torus(n_rows, n_cols)
    n = int(regular_neighbors.shape[0])
    regular = [
        set(int(j) for j in regular_neighbors[i])
        for i in range(n)
    ]

    rewired, accepted = degree_preserving_rewire(
        regular, swaps=25_000, seed=20261214
    )

    jittered_points = triangular_lattice_points(
        n_rows, n_cols, jitter=0.66, seed=123
    )
    jittered = periodic_delaunay_adjacency(
        jittered_points, n_rows, n_cols
    )

    clustered_points = clustered_periodic_points(
        n_rows, n_cols, n_clusters=120, points_per_cluster=5,
        sigma=0.20, seed=42
    )
    clustered = periodic_delaunay_adjacency(
        clustered_points, n_rows, n_cols
    )

    families = [
        (
            "hexagonal_lattice",
            regular,
            None,
            None,
            "Periodic degree-six triangular lattice; reference topology.",
            None,
        ),
        (
            "rewired_degree_six",
            rewired,
            None,
            None,
            f"25,000 accepted double-edge swaps; all degrees remain six ({accepted} accepted).",
            20261214,
        ),
        (
            "voronoi_grade2_hex32",
            jittered,
            0.322302588275,
            2,
            "Periodic Delaunay graph from a jittered triangular point pattern; synthetic and not image-derived.",
            123,
        ),
        (
            "voronoi_clustered_grade5_hex19",
            clustered,
            0.183434559825,
            5,
            "Periodic Delaunay graph from clustered points; synthetic stress test and not image-derived.",
            42,
        ),
    ]
    return [
        (name, adjacency, graph_metadata(
            name, adjacency, target_hex, target_grade, construction, seed
        ))
        for name, adjacency, target_hex, target_grade, construction, seed in families
    ]


def allocate_seed_pairs(rng, n_replicates):
    values = rng.choice(2**31 - 2, size=2 * n_replicates, replace=False) + 1
    return np.asarray(values, dtype=np.int64).reshape(n_replicates, 2)


def wilson(successes, trials, z=1.959963984540054):
    if trials <= 0:
        return float("nan"), float("nan"), float("nan")
    p = successes / trials
    denom = 1.0 + z * z / trials
    center = (p + z * z / (2.0 * trials)) / denom
    half = (
        z * math.sqrt(p * (1.0 - p) / trials + z * z / (4.0 * trials * trials))
        / denom
    )
    return p, max(0.0, center - half), min(1.0, center + half)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--calibration-replicates", type=int, default=100)
    parser.add_argument("--validation-replicates", type=int, default=400)
    parser.add_argument("--bootstrap-replicates", type=int, default=1000)
    parser.add_argument("--s-max", type=float, default=16.0)
    parser.add_argument("--s-grid-points", type=int, default=801)
    parser.add_argument("--seed", type=int, default=2026121601)
    parser.add_argument("--graph-only", action="store_true")
    args = parser.parse_args()

    if args.calibration_replicates < 2 or args.validation_replicates < 20:
        raise ValueError("Use at least 2 calibration and 20 validation replicates.")
    if args.bootstrap_replicates < 200:
        raise ValueError("Use at least 200 bootstrap replicates for percentile intervals.")
    if args.s_max <= 0.0 or args.s_grid_points < 201:
        raise ValueError("Use s_max > 0 and at least 201 operational grid points.")
    if args.output_dir.exists() and any(args.output_dir.iterdir()):
        raise ValueError("Output directory must be empty to preserve previous evidence.")
    args.output_dir.mkdir(parents=True, exist_ok=True)

    config = json.loads(
        (ROOT / "config" / "default.json").read_text(encoding="utf-8")
    )
    n_rows, n_cols = int(config["n_rows"]), int(config["n_cols"])
    initial_ecd = float(config["initial_ecd_cells_per_mm2"])
    early_loss = float(config["early_postoperative_loss_fraction"])
    mu = float(config["effective_net_loss_rate_per_month"])
    betas = [float(x) for x in config["interaction_betas"]]
    density_thresholds = [float(x) for x in config["density_thresholds_cells_per_mm2"]]
    calendar_times = np.arange(0.0, float(config["simulation_horizon_months"]) + 1e-9, 6.0)

    families = build_graph_families(n_rows, n_cols)
    graph_rows = [metadata for _, _, metadata in families]
    write_csv(args.output_dir / "graph_metadata.csv", graph_rows)
    if args.graph_only:
        print(json.dumps(graph_rows, indent=2))
        return

    n_cells = n_rows * n_cols
    initial_mean = n_cells * (1.0 - early_loss)
    threshold_counts = [
        int(math.floor(density * n_cells / initial_ecd))
        for density in density_thresholds
    ]
    s_grid = np.linspace(0.0, args.s_max, args.s_grid_points)
    target_means = initial_mean * np.exp(-mu * calendar_times)
    minimum_target = float(target_means[-1])

    # Draw the complete experiment seed pool in one without-replacement call.
    # Calling choice(replace=False) separately for each batch would still permit
    # collisions across batches, so the global pool is sliced deterministically.
    seed_rng = np.random.default_rng(args.seed)
    total_calibration_pairs = (
        len(families) * (len(betas) - 1) * args.calibration_replicates
    )
    total_validation_pairs = (
        len(families) * len(betas) * args.validation_replicates
    )
    seed_values = seed_rng.choice(
        2**31 - 2,
        size=2 * (total_calibration_pairs + total_validation_pairs),
        replace=False,
    ) + 1
    seed_cursor = 0

    def take_seed_pairs(count):
        nonlocal seed_cursor
        start = seed_cursor
        end = start + 2 * count
        if end > seed_values.size:
            raise RuntimeError("Global seed pool exhausted.")
        seed_cursor = end
        return np.asarray(seed_values[start:end], dtype=np.int64).reshape(count, 2)

    seed_chunks = []
    mean_rows, calibration_rows, cdf_rows, summary_rows = [], [], [], []
    experiment_records = []
    passage_samples = {}
    count_samples = {}

    for graph_index, (graph_name, adjacency, metadata) in enumerate(families):
        neighbors, degrees = adjacency_arrays(adjacency)
        for beta_index, beta in enumerate(betas):
            if beta == 0.0:
                calibration_pairs = None
            else:
                calibration_pairs = take_seed_pairs(args.calibration_replicates)
                seed_chunks.append(calibration_pairs)
            validation_pairs = take_seed_pairs(args.validation_replicates)
            seed_chunks.append(validation_pairs)

            if beta == 0.0:
                calibration_mean = initial_mean * np.exp(-s_grid)
                calibration_se = np.zeros_like(s_grid)
                calibration_method = "analytic_independent_control"
            else:
                calibration_counts, _, _, _ = simulate_many(
                    neighbors,
                    degrees,
                    beta=beta,
                    lambda0=1.0,
                    early_loss_fraction=early_loss,
                    thresholds=[0],
                    observation_times=s_grid,
                    tmax=args.s_max,
                    n_replicates=args.calibration_replicates,
                    seed_pairs=calibration_pairs,
                )
                calibration_mean = np.mean(calibration_counts, axis=0)
                if calibration_mean[0] <= 0.0:
                    raise ArithmeticError("Calibration sample has zero initial survivors.")
                initial_scale = initial_mean / calibration_mean[0]
                calibration_mean = calibration_mean * initial_scale
                calibration_se = (
                    np.std(calibration_counts, axis=0, ddof=1)
                    / math.sqrt(args.calibration_replicates)
                    * initial_scale
                )
                calibration_method = "independent_unit_hazard_calibration"

            if np.any(np.diff(calibration_mean) > 1e-8):
                raise ArithmeticError(
                    f"Non-monotone calibration curve for {graph_name}, beta={beta}."
                )
            if calibration_mean[-1] > minimum_target:
                raise ValueError(
                    f"s_max={args.s_max} is too short for {graph_name}, beta={beta}; "
                    f"terminal calibration mean {calibration_mean[-1]:.3f} "
                    f"exceeds target {minimum_target:.3f}."
                )

            clock = MeanMatchedClock(
                operational_times=s_grid,
                mean_counts=calibration_mean,
                initial_mean=initial_mean,
                reference_hazard_per_month=mu,
            )
            operational_observations = np.asarray(
                clock.operational_time(calendar_times), dtype=float
            )
            if np.any(np.diff(operational_observations) < -1e-10):
                raise ArithmeticError("Operational observation times are not monotone.")

            validation_counts, validation_taus, _, _ = simulate_many(
                neighbors,
                degrees,
                beta=beta,
                lambda0=1.0,
                early_loss_fraction=early_loss,
                thresholds=threshold_counts,
                observation_times=operational_observations,
                tmax=args.s_max,
                n_replicates=args.validation_replicates,
                seed_pairs=validation_pairs,
            )
            validation_means = np.mean(validation_counts, axis=0)
            validation_ses = (
                np.std(validation_counts, axis=0, ddof=1)
                / math.sqrt(args.validation_replicates)
            )
            calendar_taus = clock.first_passage_calendar_times(validation_taus)
            passage_samples[(graph_name, beta)] = np.asarray(calendar_taus).copy()
            count_samples[(graph_name, beta)] = np.asarray(validation_counts).copy()

            for j, s in enumerate(s_grid):
                calibration_rows.append({
                    "graph": graph_name,
                    "beta": beta,
                    "operational_time": float(s),
                    "calibration_mean": float(calibration_mean[j]),
                    "calibration_se": float(calibration_se[j]),
                    "calibration_method": calibration_method,
                })

            for j, t in enumerate(calendar_times):
                mean_rows.append({
                    "graph": graph_name,
                    "beta": beta,
                    "calendar_months": float(t),
                    "target_mean": float(target_means[j]),
                    "validation_mean": float(validation_means[j]),
                    "validation_se": float(validation_ses[j]),
                    "mean_residual": float(validation_means[j] - target_means[j]),
                    "operational_time": float(operational_observations[j]),
                })

            for threshold_index, (density, count_threshold) in enumerate(
                zip(density_thresholds, threshold_counts)
            ):
                tau = calendar_taus[:, threshold_index]
                crossed = np.isfinite(tau)
                finite_tau = tau[crossed]
                if finite_tau.size:
                    p10, median, p90 = np.quantile(finite_tau, [0.1, 0.5, 0.9])
                    width = float(p90 - p10)
                else:
                    p10 = median = p90 = width = float("nan")
                crossed_by_horizon = int(np.sum(crossed & (tau <= calendar_times[-1])))
                frac, frac_lo, frac_hi = wilson(
                    crossed_by_horizon, args.validation_replicates
                )
                summary_rows.append({
                    "graph": graph_name,
                    "beta": beta,
                    "threshold_density_cells_per_mm2": density,
                    "threshold_count": count_threshold,
                    "validation_replicates": args.validation_replicates,
                    "n_crossed_by_horizon": crossed_by_horizon,
                    "fraction_crossed_by_horizon": frac,
                    "fraction_crossed_wilson95_lower": frac_lo,
                    "fraction_crossed_wilson95_upper": frac_hi,
                    "p10_calendar_months_among_crossed": float(p10),
                    "median_calendar_months_among_crossed": float(median),
                    "p90_calendar_months_among_crossed": float(p90),
                    "p10_p90_width_months_among_crossed": width,
                })

                for j, t in enumerate(calendar_times):
                    successes = int(np.sum(crossed & (tau <= t)))
                    cdf, lower, upper = wilson(
                        successes, args.validation_replicates
                    )
                    independent_cdf = float(binom.cdf(
                        count_threshold,
                        n_cells,
                        (1.0 - early_loss) * math.exp(-mu * t),
                    ))
                    cdf_rows.append({
                        "graph": graph_name,
                        "beta": beta,
                        "threshold_density_cells_per_mm2": density,
                        "threshold_count": count_threshold,
                        "calendar_months": float(t),
                        "first_passage_cdf": cdf,
                        "first_passage_cdf_wilson95_lower": lower,
                        "first_passage_cdf_wilson95_upper": upper,
                        "independent_binomial_cdf": independent_cdf,
                        "cdf_difference_vs_independent": cdf - independent_cdf,
                    })

            experiment_records.append({
                "graph": graph_name,
                "beta": beta,
                "calibration_method": calibration_method,
                "calibration_replicates": (
                    0 if calibration_pairs is None else args.calibration_replicates
                ),
                "validation_replicates": args.validation_replicates,
                "calibration_seed_pairs_sha256": (
                    None if calibration_pairs is None else
                    hashlib.sha256(calibration_pairs.astype("<i8").tobytes()).hexdigest()
                ),
                "validation_seed_pairs_sha256": hashlib.sha256(
                    validation_pairs.astype("<i8").tobytes()
                ).hexdigest(),
                "minimum_operational_observation_time": float(operational_observations[0]),
                "maximum_operational_observation_time": float(operational_observations[-1]),
                "maximum_absolute_mean_residual": float(
                    np.max(np.abs(validation_means - target_means))
                ),
            })
            print(
                f"completed {graph_name} beta={beta:+.2f}: "
                f"max |mean residual|={np.max(np.abs(validation_means-target_means)):.3f}",
                flush=True,
            )

    # Bootstrap validation trajectories to quantify conditional uncertainty in
    # first-passage summaries. These intervals hold the estimated calibration
    # clock fixed; the separate nested-calibration workstream addresses clock
    # uncertainty for the primary regular-lattice analysis.
    bootstrap_rng = np.random.default_rng(args.seed + 900001)
    bootstrap_stats = {}
    bootstrap_ci_rows = []
    horizon = float(calendar_times[-1])
    for graph_name, _, _ in families:
        for beta in betas:
            tau_matrix = passage_samples[(graph_name, beta)]
            draw_indices = bootstrap_rng.integers(
                0, args.validation_replicates,
                size=(args.bootstrap_replicates, args.validation_replicates),
            )
            sampled = tau_matrix[draw_indices]
            for threshold_index, density in enumerate(density_thresholds):
                values = sampled[:, :, threshold_index]
                crossed = np.isfinite(values) & (values <= horizon)
                fraction = crossed.mean(axis=1)
                masked = np.where(crossed, values, np.nan)
                quantiles = np.nanquantile(masked, [0.1, 0.5, 0.9], axis=1).T
                medians = quantiles[:, 1]
                widths = quantiles[:, 2] - quantiles[:, 0]
                bootstrap_stats[(graph_name, beta, threshold_index)] = {
                    "median": medians,
                    "width": widths,
                    "fraction": fraction,
                }
                bootstrap_ci_rows.append({
                    "graph": graph_name,
                    "beta": beta,
                    "threshold_density_cells_per_mm2": density,
                    "bootstrap_replicates": args.bootstrap_replicates,
                    "median_ci_lower": float(np.nanquantile(medians, 0.025)),
                    "median_ci_upper": float(np.nanquantile(medians, 0.975)),
                    "p10_p90_width_ci_lower": float(np.nanquantile(widths, 0.025)),
                    "p10_p90_width_ci_upper": float(np.nanquantile(widths, 0.975)),
                    "crossing_fraction_ci_lower": float(np.quantile(fraction, 0.025)),
                    "crossing_fraction_ci_upper": float(np.quantile(fraction, 0.975)),
                    "scope": "validation resampling conditional on calibration clock",
                })

    beta_effect_bootstrap_rows = []
    for graph_name, _, _ in families:
        for beta in betas:
            if beta == 0.0:
                continue
            for threshold_index, density in enumerate(density_thresholds):
                reference = bootstrap_stats[(graph_name, 0.0, threshold_index)]
                current = bootstrap_stats[(graph_name, beta, threshold_index)]
                median_difference = current["median"] - reference["median"]
                width_ratio = current["width"] / np.maximum(reference["width"], 1e-12)
                crossing_difference = current["fraction"] - reference["fraction"]
                beta_effect_bootstrap_rows.append({
                    "graph": graph_name,
                    "reference_beta": 0.0,
                    "beta": beta,
                    "threshold_density_cells_per_mm2": density,
                    "bootstrap_replicates": args.bootstrap_replicates,
                    "median_difference_ci_lower": float(np.quantile(median_difference, 0.025)),
                    "median_difference_ci_upper": float(np.quantile(median_difference, 0.975)),
                    "p10_p90_width_ratio_ci_lower": float(np.quantile(width_ratio, 0.025)),
                    "p10_p90_width_ratio_ci_upper": float(np.quantile(width_ratio, 0.975)),
                    "crossing_fraction_difference_ci_lower": float(np.quantile(crossing_difference, 0.025)),
                    "crossing_fraction_difference_ci_upper": float(np.quantile(crossing_difference, 0.975)),
                    "scope": "independent validation resampling conditional on both calibration clocks",
                })

    # For the vertex-transitive regular lattice, site marginals are equal,
    # so the independent matched-marginal comparator is exactly binomial.
    # Estimate expected cell-count shortfall below each clinical scenario
    # threshold and bootstrap validation trajectories (clock held fixed).
    expected_shortfall_rows = []
    support = np.arange(n_cells + 1, dtype=np.float64)
    for beta in betas:
        count_matrix = count_samples[("hexagonal_lattice", beta)]
        draw_indices = bootstrap_rng.integers(
            0, args.validation_replicates,
            size=(args.bootstrap_replicates, args.validation_replicates),
        )
        for threshold_index, (density, threshold_count) in enumerate(
            zip(density_thresholds, threshold_counts)
        ):
            for time_index, t in enumerate(calendar_times):
                deficits = np.maximum(
                    threshold_count - count_matrix[:, time_index], 0
                ).astype(np.float64)
                bootstrap_means = deficits[draw_indices].mean(axis=1)
                p_ind = (1.0 - early_loss) * math.exp(-mu * float(t))
                independent_deficit = float(
                    np.maximum(threshold_count - support, 0.0)
                    @ binom.pmf(support, n_cells, p_ind)
                )
                expected_shortfall_rows.append({
                    "graph": "hexagonal_lattice",
                    "beta": beta,
                    "threshold_density_cells_per_mm2": density,
                    "threshold_count": threshold_count,
                    "calendar_months": float(t),
                    "empirical_expected_shortfall_cells": float(deficits.mean()),
                    "independent_binomial_expected_shortfall_cells": independent_deficit,
                    "expected_shortfall_difference_cells": float(
                        deficits.mean() - independent_deficit
                    ),
                    "bootstrap_ci_lower_cells": float(
                        np.quantile(bootstrap_means, 0.025)
                    ),
                    "bootstrap_ci_upper_cells": float(
                        np.quantile(bootstrap_means, 0.975)
                    ),
                    "difference_ci_lower_cells": float(
                        np.quantile(bootstrap_means - independent_deficit, 0.025)
                    ),
                    "difference_ci_upper_cells": float(
                        np.quantile(bootstrap_means - independent_deficit, 0.975)
                    ),
                    "bootstrap_replicates": args.bootstrap_replicates,
                    "scope": "validation resampling conditional on calibration clock",
                })

    comparison_bootstrap_rows = []
    reference_name = "hexagonal_lattice"
    for graph_name, _, _ in families:
        if graph_name == reference_name:
            continue
        for beta in betas:
            for threshold_index, density in enumerate(density_thresholds):
                ref = bootstrap_stats[(reference_name, beta, threshold_index)]
                current = bootstrap_stats[(graph_name, beta, threshold_index)]
                median_difference = current["median"] - ref["median"]
                width_ratio = current["width"] / np.maximum(ref["width"], 1e-12)
                crossing_difference = current["fraction"] - ref["fraction"]
                comparison_bootstrap_rows.append({
                    "graph": graph_name,
                    "reference_graph": reference_name,
                    "beta": beta,
                    "threshold_density_cells_per_mm2": density,
                    "bootstrap_replicates": args.bootstrap_replicates,
                    "median_difference_ci_lower": float(np.quantile(median_difference, 0.025)),
                    "median_difference_ci_upper": float(np.quantile(median_difference, 0.975)),
                    "p10_p90_width_ratio_ci_lower": float(np.quantile(width_ratio, 0.025)),
                    "p10_p90_width_ratio_ci_upper": float(np.quantile(width_ratio, 0.975)),
                    "crossing_fraction_difference_ci_lower": float(np.quantile(crossing_difference, 0.025)),
                    "crossing_fraction_difference_ci_upper": float(np.quantile(crossing_difference, 0.975)),
                    "scope": "independent validation resampling conditional on both calibration clocks",
                })

    replicate_arrays = {}
    for (graph_name, beta), tau_matrix in passage_samples.items():
        key = f"{graph_name}__beta_{beta:+.2f}"
        key = key.replace("+", "p").replace("-", "m").replace(".", "_")
        replicate_arrays[key] = tau_matrix
    np.savez_compressed(
        args.output_dir / "first_passage_calendar_replicates.npz",
        **replicate_arrays,
    )
    count_arrays = {}
    for (graph_name, beta), count_matrix in count_samples.items():
        key = f"{graph_name}__beta_{beta:+.2f}"
        key = key.replace("+", "p").replace("-", "m").replace(".", "_")
        count_arrays[key] = count_matrix
    np.savez_compressed(
        args.output_dir / "validation_count_trajectories.npz",
        **count_arrays,
    )

    write_csv(args.output_dir / "graph_calibration_curves.csv", calibration_rows)
    write_csv(args.output_dir / "graph_mean_validation.csv", mean_rows)
    write_csv(args.output_dir / "graph_first_passage_cdf.csv", cdf_rows)
    write_csv(args.output_dir / "graph_first_passage_summary.csv", summary_rows)
    write_csv(args.output_dir / "graph_first_passage_bootstrap_ci.csv", bootstrap_ci_rows)
    write_csv(
        args.output_dir / "graph_family_comparison_bootstrap_ci.csv",
        comparison_bootstrap_rows,
    )
    write_csv(
        args.output_dir / "graph_expected_shortfall_hexagonal_lattice.csv",
        expected_shortfall_rows,
    )
    write_csv(
        args.output_dir / "graph_beta_effect_bootstrap_ci.csv",
        beta_effect_bootstrap_rows,
    )

    # Compare each non-reference graph with the regular hexagonal torus.
    lookup = {
        (r["graph"], r["beta"], r["threshold_density_cells_per_mm2"]): r
        for r in summary_rows
    }
    comparison_rows = []
    reference_name = "hexagonal_lattice"
    for graph_name, _, _ in families:
        if graph_name == reference_name:
            continue
        for beta in betas:
            for density in density_thresholds:
                ref = lookup[(reference_name, beta, density)]
                current = lookup[(graph_name, beta, density)]
                comparison_rows.append({
                    "graph": graph_name,
                    "reference_graph": reference_name,
                    "beta": beta,
                    "threshold_density_cells_per_mm2": density,
                    "median_difference_months": (
                        current["median_calendar_months_among_crossed"]
                        - ref["median_calendar_months_among_crossed"]
                    ),
                    "p10_p90_width_ratio": (
                        current["p10_p90_width_months_among_crossed"]
                        / ref["p10_p90_width_months_among_crossed"]
                        if ref["p10_p90_width_months_among_crossed"] > 0 else float("nan")
                    ),
                    "crossing_fraction_difference": (
                        current["fraction_crossed_by_horizon"]
                        - ref["fraction_crossed_by_horizon"]
                    ),
                })
    write_csv(args.output_dir / "graph_family_comparison.csv", comparison_rows)

    all_seed_pairs = np.concatenate(seed_chunks, axis=0)
    if seed_cursor != seed_values.size:
        raise AssertionError("Global seed pool was not consumed exactly.")
    if np.unique(all_seed_pairs).size != all_seed_pairs.size:
        raise AssertionError("Seed allocation contains a collision.")
    seed_plan_sha256 = hashlib.sha256(
        all_seed_pairs.astype("<i8").tobytes()
    ).hexdigest()

    output_hashes = {}
    output_files = list(args.output_dir.glob("*.csv")) + list(args.output_dir.glob("*.npz"))
    for path in sorted(output_files):
        output_hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()

    metadata = {
        "method": (
            "Independent calibration and validation Monte Carlo samples on each graph; "
            "unit operational baseline hazard; deterministic inverse-mean clock; "
            "validation first-passage times mapped to calendar time."
        ),
        "not_patient_specific": True,
        "n_rows": n_rows,
        "n_cols": n_cols,
        "n_cells": n_cells,
        "initial_ecd_cells_per_mm2": initial_ecd,
        "early_postoperative_loss_fraction": early_loss,
        "initial_expected_survivors": initial_mean,
        "reference_hazard_per_month": mu,
        "reference_hazard_95pct_interval": config.get(
            "effective_net_loss_rate_95pct_interval"
        ),
        "interaction_betas": betas,
        "threshold_densities_cells_per_mm2": density_thresholds,
        "threshold_counts": threshold_counts,
        "calendar_times_months": calendar_times.tolist(),
        "calibration_replicates_per_nonzero_beta": args.calibration_replicates,
        "validation_replicates_per_graph_beta": args.validation_replicates,
        "bootstrap_replicates_for_first_passage_summaries": args.bootstrap_replicates,
        "bootstrap_scope": (
            "Validation-trajectory resampling conditional on the fitted calibration "
            "curves; calibration-clock uncertainty is not included in these graph-family CIs."
        ),
        "expected_shortfall_scope": (
            "Computed for the vertex-transitive regular hexagonal lattice, where the "
            "matched-marginal independent comparator is homogeneous binomial."
        ),
        "operational_grid_max": args.s_max,
        "operational_grid_points": args.s_grid_points,
        "seed_master": args.seed,
        "seed_plan_sha256": seed_plan_sha256,
        "total_unique_seed_values": int(all_seed_pairs.size),
        "graphs": graph_rows,
        "experiments": experiment_records,
        "output_sha256": output_hashes,
        "morphology_boundary": (
            "The exact-six degree fraction is matched approximately to central "
            "OSF 75KMU eye-level median HEX summaries for Krachmer grades 2 and 5. "
            "The graphs are synthetic periodic Delaunay stress tests, not patient "
            "graphs; the OSF deposit has no centroids or adjacency coordinates."
        ),
        "interpretation_boundary": (
            "Graph comparisons are conditional on this reduced irreversible pure-death "
            "model, independent initial postoperative loss, chosen beta sensitivity "
            "values, and Monte Carlo calibration. They are not clinical forecasts and "
            "do not identify beta from the cross-sectional OSF cohort."
        ),
    }
    (args.output_dir / "graph_family_robustness_metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n",
        encoding="utf-8",
    )
    print("Graph-family robustness experiment complete.")
    print(json.dumps({
        "output_dir": str(args.output_dir),
        "seed_plan_sha256": seed_plan_sha256,
        "graphs": [row["graph"] for row in graph_rows],
        "experiments": len(experiment_records),
        "mean_rows": len(mean_rows),
        "first_passage_cdf_rows": len(cdf_rows),
    }, indent=2))


if __name__ == "__main__":
    main()
