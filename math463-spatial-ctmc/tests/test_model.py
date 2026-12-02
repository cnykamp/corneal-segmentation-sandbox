import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from corneal_ctmc.model import (
    hexagonal_torus,
    simulate_many,
    independent_expected_count,
    independent_count_variance,
    independent_first_passage_moments,
)


def test_hexagonal_graph_has_degree_six():
    neighbours, coords, degrees = hexagonal_torus(8, 10)
    assert neighbours.shape == (80, 6)
    assert coords.shape == (80, 2)
    assert np.all(degrees == 6)
    assert np.all((neighbours >= 0) & (neighbours < 80))


def test_beta_zero_mean_matches_analytic_baseline():
    neighbours, _, degrees = hexagonal_torus(8, 10)
    n = neighbours.shape[0]
    t = 24.0
    counts, _, _, _ = simulate_many(
        neighbours, degrees, beta=0.0, lambda0=0.0064,
        early_loss_fraction=0.211, thresholds=[0],
        observation_times=[t], tmax=t, n_replicates=500, seed=17
    )
    simulated = float(np.mean(counts[:, 0]))
    expected = independent_expected_count(n, 0.211, 0.0064, t)
    assert abs(simulated - expected) / expected < 0.06


def test_independent_first_passage_moments_are_positive():
    mean, variance = independent_first_passage_moments(100, 20, 0.0064)
    assert mean > 0
    assert variance > 0


def test_main_simulation_continues_after_threshold_crossing():
    neighbours, _, degrees = hexagonal_torus(8, 10)
    n = neighbours.shape[0]
    times = [24.0, 120.0, 240.0]
    counts, taus, _, _ = simulate_many(
        neighbours, degrees, beta=0.0, lambda0=0.0064,
        early_loss_fraction=0.211, thresholds=[20, 10, 5],
        observation_times=times, tmax=240.0, n_replicates=400, seed=71
    )
    expected = [independent_expected_count(n, 0.211, 0.0064, t) for t in times]
    simulated = np.mean(counts, axis=0)
    assert np.all(np.abs(simulated - expected) / np.maximum(expected, 1.0) < 0.08)


def test_label_mask_centroids_and_delaunay_graph():
    from corneal_ctmc.spatial_geometry import graph_from_label_mask
    mask = np.zeros((30, 30), dtype=np.uint8)
    mask[3:8, 3:8] = 2
    mask[3:8, 14:19] = 2
    mask[14:19, 8:13] = 2
    result = graph_from_label_mask(mask, min_area_px=5, max_edge_factor=5.0)
    assert result["centroids_xy_pixels"].shape == (3, 2)
    assert result["cell_areas_pixels"].tolist() == [25, 25, 25]
    assert result["neighbours"].shape[0] == 3
    assert np.all(result["degrees"] >= 1)


def test_hexagonal_graph_is_symmetric_and_has_no_self_loops():
    neighbours, _, _ = hexagonal_torus(8, 10)
    edges = {(i, int(j)) for i in range(len(neighbours)) for j in neighbours[i]}
    assert all(i != j for i, j in edges)
    assert all((j, i) in edges for i, j in edges)


def test_beta_zero_variance_matches_binomial_analytic_variance():
    neighbours, _, degrees = hexagonal_torus(8, 10)
    n = neighbours.shape[0]
    t = 24.0
    counts, _, _, _ = simulate_many(
        neighbours, degrees, beta=0.0, lambda0=0.0064,
        early_loss_fraction=0.211, thresholds=[0],
        observation_times=[t], tmax=t, n_replicates=1500, seed=217
    )
    simulated_variance = float(np.var(counts[:, 0], ddof=1))
    expected_variance = independent_count_variance(n, 0.211, 0.0064, t)
    assert abs(simulated_variance - expected_variance) / expected_variance < 0.12


def test_beta_zero_first_passage_mean_matches_analytic_benchmark():
    neighbours, _, degrees = hexagonal_torus(8, 10)
    _, taus, _, _ = simulate_many(
        neighbours, degrees, beta=0.0, lambda0=0.0064,
        early_loss_fraction=0.211, thresholds=[20],
        observation_times=[], tmax=1000.0, n_replicates=1000, seed=902
    )
    expected_survivors = int(round(80 * (1.0 - 0.211)))
    expected_mean, _ = independent_first_passage_moments(expected_survivors, 20, 0.0064)
    simulated_mean = float(np.nanmean(taus[:, 0]))
    assert np.isfinite(simulated_mean)
    assert abs(simulated_mean - expected_mean) / expected_mean < 0.08