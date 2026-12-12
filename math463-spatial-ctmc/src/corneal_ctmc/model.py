"""Finite-state spatially interacting pure-death CTMC for a corneal cell mosaic.

The model is deliberately reduced: it represents a fixed cell-adjacency graph,
with no migration, proliferation, or explicit guttae dynamics. The baseline
hazard is an effective net ECD-loss hazard, not a separately identified
biological apoptosis rate.
"""
from __future__ import annotations

import math
from typing import Iterable

import numpy as np
from numba import njit


def hexagonal_torus(n_rows: int = 20, n_cols: int = 30):
    """Return a periodic triangular/hexagonal adjacency graph and plotting coords.

    Each node has six neighbours. Axial coordinates (q, r) are mapped to
    x=q+r/2, y=sqrt(3)r/2. Periodic boundaries remove artificial edge effects.
    """
    if n_rows < 3 or n_cols < 3:
        raise ValueError("Use at least 3 rows and 3 columns.")
    n = n_rows * n_cols
    neighbours = np.empty((n, 6), dtype=np.int64)
    degrees = np.full(n, 6, dtype=np.int64)
    directions = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1))
    coords = np.empty((n, 2), dtype=np.float64)
    for r in range(n_rows):
        for q in range(n_cols):
            i = r * n_cols + q
            coords[i, 0] = q + 0.5 * r
            coords[i, 1] = (math.sqrt(3.0) / 2.0) * r
            for k, (dq, dr) in enumerate(directions):
                qq = (q + dq) % n_cols
                rr = (r + dr) % n_rows
                neighbours[i, k] = rr * n_cols + qq
    return neighbours, coords, degrees


@njit
def _simulate_ctmc(neighbours, degrees, initial_alive, beta, lambda0, thresholds,
                   observation_times, tmax, seed, stop_at_threshold):
    """Gillespie direct-method simulation of the interacting pure-death CTMC.

    Cell i's transition intensity is
        h_i(x) = x_i * lambda0 * exp(beta * dead_neighbour_fraction_i).

    beta=0 recovers independent exponential cell loss. Positive beta represents
    a hypothesized local amplification of loss; beta is not estimated from ECD.
    """
    np.random.seed(seed)
    n = initial_alive.size
    alive = initial_alive.copy()
    dead_fraction = np.zeros(n, dtype=np.float64)
    rates = np.zeros(n, dtype=np.float64)
    n_alive = 0

    for i in range(n):
        n_alive += alive[i]
    max_degree = neighbours.shape[1]
    for i in range(n):
        dead_neighbours = 0
        for k in range(max_degree):
            j = neighbours[i, k]
            if j >= 0:
                dead_neighbours += 1 - alive[j]
        if degrees[i] > 0:
            dead_fraction[i] = dead_neighbours / degrees[i]
        else:
            dead_fraction[i] = 0.0
        if alive[i] == 1:
            rates[i] = lambda0 * math.exp(beta * dead_fraction[i])

    total_rate = 0.0
    for i in range(n):
        total_rate += rates[i]

    counts = np.empty(observation_times.size, dtype=np.float64)
    counts[:] = np.nan
    taus = np.empty(thresholds.size, dtype=np.float64)
    taus[:] = np.nan

    for j in range(thresholds.size):
        if n_alive <= thresholds[j]:
            taus[j] = 0.0

    t = 0.0
    obs_idx = 0
    while obs_idx < observation_times.size and observation_times[obs_idx] <= 0.0:
        counts[obs_idx] = n_alive
        obs_idx += 1

    while total_rate > 0.0 and t < tmax:
        if stop_at_threshold and n_alive <= thresholds[thresholds.size - 1]:
            break
        u = np.random.random()
        if u < 1e-300:
            u = 1e-300
        dt = -math.log(u) / total_rate
        next_t = t + dt
        record_until = next_t
        if record_until > tmax:
            record_until = tmax
        while obs_idx < observation_times.size and observation_times[obs_idx] <= record_until:
            counts[obs_idx] = n_alive
            obs_idx += 1
        if next_t > tmax:
            t = tmax
            break
        t = next_t

        pick = np.random.random() * total_rate
        cumulative = 0.0
        dead_idx = -1
        for i in range(n):
            cumulative += rates[i]
            if cumulative >= pick:
                dead_idx = i
                break
        if dead_idx < 0:
            continue

        old_rate = rates[dead_idx]
        alive[dead_idx] = 0
        rates[dead_idx] = 0.0
        total_rate -= old_rate
        n_alive -= 1

        # The newly dead cell increases exposure for its still-live neighbours.
        for k in range(max_degree):
            j = neighbours[dead_idx, k]
            if j >= 0 and alive[j] == 1:
                old_j_rate = rates[j]
                if degrees[j] > 0:
                    dead_fraction[j] += 1.0 / degrees[j]
                new_j_rate = lambda0 * math.exp(beta * dead_fraction[j])
                rates[j] = new_j_rate
                total_rate += new_j_rate - old_j_rate

        for j in range(thresholds.size):
            if math.isnan(taus[j]) and n_alive <= thresholds[j]:
                taus[j] = t

        if total_rate < 0.0 and total_rate > -1e-10:
            total_rate = 0.0

    while obs_idx < observation_times.size:
        counts[obs_idx] = n_alive
        obs_idx += 1
    return counts, taus, alive, t


def make_initial_state(n_cells: int, early_loss_fraction: float, seed: int) -> np.ndarray:
    """Independent one-time postoperative loss, as in the reference model."""
    rng = np.random.default_rng(seed)
    return (rng.random(n_cells) >= early_loss_fraction).astype(np.uint8)


def simulate_many(neighbours: np.ndarray, degrees: np.ndarray, beta: float, lambda0: float,
                  early_loss_fraction: float, thresholds: Iterable[int],
                  observation_times: Iterable[float], tmax: float,
                  n_replicates: int, seed: int = 12345, seed_pairs=None):
    """Run independent Monte Carlo replicates; return counts, taus, final states."""
    thresholds = np.asarray(tuple(thresholds), dtype=np.int64)
    observation_times = np.asarray(tuple(observation_times), dtype=np.float64)
    n_cells = neighbours.shape[0]
    counts = np.empty((n_replicates, observation_times.size), dtype=np.float64)
    taus = np.empty((n_replicates, thresholds.size), dtype=np.float64)
    final_states = np.empty((n_replicates, n_cells), dtype=np.uint8)
    final_times = np.empty(n_replicates, dtype=np.float64)
    if seed_pairs is None:
        # Preserve legacy historical replay for callers that do not specify a plan.
        seed_rng = np.random.default_rng(seed)
        seed_pairs = seed_rng.integers(1, 2**31 - 1, size=(n_replicates, 2))
    else:
        seed_pairs = np.asarray(seed_pairs)
        if (seed_pairs.shape != (n_replicates, 2)
            or not np.issubdtype(seed_pairs.dtype, np.integer)
            or np.any(seed_pairs < 1) or np.any(seed_pairs >= 2**31-1)
            or np.unique(seed_pairs).size != seed_pairs.size):
            raise ValueError("Explicit seed pairs must be in range and unique across roles")
    for r in range(n_replicates):
        init_seed, event_seed = map(int, seed_pairs[r])
        initial = make_initial_state(n_cells, early_loss_fraction, init_seed)
        c, tau, final_alive, final_t = _simulate_ctmc(
            neighbours, degrees, initial, float(beta), float(lambda0), thresholds,
            observation_times, float(tmax), event_seed, False
        )
        counts[r, :] = c
        taus[r, :] = tau
        final_states[r, :] = final_alive
        final_times[r] = final_t
    return counts, taus, final_states, final_times


def simulate_to_count(neighbours: np.ndarray, degrees: np.ndarray, initial_alive: np.ndarray,
                      beta: float, lambda0: float, target_count: int,
                      seed: int = 20261202, tmax: float = 10000.0):
    """Return the state and time when a trajectory first reaches target_count."""
    c, tau, alive, final_t = _simulate_ctmc(
        neighbours, degrees, initial_alive.astype(np.uint8), float(beta), float(lambda0),
        np.asarray([target_count], dtype=np.int64), np.asarray([], dtype=np.float64),
        float(tmax), int(seed), True
    )
    return alive, float(tau[0]), int(alive.sum())


def density_from_count(count, n_cells: int, initial_ecd: float):
    return np.asarray(count) * (initial_ecd / n_cells)


def independent_expected_count(n_cells: int, early_loss_fraction: float,
                                lambda0: float, t: float):
    """Analytic E[N(t)] for beta=0, including independent initial loss."""
    return n_cells * (1.0 - early_loss_fraction) * math.exp(-lambda0 * t)


def independent_count_variance(n_cells: int, early_loss_fraction: float,
                               lambda0: float, t: float):
    """Analytic Var[N(t)] for beta=0, including independent initial loss."""
    p = (1.0 - early_loss_fraction) * math.exp(-lambda0 * t)
    return n_cells * p * (1.0 - p)


def independent_first_passage_moments(n_initial: int, threshold_count: int,
                                      lambda0: float):
    """Mean/variance of tau to threshold for beta=0, conditional on n_initial.

    The pure-death chain has transition rate k*lambda0 while k cells remain,
    so tau is a sum of independent exponentials with rates
    (threshold_count+1)*lambda0, ..., n_initial*lambda0.
    """
    if n_initial <= threshold_count:
        return 0.0, 0.0
    ks = np.arange(threshold_count + 1, n_initial + 1, dtype=np.float64)
    mean = np.sum(1.0 / (lambda0 * ks))
    variance = np.sum(1.0 / ((lambda0 * ks) ** 2))
    return float(mean), float(variance)
