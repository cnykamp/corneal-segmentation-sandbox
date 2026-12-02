"""Post-processing utilities for the Math 463 spatial CTMC project."""
from __future__ import annotations

import numpy as np


def dead_edge_ratio(neighbours: np.ndarray, alive: np.ndarray) -> float:
    """Observed dead-dead edge fraction divided by p_dead^2.

    Values above one indicate more adjacent dead-cell pairs than expected under
    uniform random placement at the same global dead fraction.
    """
    n = len(alive)
    edges = set()
    for i in range(n):
        for j in neighbours[i]:
            j = int(j)
            if j >= 0 and i < j:
                edges.add((i, j))
    if not edges:
        return float("nan")
    dead = 1 - alive.astype(np.uint8)
    p_dead = float(dead.mean())
    if p_dead <= 0.0:
        return 0.0
    dd = sum(int(dead[i]) * int(dead[j]) for i, j in edges)
    observed = dd / len(edges)
    return float(observed / (p_dead ** 2))


def largest_dead_component_fraction(neighbours: np.ndarray, alive: np.ndarray) -> float:
    """Largest connected dead-cell component divided by all dead cells."""
    dead = 1 - alive.astype(np.uint8)
    total_dead = int(dead.sum())
    if total_dead == 0:
        return 0.0
    seen = np.zeros(len(alive), dtype=np.uint8)
    largest = 0
    for start in range(len(alive)):
        if dead[start] == 0 or seen[start] == 1:
            continue
        stack = [start]
        seen[start] = 1
        size = 0
        while stack:
            i = stack.pop()
            size += 1
            for j in neighbours[i]:
                j = int(j)
                if j >= 0 and dead[j] == 1 and seen[j] == 0:
                    seen[j] = 1
                    stack.append(j)
        if size > largest:
            largest = size
    return float(largest / total_dead)


def empirical_cdf(values: np.ndarray):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if values.size == 0:
        return np.array([]), np.array([])
    x = np.sort(values)
    y = np.arange(1, x.size + 1) / x.size
    return x, y
