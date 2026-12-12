#!/usr/bin/env python3
"""Exact finite-state audit of graph-uniform factorial-moment and association results.

This is a deterministic CTMC matrix-exponential calculation, not Monte Carlo.
The state space has 2**n configurations, so the supplied examples are small
verification cases rather than a large-graph solver.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply
from scipy.stats import binom

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "theory" / "results"
P0 = 0.789
MU = 0.0064
BETAS = (-1.0, 0.0, 0.75, 1.5)
TIMES = (0.0, 1.0, 60.0, 180.0, 360.0)
TOL = 2e-9


def make_graph(n: int, edges: list[tuple[int, int]]) -> list[tuple[int, ...]]:
    adjacency = [set() for _ in range(n)]
    for i, j in edges:
        if i == j:
            raise ValueError("Self-loops are not permitted.")
        adjacency[i].add(j)
        adjacency[j].add(i)
    return [tuple(sorted(row)) for row in adjacency]


def graph_families():
    n = 6
    path = [(i, i + 1) for i in range(n - 1)]
    cycle = path + [(n - 1, 0)]
    star = [(0, i) for i in range(1, n)]
    complete = [(i, j) for i in range(n) for j in range(i + 1, n)]
    chorded = cycle + [(0, 3)]

    rows, cols = 3, 3
    directions = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1))
    torus_edges = set()
    for r in range(rows):
        for q in range(cols):
            i = r * cols + q
            for dq, dr in directions:
                qq, rr = (q + dq) % cols, (r + dr) % rows
                j = rr * cols + qq
                torus_edges.add((min(i, j), max(i, j)))

    return [
        ("path6", make_graph(6, path), False),
        ("cycle6", make_graph(6, cycle), True),
        ("star6", make_graph(6, star), False),
        ("complete6", make_graph(6, complete), True),
        ("cycle_chord6", make_graph(6, chorded), False),
        ("hex_torus3x3", make_graph(9, sorted(torus_edges)), True),
    ]


def build_generator(adjacency, beta):
    n = len(adjacency)
    n_states = 1 << n
    rows, cols, values = [], [], []
    for mask in range(n_states):
        total = 0.0
        for i, neighbors in enumerate(adjacency):
            if not (mask & (1 << i)):
                continue
            if neighbors:
                dead_fraction = sum(
                    1 for j in neighbors if not (mask & (1 << j))
                ) / len(neighbors)
            else:
                dead_fraction = 0.0
            rate = math.exp(beta * dead_fraction)
            rows.append(mask)
            cols.append(mask ^ (1 << i))
            values.append(rate)
            total += rate
        if total:
            rows.append(mask)
            cols.append(mask)
            values.append(-total)
    return csr_matrix((values, (rows, cols)), shape=(n_states, n_states))


def falling_factorials(counts, n):
    result = np.zeros((n + 1, len(counts)), dtype=np.float64)
    result[0, :] = 1.0
    for k in range(1, n + 1):
        result[k, :] = result[k - 1, :] * (counts - (k - 1))
        result[k, counts < k] = 0.0
    return result


def initial_law(counts):
    return np.power(P0, counts) * np.power(1.0 - P0, counts.max() - counts)


def evolve(generator, initial, operational_time):
    if operational_time == 0.0:
        return initial.copy()
    probabilities = expm_multiply(generator.transpose().tocsr() * operational_time,
                                  initial)
    if probabilities.min() < -1e-10:
        raise ArithmeticError("Matrix exponential produced a material negative probability.")
    probabilities = np.maximum(probabilities, 0.0)
    probabilities /= probabilities.sum()
    return probabilities


def moments(probabilities, factorial_table, counts):
    factorial = factorial_table @ probabilities
    mean = float(counts @ probabilities)
    second = float((counts * counts) @ probabilities)
    return factorial, mean, second - mean * mean


def matched_clock(generator, initial, counts, target_mean, calendar_time):
    if calendar_time == 0.0:
        return 0.0
    def objective(s):
        p = evolve(generator, initial, s)
        return float(counts @ p) - target_mean
    hi = max(1.0, MU * calendar_time)
    while objective(hi) > 0.0:
        hi *= 2.0
        if hi > 1e5:
            raise ArithmeticError("Could not bracket the inverse-mean clock.")
    return float(brentq(objective, 0.0, hi, xtol=1e-12, rtol=1e-12))


def site_marginals(probabilities, masks, n):
    return np.array([
        probabilities[(masks & (1 << i)) != 0].sum()
        for i in range(n)
    ])


def pairwise_covariances(probabilities, masks, marginals):
    covariances = []
    n = len(marginals)
    for i in range(n):
        for j in range(i + 1, n):
            both = ((masks & (1 << i)) != 0) & ((masks & (1 << j)) != 0)
            covariances.append(float(probabilities[both].sum()
                                     - marginals[i] * marginals[j]))
    return covariances or [0.0]


def run():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    cdf_rows = []
    checks = {
        "factorial_moment_bounds": True,
        "exact_mean_match": True,
        "pairwise_covariance_nonnegative_for_nonnegative_beta": True,
        "vertex_transitive_equal_marginals": True,
        "vertex_transitive_variance_bound": True,
        "vertex_transitive_endpoint_bounds": True,
    }
    graph_meta = []

    for graph_name, adjacency, vertex_transitive in graph_families():
        n = len(adjacency)
        n_states = 1 << n
        masks = np.arange(n_states, dtype=np.uint64)
        counts = np.fromiter((int(x).bit_count() for x in masks),
                             dtype=np.int64, count=n_states)
        factorial_table = falling_factorials(counts, n)
        initial = initial_law(counts)
        if not np.isclose(initial.sum(), 1.0, atol=1e-12):
            raise ArithmeticError(f"Initial law is not normalized: {graph_name}")
        m0 = float(counts @ initial)
        f_initial = factorial_table @ initial
        graph_meta.append({
            "graph": graph_name,
            "n": n,
            "degrees": [len(row) for row in adjacency],
            "vertex_transitive": vertex_transitive,
            "state_count": n_states,
        })

        for beta in BETAS:
            generator = build_generator(adjacency, beta)
            for t in TIMES:
                target = m0 * math.exp(-MU * t)
                s = matched_clock(generator, initial, counts, target, t)
                probability = evolve(generator, initial, s)
                factorial, mean, variance = moments(
                    probability, factorial_table, counts
                )
                if abs(mean - target) > TOL:
                    checks["exact_mean_match"] = False
                    raise AssertionError((graph_name, beta, t, mean, target))

                abs_beta = abs(beta)
                lower_slacks = []
                upper_slacks = []
                for k in range(1, n + 1):
                    lower = f_initial[k] * math.exp(
                        -k * MU * math.exp(abs_beta) * t
                    )
                    upper = f_initial[k] * math.exp(
                        -k * MU * math.exp(-abs_beta) * t
                    )
                    lower_slacks.append(factorial[k] - lower)
                    upper_slacks.append(upper - factorial[k])
                    if factorial[k] < lower - TOL or factorial[k] > upper + TOL:
                        checks["factorial_moment_bounds"] = False
                        raise AssertionError({
                            "graph": graph_name, "beta": beta, "time": t,
                            "k": k, "observed": factorial[k],
                            "lower": lower, "upper": upper,
                        })

                marginals = site_marginals(probability, masks, n)
                covariances = pairwise_covariances(
                    probability, masks, marginals
                )
                min_cov = float(min(covariances))
                if beta >= 0.0 and min_cov < -TOL:
                    checks["pairwise_covariance_nonnegative_for_nonnegative_beta"] = False
                    raise AssertionError((graph_name, beta, t, min_cov))

                p = P0 * math.exp(-MU * t)
                independent_variance = n * p * (1.0 - p)
                p_zero = float(probability[0])
                p_full = float(probability[-1])
                independent_p_zero = (1.0 - p) ** n
                independent_p_full = p ** n
                marginal_spread = float(marginals.max() - marginals.min())

                if vertex_transitive:
                    if marginal_spread > TOL:
                        checks["vertex_transitive_equal_marginals"] = False
                        raise AssertionError((graph_name, beta, t, marginal_spread))
                    if beta >= 0.0 and variance < independent_variance - TOL:
                        checks["vertex_transitive_variance_bound"] = False
                        raise AssertionError((graph_name, beta, t, variance,
                                              independent_variance))
                    if beta >= 0.0 and (
                        p_zero < independent_p_zero - TOL
                        or p_full < independent_p_full - TOL
                    ):
                        checks["vertex_transitive_endpoint_bounds"] = False
                        raise AssertionError((graph_name, beta, t, p_zero,
                                              independent_p_zero, p_full,
                                              independent_p_full))

                rows.append({
                    "graph": graph_name,
                    "n": n,
                    "vertex_transitive": vertex_transitive,
                    "beta": beta,
                    "calendar_months": t,
                    "operational_time": s,
                    "mean": mean,
                    "target_mean": target,
                    "variance": variance,
                    "independent_variance": independent_variance,
                    "variance_ratio_vs_independent": (
                        variance / independent_variance
                        if independent_variance > 0 else 1.0
                    ),
                    "p_zero": p_zero,
                    "p_zero_independent": independent_p_zero,
                    "p_all_alive": p_full,
                    "p_all_alive_independent": independent_p_full,
                    "minimum_pairwise_covariance": min_cov,
                    "marginal_spread": marginal_spread,
                    "minimum_factorial_lower_slack": min(lower_slacks),
                    "minimum_factorial_upper_slack": min(upper_slacks),
                })

                for threshold in range(n):
                    cdf = float(probability[counts <= threshold].sum())
                    cdf_ind = float(binom.cdf(threshold, n, p))
                    cdf_rows.append({
                        "graph": graph_name,
                        "n": n,
                        "vertex_transitive": vertex_transitive,
                        "beta": beta,
                        "calendar_months": t,
                        "threshold_count": threshold,
                        "cdf_interacting": cdf,
                        "cdf_independent": cdf_ind,
                        "cdf_difference": cdf - cdf_ind,
                    })

    with (OUT / "exact_graph_moment_validation.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (OUT / "exact_graph_threshold_cdf_comparison.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(cdf_rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(cdf_rows)

    # A deliberately explicit counterexample to overclaiming an interior-tail
    # ordering: on C6 at beta=1.5, the r=1 CDF difference changes sign between
    # one and 360 calendar months.
    selected = [
        r for r in cdf_rows
        if r["graph"] == "cycle6" and r["beta"] == 1.5
        and r["threshold_count"] == 1
        and r["calendar_months"] in (1.0, 360.0)
    ]
    selected.sort(key=lambda r: r["calendar_months"])
    if len(selected) != 2 or not (
        selected[0]["cdf_difference"] * selected[1]["cdf_difference"] < 0.0
    ):
        raise AssertionError("Expected an interior-threshold CDF sign change on C6.")

    summary = {
        "method": "Exact finite-state CTMC matrix exponential via sparse expm_multiply; no Monte Carlo.",
        "initial_survival_probability": P0,
        "reference_hazard_per_month": MU,
        "betas": list(BETAS),
        "calendar_times_months": list(TIMES),
        "graphs": graph_meta,
        "checks": checks,
        "all_checks_passed": all(checks.values()),
        "interior_threshold_sign_change": selected,
        "interpretation": (
            "Theorem A bounds were checked for all graph families and beta values. "
            "For beta>=0, pairwise association was checked numerically; on the "
            "vertex-transitive cycle, complete graph, and triangular torus, the "
            "variance and endpoint inequalities were checked. The interior CDF "
            "sign change demonstrates why Theorem B does not order intermediate thresholds."
        ),
    }
    (OUT / "exact_graph_moment_validation.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    run()
