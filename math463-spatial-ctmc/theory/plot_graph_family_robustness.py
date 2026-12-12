#!/usr/bin/env python3
"""Create publication-oriented figures for the graph-family robustness run."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "theory" / "results" / "graph_family_robustness"
FIGURES = RESULTS / "figures"

GRAPH_ORDER = [
    "hexagonal_lattice",
    "rewired_degree_six",
    "voronoi_grade2_hex32",
    "voronoi_clustered_grade5_hex19",
]
GRAPH_LABELS = {
    "hexagonal_lattice": "Regular hexagonal",
    "rewired_degree_six": "Rewired degree-six",
    "voronoi_grade2_hex32": "Voronoi, HEX 33%",
    "voronoi_clustered_grade5_hex19": "Clustered Voronoi, HEX 19%",
}


def plot_width_by_beta():
    summary = pd.read_csv(RESULTS / "graph_first_passage_summary.csv")
    intervals = pd.read_csv(RESULTS / "graph_first_passage_bootstrap_ci.csv")
    threshold = 500.0
    fig, ax = plt.subplots(figsize=(8.2, 5.2))
    for graph in GRAPH_ORDER:
        s = summary[
            (summary.graph == graph)
            & (summary.threshold_density_cells_per_mm2 == threshold)
        ].sort_values("beta")
        c = intervals[
            (intervals.graph == graph)
            & (intervals.threshold_density_cells_per_mm2 == threshold)
        ].sort_values("beta")
        y = s.p10_p90_width_months_among_crossed.to_numpy()
        lo = c.p10_p90_width_ci_lower.to_numpy()
        hi = c.p10_p90_width_ci_upper.to_numpy()
        ax.errorbar(
            s.beta.to_numpy(),
            y,
            yerr=np.vstack((y - lo, hi - y)),
            marker="o",
            capsize=3,
            linewidth=1.8,
            label=GRAPH_LABELS[graph],
        )
    ax.set_xlabel("Neighbor-dependent interaction parameter, beta")
    ax.set_ylabel("p10–p90 first-passage width (months)")
    ax.set_title("First-passage dispersion at 500 cells/mm²")
    ax.grid(alpha=0.25)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIGURES / "first_passage_width_by_beta_500.png", dpi=220)
    plt.close(fig)


def plot_cdf_comparison():
    cdf = pd.read_csv(RESULTS / "graph_first_passage_cdf.csv")
    selected = cdf[
        (cdf.beta == 1.5)
        & (cdf.threshold_density_cells_per_mm2 == 500.0)
    ]
    fig, ax = plt.subplots(figsize=(8.2, 5.2))
    for graph in GRAPH_ORDER:
        g = selected[selected.graph == graph].sort_values("calendar_months")
        x = g.calendar_months.to_numpy()
        y = g.first_passage_cdf.to_numpy()
        lo = g.first_passage_cdf_wilson95_lower.to_numpy()
        hi = g.first_passage_cdf_wilson95_upper.to_numpy()
        ax.plot(x, y, linewidth=1.8, label=GRAPH_LABELS[graph])
        ax.fill_between(x, lo, hi, alpha=0.10)
    independent = selected[selected.graph == "hexagonal_lattice"].sort_values(
        "calendar_months"
    )
    ax.plot(
        independent.calendar_months,
        independent.independent_binomial_cdf,
        linestyle="--",
        linewidth=1.8,
        label="Independent benchmark",
    )
    ax.set_xlabel("Calendar time (months)")
    ax.set_ylabel("First-passage CDF")
    ax.set_title("First passage at 500 cells/mm², beta = 1.5")
    ax.set_ylim(-0.02, 1.02)
    ax.grid(alpha=0.25)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIGURES / "first_passage_cdf_beta15_threshold500.png", dpi=220)
    plt.close(fig)


def plot_expected_shortfall():
    data = pd.read_csv(
        RESULTS / "graph_expected_shortfall_hexagonal_lattice.csv"
    )
    data = data[data.beta == 1.5]
    fig, ax = plt.subplots(figsize=(8.2, 5.2))
    for density in (700.0, 500.0, 400.0):
        g = data[
            data.threshold_density_cells_per_mm2 == density
        ].sort_values("calendar_months")
        x = g.calendar_months.to_numpy()
        y = g.expected_shortfall_difference_cells.to_numpy()
        lo = g.difference_ci_lower_cells.to_numpy()
        hi = g.difference_ci_upper_cells.to_numpy()
        ax.plot(x, y, linewidth=1.8, label=f"{density:.0f} cells/mm²")
        ax.fill_between(x, lo, hi, alpha=0.12)
    ax.axhline(0.0, linestyle="--", linewidth=1.2)
    ax.set_xlabel("Calendar time (months)")
    ax.set_ylabel("Excess expected shortfall (cells)")
    ax.set_title("Expected shortfall under positive local interaction, beta = 1.5")
    ax.grid(alpha=0.25)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIGURES / "expected_shortfall_excess_beta15.png", dpi=220)
    plt.close(fig)


def plot_degree_distributions():
    metadata = pd.read_csv(RESULTS / "graph_metadata.csv")
    degree_values = list(range(3, 13))
    x = np.arange(len(degree_values))
    width = 0.19
    fig, ax = plt.subplots(figsize=(9.0, 5.2))
    for i, graph in enumerate(GRAPH_ORDER):
        row = metadata[metadata.graph == graph].iloc[0]
        histogram = json.loads(row.degree_histogram)
        proportions = [
            histogram.get(str(d), 0) / int(row.n_cells)
            for d in degree_values
        ]
        ax.bar(
            x + (i - (len(GRAPH_ORDER) - 1) / 2) * width,
            proportions,
            width=width,
            label=GRAPH_LABELS[graph],
        )
    ax.set_xticks(x, degree_values)
    ax.set_xlabel("Number of neighbors (graph degree)")
    ax.set_ylabel("Fraction of vertices")
    ax.set_title("Degree distributions used in the graph robustness experiment")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIGURES / "graph_degree_distributions.png", dpi=220)
    plt.close(fig)


def main():
    FIGURES.mkdir(parents=True, exist_ok=True)
    plot_width_by_beta()
    plot_cdf_comparison()
    plot_expected_shortfall()
    plot_degree_distributions()
    metadata_path = RESULTS / "graph_family_robustness_metadata.json"
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    for path in sorted(FIGURES.glob("*.png")):
        metadata.setdefault("output_sha256", {})[
            f"figures/{path.name}"
        ] = __import__("hashlib").sha256(path.read_bytes()).hexdigest()
    metadata["figures"] = [path.name for path in sorted(FIGURES.glob("*.png"))]
    metadata_path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print("Figures written to", FIGURES)


if __name__ == "__main__":
    main()
