"""Build cell-centroid and Delaunay adjacency graphs from annotated label masks.

Expected label convention from the corneal segmentation pilot:
1 = cell boundary, 2 = cell interior, 3 = background/excluded region.
"""
from __future__ import annotations

import numpy as np
from scipy.ndimage import generate_binary_structure, label
from scipy.spatial import Delaunay, QhullError, cKDTree


def extract_cell_centroids(label_image: np.ndarray, interior_label: int = 2,
                           min_area_px: int = 10):
    """Return centroids (x,y), component areas, and component label image.

    Four-connected components are used so that diagonal corner contacts do not
    silently merge distinct cell interiors. Coordinates are in pixels unless a
    microscope calibration is supplied later.
    """
    image = np.asarray(label_image)
    if image.ndim != 2:
        raise ValueError("label_image must be a 2D array")
    components, n_components = label(image == interior_label,
                                     structure=generate_binary_structure(2, 1))
    if n_components == 0:
        raise ValueError("No cell-interior components found")
    flat = components.ravel()
    areas = np.bincount(flat, minlength=n_components + 1)[1:]
    yy, xx = np.indices(image.shape)
    x_sums = np.bincount(flat, weights=xx.ravel(), minlength=n_components + 1)[1:]
    y_sums = np.bincount(flat, weights=yy.ravel(), minlength=n_components + 1)[1:]
    keep = areas >= int(min_area_px)
    if not np.any(keep):
        raise ValueError("No cell interiors remain after min_area_px filtering")
    centroids = np.column_stack((x_sums[keep] / areas[keep], y_sums[keep] / areas[keep]))
    kept_areas = areas[keep].astype(np.int64)
    return centroids.astype(np.float64), kept_areas, components


def adjacency_from_centroids(centroids: np.ndarray, max_edge_factor: float = 2.5):
    """Construct an undirected Delaunay-neighbour graph from cell centroids.

    Long edges are filtered relative to the median nearest-neighbour distance to
    reduce spurious links across large masked/excluded gaps. The threshold is a
    tunable geometric heuristic and must be sensitivity-tested on real images.
    Returns a padded neighbour matrix (unused entries = -1) and degree vector.
    """
    points = np.asarray(centroids, dtype=np.float64)
    if points.ndim != 2 or points.shape[1] != 2 or points.shape[0] < 3:
        raise ValueError("At least three 2D centroids are required")
    if not np.isfinite(points).all():
        raise ValueError("Centroids must be finite")
    tree = cKDTree(points)
    nn_distances, _ = tree.query(points, k=2)
    median_nn = float(np.median(nn_distances[:, 1]))
    if median_nn <= 0:
        raise ValueError("Centroids contain duplicate locations")
    max_edge = float(max_edge_factor) * median_nn

    edges = set()
    try:
        tri = Delaunay(points)
        for simplex in tri.simplices:
            for a, b in ((simplex[0], simplex[1]), (simplex[1], simplex[2]), (simplex[2], simplex[0])):
                i, j = sorted((int(a), int(b)))
                if np.linalg.norm(points[i] - points[j]) <= max_edge:
                    edges.add((i, j))
    except QhullError:
        # Degenerate/near-collinear centroid sets: fall back to a symmetric
        # six-nearest-neighbour graph, with distance filtering retained.
        k = min(7, len(points))
        _, idx = tree.query(points, k=k)
        for i in range(len(points)):
            for j in np.atleast_1d(idx[i])[1:]:
                j = int(j)
                if i != j and np.linalg.norm(points[i] - points[j]) <= max_edge:
                    edges.add(tuple(sorted((i, j))))

    adjacency = [set() for _ in range(len(points))]
    for i, j in edges:
        adjacency[i].add(j)
        adjacency[j].add(i)
    degrees = np.asarray([len(a) for a in adjacency], dtype=np.int64)
    max_degree = max(1, int(degrees.max()))
    neighbours = np.full((len(points), max_degree), -1, dtype=np.int64)
    for i, adjacent in enumerate(adjacency):
        if adjacent:
            neighbours[i, :len(adjacent)] = np.asarray(sorted(adjacent), dtype=np.int64)
    return neighbours, degrees


def graph_from_label_mask(label_image: np.ndarray, interior_label: int = 2,
                          min_area_px: int = 10, max_edge_factor: float = 2.5):
    """Convenience wrapper returning centroids, areas, graph, and degrees."""
    centroids, areas, component_labels = extract_cell_centroids(
        label_image, interior_label=interior_label, min_area_px=min_area_px
    )
    neighbours, degrees = adjacency_from_centroids(centroids, max_edge_factor=max_edge_factor)
    return {
        "centroids_xy_pixels": centroids,
        "cell_areas_pixels": areas,
        "component_labels": component_labels,
        "neighbours": neighbours,
        "degrees": degrees,
    }
