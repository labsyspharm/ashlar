"""Spatial searches for nominal tile positions."""

import numpy as np
from scipy.spatial import cKDTree, distance


def neighbor_edges(positions, max_distance):
    """Yield each neighboring pair once, in the original row-major order."""
    # Tiles without finite coordinates have no edges in the dense graph.
    indices = np.flatnonzero(np.isfinite(positions).all(axis=1))
    tree = cKDTree(np.asarray(positions)[indices])
    pairs = tree.sparse_distance_matrix(
        tree, max_distance, p=1, output_type="ndarray"
    )
    # Exclude coincident tiles and the inclusive upper bound of the query.
    i, j, d = pairs["i"], pairs["j"], pairs["v"]
    keep = (i < j) & (d > 0) & (d < max_distance)
    i, j = indices[i[keep]], indices[j[keep]]
    # NetworkX insertion order affects tie breaking in the spanning tree.
    order = np.lexsort((j, i))
    return zip(i[order], j[order])


def nearest_indices(reference, positions):
    """Match each position to its nearest reference, preferring lower indices."""
    reference = np.asarray(reference, dtype=float)
    positions = np.asarray(positions, dtype=float)
    if len(reference) == 0:
        raise ValueError("Cannot match tiles without reference positions")
    if np.isfinite(reference).all() and np.isfinite(positions).all():
        distances, indices = cKDTree(reference).query(positions, k=2)
        result = indices[:, 0].copy()
        # cKDTree does not guarantee a stable order for equidistant tiles.
        fallback = np.flatnonzero(distances[:, 0] == distances[:, 1])
    else:
        # cKDTree rejects non-finite coordinates. Retain cdist semantics.
        result = np.empty(len(positions), dtype=np.intp)
        fallback = np.arange(len(positions))
    # Bound temporary memory even for an entire grid of half-tile offsets.
    for start in range(0, len(fallback), 32):
        rows = fallback[start:start + 32]
        result[rows] = distance.cdist(positions[rows], reference).argmin(axis=1)
    return result
