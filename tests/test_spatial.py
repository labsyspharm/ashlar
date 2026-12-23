"""Compare tile searches against the original dense implementations."""

import unittest

import networkx as nx
import numpy as np
from scipy.spatial import distance

from ashlar import _spatial


class SpatialTests(unittest.TestCase):

    def check_neighbors(self, positions, radius):
        d = distance.squareform(distance.pdist(positions, metric="cityblock"))
        expected = nx.from_edgelist(zip(*np.nonzero((d > 0) & (d < radius))))
        actual = nx.from_edgelist(_spatial.neighbor_edges(positions, radius))
        for graph in (expected, actual):
            graph.add_nodes_from(range(len(positions)))
        self.assertEqual(list(actual), list(expected))
        for node in expected:
            self.assertEqual(list(actual[node]), list(expected[node]))

    def check_nearest(self, reference, positions):
        expected = distance.cdist(reference, positions).argmin(axis=0)
        actual = _spatial.nearest_indices(reference, positions)
        np.testing.assert_array_equal(actual, expected)

    def test_neighbor_boundaries(self):
        positions = np.array([
            [0, 0], [0, 0], [3, 2], [3, 1.99], [-1, 0], [30, 40]
        ])
        self.check_neighbors(positions, 5)
        self.check_neighbors(positions[:1], 5)
        self.check_neighbors(positions[:2], 5)

    def test_reference_ties(self):
        reference = np.array([[1, 1], [-1, 1], [1, -1], [-1, -1], [1, 1]])
        self.check_nearest(reference, [[0, 0], [0, -1], [1, 1]])
        self.check_nearest(reference[:1], [[0, 0], [1, 1]])
        grid = np.indices((10, 10)).reshape(2, -1).T
        self.check_nearest(grid, grid + 0.5)

    def test_irregular_positions(self):
        rng = np.random.default_rng(11)
        reference = rng.normal(size=(150, 2))
        self.check_neighbors(reference, 0.75)
        self.check_nearest(reference, rng.normal(size=(240, 2)))

    def test_nonfinite_positions(self):
        reference = np.array([[1, 0], [np.nan, 2], [0, 0], [np.inf, 2]])
        self.check_neighbors(reference, 2)
        self.check_nearest(reference, [[0, 0], [1, 1]])
        self.check_nearest(reference[:1], reference)


if __name__ == "__main__":
    unittest.main()
