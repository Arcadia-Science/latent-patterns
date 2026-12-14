import unittest

import numpy as np

from workflows.benchmark_calibration import paper_scan
from workflows.panel_mapping import mapping


class CalibrationTests(unittest.TestCase):
    def test_paper_selection_uses_compressed_permutation_columns(self):
        scan = dict(names=np.array(['unused', 'constant', 'ideal_pulse', 'green']),
                    variable=np.array([True, False, True, True]),
                    lod=np.array([[8., np.nan, 2., 3.]]),
                    permutation_maxima=np.array([[90., 4., 1.], [80., 2., 5.]]))
        result = paper_scan(scan, ['green', 'constant', 'pulse'])
        np.testing.assert_array_equal(result['permutation_maxima'], [[1., 4.], [5., 2.]])
        self.assertAlmostEqual(result['joint_threshold'], 4.95)

    def test_near_dependent_panels_match_direct_permuted_fits(self):
        rng = np.random.default_rng(95)
        n = 80
        x, y, noise = rng.normal(size=(3, n))
        traits = np.column_stack([x, y, x + y + 1e-9 * noise, np.ones(n)])
        orders = np.array([[0, 1, 2, 3], [3, 2, 1, 0]])
        g = rng.integers(0, 3, size=(n, 4))
        lod, null, ranks, diagnostics = mapping(g, traits, orders, [1, 2, 3, 4], 3, 17)
        np.testing.assert_array_equal(ranks, [[1, 2, 2, 2], [0, 1, 2, 2]])
        np.testing.assert_array_equal(lod[:, 0, -1], lod[:, 1, -1])
        np.testing.assert_array_equal(null[:, 0, -1], null[:, 1, -1])
        self.assertLess(diagnostics['first_permutation_direct_regression_max_error'], 1e-6)
