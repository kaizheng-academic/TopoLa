import unittest

import numpy as np

from topola import topoconv, topola_distance


class TestTopoLa(unittest.TestCase):
    def test_regularized_system(self):
        x = np.array([[1., 2., 0.], [0., 1., 0.], [2., 4., 0.], [-1., 0., 0.]])
        for a in (x, x.T, x[:3], np.zeros((3, 2)), np.ones((1, 4))):
            gram = a @ a.T
            for lam in (0.03, 1., 12.):
                expected = np.linalg.solve(gram + lam * np.eye(len(a)), gram)
                np.testing.assert_allclose(topola_distance(a, lam), expected, atol=1e-12)
                np.testing.assert_allclose(topoconv(a, lam), expected @ a, atol=1e-12)

    def test_feature_rotation(self):
        x = np.array([[2, 3], [1, 0], [-1, 2]])
        q = np.array([[0.6, -0.8], [0.8, 0.6]])
        np.testing.assert_allclose(topola_distance(x @ q, 2), topola_distance(x, 2), atol=1e-12)
        np.testing.assert_allclose(topoconv(x @ q, 2), topoconv(x, 2) @ q, atol=1e-12)

    def test_invalid_arguments(self):
        for lam in (0, -1, float("nan"), float("inf"), 1j, True):
            with self.assertRaises(ValueError):
                topoconv([[1]], lam)
        for x in ([], [1], [[]], [[np.inf]], [[1j]]):
            with self.assertRaises(ValueError):
                topola_distance(x, 1.)
