"""Least-squares reconstruction of unordered regular polygons."""

import itertools
import unittest

import numpy as np

from geometry import reconstruct


class ReconstructionTests(unittest.TestCase):
    def test_shuffled_octagon_in_original_coordinates(self):
        angles = np.arange(8) * np.pi / 4 + 0.1
        vertices = np.column_stack((np.cos(angles), np.sin(angles)))
        points = 3 * vertices[[6, 1, 7, 0, 3, 4, 5, 2]] + [8, -5]
        points.setflags(write=False)
        fit = reconstruct(points)
        np.testing.assert_allclose(fit["center"], [8, -5])
        self.assertAlmostEqual(fit["radius"], 3)
        self.assertEqual(fit["cyclic_order"], [3, 1, 7, 4, 5, 6, 0, 2])
        np.testing.assert_allclose(fit["vertices"], points, atol=1e-14)
        self.assertLess(fit["l2_error"], 1e-14)

    def test_one_displaced_vertex(self):
        points = [[1.1, 0], [0, 1], [-1, 0], [0, -1]]
        fit = reconstruct(points)
        np.testing.assert_allclose(fit["center"], [0.025, 0], atol=1e-15)
        self.assertAlmostEqual(fit["radius"], 1.025)
        self.assertAlmostEqual(fit["max_error"], 0.05)
        self.assertAlmostEqual(fit["l2_error"], np.sqrt(0.005))

    def test_angular_order_can_be_suboptimal(self):
        points = [[10, 0], [2, 1], [-2, 1], [-10, -2]]
        # Sorting by angle gives a squared error of 115.5.
        fit = reconstruct(points)
        self.assertAlmostEqual(fit["l2_error"] ** 2, 105)

    def test_matches_exhaustive_least_squares(self):
        rng = np.random.default_rng(42)
        for n in range(3, 8):
            roots = np.exp(2j * np.pi * np.arange(n) / n)
            basis = np.column_stack((np.ones(n), roots))
            for _ in range(3):
                points = rng.normal(size=(n, 2))
                z = points[:, 0] + 1j * points[:, 1]
                # Fix the first index since cyclic shifts fit the same polygon.
                best = min(
                    np.linalg.lstsq(basis, z[[0, *tail]], rcond=None)[1][0]
                    for tail in itertools.permutations(range(1, n))
                )
                fit = reconstruct(points)
                self.assertAlmostEqual(fit["l2_error"] ** 2, best)
                errors = np.linalg.norm(points - fit["vertices"], axis=1)
                self.assertAlmostEqual(fit["l2_error"], np.linalg.norm(errors))
                self.assertAlmostEqual(fit["max_error"], errors.max())

    def test_repeated_and_collinear_points(self):
        fit = reconstruct([[1, 0], [1, 0], [-1, 0], [-1, 0]])
        self.assertAlmostEqual(fit["radius"], 1 / np.sqrt(2))
        self.assertAlmostEqual(fit["l2_error"], np.sqrt(2))

    def test_scale_does_not_change_relative_errors(self):
        points = np.array([[2, 1], [2, -1], [-2, 1], [-2, -1]])
        for scale in (1e-200, 1e200):
            with self.subTest(scale=scale):
                fit = reconstruct(scale * points)
                self.assertAlmostEqual(fit["radius"] / scale, 3 / np.sqrt(2))
                self.assertAlmostEqual(fit["l2_error"] / scale, np.sqrt(2))

    def test_invalid_or_collapsed_points(self):
        for points in ([[2, 3]] * 4, [[0, 0]] * 2, [[np.inf, 0]] * 3):
            with self.subTest(points=points), self.assertRaises(ValueError):
                reconstruct(points)

    def test_radius_outside_floating_point_range(self):
        x = np.finfo(float).max
        with self.assertRaisesRegex(ValueError, "floating-point range"):
            reconstruct([[x, x], [x, -x], [-x, -x], [-x, x]])


if __name__ == "__main__":
    unittest.main()
