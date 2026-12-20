"""Tests for the power sums and their measurement error bounds."""

import unittest

import numpy as np

from invariants import bounded_power_sums, power_sums
from recognize_shapes import preprocess_points


def unit_polygon(n):
    return np.exp(1j * np.linspace(0, 2 * np.pi, n, endpoint=False))


def preprocess_vertices(vertices, epsilon):
    return preprocess_points(np.column_stack((vertices.real, vertices.imag)), epsilon)


class PowerSumTests(unittest.TestCase):
    def test_shuffled_regular_polygons(self):
        rng = np.random.default_rng(42)
        for n in (3, 4, 5, 8, 17):
            with self.subTest(n=n):
                vertices = (3 + 4j) * unit_polygon(n) + (10 - 7j)
                centered, _ = preprocess_vertices(rng.permutation(vertices), 0.01)

                sums = dict(power_sums(centered))
                self.assertEqual(list(sums), list(range(2, n)))
                np.testing.assert_allclose(list(sums.values()), 0, atol=1e-12)

    def test_reordering_and_rotating_an_irregular_polygon(self):
        vertices = np.array([1, 2j, -1 - 1j, -1j])
        vertices.setflags(write=False)
        expected = {2: -4 + 2j, 3: 3 - 9j}
        self.assertEqual(dict(power_sums(vertices)), expected)
        self.assertEqual(dict(power_sums(vertices[[2, 0, 3, 1]])), expected)

        rotated = dict(power_sums(1j * vertices))
        for k, value in expected.items():
            self.assertEqual(rotated[k], 1j**k * value)

    def test_triangle_and_its_center_need_the_last_degree(self):
        omega = np.exp(2j * np.pi / 3)
        sums = dict(power_sums(np.array([0, 1, omega, omega**2])))
        self.assertAlmostEqual(sums[2], 0)
        self.assertAlmostEqual(sums[3], 3)

    def test_collapsed_points_also_give_zero_sums(self):
        self.assertEqual(dict(power_sums(np.zeros(4, dtype=complex))), {2: 0, 3: 0})


class PowerSumBoundTests(unittest.TestCase):
    def test_bounds_depend_on_the_measured_radii(self):
        # With mean radius 1/2, the degree two factors are 3/2, 3/2, 1/2, 1/2.
        centered = np.array([1, -1, 0, 0], dtype=complex)
        rows = list(bounded_power_sums(centered, 1 / 8))
        self.assertEqual([(k, value) for k, value, _ in rows], [(2, 2), (3, 0)])
        np.testing.assert_allclose([b for _, _, b in rows], [np.sqrt(5) / 4, 5 / 8])

    def test_shifted_centroid(self):
        # Moving one vertex right and three left by 1/8 shifts the first
        # centered vertex by 3/16, more than the original error bound.
        points = np.array([[1.125, 0], [-0.125, 1], [-1.125, 0], [-0.125, -1]])
        centered, epsilon = preprocess_points(points, 0.13)
        for k, value, bound in bounded_power_sums(centered, epsilon):
            with self.subTest(k=k):
                self.assertLessEqual(abs(value), bound)

    def test_aligned_errors_approach_the_bound(self):
        vertices = unit_polygon(7)
        epsilon = 1e-5
        for degree in (2, 6):
            with self.subTest(degree=degree):
                # Align the linear terms in the expansion of the chosen power.
                errors = 0.99999 * epsilon * vertices.conj() ** (degree - 1)
                centered, scaled = preprocess_vertices(vertices + errors, epsilon)
                ratios = {
                    k: abs(value) / bound
                    for k, value, bound in bounded_power_sums(centered, scaled)
                }
                self.assertLessEqual(max(ratios.values()), 1)
                self.assertGreater(ratios[degree], 0.9999)

    def test_high_degrees_at_unit_radius(self):
        centered = np.tile([1j, -1j], 513)
        bounds = [bound for _, _, bound in bounded_power_sums(centered, 1.0)]
        n = len(centered)
        np.testing.assert_allclose(bounds, n * np.arange(2, n))

    def test_tiny_radii_keep_a_nonzero_bound(self):
        centered = 1e-100 * np.array([3, -1, -1, -1], dtype=complex)
        for k, value, bound in bounded_power_sums(centered, 1.0):
            with self.subTest(k=k):
                self.assertGreater(abs(value), 0)
                self.assertLessEqual(abs(value), bound)


if __name__ == "__main__":
    unittest.main()
