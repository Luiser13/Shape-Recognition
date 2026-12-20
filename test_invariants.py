"""Checks for the exact polynomial criterion in section 2.3."""

import unittest

import numpy as np

from invariants import power_sums
from recognize_shapes import preprocess_points


class PowerSumTests(unittest.TestCase):
    def test_shuffled_regular_polygons(self):
        rng = np.random.default_rng(42)
        for n in (3, 4, 5, 8, 17):
            with self.subTest(n=n):
                angles = np.linspace(0, 2 * np.pi, n, endpoint=False)
                vertices = (3 + 4j) * np.exp(1j * angles) + (10 - 7j)
                points = np.column_stack((vertices.real, vertices.imag))
                centered, _ = preprocess_points(rng.permutation(points), 0.01)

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


if __name__ == "__main__":
    unittest.main()
