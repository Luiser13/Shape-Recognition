"""Baseline checks for the geometric recognition protocol."""

import unittest

import numpy as np

from recognize_shapes import preprocess_points, recognize, step_components


class PreprocessingTests(unittest.TestCase):
    def test_points_and_error_share_the_same_scale(self):
        points = [[5, 1], [9, 1], [7, 4]]
        centered, epsilon = preprocess_points(points, 0.25)
        expected = np.array([-2 - 1j, 2 - 1j, 2j]) / np.sqrt(5)
        np.testing.assert_allclose(centered, expected)
        self.assertAlmostEqual(epsilon, 0.25 / np.sqrt(5))

    def test_coincident_points_have_a_finite_scale(self):
        centered, epsilon = preprocess_points([[2, 3]] * 4, 0.01)
        np.testing.assert_array_equal(centered, np.zeros(4))
        self.assertEqual(epsilon, 1)


class RecognitionTests(unittest.TestCase):
    def test_shuffled_octagon(self):
        angles = np.pi / 8 + np.arange(8) * np.pi / 4
        vertices = np.column_stack((np.cos(angles), np.sin(angles)))
        points = vertices[[6, 1, 7, 0, 3, 4, 5, 2]]
        result = recognize(points, 0.01)

        self.assertEqual(result["status"], "compatible")
        self.assertEqual(result["cyclic_order"], [3, 1, 7, 4, 5, 6, 0, 2])
        self.assertEqual(result["convex_steps"], [1, 7])
        self.assertEqual(result["star_steps"], [3, 5])
        self.assertEqual(result["degenerate_component_counts"], {2: 2, 4: 4, 6: 2})
        self.assertEqual(
            step_components(result["cyclic_order"], 2),
            [[3, 7, 5, 0], [1, 4, 6, 2]],
        )

    def test_noisy_square_preserves_input_indices_after_translation_and_scaling(self):
        points = np.array([[1.01, 1], [-1, -1], [1, -1], [-1, 1]])
        original = points.copy()
        result = recognize(points, 0.02)
        self.assertEqual(result["status"], "compatible")
        self.assertEqual(result["cyclic_order"], [0, 3, 1, 2])
        self.assertEqual(recognize(10 * points + [40, -20], 0.2), result)
        np.testing.assert_array_equal(points, original)

    def test_rectangle_exceeds_error_bound(self):
        rectangle = [[0, 0], [1, 0], [1, 2], [0, 2]]
        self.assertEqual(recognize(rectangle, 0.01), {"status": "incompatible"})

    def test_uncertain_order_is_inconclusive(self):
        square = [[1, 0], [0, 1], [-1, 0], [0, -1]]
        for points, epsilon in [([[2, 3]] * 4, 0.01), (square, 1.0), (square, 0.5)]:
            with self.subTest(points=points, epsilon=epsilon):
                self.assertEqual(recognize(points, epsilon), {"status": "inconclusive"})

    def test_invalid_coordinates(self):
        for points in ([[0, 1], [2, 3]], [[0, 1, 2]] * 3, [[np.nan, 0]] * 3):
            with self.subTest(points=points), self.assertRaises(ValueError):
                recognize(points, 0.01)

    def test_invalid_error_bound(self):
        for epsilon in (0, -1, np.inf, np.nan):
            with self.subTest(epsilon=epsilon), self.assertRaises(ValueError):
                recognize([[0, 0], [1, 0], [0, 1]], epsilon)


if __name__ == "__main__":
    unittest.main()
