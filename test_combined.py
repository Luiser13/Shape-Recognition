"""Integration checks for the three sources of geometric evidence."""

import json
import subprocess
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from geometry import reconstruct
from invariants import recognize_invariants
from recognize_shapes import recognize, recognize_combined


SQUARE = [[1, 0], [0, 1], [-1, 0], [0, -1]]


class CombinedTests(unittest.TestCase):
    def test_least_squares_miss_does_not_override_a_geometric_fit(self):
        points = [[1.1, 0], [0, 1], [-1, 0], [0, -1]]
        result = recognize_combined(points, 0.045)
        self.assertEqual(result["status"], "compatible")
        self.assertEqual(result["reason"], "geometric")
        self.assertGreater(result["reconstruction"]["max_error"], 0.045)
        self.assertEqual(result["geometric"], recognize(points, 0.045))
        self.assertEqual(result["invariants"], recognize_invariants(points, 0.045))
        self.assertEqual(result["reconstruction"], reconstruct(points))

    def test_candidate_can_fail_geometry(self):
        rectangle = [[2, 1], [2, -1], [-2, 1], [-2, -1]]
        result = recognize_combined(rectangle, 0.68)
        self.assertEqual(result["invariants"]["status"], "candidate")
        self.assertEqual(result["geometric"]["status"], "incompatible")
        self.assertEqual(result["status"], "incompatible")

    def test_invariants_can_reject_without_recovering_order(self):
        result = recognize_combined([[0, 0], [0, 0], [1, 0], [0, 1]], 0.001)
        self.assertEqual(result["geometric"]["status"], "inconclusive")
        self.assertEqual(result["reason"], "invariants")
        self.assertEqual(result["status"], "incompatible")

    def test_fit_proves_existence_when_order_is_uncertain(self):
        for scale in (1e-180, 1.0, 1e180):
            with self.subTest(scale=scale):
                points = scale * np.array(SQUARE)
                result = recognize_combined(points, 0.5 * scale)
                self.assertEqual(result["geometric"]["status"], "inconclusive")
                self.assertEqual(result["status"], "compatible")
                self.assertEqual(result["reason"], "least_squares")
                self.assertAlmostEqual(result["reconstruction"]["radius"] / scale, 1)

    def test_strict_error_boundary_stays_inconclusive(self):
        points = [[1.125, 0], [0, 0.875], [-1.125, 0], [0, -0.875]]
        result = recognize_combined(points, 0.125)
        self.assertAlmostEqual(result["reconstruction"]["max_error"], 0.125)
        self.assertEqual(result["status"], "inconclusive")

    def test_rounding_margin_scales_with_the_points(self):
        for scale in (1e-180, 1.0, 1e180):
            with self.subTest(scale=scale):
                result = recognize_combined(scale * np.array(SQUARE), 1e-16 * scale)
                self.assertEqual(result["status"], "inconclusive")

    def test_refitting_one_possible_order_can_only_confirm_a_fit(self):
        points = [[2.5, 0], [0, 1], [-1, 0], [0, -1]]
        for epsilon, status in [(0.675, "compatible"), (0.6, "inconclusive")]:
            with self.subTest(epsilon=epsilon):
                result = recognize_combined(points, epsilon)
                self.assertEqual(result["geometric"]["status"], "inconclusive")
                self.assertEqual(result["invariants"]["status"], "candidate")
                self.assertGreater(result["reconstruction"]["max_error"], epsilon)
                self.assertEqual(result["status"], status)
                if status == "compatible":
                    self.assertEqual(result["reason"], "reconstructed_order")

    def test_coincident_points_have_no_reconstruction(self):
        result = recognize_combined([[2, 3]] * 4, 0.01)
        self.assertEqual(result["status"], "inconclusive")
        self.assertIsNone(result["reconstruction"])
        self.assertIn("coincident", result["reconstruction_error"])

    def test_extreme_error_bound_does_not_change_the_reconstruction(self):
        points = 1e-200 * np.array(SQUARE)
        result = recognize_combined(points, 1e200)
        self.assertEqual(result["reconstruction"], reconstruct(points))

    def test_invalid_input_is_not_an_inconclusive_result(self):
        for points, epsilon in [(SQUARE, 0), ([[0, 0]] * 2, 0.1)]:
            with self.subTest(epsilon=epsilon), self.assertRaises(ValueError):
                recognize_combined(points, epsilon)

    def test_conflicting_evidence_is_reported(self):
        rejection = {"status": "incompatible"}
        with patch("recognize_shapes.check_invariants", return_value=rejection):
            result = recognize_combined(SQUARE, 0.01)
        self.assertEqual(result["status"], "inconclusive")
        self.assertEqual(result["reason"], "conflicting_evidence")

    def test_cli_matches_the_python_methods(self):
        script = Path(__file__).with_name("recognize_shapes.py")
        for options, method in [
            ([], recognize),
            (["--method", "geometric"], recognize),
            (["--method", "invariants"], recognize_invariants),
            (["--method", "combined"], recognize_combined),
        ]:
            with self.subTest(options=options):
                output = subprocess.check_output(
                    [sys.executable, "-B", str(script), "0.01", *options],
                    input=json.dumps(SQUARE), text=True,
                )
                expected = json.loads(json.dumps(method(SQUARE, 0.01)))
                self.assertEqual(json.loads(output), expected)


if __name__ == "__main__":
    unittest.main()
