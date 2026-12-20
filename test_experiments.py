"""Check paired counts and the CSV used for the comparison."""

import csv
import unittest
from itertools import islice, product
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from datasets import generate_cases
from experiments import METHODS, STATUSES, main, run_experiments


class ExperimentTests(unittest.TestCase):
    def test_counts_keep_errors_candidates_and_uncertainty_separate(self):
        cases = list(islice(generate_cases(repeats=2), 2))
        # Include a deliberate false rejection of the second regular polygon.
        decisions = [
            {
                "geometric": {"status": "inconclusive"},
                "invariants": {"status": "candidate"},
                "status": "compatible",
            },
            {
                "geometric": {"status": "incompatible"},
                "invariants": {"status": "inconclusive"},
                "status": "incompatible",
            },
        ]
        with patch("experiments.recognize_combined", side_effect=decisions) as check:
            rows = run_experiments(cases)
        self.assertEqual(check.call_count, len(cases))
        self.assertTrue(all(row["truth"] == "compatible" for row in rows))
        geometric, invariants, combined = rows
        self.assertEqual(geometric["inconclusive"], 1)
        self.assertEqual(geometric["incompatible"], 1)
        self.assertEqual(invariants["candidate"], 1)
        self.assertEqual(invariants["inconclusive"], 1)
        self.assertEqual(combined["compatible"], 1)
        self.assertEqual(combined["incompatible"], 1)

    def test_csv_reproduces_each_setting_in_generation_order(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "results.csv"
            second = path.with_name("second.csv")
            args = ["--seed", "7", "--repeats", "1", "--output"]
            main([*args, str(path)])
            main([*args, str(second)])
            self.assertEqual(path.read_bytes(), second.read_bytes())
            with path.open(newline="", encoding="utf-8") as file:
                rows = list(csv.DictReader(file))
        expected = product(generate_cases(seed=7, repeats=1), METHODS)
        for row, (case, method) in zip(rows, expected, strict=True):
            self.assertEqual(row["family"], case.family)
            self.assertEqual(int(row["n"]), len(case.points))
            self.assertEqual(float(row["noise"]), case.relative_epsilon)
            self.assertEqual(row["truth"], "compatible" if case.valid else "incompatible")
            self.assertEqual(row["method"], method)
            self.assertEqual(int(row["total"]), 1)
            self.assertEqual(sum(int(row[s]) for s in STATUSES), 1)


if __name__ == "__main__":
    unittest.main()
