"""Compare recognition methods on the same seeded polygon measurements."""

import argparse
import csv
from pathlib import Path

from datasets import DEFAULT_REPEATS, DEFAULT_SEED, generate_cases
from recognize_shapes import recognize_combined


METHODS = ("geometric", "invariants", "combined")
STATUSES = ("compatible", "candidate", "inconclusive", "incompatible")
GROUP_FIELDS = ("family", "n", "noise", "truth", "method")


def run_experiments(cases):
    """Count each method's decisions by family, size, epsilon/radius and label."""
    counts = {}
    for case in cases:
        result = recognize_combined(case.points, case.epsilon)
        truth = "compatible" if case.valid else "incompatible"
        for method in METHODS:
            key = (case.family, len(case.points), case.relative_epsilon, truth, method)
            if key not in counts:
                counts[key] = dict.fromkeys(STATUSES, 0)
            decision = result if method == "combined" else result[method]
            counts[key][decision["status"]] += 1

    return [
        dict(zip(GROUP_FIELDS, key), total=sum(row.values()), **row)
        for key, row in counts.items()
    ]


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED, help="sample seed")
    parser.add_argument(
        "--repeats", type=int, default=DEFAULT_REPEATS, help="polygons per setting"
    )
    parser.add_argument(
        "--output", type=Path, default=Path("docs/results.csv"), help="CSV file"
    )
    args = parser.parse_args(argv)
    try:
        rows = run_experiments(generate_cases(args.seed, args.repeats))
    except ValueError as error:
        parser.error(str(error))

    with args.output.open("w", newline="", encoding="utf-8") as output:
        fields = (*GROUP_FIELDS, "total", *STATUSES)
        writer = csv.DictWriter(output, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
