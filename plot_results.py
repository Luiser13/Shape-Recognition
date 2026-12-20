"""Build the comparison table and figure from the experiment counts."""

import csv
from collections import Counter, defaultdict
from io import StringIO
from pathlib import Path

import numpy as np
from matplotlib import rc_context
from matplotlib.figure import Figure

from experiments import STATUSES


def summarize(rows):
    families = defaultdict(Counter)
    confirmations = defaultdict(lambda: defaultdict(Counter))
    for row in rows:
        family, method = row["family"], row["method"]
        counts = {key: int(row[key]) for key in STATUSES}
        families[family, row["truth"], method].update(counts)
        if row["truth"] == "compatible":
            confirmations[family][float(row["noise"]), method].update(counts)
    return families, confirmations


def write_table(families, path):
    lines = [
        "# Recognition results",
        "",
        "Each method tested the same inputs. A candidate passed the invariant",
        "checks. Confirmation requires a fit within the error limit at every vertex.",
        "",
        "| Family | Known status | Method | Cases | Confirmed | Candidate | Inconclusive | Rejected |",
        "|---|---|---|---:|---:|---:|---:|---:|",
    ]
    for (family, truth, method), counts in families.items():
        cells = [f"`{family}`", truth, method, counts.total()]
        cells.extend(counts[key] for key in STATUSES)
        lines.append("| " + " | ".join(map(str, cells)) + " |")
    lines.extend([
        "",
        "![Confirmed regular polygons by relative error limit](results.svg)",
        "",
        "[Counts by size and error limit](results.csv)",
    ])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")


def plot_family(ax, counts, title):
    ratios = sorted({ratio for ratio, _ in counts})
    x = np.arange(len(ratios))
    for method, offset, color in (
        ("geometric", -0.17, "#375682"),
        ("combined", 0.17, "#b54620"),
    ):
        groups = [counts[ratio, method] for ratio in ratios]
        rates = [c["compatible"] / c.total() for c in groups]
        labels = [f"{c['compatible']}/{c.total()}" for c in groups]
        bars = ax.bar(x + offset, rates, width=0.31, label=method.title(), color=color)
        ax.bar_label(bars, labels, padding=4, color=color, size=9, weight="bold")

    ax.set_title(title, size=11)
    ax.set_xticks(x, [f"{ratio:.0%}" for ratio in ratios])
    ticks = np.linspace(0, 1, 5)
    ax.set_yticks(ticks, [f"{rate:.0%}" for rate in ticks])
    ax.set_ylim(0, 1.13)
    ax.grid(axis="y", color="#dce1ea")
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=6)


def plot_confirmations(confirmations, path):
    fig = Figure(figsize=(10, 4.4), layout="constrained")
    fig.get_layout_engine().set(wspace=0.1, h_pad=0.1)
    disk, boundary = fig.subplots(1, 2, sharey=True, width_ratios=[2, 1])
    plot_family(disk, confirmations["regular"], "Uniform errors in the disk")
    plot_family(boundary, confirmations["boundary"], "Errors at 99% of the limit")
    fig.suptitle("Confirmed regular polygons", x=0.05, ha="left", weight="bold", size=15)
    fig.supxlabel("Error limit as a share of the polygon radius", size=11)
    fig.legend(*disk.get_legend_handles_labels(), loc="upper right", ncols=2, frameon=False)
    svg = StringIO()
    with rc_context({"svg.hashsalt": "regular-polygons", "svg.fonttype": "none"}):
        fig.savefig(svg, format="svg", metadata={"Date": None, "Creator": None})
    # Matplotlib leaves a space at the end of each SVG path segment.
    path.write_text(svg.getvalue().replace(" \n", "\n"), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    source = Path("docs/results.csv")
    with source.open(newline="", encoding="utf-8") as file:
        families, confirmations = summarize(csv.DictReader(file))
    write_table(families, source.with_suffix(".md"))
    plot_confirmations(confirmations, source.with_suffix(".svg"))
