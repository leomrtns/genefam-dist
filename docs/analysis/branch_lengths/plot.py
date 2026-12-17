# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT

"""Plot the best reference match for each held-out HOG and metric."""

import argparse
from collections import defaultdict
import csv
from pathlib import Path
from statistics import median

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scores", type=Path)
    parser.add_argument("figure", type=Path)
    args = parser.parse_args()
    scores = defaultdict(lambda: defaultdict(list))
    with args.scores.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            scores[row["metric"], row["family"]][row["panel"]].append(float(row["value"]))

    figure, axes = plt.subplots(1, 3, figsize=(9, 3.3), layout="constrained")
    for axis, metric, label in zip(axes, ("patristic", "wrf", "kf"),
                                  ("Patristic RMS", "Weighted RF", "Kuhner–Felsenstein")):
        values = [(min(panels["inferred"]), min(panels["permuted"]))
                  for (key, _), panels in scores.items() if key == metric]
        for pair in values:
            axis.plot((0, 1), pair, "o-", color="#236a78", alpha=0.38, lw=0.7, ms=3.4)
        axis.plot((0, 1), list(map(median, zip(*values))), "D-", color="#8e4100", lw=2, ms=5,
                  label="Median")
        axis.set_xticks((0, 1), ("Inferred", "Label-permuted"))
        axis.set_title(f"{label} ({len(values)} HOGs)")
        axis.set_xlim(-0.22, 1.22)
        axis.grid(axis="y", alpha=0.2)
    axes[0].set_ylabel("Best normalized distance")
    axes[0].legend(frameon=False, loc="lower right")
    figure.savefig(args.figure)


if __name__ == "__main__":
    main()
