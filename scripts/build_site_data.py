#!/usr/bin/env python3
"""Copy the frozen public artifacts needed under the GitHub Pages root."""

import argparse
from pathlib import Path
from shutil import copyfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "docs")
    args = parser.parse_args()
    for dest, source, names in (
        ("data", "results", ("alarm_rates.csv", "window_scores.csv.gz",
                             "frozen_thresholds.json", "inflow_summary.csv")),
        ("figures", "results/analysis/figures", tuple(
            f"v3_{name}.svg" for name in ("transfer", "roc", "seed", "inflow"))),
    ):
        folder = args.output / dest
        folder.mkdir(parents=True, exist_ok=True)
        for name in names:
            copyfile(ROOT / source / name, folder / name)


if __name__ == "__main__":
    main()
