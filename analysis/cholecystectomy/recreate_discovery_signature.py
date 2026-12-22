#!/usr/bin/env python3
"""Reproduce the 20 discovery estimates and historical percentile intervals."""

import csv
import os
from pathlib import Path

import numpy as np
from scipy.stats import mannwhitneyu

from biliary_reanalysis import MATRIX_REL_PATHS, REPO_ROOT


def main():
    root = Path(os.environ["BILIARY_DATA_ROOT"]).expanduser()
    rng = np.random.default_rng(20261125)
    shared = None
    discovery_rows = None
    discovery_header = None
    for label, relative in MATRIX_REL_PATHS.items():
        with (root / relative).open(encoding="utf-8", newline="") as stream:
            reader = csv.reader(stream, delimiter="\t")
            columns = next(reader)[1:]
            shared = set(columns) if shared is None else shared.intersection(columns)
            if label == "ds1":
                discovery_header = columns
                discovery_rows = [row for row in reader if row and row[0]]
    features = sorted(shared)
    if len(features) != 112:
        raise RuntimeError(f"Expected 112 shared features, found {len(features)}.")
    positions = [discovery_header.index(feature) + 1 for feature in features]
    log_counts = np.log(np.array([[float(row[i]) for i in positions] for row in discovery_rows]) + 0.5)
    clr = log_counts - log_counts.mean(axis=1, keepdims=True)
    case = [i for i, row in enumerate(discovery_rows) if row[0].startswith("PC")]
    control = [i for i, row in enumerate(discovery_rows) if row[0].startswith("HC")]
    if len(case) != 52 or len(control) != 52:
        raise RuntimeError("Discovery groups must contain 52 profiles each.")

    p = np.array([mannwhitneyu(clr[case, j], clr[control, j], alternative="two-sided").pvalue
                  for j in range(len(features))])
    order = np.argsort(p)
    adjusted = np.empty_like(p)
    ranked = len(p) * p[order] / np.arange(1, len(p) + 1)
    adjusted[order] = np.minimum(1, np.minimum.accumulate(ranked[::-1])[::-1])
    effect = np.median(clr[case], axis=0) - np.median(clr[control], axis=0)
    selected = np.flatnonzero((adjusted < 0.05) & (np.abs(effect) >= 1))
    if len(selected) != 20:
        raise RuntimeError(f"Expected 20 discovery features, found {len(selected)}.")
    output = []
    for j in selected:
        resampled = []
        for _ in range(2000):
            a = rng.choice(case, len(case), replace=True)
            b = rng.choice(control, len(control), replace=True)
            resampled.append(np.median(clr[a, j]) - np.median(clr[b, j]))
        lo, hi = np.percentile(resampled, [2.5, 97.5])
        output.append((features[j], effect[j], lo, hi))

    released_file = REPO_ROOT / "data/reference/T2_frozen_signature.csv"
    with released_file.open(encoding="utf-8", newline="") as stream:
        locked = {row["genus"]: [float(row[k]) for k in ("dx", "dx_lo", "dx_hi")]
                  for row in csv.DictReader(stream)}
    for genus, *values in output:
        if genus not in locked or not np.allclose(values, locked[genus], rtol=0, atol=1e-12):
            raise RuntimeError(f"Discovery signature differs from the release for {genus}. Check matrix hashes and row ordering.")
    out = Path(os.environ.get("BILIARY_DISCOVERY_OUTPUT", REPO_ROOT / "build" / "discovery"))
    out.mkdir(parents=True, exist_ok=True)
    with (out / "T2_frozen_signature.csv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["genus", "dx", "dx_lo", "dx_hi"])
        writer.writerows(sorted(output, key=lambda row: -abs(row[1])))
    print("Recreated and verified the 20 frozen discovery estimates and percentile intervals.")


if __name__ == "__main__":
    main()
