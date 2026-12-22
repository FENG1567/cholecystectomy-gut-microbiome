#!/usr/bin/env python3
"""Rebuild and verify manuscript exhibits from the released aggregate data."""

import argparse
import csv
import hashlib
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from statistics import median

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"

INPUTS = {
    "mwu_bh_112_full.csv": "supplement/S01_Discovery_112.csv",
    "frozen_target_100_conditional.csv": "supplement/S02_Frozen_100.csv",
    "family_counts.csv": "supplement/S04_Visit_summaries.csv",
    "leave_one_family_out_stability.csv": "supplement/S10_Leave_one_visit.csv",
    "latest_visit_only_4family_sensitivity.csv": "supplement/S12_Last_visit_only.csv",
    "ratio_units_aggregate.csv": "supplement/S16_Training_ratios.csv",
    "wastyk_observed_fixed_k_metrics.csv": "supplement/S20_Wastyk_observed.csv",
    "external_validation_summary.csv": "supplement/S23_External_aligned.csv",
    "T2_frozen_signature.csv": "reference/T2_frozen_signature.csv",
    "within_training_loco_audit.csv": "reference/within_training_loco_audit.csv",
}


def records(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def verify_manifest():
    for line in (ROOT / "manifest.sha256").read_text(encoding="utf-8").splitlines():
        expected, name = line.split("  ", 1)
        path = (ROOT / name).resolve()
        if not path.is_relative_to(ROOT) or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise RuntimeError(f"Release manifest verification failed: {name}")


def truth(row, column):
    return row[column].strip().lower() in {"true", "1"}


def verify_aggregate_numbers():
    frozen = records(DATA / "supplement/S02_Frozen_100.csv")
    joint = records(DATA / "supplement/S03_Joint_560.csv")
    assert len(frozen) == 100 and len(joint) == 560
    indicators = (
        "contrast_two_sided_joint_ci_excludes_zero",
        "directional_comparison_applicable",
        "direction_match_by_median",
        "conditional_followup_only_ci_excludes_dx_in_frozen_direction",
        "conditional_followup_only_ci_excludes_dx_uncertainty_bound",
    )
    assert [sum(truth(row, name) for row in frozen) for name in indicators] == [13, 90, 36, 48, 17]
    reductions = [row["genus"] for row in frozen if float(row["absolute_magnitude_reduction_joint_lo"]) > 0]
    assert reductions == ["Megamonas"] * 3
    for omitted, expected in {
        ("ds2_6M", "ds2_12M"): (60, 6, 3),
        ("ds3_3M",): (80, 12, 2),
        ("ds4_post",): (80, 9, 2),
        ("mao_1M",): (80, 12, 2),
    }.items():
        subset = [row for row in frozen if row["family"] not in omitted]
        assert (len(subset), sum(truth(row, indicators[0]) for row in subset),
                sum(float(row["absolute_magnitude_reduction_joint_lo"]) > 0 for row in subset)) == expected

    ratios = records(DATA / "supplement/S16_Training_ratios.csv")
    assert len(ratios) == 405 and round(median(float(row["ratio"]) for row in ratios), 3) == 0.699
    folds = records(DATA / "reference/within_training_loco_audit.csv")
    scores = [round(sum(float(row[key]) for row in folds) / len(folds), 3)
              for key in ("mae_fixed_k", "mae_null", "mae_identity")]
    assert scores == [0.787, 1.010, 1.047]
    print("Verified 100 frozen comparisons, 560 joint-inference units, cohort omissions and training MAEs.", flush=True)


def equivalent(first, second):
    if first == second:
        return True
    try:
        a, b = float(first), float(second)
    except (TypeError, ValueError):
        return False
    return math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-12)


def verify_csv_directory(actual, reference):
    expected_names = {path.name for path in reference.glob("*.csv")}
    if {path.name for path in actual.glob("*.csv")} != expected_names:
        raise RuntimeError(f"CSV file set differs from {reference}")
    for name in sorted(expected_names):
        before = records(reference / name)
        after = records(actual / name)
        if len(before) != len(after):
            raise RuntimeError(f"Different row counts in {name}")
        for i, (reference_row, generated_row) in enumerate(zip(before, after), 2):
            if list(reference_row) != list(generated_row) or not all(
                equivalent(value, generated_row[key]) for key, value in reference_row.items()
            ):
                raise RuntimeError(f"Different values in {name}, CSV row {i}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "build" / "exhibits",
                        help="Directory for generated exhibits. Must not already exist.")
    parser.add_argument("--check-only", action="store_true", help="Verify the manifest and summary data without plotting.")
    args = parser.parse_args()
    verify_manifest()
    verify_aggregate_numbers()
    if args.check_only:
        return
    out = args.out.resolve()
    if out == ROOT or out.is_relative_to(DATA) or out.is_relative_to(ROOT / "analysis"):
        parser.error("--out must be outside the released data and analysis source directories")
    out.mkdir(parents=True, exist_ok=False)
    inputs = out / "inputs"
    inputs.mkdir()
    for basename, relative in INPUTS.items():
        shutil.copyfile(DATA / relative, inputs / basename)
    env = dict(os.environ, MPLBACKEND="Agg", REPRO_INPUT=str(inputs), REPRO_OUTPUT=str(out))
    for script in ("build_tables.py", "make_latest_compact_figures.py",
                   "make_latest_figure2.py", "make_latest_figure1.py"):
        subprocess.run([sys.executable, str(ROOT / "analysis" / "exhibits" / script)],
                       env=env, check=True)
    verify_csv_directory(out / "tables", DATA / "tables")
    verify_csv_directory(out / "source_data", DATA / "figure_source")
    for pdf in [f"Figure{num}.pdf" for num in range(1, 5)] + ["Supplementary_Figures.pdf"]:
        if not (out / pdf).read_bytes().startswith(b"%PDF-"):
            raise RuntimeError(f"Missing PDF output: {pdf}")
    print("Rebuilt and verified Tables 1–4 and the figure source data for Figures 1–4 and S1–S2.")


if __name__ == "__main__":
    main()
