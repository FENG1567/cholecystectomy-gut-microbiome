#!/usr/bin/env python3
"""Verify optional analyses rerun on independently prepared external inputs."""

import argparse
from pathlib import Path

from reproduce import DATA, equivalent, records


def compare(actual, reference, normalize=False):
    observed = records(actual)
    if normalize:
        observed = [row for row in observed if "treatment_only" not in row.get("analysis", "")]
        for row in observed:
            if row.get("cohort") == "MDA_PRJNA945408":
                row["cohort"] = "PREVENT_TD_PRJNA945408"
    expected = records(DATA / "supplement" / reference)
    if len(observed) != len(expected):
        raise RuntimeError(f"Different row counts: {actual} and {reference}")
    for i, (new, old) in enumerate(zip(observed, expected), 2):
        for key, value in old.items():
            if key not in new or not equivalent(new[key], value):
                raise RuntimeError(f"Disagreement in {reference}, row {i}, field {key}")
    print(f"Matched {reference} ({len(expected)} rows)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("primary", "sensitivity", "calibration", "wastyk", "exhibits"):
        parser.add_argument(f"--{option}", type=Path, help=f"Output directory for the {option} analysis")
    a = parser.parse_args()
    if not any((a.primary, a.sensitivity, a.calibration, a.wastyk, a.exhibits)):
        parser.error("Provide at least one output directory.")
    if a.primary:
        for produced, released in (
            ("frozen_target_100_conditional", "S02_Frozen_100"),
            ("full_112x5_inference", "S03_Joint_560"),
            ("family_counts", "S04_Visit_summaries"),
            ("depth_sensitivity", "S06_Depth_screen"),
            ("leave_one_family_out_stability", "S10_Leave_one_visit"),
            ("fixed_analytical_margin_sensitivity", "S11_Analytical_margins"),
            ("latest_visit_only_4family_sensitivity", "S12_Last_visit_only"),
        ):
            compare(a.primary / f"{produced}.csv", f"{released}.csv")
    if a.sensitivity:
        for subdir, produced, released in (
            ("discovery_mwu_bh_sensitivity", "mwu_bh_112_full", "S01_Discovery_112"),
            ("audit_five_biliary_inputs", "five_biliary_input_scale_provenance", "S05_Count_matrix_QC"),
            ("discovery_mwu_bh_sensitivity", "mwu_bh_sensitivity_summary", "S07_Discovery_sensitivity"),
            ("maxT_scale_reference_sensitivity", "maxT_scale_reference_sensitivity_summary", "S08_Joint_sensitivity"),
            ("maxT_scale_reference_sensitivity", "maxT_scale_reference_sensitivity_cells", "S09_Sensitivity_cells"),
            ("maxT_scale_reference_sensitivity", "maxT_megamonas_coverage", "S13_Megamonas_sensitivity"),
            ("audit_five_biliary_inputs", "five_biliary_taxon_alignment", "S22_Taxon_alignment"),
            ("frozen_taxon_detection", "frozen_taxon_observed_detection", "S24_Frozen_feature_detection"),
        ):
            compare(a.sensitivity / subdir / f"{produced}.csv", f"{released}.csv")
    if a.calibration:
        for produced, released in (
            ("source_arms_visits_aggregate", "S15_Training_arms"),
            ("ratio_units_aggregate", "S16_Training_ratios"),
            ("ratio_cutoff_sensitivity", "S17_Ratio_null_check"),
            ("loco_shrinkage_comparator", "S18_Leave_one_trial"),
        ):
            compare(a.calibration / f"{produced}.csv", f"{released}.csv")
        for produced, released in (
            ("genus_k_sensitivity", "S19_External_coefficient"),
            ("external_validation_summary", "S23_External_aligned"),
        ):
            compare(a.calibration / "outputs_release" / f"{produced}.csv", f"{released}.csv", normalize=True)
    if a.wastyk:
        compare(a.wastyk / "wastyk_observed_fixed_k_metrics.csv", "S20_Wastyk_observed.csv")
        compare(a.wastyk / "wastyk_observed_disjoint_split_sensitivity.csv", "S21_Wastyk_disjoint.csv")
    if a.exhibits:
        compare(a.exhibits / "supplement_tables/S14_Biliary_k_diagnostic.csv", "S14_Biliary_k_diagnostic.csv")


if __name__ == "__main__":
    main()
