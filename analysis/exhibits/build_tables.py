#!/usr/bin/env python3
"""Assemble manuscript exhibits from the frozen aggregate releases."""

import csv
import os
from pathlib import Path


ROOT = Path(os.environ["REPRO_OUTPUT"])
RELEASE = Path(os.environ["REPRO_INPUT"])
DISCOVERY = RELEASE
TABLES = ROOT / "tables"
SUPPLEMENT = ROOT / "supplement_tables"
FAMILIES = {
    "ds2_6M": "Taiwan, 6 months",
    "ds2_12M": "Taiwan, 12 months",
    "ds3_3M": "Ajou, 3 months",
    "ds4_post": "Russia, 1–3 days",
    "mao_1M": "Mao, 1 month",
}


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def fmt(value, places=3):
    return f"{float(value):.{places}f}".replace("-", "−")


def error_difference(row, name):
    point = fmt(row[name], 4)
    if not row[name + "_lo"]:
        return f"{point} (descriptive)"
    return f"{point} [{fmt(row[name + '_lo'], 4)}, {fmt(row[name + '_hi'], 4)}]"


def main():
    TABLES.mkdir(exist_ok=True)
    SUPPLEMENT.mkdir(exist_ok=True)
    write(TABLES / "table1.csv",
          ("Source / accession", "Setting", "Design and sampling", "Participants or groups", "Visit pairs", "Genus-level labels"),
          [
              ("PRJNA541484 (Ren et al.)", "Mainland China", "16S V3–V4. Postoperative 0.5–25 years vs healthy", "52 postoperative, 52 healthy", "—", 596),
              ("PRJNA1188648 (Chiu et al.)", "Taiwan", "16S V3–V4. Baseline to 6 and 12 months", "Same 10 at both visits", "10 + 10", 164),
              ("10.17632/hyndhh7xgn.1 (Noh et al.)", "South Korea", "16S V3–V4. Baseline to 3 months", "21 paired in public archive", 21, 165),
              ("PRJNA687360 (Grigor’eva et al.)", "Russia", "16S V3–V4. Preoperative day to postoperative days 1–3", "28 women", 28, 198),
              ("PRJNA1314443 (Ye et al.)", "Mainland China", "16S V3–V4. Baseline to 1 month, symptom-selected subset", "45 paired in verified matrix", 45, 704),
          ])

    discovery = read(DISCOVERY / "mwu_bh_112_full.csv")
    fitted = {r["genus"]: r for r in discovery}
    frozen = read(RELEASE / "T2_frozen_signature.csv")
    assert len(discovery) == 112 and len(frozen) == 20
    gate = {r["genus"] for r in discovery if float(r["q_BH"]) < .05 and abs(float(r["delta_x_PC_minus_HC"])) >= 1}
    assert gate == {r["genus"] for r in frozen}
    values = [
        (r["genus"], fmt(r["dx"]), f'{fmt(r["dx_lo"])} to {fmt(r["dx_hi"])}', f'{float(fitted[r["genus"]]["q_BH"]):.6g}')
        for r in frozen
    ]
    write(TABLES / "table2.csv", ("Genus-level feature", "ΔX (CLR)", "Discovery 95% CI", "BH q"), values)

    summaries = read(RELEASE / "family_counts.csv")
    names = (
        "primary_joint_delta_x_minus_delta_w_ci_excludes_zero_of_112",
        "primary_joint_absolute_magnitude_reduction_positive_of_112",
        "conditional_direction_matches_of_identifiable",
        "conditional_followup_only_joint_ci_excludes_dx_point_of_identifiable",
        "conditional_followup_only_joint_ci_excludes_dx_uncertainty_bound_of_identifiable",
    )
    paired = []
    for r in summaries:
        numerator = [int(r[key]) for key in names]
        assert r["frozen_direction_identifiable"] == "18"
        paired.append((FAMILIES[r["family"]], r["n_pairs"], *(f"{v}/{d}" for v, d in zip(numerator, (20, 20, 18, 18, 18)))))
    totals = [sum(int(r[key]) for r in summaries) for key in names]
    assert totals == [13, 3, 36, 48, 17]
    paired.append(("All paired visits", "114 observations", *(f"{v}/{d}" for v, d in zip(totals, (100, 100, 90, 90, 90)))))
    write(TABLES / "table3.csv",
          ("Cohort and visit", "Pairs", "Signed gap", "Absolute reduction", "Direction match", "Fixed point excluded", "Fixed bound excluded"), paired)

    external = read(RELEASE / "external_validation_summary.csv")
    external = {r["cohort"]: r for r in external if r["analysis"] == "primary_aligned_pair_complete"}
    rows = []
    for key, label, visit in (
        ("GutBugs", "GutBugs, FMT vs saline", "Baseline–week 6"),
        ("Finland", "Finland, donor vs autologous FMT", "Day 0–28"),
        ("PREVENT_TD_PRJNA945408", "PREVENT TD, rifaximin vs placebo", "Visit 1–2"),
    ):
        r = external[key]
        rows.append((label, visit, f'{r["n_pairs_treatment"]}/{r["n_pairs_control"]}', r["n_taxa"], "0.699",
                     " / ".join(fmt(r[k], 4) for k in ("mae_k", "mae_null", "mae_identity")),
                     error_difference(r, "delta_mae_k_minus_null"), error_difference(r, "delta_mae_k_minus_identity")))
    w = next(r for r in read(RELEASE / "wastyk_observed_fixed_k_metrics.csv")
             if r["reference"] == "endpoint_only_primary" and r["model"] == "genus_primary")
    rows.append(("Wastyk, fermented food vs high fiber", "Week −2 to 10", f'{w["pairs_fermented"]}/{w["pairs_fiber"]}', w["prevalence_ge_0_5_features"], "0.683",
                 " / ".join(fmt(w[k], 4) for k in ("mae_k", "mae_null", "mae_identity")),
                 f'{fmt(w["delta_mae_k_minus_null"],4)} [{fmt(w["delta_k_minus_null_lo"],4)}, {fmt(w["delta_k_minus_null_hi"],4)}]',
                 f'{fmt(w["delta_mae_k_minus_identity"],4)} [{fmt(w["delta_k_minus_identity_lo"],4)}, {fmt(w["delta_k_minus_identity_hi"],4)}]'))
    write(TABLES / "table4.csv", ("Trial and contrast", "Window", "Pairs T/C", "Features", "Fixed k",
                                "MAE k / zero / unscaled", "k − zero, 95% CI", "k − unscaled, 95% CI"), rows)

    conditional = read(RELEASE / "frozen_target_100_conditional.csv")
    assert len(conditional) == 100
    diag = []
    for label in (*FAMILIES, "all_visits"):
        cells = [r for r in conditional if r["family"] == label or label == "all_visits"]
        predictions = [(float(r["delta_x_locked_point"]), float(r["delta_w_median_clr"])) for r in cells]
        errors = [sum(abs(k * dx - dw) for dx, dw in predictions) / len(predictions) for k in (0, .683, .699, 1)]
        diag.append((label, len(cells), *errors))
    write(SUPPLEMENT / "S14_Biliary_k_diagnostic.csv", ("Visit", "Units", "MAE zero", "MAE k 0.683", "MAE k 0.699", "MAE unscaled"), diag)


if __name__ == "__main__":
    main()
