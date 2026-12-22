#!/usr/bin/env python3
"""Full-panel paired max-|t| sensitivities for pseudocount and CLR reference."""
from __future__ import annotations

import re
from pathlib import Path
import os

import numpy as np
import pandas as pd

REPOSITORY = Path(__file__).resolve().parents[2]
BASE = Path(os.environ["BILIARY_DATA_ROOT"]).expanduser()
OUT = Path(os.environ.get("BILIARY_SENSITIVITY_OUTPUT", REPOSITORY / "build/sensitivity")) / Path(__file__).stem
PRIMARY = Path(os.environ.get("BILIARY_REANALYSIS_ROOT", REPOSITORY / "build/primary"))
FROZEN_SIGNATURE = REPOSITORY / "data/reference/T2_frozen_signature.csv"
B = 5000
SEED = 20261210
FAMILIES = [
    ("ds2_6M", "ds2", "6M", 10),
    ("ds2_12M", "ds2", "12M", 10),
    ("ds3_3M", "ds3", "3M", 21),
    ("ds4_post", "ds4", "post", 28),
    ("mao_1M", "mao", "1M", 45),
]


def load_matrix(rel: str) -> pd.DataFrame:
    df = pd.read_csv(BASE / rel, sep="\t", index_col=0)
    df.index = df.index.astype(str)
    df.columns = df.columns.astype(str)
    return df.apply(pd.to_numeric, errors="coerce").fillna(0.0)


def clr(df: pd.DataFrame, genera: list[str], pseudo: float) -> pd.DataFrame:
    x = np.log(df[genera].to_numpy(dtype=float) + pseudo)
    return pd.DataFrame(x - x.mean(axis=1, keepdims=True), index=df.index, columns=genera)


def parse_sample(sample: str, dataset: str):
    if dataset == "ds2":
        if "-" not in sample:
            return None
        sid, visit = sample.rsplit("-", 1)
        return sid, visit
    if dataset == "ds3":
        m = re.match(r"^ASN\.(pre|post)(.+)$", sample)
        return (m.group(2), "BL" if m.group(1) == "pre" else "3M") if m else None
    if dataset == "ds4":
        m = re.match(r"^(.+)-([12])$", sample)
        return (m.group(1), "BL" if m.group(2) == "1" else "post") if m else None
    if dataset == "mao":
        s = sample.removesuffix("_1.fq.gz")
        m = re.match(r"^T([012])-(.+)$", s)
        return (m.group(2), {"0": "BL", "1": "1M", "2": "T2"}[m.group(1)]) if m else None
    return None


def make_pairs(mat: pd.DataFrame, dataset: str, visit: str, genera: list[str], pseudo: float):
    parsed = [(s, parse_sample(s, dataset)) for s in mat.index]
    parsed = [(s, k) for s, k in parsed if k is not None]
    pre: dict[str, str] = {}
    post: dict[str, str] = {}
    for sample, (sid, tp) in parsed:
        target = pre if tp == "BL" else post if tp == visit else None
        if target is None:
            continue
        if sid in target:
            raise ValueError(f"duplicate {dataset} sample for subject/timepoint")
        target[sid] = sample
    ids = sorted(set(pre) & set(post))
    c = clr(mat, genera, pseudo)
    delta = np.vstack([c.loc[post[sid]].to_numpy() - c.loc[pre[sid]].to_numpy() for sid in ids])
    return ids, delta


def run_condition(
    label: str,
    pseudo: float,
    genera: list[str],
    target: set[str],
    matrices: dict[str, pd.DataFrame],
) -> tuple[pd.DataFrame, dict]:
    pair_data = {}
    for family, dataset, visit, expected in FAMILIES:
        ids, delta = make_pairs(matrices[dataset], dataset, visit, genera, pseudo)
        if len(ids) != expected:
            raise ValueError(f"{family}: expected {expected} pairs, got {len(ids)}")
        pair_data[family] = (ids, delta)
    if set(pair_data["ds2_6M"][0]) != set(pair_data["ds2_12M"][0]):
        raise ValueError("ds2 6M/12M subject sets differ")

    d1 = clr(matrices["ds1"], genera, pseudo)
    pc_mask = np.array([s.startswith("PC") for s in d1.index], dtype=bool)
    hc_mask = np.array([s.startswith("HC") for s in d1.index], dtype=bool)
    if pc_mask.sum() != 52 or hc_mask.sum() != 52:
        raise ValueError(f"ds1 sample counts changed: PC={pc_mask.sum()} HC={hc_mask.sum()}")
    pc = d1.loc[pc_mask].to_numpy()
    hc = d1.loc[hc_mask].to_numpy()
    dx = np.median(pc, axis=0) - np.median(hc, axis=0)

    rng = np.random.default_rng(SEED)
    boot_dw = {f: np.empty((B, len(genera)), dtype=float) for f, _, _, _ in FAMILIES}
    boot_dx = np.empty((B, len(genera)), dtype=float)
    for b in range(B):
        i2 = rng.integers(0, 10, size=10)
        i3 = rng.integers(0, 21, size=21)
        i4 = rng.integers(0, 28, size=28)
        im = rng.integers(0, 45, size=45)
        boot_dw["ds2_6M"][b] = np.median(pair_data["ds2_6M"][1][i2], axis=0)
        boot_dw["ds2_12M"][b] = np.median(pair_data["ds2_12M"][1][i2], axis=0)
        boot_dw["ds3_3M"][b] = np.median(pair_data["ds3_3M"][1][i3], axis=0)
        boot_dw["ds4_post"][b] = np.median(pair_data["ds4_post"][1][i4], axis=0)
        boot_dw["mao_1M"][b] = np.median(pair_data["mao_1M"][1][im], axis=0)
        ip = rng.integers(0, len(pc), size=len(pc))
        ih = rng.integers(0, len(hc), size=len(hc))
        boot_dx[b] = np.median(pc[ip], axis=0) - np.median(hc[ih], axis=0)

    point_dw = np.concatenate([np.median(pair_data[f][1], axis=0) for f, _, _, _ in FAMILIES])
    boot_dw_flat = np.concatenate([boot_dw[f] for f, _, _, _ in FAMILIES], axis=1)
    point_dx_flat = np.tile(dx, len(FAMILIES))
    boot_dx_flat = np.tile(boot_dx, (1, len(FAMILIES)))
    point = point_dx_flat - point_dw
    boot = boot_dx_flat - boot_dw_flat
    se = np.std(boot, axis=0, ddof=1)
    safe = np.where(se > 0, se, 1.0)
    tmax = np.max(np.abs((boot - point) / safe), axis=1)
    critical = float(np.quantile(tmax, 0.95))
    lo = point - critical * se
    hi = point + critical * se

    rows = []
    offset = 0
    for family, _, _, expected in FAMILIES:
        for j, genus in enumerate(genera):
            i = offset + j
            rows.append(
                {
                    "condition": label,
                    "clr_reference_bins": len(genera),
                    "pseudocount_raw_count_units": pseudo,
                    "family": family,
                    "genus": genus,
                    "feature_type": "unassigned category" if genus == "unassigned" else "named genus bin",
                    "n_pairs": expected,
                    "delta_x_pc_minus_hc": float(dx[j]),
                    "delta_w_post_minus_baseline": float(point_dw[i]),
                    "delta_x_minus_delta_w": float(point[i]),
                    "joint_maxT95_lo": float(lo[i]),
                    "joint_maxT95_hi": float(hi[i]),
                    "joint_ci_excludes_zero": bool(lo[i] > 0 or hi[i] < 0),
                    "T2_frozen_target": genus in target,
                    "Megamonas": genus == "Megamonas",
                    "bootstrap_draws": B,
                    "seed": SEED,
                    "joint_maxT_critical": critical,
                }
            )
        offset += len(genera)
    return pd.DataFrame(rows), {
        "condition": label,
        "clr_reference_bins": len(genera),
        "family_panel_cells": len(genera) * len(FAMILIES),
        "bootstrap_draws": B,
        "seed": SEED,
        "joint_maxT_critical": critical,
        "signed_intervals_excluding_zero_full_panel": int(np.sum((lo > 0) | (hi < 0))),
        "T2_frozen_target_cells_present": int(sum(g in genera for g in target) * len(FAMILIES)),
        "T2_target_signed_intervals_excluding_zero": int(sum(
            (row["T2_frozen_target"] and row["joint_ci_excludes_zero"]) for row in rows
        )),
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    matrices = {
        "ds1": load_matrix("work/dada2/ds1/genus_table.tsv"),
        "ds2": load_matrix("work/dada2/ds2/genus_table.tsv"),
        "ds3": load_matrix("work/dada2/ds3/genus_table.tsv"),
        "ds4": load_matrix("work/dada2/ds4/genus_table.tsv"),
        "mao": load_matrix("work/dada2/mao/genus_table.tsv"),
    }
    common = set(matrices["ds1"].columns)
    for name in ("ds2", "ds3", "ds4", "mao"):
        common &= set(matrices[name].columns)
    all_genera = sorted(common)
    if len(all_genera) != 112 or "unassigned" not in all_genera:
        raise ValueError(f"Expected common locked 112-bin universe, got {len(all_genera)}")
    target_table = pd.read_csv(FROZEN_SIGNATURE)
    target = set(target_table["genus"].astype(str))
    if len(target) != 20 or not target.issubset(all_genera) or "Megamonas" not in all_genera:
        raise ValueError("T2 frozen target or Megamonas missing from shared universe")

    conditions = [
        ("112bin_pseudo0.1", 0.1, all_genera),
        ("112bin_pseudo1.0", 1.0, all_genera),
        ("111named_pseudo0.5", 0.5, [g for g in all_genera if g != "unassigned"]),
    ]
    out_frames = []
    summaries = []
    primary = pd.read_csv(PRIMARY / "full_112x5_inference.csv")
    primary["joint_ci_excludes_zero"] = (
        primary["joint_delta_x_minus_delta_w_excludes_zero"].astype(str).str.lower().eq("true")
    )
    baseline_sig = {
        (str(r.family), str(r.genus))
        for r in primary.itertuples()
        if bool(r.joint_ci_excludes_zero)
    }
    target_primary = {
        (str(r.family), str(r.genus))
        for r in primary.itertuples()
        if str(r.genus) in target
    }
    primary_summary = {
        "condition": "112bin_pseudo0.5_existing_primary",
        "clr_reference_bins": 112,
        "family_panel_cells": 560,
        "bootstrap_draws": 5000,
        "seed": 20261210,
        "joint_maxT_critical": float(primary["bootstrap_joint_critical_contrast_maxT"].iloc[0]),
        "signed_intervals_excluding_zero_full_panel": len(baseline_sig),
        "T2_frozen_target_cells_present": len(target_primary),
        "T2_target_signed_intervals_excluding_zero": sum(g in target for _, g in baseline_sig),
    }
    summaries.append(primary_summary)
    for label, pseudo, genera in conditions:
        df, summary = run_condition(label, pseudo, genera, target, matrices)
        sig = {(r.family, r.genus) for r in df.itertuples() if r.joint_ci_excludes_zero}
        target_cells = {(r.family, r.genus) for r in df.itertuples() if r.T2_frozen_target}
        summary.update(
            {
                "overlap_with_primary_signed_hits": len(sig & baseline_sig),
                "primary_signed_hits_lost": len((baseline_sig & target_cells) - sig),
                "new_signed_hits_vs_primary": len(sig - baseline_sig),
                "common_T2_target_cells_vs_primary": len(target_cells & target_primary),
                "Megamonas_cells_present": int((df["genus"] == "Megamonas").sum()),
                "Megamonas_signed_intervals_excluding_zero": int(
                    df.loc[df["genus"] == "Megamonas", "joint_ci_excludes_zero"].sum()
                ),
            }
        )
        summaries.append(summary)
        out_frames.append(df)

    sensitivity = pd.concat(out_frames, ignore_index=True)
    primary_cells = primary[
        ["family", "genus", "delta_x_minus_delta_w_point", "boot_joint_maxT_deltaX_minus_deltaW_lo",
         "boot_joint_maxT_deltaX_minus_deltaW_hi", "joint_ci_excludes_zero"]
    ].copy()
    primary_cells["condition"] = "112bin_pseudo0.5_existing_primary"
    primary_cells.rename(
        columns={
            "delta_x_minus_delta_w_point": "delta_x_minus_delta_w",
            "boot_joint_maxT_deltaX_minus_deltaW_lo": "joint_maxT95_lo",
            "boot_joint_maxT_deltaX_minus_deltaW_hi": "joint_maxT95_hi",
        },
        inplace=True,
    )
    primary_cells["clr_reference_bins"] = 112
    primary_cells["pseudocount_raw_count_units"] = 0.5
    primary_cells["n_pairs"] = primary_cells["family"].map({f: n for f, _, _, n in FAMILIES})
    primary_cells["feature_type"] = np.where(primary_cells["genus"] == "unassigned", "unassigned category", "named genus bin")
    primary_cells["T2_frozen_target"] = primary_cells["genus"].isin(target)
    primary_cells["Megamonas"] = primary_cells["genus"].eq("Megamonas")
    primary_cells["bootstrap_draws"] = 5000
    primary_cells["seed"] = 20261210
    primary_cells["joint_maxT_critical"] = primary["bootstrap_joint_critical_contrast_maxT"]
    all_cells = pd.concat([primary_cells, sensitivity], ignore_index=True, sort=False)
    all_cells.to_csv(OUT / "maxT_scale_reference_sensitivity_cells.csv", index=False)
    pd.DataFrame(summaries).to_csv(OUT / "maxT_scale_reference_sensitivity_summary.csv", index=False)
    all_cells.loc[all_cells["genus"] == "Megamonas"].to_csv(OUT / "maxT_megamonas_coverage.csv", index=False)
    print(pd.DataFrame(summaries).to_string(index=False), flush=True)
    print(f"outputs={OUT}", flush=True)


if __name__ == "__main__":
    main()
