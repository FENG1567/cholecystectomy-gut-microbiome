#!/usr/bin/env python3
"""Compute 112-bin discovery MWU/BH results and focused scale sensitivities."""
from __future__ import annotations

import hashlib
from pathlib import Path
import os

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

REPOSITORY = Path(__file__).resolve().parents[2]
BASE = Path(os.environ["BILIARY_DATA_ROOT"]).expanduser()
OUT = Path(os.environ.get("BILIARY_SENSITIVITY_OUTPUT", REPOSITORY / "build/sensitivity")) / Path(__file__).stem
PRIMARY = Path(os.environ.get("BILIARY_REANALYSIS_ROOT", REPOSITORY / "build/primary"))
FROZEN_SIGNATURE = REPOSITORY / "data/reference/T2_frozen_signature.csv"
MATRIX = BASE / "work/dada2/ds1/genus_table.tsv"
LOCKED_DELTA = FROZEN_SIGNATURE
FULL_UNIVERSE = PRIMARY / "full_112x5_inference.csv"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def bh(pvalues: np.ndarray) -> np.ndarray:
    if len(pvalues) == 0:
        return np.array([], dtype=float)
    m = len(pvalues)
    order = np.argsort(pvalues, kind="mergesort")
    ranked = np.asarray(pvalues, dtype=float)[order] * m / np.arange(1, m + 1)
    adjusted = np.minimum.accumulate(ranked[::-1])[::-1]
    result = np.empty(m, dtype=float)
    result[order] = np.minimum(adjusted, 1.0)
    return result


def by(pvalues: np.ndarray) -> np.ndarray:
    if len(pvalues) == 0:
        return np.array([], dtype=float)
    m = len(pvalues)
    harmonic = np.sum(1.0 / np.arange(1, m + 1))
    order = np.argsort(pvalues, kind="mergesort")
    ranked = np.asarray(pvalues, dtype=float)[order] * m * harmonic / np.arange(1, m + 1)
    adjusted = np.minimum.accumulate(ranked[::-1])[::-1]
    result = np.empty(m, dtype=float)
    result[order] = np.minimum(adjusted, 1.0)
    return result


def run_variant(
    counts: pd.DataFrame,
    taxa_reference: list[str],
    taxa_test: list[str],
    pseudo: float,
    variant: str,
    pc_mask: np.ndarray,
    hc_mask: np.ndarray,
) -> pd.DataFrame:
    x = counts[taxa_reference].to_numpy(dtype=float)
    z = np.log(x + pseudo)
    clr = z - z.mean(axis=1, keepdims=True)
    c = pd.DataFrame(clr, index=counts.index, columns=taxa_reference)
    pc = c.loc[pc_mask]
    hc = c.loc[hc_mask]
    rows: list[dict] = []
    pvalues: list[float] = []
    for taxon in taxa_test:
        a = pc[taxon].to_numpy(dtype=float)
        b = hc[taxon].to_numpy(dtype=float)
        p = float(mannwhitneyu(a, b, alternative="two-sided", method="auto").pvalue)
        pvalues.append(p)
        rows.append(
            {
                "variant": variant,
                "reference_bins": len(taxa_reference),
                "tested_bins": len(taxa_test),
                "pseudocount_raw_count_units": pseudo,
                "genus": taxon,
                "feature_type": "unassigned category" if taxon == "unassigned" else "named genus bin",
                "n_PC": int(pc_mask.sum()),
                "n_HC": int(hc_mask.sum()),
                "median_PC_CLR": float(np.median(a)),
                "median_HC_CLR": float(np.median(b)),
                "delta_x_PC_minus_HC": float(np.median(a) - np.median(b)),
                "p_MWU_two_sided": p,
            }
        )
    qbh = bh(np.asarray(pvalues))
    qby = by(np.asarray(pvalues))
    for row, q1, q2 in zip(rows, qbh, qby):
        row["q_BH"] = float(q1)
        row["q_BY"] = float(q2)
        row["selected_q_BH_lt_0_05"] = bool(q1 < 0.05)
    return pd.DataFrame(rows)


def summarize_variant(df: pd.DataFrame, frozen: set[str], condition: str) -> dict:
    hits = set(df.loc[df["q_BH"] < 0.05, "genus"])
    return {
        "condition": condition,
        "tested_bins": int(df["genus"].nunique()),
        "q_BH_lt_0_05": len(hits),
        "frozen20_recovered": len(hits & frozen),
        "nonfrozen_hits": len(hits - frozen),
        "frozen20_not_selected": len(frozen - hits),
        "q05_hit_taxa": "; ".join(sorted(hits)),
        "frozen20_not_selected_taxa": "; ".join(sorted(frozen - hits)),
        "additional_q05_taxa": "; ".join(sorted(hits - frozen)),
    }


def main() -> None:
    if OUT.exists() and any(OUT.iterdir()):
        raise RuntimeError(f"Refusing to overwrite nonempty output directory: {OUT}")
    OUT.mkdir(parents=True, exist_ok=True)
    counts = pd.read_csv(MATRIX, sep="\t", index_col=0)
    counts.index = counts.index.astype(str)
    counts.columns = counts.columns.astype(str)
    counts = counts.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    full = pd.read_csv(FULL_UNIVERSE)
    taxa = list(dict.fromkeys(full["genus"].astype(str).tolist()))
    if len(taxa) != 112 or "unassigned" not in taxa:
        raise ValueError(f"Expected 112 bins including unassigned, got {len(taxa)}")
    missing = sorted(set(taxa) - set(counts.columns))
    if missing:
        raise ValueError(f"Locked bins absent from ds1 matrix: {missing}")

    ids = pd.Index(counts.index)
    pc_mask = np.array([s.upper().startswith("PC") for s in ids], dtype=bool)
    hc_mask = np.array([s.upper().startswith("HC") for s in ids], dtype=bool)
    other = ids[~(pc_mask | hc_mask)]
    if not pc_mask.any() or not hc_mask.any() or len(other):
        raise ValueError(
            f"Discovery group mapping failed: PC={pc_mask.sum()}, HC={hc_mask.sum()}, "
            f"unmapped={len(other)}"
        )
    locked = pd.read_csv(LOCKED_DELTA)
    locked["genus"] = locked["genus"].astype(str)
    frozen = set(locked["genus"])
    if len(frozen) != 20:
        raise ValueError(f"Expected 20 bins in the frozen ΔX table, got {len(frozen)}")
    if not frozen.issubset(taxa):
        raise ValueError("The T2 frozen 20 contains bins outside the locked 112-bin universe")

    p05 = run_variant(counts, taxa, taxa, 0.5, "primary_112_pseudo0.5", pc_mask, hc_mask)
    p05 = p05.merge(locked[["genus", "dx"]].rename(columns={"dx": "locked_delta_x"}), on="genus", how="left")
    p05["delta_x_difference_from_locked"] = p05["delta_x_PC_minus_HC"] - p05["locked_delta_x"]
    p05["frozen20_member"] = p05["genus"].isin(frozen)
    p05.to_csv(OUT / "mwu_bh_112_full.csv", index=False)

    variants = [p05]
    summaries = [summarize_variant(p05, frozen, "112-bin CLR reference; pseudocount 0.5 raw counts")]
    for pseudo in (0.1, 1.0):
        df = run_variant(counts, taxa, taxa, pseudo, f"reference112_pseudo{pseudo}", pc_mask, hc_mask)
        variants.append(df)
        summaries.append(summarize_variant(df, frozen, f"112-bin reference; pseudocount {pseudo} raw counts"))
    named = [g for g in taxa if g != "unassigned"]
    for pseudo in (0.1, 0.5, 1.0):
        df = run_variant(counts, named, named, pseudo, f"reference111_named_pseudo{pseudo}", pc_mask, hc_mask)
        variants.append(df)
        summaries.append(summarize_variant(df, frozen, f"111 named-genus reference; pseudocount {pseudo} raw counts"))

    overall_prev = (counts[taxa] > 0).mean(axis=0)
    for threshold in (0.10, 0.25):
        kept = [g for g in taxa if float(overall_prev[g]) >= threshold]
        df = run_variant(counts, taxa, kept, 0.5, f"prevalence_ge_{int(threshold*100)}pct", pc_mask, hc_mask)
        variants.append(df)
        summaries.append(summarize_variant(df, frozen, f"112-bin reference; prevalence >= {int(threshold*100)}% pooled"))

    assigned_depth = counts.sum(axis=1)
    for cutoff in (1000, 5000, 10000):
        keep_samples = assigned_depth >= cutoff
        pc_cut = pc_mask & keep_samples.to_numpy()
        hc_cut = hc_mask & keep_samples.to_numpy()
        if pc_cut.sum() < 2 or hc_cut.sum() < 2:
            continue
        df = run_variant(counts, taxa, taxa, 0.5, f"assigned_depth_ge_{cutoff}", pc_cut, hc_cut)
        variants.append(df)
        summaries.append(
            summarize_variant(df, frozen, f"112-bin reference; assigned genus reads/sample >= {cutoff}")
            | {"n_PC": int(pc_cut.sum()), "n_HC": int(hc_cut.sum())}
        )

    pd.concat(variants, ignore_index=True).to_csv(OUT / "mwu_bh_variant_values.csv", index=False)
    pd.DataFrame(summaries).to_csv(OUT / "mwu_bh_sensitivity_summary.csv", index=False)

    recon = p05[
        [
            "genus", "feature_type", "p_MWU_two_sided", "q_BH", "q_BY",
            "frozen20_member", "selected_q_BH_lt_0_05",
            "delta_x_PC_minus_HC", "locked_delta_x", "delta_x_difference_from_locked",
        ]
    ].copy()
    recon["membership_result"] = np.select(
        [
            recon["frozen20_member"] & recon["selected_q_BH_lt_0_05"],
            recon["frozen20_member"] & ~recon["selected_q_BH_lt_0_05"],
            ~recon["frozen20_member"] & recon["selected_q_BH_lt_0_05"],
        ],
        ["frozen and MWU-BH selected", "frozen only", "MWU-BH selected only"],
        default="neither",
    )
    recon.to_csv(OUT / "frozen20_membership_reconciliation.csv", index=False)
    taxa_table = pd.DataFrame(
        {
            "genus_or_category": taxa,
            "feature_type": ["unassigned category" if g == "unassigned" else "named genus bin" for g in taxa],
            "present_in_ds1_matrix": [True] * len(taxa),
            "prevalence_all_discovery_samples": [float(overall_prev[g]) for g in taxa],
            "prevalence_PC": [float((counts.loc[pc_mask, g] > 0).mean()) for g in taxa],
            "prevalence_HC": [float((counts.loc[hc_mask, g] > 0).mean()) for g in taxa],
        }
    )
    taxa_table.to_csv(OUT / "taxon_universe_112.csv", index=False)

    lock_check = p05[p05["frozen20_member"]][
        ["genus", "delta_x_PC_minus_HC", "locked_delta_x", "delta_x_difference_from_locked"]
    ].copy()
    lock_check["abs_difference"] = lock_check["delta_x_difference_from_locked"].abs()
    lock_check.to_csv(OUT / "frozen20_delta_x_reconciliation.csv", index=False)
    integrity = pd.DataFrame(
        [
            {"role": "ds1 discovery genus count matrix", "path": str(MATRIX), "bytes": MATRIX.stat().st_size, "sha256": sha256(MATRIX)},
            {"role": "locked frozen discovery signature", "path": str(LOCKED_DELTA), "bytes": LOCKED_DELTA.stat().st_size, "sha256": sha256(LOCKED_DELTA)},
            {"role": "locked 112-bin universe source", "path": str(FULL_UNIVERSE), "bytes": FULL_UNIVERSE.stat().st_size, "sha256": sha256(FULL_UNIVERSE)},
        ]
    )
    integrity.to_csv(OUT / "input_integrity.csv", index=False)
    pd.DataFrame(
        [
            {"group": "PC", "n": int(pc_mask.sum()), "min_assigned_genus_reads": float(assigned_depth.loc[pc_mask].min()), "median_assigned_genus_reads": float(assigned_depth.loc[pc_mask].median()), "max_assigned_genus_reads": float(assigned_depth.loc[pc_mask].max())},
            {"group": "HC", "n": int(hc_mask.sum()), "min_assigned_genus_reads": float(assigned_depth.loc[hc_mask].min()), "median_assigned_genus_reads": float(assigned_depth.loc[hc_mask].median()), "max_assigned_genus_reads": float(assigned_depth.loc[hc_mask].max())},
        ]
    ).to_csv(OUT / "discovery_group_depth_summary.csv", index=False)

    max_dx_diff = float(lock_check["abs_difference"].max())
    primary_hits = set(p05.loc[p05["q_BH"] < 0.05, "genus"])
    print(
        f"done: n_PC={pc_mask.sum()} n_HC={hc_mask.sum()} taxa={len(taxa)} "
        f"primary_q05={len(primary_hits)} frozen_overlap={len(primary_hits & frozen)} "
        f"max_abs_deltaX_lock_diff={max_dx_diff:.8g}"
    )
    print(f"outputs={OUT}")


if __name__ == "__main__":
    main()
