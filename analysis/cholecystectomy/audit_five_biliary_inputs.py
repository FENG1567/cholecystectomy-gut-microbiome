#!/usr/bin/env python3
"""Audit scale, dimensions, locked-bin alignment, and provenance for five biliary matrices."""
from __future__ import annotations

import hashlib
from pathlib import Path
import os

import numpy as np
import pandas as pd

REPOSITORY = Path(__file__).resolve().parents[2]
BASE = Path(os.environ["BILIARY_DATA_ROOT"]).expanduser()
OUT = Path(os.environ.get("BILIARY_SENSITIVITY_OUTPUT", REPOSITORY / "build/sensitivity")) / Path(__file__).stem
PRIMARY = Path(os.environ.get("BILIARY_REANALYSIS_ROOT", REPOSITORY / "build/primary"))
FROZEN_SIGNATURE = REPOSITORY / "data/reference/T2_frozen_signature.csv"
UNIVERSE_FILE = PRIMARY / "full_112x5_inference.csv"
FILES = {
    "ds1_discovery": BASE / "work/dada2/ds1/genus_table.tsv",
    "ds2_followup_6_12M": BASE / "work/dada2/ds2/genus_table.tsv",
    "ds3_followup_3M": BASE / "work/dada2/ds3/genus_table.tsv",
    "ds4_acute_followup": BASE / "work/dada2/ds4/genus_table.tsv",
    "mao_followup_T1": BASE / "work/dada2/mao/genus_table.tsv",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    universe = list(dict.fromkeys(pd.read_csv(UNIVERSE_FILE)["genus"].astype(str)))
    rows = []
    align = []
    for label, path in FILES.items():
        df = pd.read_csv(path, sep="\t", index_col=0)
        df.index = df.index.astype(str)
        df.columns = df.columns.astype(str)
        raw = df.apply(pd.to_numeric, errors="coerce")
        x = raw.to_numpy(dtype=float)
        finite = x[np.isfinite(x)]
        row_sums = np.nansum(x, axis=1)
        nonzero = finite[finite != 0]
        int_fraction = float(np.isclose(finite, np.rint(finite), atol=1e-8).mean()) if len(finite) else float("nan")
        row_sum_median = float(np.median(row_sums))
        if int_fraction > 0.999 and row_sum_median > 1000:
            scale = "integer assigned-read counts"
        elif np.all((row_sums >= 0.98) & (row_sums <= 1.02)):
            scale = "relative proportions summing approximately to 1"
        elif np.all((row_sums >= 98) & (row_sums <= 102)):
            scale = "relative percentages summing approximately to 100"
        else:
            scale = "other/unresolved numeric scale"
        present = [g for g in universe if g in raw.columns]
        missing = [g for g in universe if g not in raw.columns]
        rows.append(
            {
                "dataset": label,
                "path": str(path),
                "sha256": sha256(path),
                "bytes": path.stat().st_size,
                "samples_rows": len(df),
                "all_taxon_columns": len(df.columns),
                "locked_112_bins_present": len(present),
                "locked_112_bins_missing": len(missing),
                "numeric_cell_fraction": float(np.isfinite(x).mean()),
                "integer_cell_fraction": int_fraction,
                "zero_cell_fraction": float((finite == 0).mean()) if len(finite) else float("nan"),
                "minimum_nonzero_value": float(nonzero.min()) if len(nonzero) else float("nan"),
                "maximum_value": float(np.nanmax(x)),
                "minimum_sample_row_sum": float(row_sums.min()),
                "median_sample_row_sum": row_sum_median,
                "maximum_sample_row_sum": float(row_sums.max()),
                "relative_proportion_row_sum_all": bool(np.all((row_sums >= 0.98) & (row_sums <= 1.02))),
                "relative_percent_row_sum_all": bool(np.all((row_sums >= 98) & (row_sums <= 102))),
                "scale_classification": scale,
                "locked_bins_missing_names": "; ".join(missing),
            }
        )
        align.append(
            {
                "dataset": label,
                "locked_named_genus_bins": sum(g != "unassigned" for g in universe),
                "locked_unassigned_category": "unassigned" in universe,
                "present_named_bins": sum(g in raw.columns for g in universe if g != "unassigned"),
                "present_unassigned_category": "unassigned" in raw.columns,
                "present_locked_bins_total": len(present),
                "missing_locked_bins_total": len(missing),
                "missing_names": "; ".join(missing),
            }
        )
    pd.DataFrame(rows).to_csv(OUT / "five_biliary_input_scale_provenance.csv", index=False)
    pd.DataFrame(align).to_csv(OUT / "five_biliary_taxon_alignment.csv", index=False)
    for row in rows:
        print(
            f"{row['dataset']}: {row['samples_rows']} samples, {row['all_taxon_columns']} bins, "
            f"locked {row['locked_112_bins_present']}/112, integer_fraction={row['integer_cell_fraction']:.6g}, "
            f"row_sum={row['minimum_sample_row_sum']:.0f}/{row['median_sample_row_sum']:.0f}/{row['maximum_sample_row_sum']:.0f}, "
            f"scale={row['scale_classification']}"
        )
    print(f"outputs={OUT}")


if __name__ == "__main__":
    main()
