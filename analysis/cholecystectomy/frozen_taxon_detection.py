#!/usr/bin/env python3
"""Aggregate paired-endpoint genus detection. Write no subject identifiers."""
import pandas as pd
from maxT_scale_reference_sensitivity import BASE, FAMILIES, FROZEN_SIGNATURE, OUT, parse_sample

run = OUT.parent / "frozen_taxon_detection"
run.mkdir(parents=True, exist_ok=True)
tables = {}
for group in ("ds1", "ds2", "ds3", "ds4", "mao"):
    matrix = pd.read_csv(BASE / f"work/dada2/{group}/genus_table.tsv", sep="\t", index_col=0)
    assert matrix.index.is_unique and matrix.columns.is_unique
    assert matrix.notna().all().all(), f"missing cells in {group}"
    tables[group] = matrix
frozen = pd.read_csv(FROZEN_SIGNATURE)["genus"].tolist()
discovery = tables["ds1"]
summaries = []
for genus in frozen:
    for arm in ("PC", "HC"):
        column = discovery.loc[discovery.index.str.startswith(arm), genus]
        assert len(column) == 52
        summaries.append({"cohort_visit": "ds1_discovery", "arm_or_design":arm,"genus":genus, "n_participants":len(column),
                          "detect_first":int((column > 0).sum()), "detect_last":None, "detect_both":None, "detect_either":None})
for family, dataset, visit, size in FAMILIES:
    matrix = tables[dataset]
    baseline, followup = {}, {}
    for sample in matrix.index:
        pair = parse_sample(sample, dataset)
        if pair is None:
            continue
        subject, time = pair
        lookup = baseline if time == "BL" else followup if time == visit else None
        if lookup is not None:
            assert subject not in lookup
            lookup[subject] = sample
    subjects = sorted(baseline.keys() & followup.keys())
    assert len(subjects) == size
    bl = matrix.loc[[baseline[s] for s in subjects], frozen].to_numpy() > 0
    follow = matrix.loc[[followup[s] for s in subjects], frozen].to_numpy() > 0
    for j, genus in enumerate(frozen):
        a,b = bl[:,j],follow[:,j]
        summaries.append({"cohort_visit":family, "arm_or_design":"complete pairs", "genus":genus,"n_participants":len(subjects),
              "detect_first":int(a.sum()), "detect_last":int(b.sum()),"detect_both":int((a & b).sum()),"detect_either":int((a | b).sum())})
out = pd.DataFrame(summaries)
assert len(out)==140
out.to_csv(run/"frozen_taxon_observed_detection.csv",index=False)
print(out[out["genus"].isin(["Megamonas","Lactobacillus"])].to_string(index=False),flush=True)

