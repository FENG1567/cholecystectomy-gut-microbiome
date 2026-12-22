# Source datasets and reproducibility scope

## Cholecystectomy cohorts

| Matrix label | Source and primary paper | Analysis subset |
|---|---|---|
| ds1 | [PRJNA541484](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA541484), [Ren et al.](https://doi.org/10.3389/fonc.2020.01418) | 52 postoperative and 52 healthy-control profiles |
| ds2 | [PRJNA1188648](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1188648), [Chiu et al.](https://doi.org/10.1002/jgh3.70329) | The same 10 people at 6 and 12 months |
| ds3 | [Mendeley Data, version 1](https://doi.org/10.17632/hyndhh7xgn.1), [Noh et al.](https://doi.org/10.1097/JS9.0000000000000518) | 21 complete preoperative to 3-month pairs |
| ds4 | [PRJNA687360](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA687360), [Grigor’eva et al.](https://doi.org/10.3390/jpm11040294) | 28 preoperative to postoperative day 1–3 pairs |
| mao | [PRJNA1314443](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1314443), [Ye et al.](https://doi.org/10.1186/s12866-026-05346-4) | 45 verified baseline to month-1 pairs from the symptom-selected subset |

The primary input is five specimen-by-genus matrices of assigned integer
read counts, processed with DADA2 and a SILVA 138 taxonomic reference.
The source-specific sample-name conventions are implemented in
`analysis/cholecystectomy/biliary_reanalysis.py`. The primary CLR applies
a pseudocount of 0.5 to assigned read counts on the shared 112-feature
reference. It uses the same independent discovery group draws across visits
and reuses the Taiwan participant draws for both visits. The 5,000-resample
analysis uses seed 20261210. The primary run starts from the processed
matrices and the released [frozen discovery signature](../data/reference/T2_frozen_signature.csv),
which includes the historical 2,000-resample discovery intervals.

Use the corresponding archive accessions to locate raw records and source
metadata. The processed matrices must match the study's filtering,
taxonomy aggregation and sample mapping. [Input hashes](surgery_input_sha256.txt)
identify the five exact private working files without publishing any rows
or participant identifiers. The [DADA2 processing components](../analysis/preprocessing/)
show how primer-trimmed reads were processed and aggregated by genus.
They require cohort-specific source manifests, primers, read orientation,
and the external SILVA reference. This release does not distribute the
exact five matrices or automate reconstruction from archive download to
matched study matrices.

```bash
export BILIARY_DATA_ROOT="/path/to/study-inputs"
python analysis/cholecystectomy/recreate_discovery_signature.py
python analysis/cholecystectomy/biliary_reanalysis.py
python analysis/cholecystectomy/discovery_mwu_bh_sensitivity.py
python analysis/cholecystectomy/maxT_scale_reference_sensitivity.py
python analysis/cholecystectomy/audit_five_biliary_inputs.py
python analysis/cholecystectomy/frozen_taxon_detection.py
```

The expected relative matrix paths are in the input hash file. Default
outputs are under `build/primary` and `build/sensitivity`. Set
`BILIARY_REANALYSIS_ROOT` and `BILIARY_SENSITIVITY_OUTPUT` to new locations
for an isolated run. Code expects the input label mapping and fails when the
observed paired denominators differ from the study analysis set.

## Intervention calibration

| Setting | Source | Subset and role |
|---|---|---|
| Three drug-training trials | [OAD_Microbiota](https://github.com/rusher321/OAD_Microbiota) | Archived CLR and phenotype objects, trial codes ZhangYF_2020, ZhangXY_2021 and GuYY_2017 |
| GutBugs | [PRJNA637785](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA637785), [primary paper](https://doi.org/10.1186/s40168-021-01060-7) | GutBugs recipients, FMT vs saline, baseline to week 6 |
| Finland | [PRJEB65418](https://www.ebi.ac.uk/ena/browser/view/PRJEB65418), [primary paper](https://doi.org/10.1038/s41522-024-00549-x) | Donor vs autologous FMT, day 0 to 28, descriptive results |
| PREVENT TD | [PRJNA945408](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA945408), [primary paper](https://doi.org/10.1128/mbio.02790-23), [NCT02498301](https://clinicaltrials.gov/study/NCT02498301) | Visits 1 and 2, pooled rifaximin doses vs placebo |
| Wastyk | [Cell paper](https://doi.org/10.1016/j.cell.2021.06.019), [pinned source](https://github.com/SonnenburgLab/fiber-fermented-study/tree/37f4c511c37d368383909c2c49b85fae7040e314) | Observed high-fermented-food vs high-fiber data, week −2 to week 10 |

The three archived drug trial codes and arm labels are reported in S15.
The workspace has no independently verified crosswalk from all three archived
codes to their primary publications. Use the archive citation for this object.
The package mean errors and exact frozen coefficient summaries are available
even without the original objects.

For the original three external profile analyses, put the named archives,
metadata and archived training RDS files in an external work directory's
`input/` subdirectory. File basenames and fingerprints are recorded in
[calibration_input_sha256.txt](calibration_input_sha256.txt). The Finland
MetaPhlAn profiles are expected at `input/profiles/finland_profiles/`
and are checked against the separately prepared source manifest
`input/finland_profiles_pin_sha256.tsv`. Archive extraction also takes place
under `input/`, so work on a copy or create a dedicated scratch directory.
The public accession records provide source access. The exact preprocessed
profile bundles and study-specific metadata crosswalks are not distributed
with this release, and equivalent profiling requires regenerating those
inputs. These are aggregate retrospective comparisons.

```bash
repo="$(pwd)"
cd /path/to/calibration-workdir
Rscript "$repo/analysis/calibration/run_validation_release.R"
Rscript "$repo/analysis/calibration/run_calibration_audit.R"
```

The first entry point writes `outputs_release/`, including training and
external result tables. The second writes training diagnostics in the
working directory. Use R with `data.table`, GNU `tar` and `sha256sum`.
The validation environment used R 4.6.1 and data.table 1.18.6.1.
The dataset labelled `MDA_PRJNA945408` is the PREVENT TD dataset, and the
published tables use its trial name.

For Wastyk, locate the five files in
[wastyk_input_sha256.txt](wastyk_input_sha256.txt) in the pinned source tree
and place them in a dedicated local work directory. The preparation step
uses the source observed key sets to exclude 43 mean-filled records.
The scoring step uses the observed complete-pair set and performs the
participant-disjoint sensitivity. Intermediate outputs contain
sample-level profiles and stay outside the release.

```bash
repo="$(pwd)"
cd /path/to/wastyk-workdir
Rscript "$repo/analysis/calibration/prepare_wastyk_observed.R"
Rscript "$repo/analysis/calibration/score_wastyk_observed_fixed_k.R"
```
