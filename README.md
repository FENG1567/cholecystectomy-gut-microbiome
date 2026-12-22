# Cholecystectomy gut microbiome contrasts across cross-sectional and paired designs in five cohorts

This replication package accompanies the manuscript “Does a Cross-Sectional
Gut Microbiome Signature Reflect Within-Person Changes After Cholecystectomy?”
by Shuo Feng, Chao Shi, Tianming Liu, Haoran Ding, Fenghe Hang, Zhenghao Huang,
and Xianzhi Meng. The study compares a fixed postoperative versus healthy-control
discovery signature with paired preoperative and postoperative changes in four
follow-up cohorts. This release contains the analysis code, aggregate results
and source data for the main and supplementary exhibits.

## Reproduce the manuscript exhibits

Python 3.11 or an equivalent environment with the versions in `requirements.txt`
is sufficient. Run from the repository root.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/reproduce.py
```

In Windows PowerShell, activate with `& ./.venv/Scripts/Activate.ps1`. The command
checks the release manifest, verifies the principal counts and training
errors directly from the released aggregate data, rebuilds Tables 1–4 and
Figures 1–4 and S1–S2, and compares the underlying figure values to the
release CSVs. Outputs are placed in `build/exhibits/`. Use
`--out another-new-directory` to run again. A Python-only
`python scripts/reproduce.py --check-only` verifies the manifest and principal
results without plotting or external data. The renderer copies the released
figure-source CSVs into the output and draws the exhibits from the aggregate
release; it does not recreate participant-level estimates. If you have rights
to use Arial, set `REPRO_FONT_DIR` to a directory with `arial.ttf` and
`arialbd.ttf` (italic files are optional). Without that setting, Matplotlib
uses Arial when installed and otherwise falls back to Liberation Sans or
DejaVu Sans. Font metrics can change tight-cropped PDF bounds and PDF metadata
can vary by platform.

## Rerun the analyses from study inputs

The authors' analysis scripts are in [analysis](analysis/). These scripts use
study-specific processed inputs, which must be obtained or reconstructed
separately. See [source records and input instructions](provenance/INPUTS.md)
for accessions, layouts, hashes, inclusion rules, and commands. The
aggregate workflow above runs independently of those inputs and cannot
recover participant-level measurements or resample participants.
Use `python scripts/check_analysis_outputs.py --help` to compare optional
analysis reruns with the release.

## Contents

| Location | Role |
|---|---|
| [data/tables](data/tables/) | Exact CSV content for main Tables 1–4 |
| [data/figure_source](data/figure_source/) | Plotted values for the main and supplementary figures |
| [data/supplement](data/supplement/) | S01–S24 in open CSV, with 4,202 aggregate rows |
| [data/reference](data/reference/) | Frozen 20-feature discovery signature and per-fold training MAEs |
| [analysis/cholecystectomy](analysis/cholecystectomy/) | Paired analysis, discovery screening, feature detection and technical sensitivities |
| [analysis/calibration](analysis/calibration/) | Training, external retrospective checks, and observed-data Wastyk sensitivity |
| [analysis/exhibits](analysis/exhibits/) | Table and figure generation from aggregate inputs |
| [manifest.sha256](manifest.sha256) | Fingerprints of the package files |

See the [data dictionary](data/README.md) for variable meanings and the
distinction between the signed contrast, directional reference comparisons,
and absolute-amplitude results.

The current journal submission uses `Supplementary_Material.docx`, which embeds
the supplementary material for the same analysis. It is not included in this
source and aggregate-data package.

## Licence and attribution

Original code is available under the [MIT License](LICENSE). The authors'
original aggregate results in `data/` are available under
[CC BY 4.0](data/LICENSE.md). External data and software retain their original
terms. Please cite this package using [CITATION.cff](CITATION.cff) and cite the
source studies listed in [INPUTS.md](provenance/INPUTS.md).
