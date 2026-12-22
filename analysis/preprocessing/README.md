# DADA2 processing components

These are the project-written DADA2 components for primer-trimmed 16S
reads. The paired-end program reads the sample/run mapping from
`work/manifest/manifest_<cohort>.tsv` in the external scratch directory and
expects paired `_1.fq.gz` and `_2.fq.gz` inputs in `work/trim/<cohort>/`.
The corresponding 250-base truncation variant is included separately.
Choose the run settings for the source and verify the resulting counts
against the released matrix fingerprints. The Mao entry point reads
`work/trim/mao/*_1.fq.gz` and uses the documented R1 truncation length of 220.

Set `BILIARY_PREPROCESS_ROOT` to an external scratch directory containing the
study-specific processed reads and reference. The reference is expected at
`work/refs/silva138_dada2.fa`. Obtain the reference from its distributor,
under its original terms. Code uses R and Bioconductor DADA2.

```bash
Rscript analysis/preprocessing/dada2_paired_from_trimmed.R ds1 2
Rscript analysis/preprocessing/dada2_mao_r1_from_trimmed.R
```

These components start after orientation correction, primer removal and sample
mapping. Deriving these inputs from public raw reads is a separate task.
See the [source records and input instructions](../../provenance/INPUTS.md).
