# Aggregate data dictionary

All CSV files are UTF-8. A blank field denotes an unavailable or inapplicable
estimate. Infinite bounds indicate an unbounded interval. Boolean flags are
encoded as true/false. Dataset and genus labels retain the source mapping.

| Files | Row unit and use |
|---|---|
| S01, S07 | Discovery feature and sensitivity setting. `delta_x_PC_minus_HC` is the difference of group medians on the CLR scale. `q_BH` is the adjusted Mann–Whitney U test p-value across the specified feature set. |
| S02, S03, S04 | Frozen feature × visit, full feature × visit, and visit summaries. `n_pairs` counts observations at the given visit. Joint interval fields are from the simultaneous bootstrap. |
| S05, S06, S22, S24 | Matrix-scale audit, depth exclusions, genus label alignment, and paired endpoint detection counts. Detection means at least one assigned read. |
| S08, S09, S13 | Joint uncertainty diagnostics under alternative pseudocounts or CLR references, including the Megamonas rows. |
| S10, S11, S12 | Leave-one-visit exact sign-test sensitivity, analytical margins, and retention of only the latest Taiwan visit. Analytical margins are CLR sensitivity values. |
| S14 | Descriptive within-surgery MAE for fixed species/genus coefficients, zero change and unscaled contrast. |
| S15–S18 | Training arms, species × trial ratios, near-zero denominator checks and held-out trial results. The 405 units are features within three trials. |
| S19–S21, S23 | Genus-coefficient sensitivity, Wastyk observed-case metrics and participant-disjoint summaries, and aligned external trial error comparisons. |

`ΔX` is a cross-sectional difference of CLR medians in the surgery analysis.
`ΔW` is the median paired CLR change. A positive signed gap `ΔX − ΔW` is
different from positive amplitude reduction `|ΔX| − |ΔW|`. Absolute-amplitude
results are exploratory. Fixed-reference shortfall indicators compare
follow-up-only intervals with the discovery point or same-direction discovery
bound. The 10 feature-by-visit units with unidentified reference direction
remain in the primary signed analysis.

For intervention trials `ΔX` uses post-intervention arm medians and `ΔW` is a
between-arm contrast of paired changes. MAE means mean absolute error in CLR
units. A negative fixed-coefficient-minus-comparator difference favours the
fixed coefficient. The outcome and contrast may share observations in the
retrospective analysis. Wastyk split quantiles summarize the repeated splits.

Figure source tables are named by exhibit and panel or comparison set. The
four main table CSVs retain the displayed manuscript precision. Other CSVs
retain the available source precision. See [licence](LICENSE.md).
