# Step 05 — exact paired CDR3 exports

Use Python 3.11+ (standard library). This standalone command consumes the Step 04
CDR3s.csv and leaves other analyses unchanged. Keep inputs and results outside Git.
See [DEC-006 to DEC-008 and DEC-014](../../../docs/analysis_decisions.md).

| Experiment | A | B |
| --- | --- | --- |
| 1 | H460 | huAEC |
| 2 | H460 | PCNB |
| 3 | H460 or PCNB | huAEC |
| 4 | huAEC | PCNB |

H460 is Batch 2a BC03 R4. huAEC is Batch 1 BC12 R4. PCNB means H460 PCNB
Batch 1 BC09 R4. Supply its exact header for experiments 2–4. Check sample
identity against the sample sheet. A missing sample cannot be treated as zero.

## Run

Set EXP to the relevant experiment directory. Use a fresh output directory for
each run. From the repository root run

```bash
python3 -m unittest discover -s steps/05_comparison/exports -v
python3 steps/05_comparison/exports/export_pairs.py \
    --experiment 1 --min-reads 2 \
    --input "$EXP/04_count_tables/r_output/tables/CDR3s.csv" \
    --out "$EXP/05_comparison/exports/ge2"
```

For experiments 2–4 set N to 2, 3 or 4, set EXP accordingly and set PCNB_COLUMN
to the literal barcode header from the table. Use one multi-sample table per run.
All required columns must be present in that table. Additional sample columns
are included in total_nt_qual validation but ignored for membership.

```bash
python3 steps/05_comparison/exports/export_pairs.py \
    --experiment "${N:?Set experiment number}" --min-reads 2 \
    --pcnb-column "${PCNB_COLUMN:?Set exact PCNB header}" \
    --input "$EXP/04_count_tables/r_output/tables/CDR3s.csv" \
    --out "$EXP/05_comparison/exports/ge2"
```

## Interpretation

- One row represents one ordered, exact VH_cdr3_aa and VL_cdr3_aa pair.
  The three baseline CSVs partition all pairs observed in the selected samples
  into shared, A only and B only. Counts and percentages refer to each original
  sample. Percentages use all valid paired observations before export filtering.
- With --min-reads N above 1 (default 2), two additional CSVs require at least N
  reads on one side and exactly zero on the other. For Exp1 the H460 delivery
  file is Exp1_R4_H460_ge2_huAEC_0_CDR3.csv at the default threshold.
  Observed absence alone does not establish specificity.
- summary.json records SHA-256 digests, Python version, totals, column mapping,
  file counts and overlap metrics. Jaccard is a fraction. Undefined ratios are
  null. threshold_per_source independently applies N to each sample. Its
  differences can include low positive counts on the opposite side and must
  not be substituted for the strict zero exports.
- Exp3 computes the union after thresholding each source independently.
  One read in each of two sources does not meet a two-read threshold.
  A pair is counted once, with separate source counts and percentages.
  No pooled abundance weighting is assumed. The display order uses descending
  maximum source count on the selected side (A for shared), then VH and VL.
