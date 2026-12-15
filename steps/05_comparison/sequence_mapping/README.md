# Exact CDR3 to aligned VH/VL mapping

Standalone Step 04 audit. Python 3.11 or newer, standard library only.
Keep all inputs and outputs outside public Git. From this directory run

```bash
python3 -m unittest -v
python3 map_cdr3_vhvl.py --tables "$ROUT/tables" \
    --samples "$SAMPLE_A" "$SAMPLE_B" --out "$EXP/05_comparison/sequence_mapping"
```

Set ROUT to the Step 04 r_output directory and SAMPLE_A and SAMPLE_B to
the literal CSV headers. Use a new output directory for each run. The script
streams filt_df.csv, sums weighted counts for each ordered pair of CDR3
amino acids and each ordered pair of VH/VL amino acid alignments, and checks
each key against CDR3s.csv and VH_VL.csv. Both counts must sum to
total_nt_qual by default. Only use --multi-sample when total_nt_qual also
includes other samples. Rows absent from both selected samples are ignored.

A shared CDR3 has a common alignment only if at least one identical joint
four-field key has positive counts in both samples. No gap stripping,
case conversion, trimming or approximate matching is applied. These are
alignments, not proof of full-length sequence identity or binding specificity.

- summary.json contains the sample order, aggregate checks, overlaps for
  both definitions and the joint keys, software version and SHA-256 digests.
- cdr3_summary.tsv has one row per CDR3 pair and sample-specific counts of
  distinct aligned pairs. shared_cdr3.tsv restricts this to the intersection.
- associations.tsv lists each observed four-field association with read counts.
- reverse_check.tsv flags alignments with multiple CDR3 annotations. Its last
  column identifies shared alignments with disjoint CDR3 annotations between
  samples. Inspect flagged records before interpreting the aggregate counts.

A and B refer to command-line order. Presence requires at least one read.
Counts of shared alignments per CDR3 cannot safely be added across CDR3s
when the same alignment has multiple annotations. Inspect summary.json for
the deduplicated alignment-level result. Review files locally and share only
aggregate diagnostics when troubleshooting.
