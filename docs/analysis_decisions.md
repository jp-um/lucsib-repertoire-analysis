# LUCSIB repertoire analysis decisions

This is the single decision log for the comparative analysis. The [pipeline methods](methods.md) describe implementation. This log records why we chose each approach and what remains open. Acceptance records a decision, not completion of an analysis.

When a decision changes, mark the original entry **Superseded**, link to its replacement, and append a dated entry explaining the change. Use **Provisional** for a working choice awaiting review and **Pending** for an unresolved question.

## DEC-001 | Use the existing preprocessing pipeline

14 December 2026 · **Accepted**

Use the same pipeline revision for both batches so that differences in processing do not confound the comparison. Retain malformed-record checks, adapter processing, internal-adapter exclusion, length and quality filtering, and the corrected canine light-chain annotation. Record the revision used for each run. See the [QC script](../steps/01_qc/run_qc.sh).

## DEC-002 | Preserve the supplier files

14 December 2026 · **Accepted**

Keep the original FASTQ files unchanged outside the repository. Identify samples by batch, barcode, target, and round because barcode numbers recur across batches. Preserve input checksums with the run outputs so that comparisons can be reproduced.

## DEC-003 | Assess the minimum read length

14 December 2026 · **Provisional**

Use the existing 1,000 bp minimum after adapter removal for the primary analysis. Repeat at 800 bp with other settings unchanged to assess sensitivity to the cutoff. Compare read retention, valid paired observations, diversity, and overlap. Counts based on untrimmed lengths cannot predict final retention.

The apparent lower bound in one supplied file motivates the second threshold. Confirm with the supplier whether the batches underwent different filtering and whether unfiltered files are available. Applying a common cutoff cannot recover previously discarded reads.

## DEC-004 | Preserve the heavy and light chain pairing

14 December 2026 · **Accepted**

Use the ordered pair of CDR3VH and CDR3VL amino-acid sequences observed together in the same scFv. Require both regions. Counting chains independently could suggest overlap even when the observed pairings differ.

## DEC-005 | Establish an exact-match baseline

14 December 2026 · **Accepted**

Two pairs match exactly when both corresponding amino-acid sequences are identical. Collapse repeated observations within each sample and preserve their counts. This baseline requires no similarity threshold.

## DEC-006 | Export all three sets

14 December 2026 · **Accepted**

Write three separate tables containing the actual pairs in the intersection (A ∩ B), A only (A ∖ B), and B only (B ∖ A). Check that the intersection and each corresponding difference reconstruct the original set. “Only” means observed in one sample under the chosen filters. Absence from the other sample does not establish binding specificity.

## DEC-007 | Retain abundance in both samples

14 December 2026 · **Accepted**

Include each pair’s read count and relative frequency in both samples, using zero for unobserved pairs. Divide by the total number of valid paired observations in the corresponding sample. This keeps changes in abundance visible even when set membership is unchanged.

## DEC-008 | Report symmetric and directional overlap

14 December 2026 · **Accepted**

Let I be the number of distinct shared pairs, U the number in the union, and a and b the distinct pair counts in A and B. Report Jaccard similarity (I / U), the percentages shared (100 × I / a and 100 × I / b), and the percentages exclusive to each sample (100 × (a − I) / a and 100 × (b − I) / b). Report undefined ratios as NA. The two directions matter when repertoire sizes differ.

## DEC-009 | Separate abundance diversity from sequence diversity

14 December 2026 · **Accepted**

Summarise within-barcode abundance using richness, exponential Shannon entropy, and inverse Simpson diversity (Hill numbers of orders 0, 1, and 2). Use exponential Shannon entropy as the primary abundance summary because it expresses diversity as an effective number of pairs.

Examine within-barcode pairwise dissimilarity distributions and their means separately. Distinct pairs may differ by very few residues. The distance definition, weighting, and any sampling of comparisons remain open under DEC-011.

## DEC-010 | Account for unequal sampling depth

14 December 2026 · **Accepted**

Track attrition from supplied reads through QC, annotation, valid paired observations, and unique pairs. Use rarefaction with uncertainty intervals to assess diversity at comparable sampling effort or coverage. Keep the full observed sets for the primary exports. Interpret sample-exclusive observations in light of unequal detection opportunities.

## DEC-011 | Define approximate matching separately

14 December 2026 · **Pending**

Review candidate distance measures and score distributions before choosing thresholds. Distinguish within-sample pairwise distances from between-sample nearest matches. Document how the two chain scores are combined, how ties and multiple matches are handled, and whether frequency weighting changes the interpretation. Report directional matches separately if the correspondence is many-to-one.

## DEC-012 | Round 4 comparisons

14 December 2026 · **Superseded** by [DEC-014](#dec-014)

Start with Exp1 using exact matching. The order fixes the meaning of each directional difference.

| Experiment | Set A | Set B |
| --- | --- | --- |
| Exp1 | H460 | huAEC |
| Exp2 | H460 | H460 PCNB |
| Exp3 | H460 PCNB ∪ H460 (proposed) | Pending confirmation |
| Exp4 | huAEC | H460 PCNB |

H460 is Batch 2a BC03, huAEC is Batch 1 BC12, and H460 PCNB is Batch 1 BC09. Batch 1 BC03 is TIM-3. Confirm whether Exp3 uses a union against huAEC and how to represent abundance for pairs observed in both source samples before running it.

## DEC-013 | Keep research data out of public Git history

14 December 2026 · **Accepted**

Commit generic code, documentation, and synthetic tests. Keep supplier files, actual antibody sequences, sample-level count tables, unpublished numerical results, figures, and credentials outside public Git history. Check staged changes, including notebook outputs, before committing.

<a id="dec-014"></a>

## DEC-014 | Confirm the round 4 comparisons

14 December 2026 · **Accepted**

This replaces DEC-012. Compare the following sets in the stated order so that the direction of each difference is explicit. Start with exact matching in Exp1.

| Experiment | Set A | Set B |
| --- | --- | --- |
| Exp1 | H460 | huAEC |
| Exp2 | H460 | H460 PCNB |
| Exp3 | H460 ∪ H460 PCNB | huAEC |
| Exp4 | huAEC | H460 PCNB |

Use H460 from Batch 2a BC03, H460 PCNB from Batch 1 BC09, and huAEC from Batch 1 BC12. For Exp3, count a pair found in both H460 samples once in the union. Retain the source labels, read counts, and relative frequencies for each sample separately so that the union preserves their provenance.

## DEC-015 | Distinguish pipeline counts from plotting counts

14 December 2026 · **Accepted**

Use `01_qc/pipeline_stats.tsv` for attrition and check the final counts against the filtered FASTQ files with SeqKit. [NanoPlot 1.48.0](https://github.com/wdecoster/NanoPlot/blob/v1.48.0/nanoplot/filteroptions.py) excludes reads shorter than 20 bp with mean quality above Q30 from its post-filtering summaries. This reporting step leaves the FASTQ inputs unchanged.

The primary QC run uses Filtlong with a 1,000 bp minimum and a 90% retention target measured in bases. The shortest retained read can exceed the minimum. Report actual retention for each sample. The 800 bp sensitivity analysis and confirmation of supplier filtering remain open under DEC-003.

## DEC-016 | Interpret read-length peaks cautiously

14 December 2026 · **Accepted**

Use length distributions to describe the samples. Peak membership alone cannot establish insert identity, an intact reading frame, or antibody display. Report the fraction of reads in a peak with its window and denominator. Do not equate that fraction in round 4 with the original library’s cloning efficiency.

The [canine library paper](https://doi.org/10.1016/j.crmeth.2025.101008) distinguishes holding vectors from the assembled construct in Figure 2. Its ligation estimate used sequence evidence from a library aliquot. The identity of the supplied map and its applicability to both sequencing batches remain unresolved.

## DEC-017 | Preserve and verify the corrected reference

14 December 2026 · **Accepted**

Keep the [pinned reference checkout](https://github.com/MikolajKocikowski/covid-scfv-publication/tree/faea81906f0509cb4e375e83cd44fff7f9a62567/for_igblast) unchanged. Use a shared working copy for all comparisons. Apply the [lambda V-region correction](../steps/00_download/correct_v_regions.py) in a separate file before activating it. Retain the original for comparison. The Exp1 checks confirmed equal line counts, changes confined to IGLV records in the diff, and identical SHA-256 digests for the corrected and active files.

## DEC-018 | Record the image used for read orientation

14 December 2026 · **Accepted**

Use `ghcr.io/mikolajkocikowski/seq2scfv-unofficial-updated:1.2` for Exp1 orientation. Its seq2scfv revision matches the [pinned commit](../config/settings.env), and IgBLAST is version 1.20.0. The installed SeqKit reports 2.3.0 while the Dockerfile specifies 2.3.1. The [orientation script](../steps/02_preprocess/run_preprocess.sh) does not call SeqKit. This check covers orientation only. Record the image ID with the local run outputs.

**Exp1 checkpoint, 14 December 2026.** Primary QC and reference preparation are complete. Step 02 remains unverified. Check that each oriented FASTA contains the same read identifiers and counts as its filtered FASTQ before proceeding to annotation.
