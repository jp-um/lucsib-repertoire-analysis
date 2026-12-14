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

14 December 2026 · **Provisional**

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
