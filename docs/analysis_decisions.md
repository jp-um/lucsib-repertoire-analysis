# LUCSIB repertoire analysis lab notebook

[Lab entries](#lab-entries) · [Analysis decisions](#analysis-decisions) · [Pipeline methods](methods.md)

Use this file as the single record of the comparative analysis. Append a dated entry after each work session, including the experiment, work performed, observations, checks, output locations, unresolved questions, and next step. Link decisions by ID. Keep raw data, sequences, unpublished numerical results, and private correspondence out of this public notebook (DEC-013).

## Lab entries

### 14 December 2026 | Exp1 | Round 4 H460 versus huAEC

**Objective.** Establish comparable inputs for the exact paired CDR3 comparison. The first deliverables will be the shared, H460-only, and huAEC-only sequence tables. All four comparisons were confirmed today, including the union for Exp3 (DEC-014).

**Where the work took place.** Ran the analysis locally on Ubuntu 24.04.5 LTS using Docker. The shell environment file `env.sh` sets the project paths. `$REPO` points to the fork, `$DATA` to the supplier files, `$TOOLS` to shared references, and `$EXP` to `experiments/exp01`. Paths below are relative to `$EXP` unless specified otherwise.

#### Work completed

1. **Set up the experiment.** Configured the fork as `origin` and Dimos’s repository as `upstream`. Confirmed both branches initially matched at `1faae33`. Created the local experiment directories. Decompressed Batch 2a BC03 (H460 R4) and Batch 1 BC12 (huAEC R4) into `inputs/`, preserving the supplier files. SeqKit read counts, total bases, and length summaries agreed with those from the compressed inputs.
2. **Checked read lengths.** The original H460 length export contained FASTQ quality tags. Regenerated the lengths from the sequence lines for both samples and verified the totals against SeqKit. Compared histograms and cumulative distributions for all supplied reads and after applying common 800 bp and 1,000 bp thresholds. These were summaries of supplied lengths. The full 800 bp QC sensitivity run remains outstanding (DEC-003).
3. **Ran Step 01.** Built `lucsib-scfv-qc` from the repository Dockerfile and verified SeqKit 2.14.0, Porechop 0.2.4, Filtlong 0.3.1, NanoPlot 1.48.0, and MultiQC 1.25.1. Ran [run_qc.sh](../steps/01_qc/run_qc.sh) with two concurrent jobs and ten threads per job. Checked the stage counts against SeqKit statistics for both filtered FASTQ files. Located all six NanoPlot reports and the MultiQC summary.
4. **Investigated reporting differences.** Compared the extra H460 NanoPlot summaries with the pipeline counts. NanoPlot’s internal short-read exclusion explains the discrepancy (DEC-015). The QC script removed intermediate cleaned and trimmed FASTQs as designed. Retained the original inputs, filtered reads, logs, and reports.
5. **Reviewed plasmid information.** Compared the read-length peaks with the supplied circular SnapGene map, the pilot study’s expected plasmid sizes, and the published canine library description (DEC-016). Reviewed the supplier correspondence for evidence of batch-specific preprocessing.
6. **Prepared the reference for Step 02.** Verified the pinned reference revision and compared the fresh working copy with the checkout using `diff -qr`. Ran [correct_v_regions.py](../steps/00_download/correct_v_regions.py) with AntPack 0.3.8.5, compared the changed records, and activated the corrected file. Verified that the active and corrected copies had identical SHA-256 digests and that the original backup differed (DEC-017). Checked the local image against the orientation script’s dependencies (DEC-018).

#### Observations and limitations

- H460 contained a larger proportion of short reads. The difference persisted under common length cutoffs. The abrupt lower bound in huAEC warrants clarification from the supplier. The available correspondence does not establish its cause.
- Most read loss occurred at the Filtlong stage. Unequal retained read counts make sampling depth important when interpreting apparent sample exclusivity. The number of usable paired observations is still unknown.
- Both samples showed two prominent read-length peaks. The larger peak was consistent with the expected size reported for the pilot. The identity of each population remains unverified. Peak proportions alone cannot establish cloning efficiency.

#### Local evidence

| Check | Files or directories |
| --- | --- |
| Input and software provenance | `input_checksums.sha256`, `git_revision.txt`, `qc_image_id.txt` |
| QC execution and attrition | `01_qc_run.log`, `01_qc/pipeline_stats.tsv` |
| Detailed QC | `01_qc/{0_cleaned,1_trimmed,2_filtered}/nanoplot/` |
| Consolidated QC | `01_qc/3_multiqc/multiqc_report.html` |
| Step 02 inputs | `01_qc/2_filtered/reads/` |
| Active reference and backups | `$TOOLS/germlines/dog/internal_data/dog/dog.ndm.imgt` and its `.original` and `.corrected` copies |

#### Step 02 | Read orientation and verification

**14 December 2026 · Completed.** Ran [run_preprocess.sh](../steps/02_preprocess/run_preprocess.sh) on both filtered FASTQ files with 20 threads, the corrected reference (DEC-017), and the image recorded in DEC-018. The script processed each sample in turn. The console log is `02_preprocess_run.log`, and the two oriented FASTA files are in `02_preprocess/`.

- For each sample, SeqKit reported the same read count, total bases, length summaries, N50, and GC percentage before and after orientation. FASTA carries no per-base quality scores, so Q20 and Q30 were excluded from the comparison.
- Extracted identifiers with `seqkit seq -n -i`, sorted them with `LC_ALL=C sort` without deduplication, and compared the two lists with `diff -q`. Both samples passed, including identifier multiplicities.
- These checks establish read retention and consistency of the summaries. They do not independently establish the strand assignment of each read.

**Next step.** Prepare Step 03 (scFv annotation). Unlike Step 02, this stage calls SeqKit. Check the image version discrepancy in DEC-018 before running it. The supplier’s processing settings and the provenance of the plasmid map remain open questions.

### 14–16 December 2026 | Exp1 | Methods review

- **14 December.** Completed Step 03 annotation. Checked the merged identifier set against the union of the source catalogues and reconciled sample counts with totals. Retain the environment information and warnings with the run logs.
- **15 December.** Preserved literal sample names during R import and checked the headers against the sample list. Completed Step 04. Ran the [mapping checks](../steps/05_comparison/sequence_mapping/) against both collapsed tables. Reviewed completeness, productivity, support and sampling depth. Keep annotation records distinct from weighted read counts.
- **16 December.** Verified that the three disjoint exports reconstruct the paired count table. Prepared the [figures](../steps/05_comparison/visualisation/) and methods report for internal review. Distinguish figures calculated from the count table from those drawn from aggregate summaries. Keep the results, correspondence and run configurations private under DEC-013.
- **Review status.** Checked upstream processing provenance. Preserve original inputs and keep any future reprocessing separately versioned. Defer the optional cutoff comparison in DEC-003 pending team review. No new processing or team approval is recorded.

**Pending agreement before Exp2–4**

- Confirm exact ordered CDR3 matching as primary and aligned VH–VL matching as supplementary. Retain the singleton-inclusive baseline and report threshold sensitivity separately. Agree on completeness criteria and depth adjustment.
- Decide whether harmonised processing is needed. Retain source-specific counts for the union in DEC-014 and agree on abundance weighting. Keep approximate matching separate under DEC-011.
- Use batch-qualified identifiers. Document how rankings, ties and intersection display limits are handled. Review attribution and redistribution rights before importing third-party plotting code.

## Analysis decisions

Each decision explains why an approach was chosen. An accepted decision does not imply that the corresponding experiment has been completed.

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
