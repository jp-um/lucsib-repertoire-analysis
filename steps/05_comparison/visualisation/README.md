# Paired CDR3 visualisations

Run independently after Step 04. This script reads one collapsed CDR3s.csv
and compares two barcode columns, retaining singletons. Input rows must have
unique ordered VH_cdr3_aa and VL_cdr3_aa pairs with standard amino acids.
Use short sample labels. Keep inputs and outputs outside the repository.

From this directory, using Python 3.12 and the pinned plotting dependencies

```bash
python3.12 -m venv "$HOME/.venvs/pairplots"
source "$HOME/.venvs/pairplots/bin/activate"
python -m pip install -r requirements.txt
python -m unittest -v
python plot_pairs.py "$ROUT/tables/CDR3s.csv" \
    --columns "$SAMPLE_A" "$SAMPLE_B" --labels A B \
    --out "$EXP/05_comparison/figures"
```

Set SAMPLE_A and SAMPLE_B to the exact CSV column names. ROUT points to
the Step 04 r_output directory. Repeated runs replace files of the same name.
The output includes individual PDF, editable SVG and 300 dpi PNG files,
a five-page PDF and metrics.json with software versions and SHA-256 digests.

1. Euler circle area scales with distinct richness. Centre separation solves
   for the exact intersection area.
2. Rank curves order the positive observations independently by relative abundance.
3. Rarefaction sums inclusion probabilities under sampling without replacement
   across distinct pairs up to the observed depth. Each probability is
   1 minus choose(N - count, depth) / choose(N, depth).
4. Panel A uses the observed proportions, with exponential Shannon entropy
   at order one. A sign change between orders one and two triggers a
   numerical crossing estimate. Panel B standardises to the smaller read
   count. The smaller sample is fixed. For the larger sample we draw
   without replacement using the multivariate hypergeometric distribution.
   Sorting positive counts before sampling makes results independent of row
   order. Defaults are --draws 2000 and --seed 42. Each draw gives a
   complete profile on q = 0 to 3 at intervals of 0.02. The line and band
   show the median and pointwise 2.5th to 97.5th percentiles over draws.
   These describe variation under subsampling of this dataset only.
   Figure 3 uses exact expectations, which can differ from the median at q = 0.
   The subsampling.hill_q012 array in metrics.json is indexed by sample,
   percentile, then order (0, 1, 2).
5. The scatter plot includes all pairs present on either side. Margins represent
   zero counts separately. Equal count combinations are aggregated.
   Panel B enlarges the shared pairs using the same full-sample denominators.
   Marker area in points squared is 23 + 43 log10(number of pairs).

Bray-Curtis similarity is the sum of the minima of relative abundances.
Morisita-Horn is twice the dot product divided by the sum of squared norms.
These are descriptive sample comparisons. Figures 3 and 4B standardise depth. No biological replicates or inferential tests are assumed.
