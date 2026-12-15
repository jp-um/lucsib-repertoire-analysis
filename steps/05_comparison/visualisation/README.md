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
4. Hill numbers use observed proportions at full depth and the exponential
   of Shannon entropy at order one. A sign change between orders one and
   two triggers a numerical crossing estimate.
5. The scatter plot includes all pairs present on either side. Margins represent
   zero counts separately. Equal count combinations are aggregated.

Bray-Curtis similarity is the sum of the minima of relative abundances.
Morisita-Horn is twice the dot product divided by the sum of squared norms.
These are descriptive sample comparisons. Only the rarefaction analysis
standardises depth. No biological replicates or inferential tests are assumed.
