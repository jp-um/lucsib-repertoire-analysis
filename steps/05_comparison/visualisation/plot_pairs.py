"""Generate five to seven figures from two Step 04 count columns. See README.md."""
import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Circle
from matplotlib.ticker import StrMethodFormatter
import numpy as np
import scipy
from scipy.optimize import brentq
from scipy.special import gammaln

COLORS = ("#006f70", "#b74716")
INK, GRAY, GRID = "#162e44", "#4d6477", "#dce6eb"
mpl.rcParams.update({
    "font.size": 11, "text.color": INK, "axes.labelcolor": INK,
    "xtick.color": GRAY, "ytick.color": GRAY, "axes.spines.top": False,
    "axes.spines.right": False, "axes.edgecolor": GRID,
    "pdf.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "pairs"
})


def read_counts(path, columns):
    if len(set(columns)) != 2:
        raise ValueError("Choose two different count columns")
    pairs, counts = set(), []
    fields = ["VH_cdr3_aa", "VL_cdr3_aa"]
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        header = reader.fieldnames or []
        if len(set(header)) != len(header) or not set(fields + columns) <= set(header):
            raise ValueError("Check CSV headers and selected column names")
        samples = set(header) - set(fields + ["total_nt_qual"])
        if not set(columns) <= samples:
            raise ValueError("Select sample abundance columns")
        for line, row in enumerate(reader, 2):
            if None in row or None in row.values():
                raise ValueError(f"Malformed row {line}")
            pair = tuple(row[k].strip().upper() for k in fields)
            if pair in pairs or any(not s or set(s) - set("ACDEFGHIKLMNPQRSTVWY") for s in pair):
                raise ValueError(f"Duplicate or invalid pair at row {line}")
            pairs.add(pair)
            values = [int(row[k]) for k in columns]
            if min(values) < 0:
                raise ValueError(f"Negative count at row {line}")
            if len(samples) == 2 and "total_nt_qual" in row:
                if sum(values) != int(row["total_nt_qual"]):
                    raise ValueError(f"Total mismatch at row {line}")
            if sum(values):
                counts.append(values)
    x = np.asarray(counts, dtype=np.int64)
    if not counts or not np.all(x.sum(axis=0) > 0):
        raise ValueError("Both samples need positive totals")
    return x


def hill(x, q):
    p = x[x > 0] / x.sum()
    if q == 1:
        return np.exp(-np.dot(p, np.log(p)))
    return np.sum(p ** q) ** (1 / (1 - q))


def rare(x, depths):
    """Expected richness without replacement, grouped by frequency."""
    n = int(x.sum())
    counts, freq = np.unique(x[x > 0], return_counts=True)
    values = []
    for k in depths:
        if k < 0 or k > n:
            raise ValueError("Depth outside observed range")
        absent = n - counts
        log_prob = (gammaln(absent + 1) - gammaln(absent - k + 1)
                    + gammaln(n - k + 1) - gammaln(n + 1))
        values.append(np.dot(freq, -np.expm1(np.minimum(log_prob, 0))))
    return np.array(values)


def distance(r, s, common):
    """Centre distance for a two-circle Euler diagram with specified overlap."""
    if not common:
        return r + s + .06 * max(r, s)
    if np.isclose(common, np.pi * min(r, s)**2, rtol=1e-12):
        return abs(r - s)

    def residual(d):
        if d <= abs(r - s):
            return np.pi * min(r, s)**2 - common
        if d >= r + s:
            return -common
        z = (r*r + d*d - s*s) / (2*d)
        return (r*r*np.arccos(np.clip(z/r, -1, 1))
                + s*s*np.arccos(np.clip((d-z)/s, -1, 1))
                - d*np.sqrt(max(0, r*r - z*z)) - common)

    return brentq(residual, abs(r - s), r + s)


def panel(number, title, caption, names):
    fig = plt.figure(figsize=(10.5, 7.2))
    fig.text(.07, .936, f"LUCSIB    /    PAIRED CDR3     •     FIGURE {number:02d}",
             color=GRAY, weight="bold", size=10)
    for i, name in enumerate(names):
        fig.text(.72 + .12*i, .936, name, color=COLORS[i], weight="bold")
    fig.text(.07, .846, title, weight="bold", size=22)
    fig.text(.07, .792, caption, size=11, color=GRAY)
    ax = fig.add_axes([.125, .21, .795, .51])
    ax.set_axisbelow(True)
    ax.grid(color=GRID, lw=.7)
    return fig, ax


def export(pdf, out, fig, stem, note):
    fig.text(.07, .059, note, color=GRAY, size=10)
    pdf.savefig(fig)
    for ext in ["pdf", "svg", "png"]:
        fig.savefig(out / f"{stem}.{ext}", dpi=300)
    plt.close(fig)


def profile(counts, orders):
    """Use a frequency table so repeated counts are handled only once."""
    values, freq = np.unique(counts[counts > 0], return_counts=True)
    p = values / counts.sum()
    result = np.empty(len(orders))
    mask = orders != 1
    powers = orders[mask]
    result[mask] = ((p[None, :] ** powers[:, None]) @ freq) ** (1 / (1 - powers))
    result[~mask] = np.exp(-np.dot(freq * p, np.log(p)))
    return result


def subsample(x, depth, orders, draws, rng):
    """Pointwise 2.5%, median and 97.5% for finite-sample rarefaction."""
    counts = np.sort(x[x > 0])
    if depth == counts.sum():
        return np.tile(profile(counts, orders), (3, 1))
    curves = np.empty((draws, len(orders)))
    for i in range(draws):
        sample = rng.multivariate_hypergeometric(counts, depth, method="marginals")
        curves[i] = profile(sample, orders)
    return np.percentile(curves, [2.5, 50, 97.5], axis=0)


def diversity_panels(pdf, out, x, names, stats, draws, seed):
    n = stats["common_depth"]
    orders = np.linspace(0, 3, 151)
    rng = np.random.default_rng(seed)
    full = np.array([profile(v, orders) for v in x.T])
    bands = np.array([subsample(v, n, orders, draws, rng) for v in x.T])
    stats["subsampling"] = dict(seed=seed, draws=draws, depth=n,
                                quantiles=[.025, .5, .975],
                                hill_q012=bands[:, :, [0, 50, 100]].tolist())
    fig, ax = panel(4, "How abundance changes the diversity ranking",
                    "Higher orders give more weight to common pairs. Both panels use the same logarithmic scale.", names)
    ax.set_position([.097, .357, .383, .325])
    other = fig.add_axes([.56, .357, .383, .325], sharey=ax)
    for j, (axis, curves, title) in enumerate([
        (ax, full, "A   Observed depths"),
        (other, bands[:, 1], f"B   Matched depth of {n:,} reads")
    ]):
        axis.set_axisbelow(True)
        axis.grid(False)
        axis.grid(axis="y", color=GRID)
        for q in range(3):
            axis.axvline(q, ls=":", lw=1.3, color="#91a2ae")
        axis.set_title(title, loc="left", fontsize=13, weight="bold", color=INK, pad=12)
        for i, y in enumerate(curves):
            if j:
                axis.fill_between(orders, bands[i, 0], bands[i, 2], color=COLORS[i], alpha=.25)
            axis.plot(orders, y, color=COLORS[i], lw=2)
            axis.scatter([0, 1, 2], y[[0, 50, 100]], color=COLORS[i], s=34, zorder=4)
        axis.set(yscale="log", xlim=(-.06, 3.04), xticks=[0, 1, 2, 3])
        axis.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
        axis.set_xlabel("Diversity order (q)", fontsize=10)
        for i, label in enumerate(["q = 0\nRichness", "q = 1\nEffective Shannon", "q = 2\nInverse Simpson"]):
            xpos = [.215, .328, .441][i] + .463*j
            fig.text(xpos, .221, label, size=8.7, ha="center", color=GRAY)
            for k, row in enumerate(curves):
                value = row[i*50]
                fig.text(xpos, .187-.033*k, f"{value:,.1f}" if i else f"{value:,.0f}", ha="center", size=10,
                         weight="bold", color=COLORS[k])
        for k, name in enumerate(names):
            fig.text(.09+.463*j, .187-.033*k, name, size=10, color=COLORS[k], weight="bold")
    ax.set_ylabel("Effective number of pairs")
    def difference(q):
        return hill(x[:, 0], q) - hill(x[:, 1], q)
    if difference(1)*difference(2) < 0:
        q = brentq(difference, 1, 2)
        stats["crossing_q_1_to_2"] = q
        ax.annotate(f"Crossing at q ≈ {q:.3f}", (q, hill(x[:, 0], q)),
                    xytext=(.51, .79), textcoords="axes fraction", fontsize=10,
                    arrowprops=dict(arrowstyle="->", color=GRAY))
    export(pdf, out, fig, "04_hill",
           f"B shows medians and pointwise 95% ranges from {draws:,} subsamples without replacement.\n"
           "The smaller sample stays fixed. Shading reflects subsampling variation only.")


def marker_area(m):
    return 23 + 43 * np.log10(m)


def abundance_panels(pdf, out, x, names, stats):
    a, b = names
    purple = "#684193"
    values, freq = np.unique(x, axis=0, return_counts=True)
    both = (values > 0).all(1)
    pct = values / x.sum(0) * 100
    fig, ax = panel(5, "Relative abundance of paired CDR3 sequences",
                    "Each marker groups pairs with identical counts in both samples. The dashed line marks equal shares of reads.", names)
    ax.set_position([.101, .292, .355, .387])
    zoom = fig.add_axes([.58, .292, .355, .387])
    for j, axis in enumerate([ax, zoom]):
        axis.set_title([f"A   All {len(x):,} pairs", f"B   {stats['shared']:,} shared pairs"][j],
                       pad=12, color=INK, weight="bold", fontsize=13, loc="left")
        if j and not both.any():
            axis.axis("off")
            axis.text(.5, .5, "No shared pairs", ha="center")
            continue
        keep = both if j else np.ones(len(freq), dtype=bool)
        vals = pct[keep]
        sizes = freq[keep]
        lower = np.log10(vals[vals > 0].min())
        upper = np.log10(vals.max())
        limits = []
        axis.set_axisbelow(True)
        axis.grid(color=GRID, lw=.7)
        coords = []
        for i, dim in enumerate([axis.xaxis, axis.yaxis]):
            positive = vals[:, i][vals[:, i] > 0]
            lo = np.log10(positive.min()) if j else lower
            hi = np.log10(positive.max()) if j else upper
            ticks = list(range(int(np.ceil(lo-.08)), int(np.floor(hi+.08))+1))
            if not ticks:
                ticks = [round(lo, 1)]
            labels = [f"{10.**k:.3g}" for k in ticks]
            zero = lo - 1
            if not j:
                span = axis.axvspan if i == 0 else axis.axhspan
                span(zero-.42, zero+.42, color=["#fcece1", "#def2f0"][i], zorder=0)
                ticks.insert(0, zero)
                labels.insert(0, "0")
            dim.set_ticks(ticks, labels)
            dim.set_tick_params(labelsize=9)
            limits.append((lo-.22 if j else zero-.42, hi+.23))
            coords.append(np.log10(vals[:, i], out=np.full(len(vals), zero), where=vals[:, i]>0))
        diag = [max(limits[0][0], limits[1][0], lower-.14), min(limits[0][1], limits[1][1])]
        axis.plot(diag, diag, ls="--", color=GRAY, lw=1.15)
        hues = np.where(vals[:, 0] == 0, COLORS[1], np.where(vals[:, 1] == 0, COLORS[0], purple))
        axis.scatter(*coords, s=marker_area(sizes), c=hues, alpha=.86, edgecolor="white", linewidth=.5)
        axis.set(xlim=limits[0], ylim=limits[1], xlabel=f"{a} (% of reads)", ylabel=f"{b} (% of reads)")
    for pos, label, color in zip([.098, .373, .635],
            [f"{a} only   {stats['exclusive'][0]:,}", f"{b} only   {stats['exclusive'][1]:,}",
             f"Shared   {stats['shared']:,} pairs at {both.sum():,} positions"], [*COLORS, purple]):
        fig.text(pos, .171, label, weight="bold", size=10.5, color=color)
    key = fig.add_axes([.095, .087, .83, .06])
    key.axis("off")
    key.set(xlim=(0, 1), ylim=(0, 1))
    key.text(0, .5, "Pairs per marker", va="center", size=10)
    for i, count in enumerate([1, 10, 100, 1000]):
        pos = .24 + i*.18
        key.scatter(pos, .5, s=marker_area(count), c=GRAY)
        key.text(pos+.025, .5, f"{count:,}", va="center", size=10)
    export(pdf, out, fig, "05_abundance",
           "Both axes use log scales. Shaded margins in A separate zero counts. Above the line, the share is higher in " + b + ".")


BINS = [1, 2, 5, 10, 20, 50, 100, 200]
BIN_NAMES = ["1", "2", "3–5", "6–10", "11–20", "21–50", "51–100", "101–200", "201+"]


def mapping_data(path, columns, csv_digest):
    """Read the verified mapping output or a de-identified aggregate summary."""
    if path.is_file():
        data = json.loads(path.read_text())
    else:
        info = json.loads((path / "summary.json").read_text())
        table = path / "cdr3_summary.tsv"
        if hashlib.sha256(table.read_bytes()).hexdigest() != info["output_sha256"][table.name]:
            raise ValueError("Mapping output digest mismatch")
        if info["alignments_with_multiple_cdr3"]:
            raise ValueError("Resolve ambiguous reverse mappings before making Figure 6")
        bins = [0] * len(BIN_NAMES)
        group = {k: [0, 0, 0] for k in ("all", "partial", "none")}
        sizes = []
        with table.open(newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                u, s = int(row["variants_union"]), int(row["variants_shared"])
                if not 0 <= s <= u or u == 0:
                    raise ValueError("Invalid variant counts")
                sizes.append(u)
                bins[sum(u > limit for limit in BINS)] += 1
                a, b = int(row["reads_A"]), int(row["reads_B"])
                if a and b:
                    key = "all" if s == u else "partial" if s else "none"
                    group[key] = [v+w for v, w in zip(group[key], [1, a, b])]
        aligned = info["paired_alignment"]
        if sum(sizes) != aligned["union"]:
            raise ValueError("Variant totals disagree")
        data = dict(source="Step 05 mapping", columns=info["samples"],
                    input_sha256=info["input_sha256"]["CDR3s.csv"], bins=bins,
                    maximum=max(sizes), groups=group, aligned_pairs=sum(sizes),
                    aligned_shared=aligned["shared"], aligned_reads=aligned["shared_reads"],
                    top10=sum(sorted(sizes, reverse=True)[:10]))
    if data["columns"] != columns or data["input_sha256"] != csv_digest:
        raise ValueError("Mapping and plotted CSV must have identical sample order and digest")
    return data


def partitions(data, stats):
    groups = data["groups"]
    totals = [sum(groups[k][i] for k in ("all", "partial", "none")) for i in range(3)]
    if totals != [stats["shared"], *stats["shared_reads"]]:
        raise ValueError("Shared pair or read totals disagree")
    if len(data["bins"]) != len(BIN_NAMES) or sum(data["bins"]) != stats["union"]:
        raise ValueError("Variant histogram does not reconcile")
    reads = []
    for i, total in enumerate(stats["totals"]):
        aligned = data["aligned_reads"][i]
        shared = stats["shared_reads"][i]
        if not groups["all"][i+1] <= aligned <= shared-groups["none"][i+1] <= total:
            raise ValueError("Inconsistent alignment support")
        reads.append([aligned, shared-aligned, total-shared])
    return np.array(reads)


def mapping_figure(pdf, out, names, data, stats):
    from matplotlib.patches import FancyBboxPatch
    reads = partitions(data, stats)
    g = data["groups"]
    n = stats["shared"]
    matched = g["all"][0] + g["partial"][0]
    teal, gold, slate = "#006e70", "#f0bb60", "#405b76"
    fig, flow = panel(6, "What changes when we compare VH and VL?",
                      "A variant is one distinct pair of aligned VH and VL amino acid sequences within a CDR3 pair.", names)
    flow.set_position([.065, .42, .555, .31])
    flow.set(xlim=(0, 1), ylim=(0, 1))
    flow.axis("off")
    flow.text(0, .96, "A   Which CDR3 pairs share variants?", weight="bold", size=13)

    def box(x, y, w, h, label, fill):
        flow.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.008,rounding_size=0.025",
                                      facecolor=fill, edgecolor="none"))
        flow.text(x+w/2, y+h/2, label, ha="center", va="center", size=10, weight="bold")

    def arrow(start, end):
        flow.annotate("", end, start, arrowprops=dict(arrowstyle="->", color=GRAY, lw=1.4))

    box(.21, .71, .58, .16, f"{n:,} shared CDR3 pairs", "#e0eaf4")
    arrow((.42, .71), (.30, .56))
    arrow((.61, .71), (.80, .56))
    box(.015, .365, .56, .19, f"{matched:,} with a common variant\n{data['aligned_shared']:,} shared VH–VL pairs", "#c5e9e3")
    box(.635, .365, .35, .19, f"{g['none'][0]:,} with no\ncommon variant", "#fce4c1")
    arrow((.24, .36), (.15, .20))
    arrow((.36, .36), (.46, .20))
    box(.01, .01, .27, .18, f"All variants\nshared ({g['all'][0]:,})", "#e3f4ef")
    box(.32, .01, .27, .18, f"Some variants\nshared ({g['partial'][0]:,})", "#e3f4ef")
    flow.text(.81, .10, f"{names[0]}  {g['none'][1]:,} reads\n{names[1]}  {g['none'][2]:,} reads",
              ha="center", va="center", size=10, color=GRAY)
    fig.text(.067, .363, "B   Share of all reads", weight="bold", size=13)
    ax = fig.add_axes([.148, .203, .454, .135])
    ax.set(xlim=(0, 100), ylim=(-.5, 1.5))
    ax.axis("off")
    for i, row in enumerate(reads):
        ax.text(-2, 1-i, names[i], ha="right", va="center", weight="bold", size=10)
        left = 0
        for j, width in enumerate(100*row/row.sum()):
            ax.barh(1-i, width, left=left, color=[teal, gold, slate][j], height=.75)
            if width >= 13:
                ax.text(left+width/2, 1-i, f"{width:.1f}%", ha="center", va="center",
                        color=INK if j == 1 else "white", weight="bold", size=10)
            left += width
    for j, label in enumerate(["Shared VH–VL pair", "Shared CDR3 pair, sample-specific VH–VL variant",
                               "CDR3 pair observed in one sample only"]):
        fig.text(.068, .168-.031*j, "■", color=[teal, gold, slate][j], size=11)
        fig.text(.091, .168-.031*j, label, size=9.5)
    fig.text(.645, .718, "C   Variants per CDR3 pair", weight="bold", size=13)
    fig.text(.645, .672, "Distinct CDR3 pairs (log scale)", color=GRAY, size=10)
    hist = fig.add_axes([.73, .245, .196, .392])
    hist.set_xscale("log")
    hist.set_xlim(.6, 5*max(data["bins"]))
    hist.set_axisbelow(True)
    hist.grid(axis="x", color=GRID)
    hist.set_yticks(range(len(BIN_NAMES)), BIN_NAMES, fontsize=9)
    hist.invert_yaxis()
    hist.xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    hist.minorticks_off()
    for i, count in enumerate(data["bins"]):
        if count:
            hist.barh(i, count-.6, left=.6, color=slate if i else teal, height=.54)
        hist.text(max(.7, count*1.14), i, f"{count:,}", va="center", size=9, weight="bold")
    fig.text(.645, .156, f"Maximum   {data['maximum']:,} variants", weight="bold", size=10)
    fig.text(.645, .107, f"Top ten pairs account for {data['top10']/data['aligned_pairs']:.1%} of variants.", size=9)
    export(pdf, out, fig, "06_mapping",
           "Alignment differences may reflect biology, read errors or coverage. Counts come from the mapping summary.")


def validate_quality(q, x, mapping):
    """Check reported aggregates against paired observations and mapping totals."""
    if mapping is None or any(q[k] != mapping[k] for k in ("input_sha256", "columns")):
        raise ValueError("Quality summary needs a matching mapping and sample order")
    pooled = q["pooled"]
    for field in ("records", "complete", "productive", "both", "incomplete_vh",
                  "incomplete_vl", "inconsistent_start_vh", "incomplete_and_inconsistent_vh",
                  "vh_under_100", "vh_under_70"):
        if sum(q[field]) != pooled[field]:
            raise ValueError(f"Check record totals for {field}")
    if pooled["variants"] != mapping["aligned_pairs"] or sum(r[0] for r in q["variants"]) != (
            pooled["variants"] + mapping["aligned_shared"]):
        raise ValueError("Inconsistent distinct alignment counts")
    for i, v in enumerate(x.T):
        n, c, p, both = [q[k][i] for k in ("records", "complete", "productive", "both")]
        if not (0 < n <= v.sum() and max(0, c+p-n) <= both <= min(c, p) <= max(c, p) <= n):
            raise ValueError("Invalid annotation partition")
        if not max(q["incomplete_vh"][i], q["incomplete_vl"][i]) <= n-c <= (
                q["incomplete_vh"][i]+q["incomplete_vl"][i]):
            raise ValueError("Inconsistent chain completeness")
        for j, depth in enumerate(q["minimum_reads"]):
            if (v >= depth).sum() != q["eligible_pairs"][i][j]:
                raise ValueError("CDR3 abundance subsets disagree")
            if not (0 <= q["singletons"][i][j] <= q["variants"][i][j] <= v[v >= depth].sum()
                    and abs(q["rho"][i][j]) <= 1):
                raise ValueError("Invalid frequency or correlation")


def quality_figure(pdf, out, names, q):
    fig, ax = panel(7, "What would a completeness filter remove?",
                    "Productivity and completeness are separate flags. These checks leave the original comparison unchanged.", names)
    ax.set_position([.099, .49, .364, .185])
    right = fig.add_axes([.57, .49, .36, .185])
    positions = np.arange(len(q["minimum_reads"]))
    for j, axis in enumerate([ax, right]):
        axis.set_axisbelow(True)
        axis.grid(False)
        axis.grid(axis="y", color=GRID)
        axis.set_xticks(positions, q["minimum_reads"])
        axis.set_xlabel("Minimum reads per CDR3 pair", fontsize=10)
        axis.set_title(["A   Read count vs variant count", "B   Variants seen once"][j],
                       pad=12, color=INK, fontsize=12, weight="bold", loc="left")
        for i in range(2):
            vals = (100*np.asarray(q["singletons"][i])/q["variants"][i]
                    if j else q["rho"][i])
            axis.plot(positions, vals, marker=["o", "s"][i], color=COLORS[i], lw=2, ms=5)
    ax.set(ylabel="Spearman ρ", ylim=(.82, 1.01), yticks=[.85, .90, .95, 1])
    right.set(ylabel="% of variants", ylim=(84, 96), yticks=[85, 90, 95])
    fig.text(.068, .37, "A–B use nested subsets. More reads allow more variants to be observed. A correlation cannot establish the cause.",
             color=GRAY, size=9.4)
    fig.text(.068, .311, "C   Annotation records retained under each rule", weight="bold", size=12)
    points = [.096, .299, .49, .664, .848]
    for pos, label in zip(points, ["Sample", "Baseline", "Productive", "Complete", "Both flags"]):
        fig.text(pos, .26, label, size=10, color=GRAY, ha="center" if pos != points[0] else "left")
    for i, name in enumerate(names):
        y = .217-i*.049
        n = q["records"][i]
        fig.text(points[0], y, name, weight="bold", color=COLORS[i])
        fig.text(points[1], y, f"{n:,}", ha="center")
        for pos, key in zip(points[2:], ["productive", "complete", "both"]):
            k = q[key][i]
            fig.text(pos, y, f"{k:,}  ({k/n:.1%})", ha="center",
                     weight="bold" if key == "complete" else "normal")
    fig.text(.068, .108, "C counts annotation records. A single record can represent multiple reads. Incompleteness mainly affects VH.", size=9.4)
    export(pdf, out, fig, "07_quality",
           "This page uses aggregate annotation and variant counts. Thresholds on the horizontal axes are categorical.")


def plot(x, names, out, draws=2000, seed=42, mapping=None, quality=None):
    out.mkdir(exist_ok=True, parents=True)
    totals = x.sum(0)
    richness = (x > 0).sum(0)
    shared = (x > 0).all(1)
    both = int(shared.sum())
    p = x / totals
    n = int(min(totals))
    a, b = names
    matched = [rare(v, [n])[0] for v in x.T]
    stats = dict(samples=names, totals=totals.tolist(), richness=richness.tolist(),
                 shared=both, union=len(x), exclusive=(richness-both).tolist(),
                 shared_reads=x[shared].sum(0).tolist(), jaccard=both/len(x),
                 bray_curtis_similarity=p.min(1).sum(),
                 morisita_horn=2*np.dot(p[:, 0], p[:, 1])/np.sum(p*p),
                 common_depth=n, rarefied=matched,
                 hill_q012=[[float(hill(v, q)) for q in range(3)] for v in x.T])
    if mapping is not None:
        partitions(mapping, stats)
        stats["mapping"] = mapping
    if quality is not None:
        validate_quality(quality, x, mapping)
        stats["quality"] = quality
    with PdfPages(out / "paired_CDR3_figures.pdf") as pdf:
        fig, ax = panel(1, "Exact overlap of paired CDR3 amino acid sequences",
                        f"{len(x):,} distinct pairs   •   {both:,} shared   •   Jaccard similarity {both/len(x):.2%}", names)
        ax.axis("off")
        ax.set_aspect("equal")
        r, s = np.sqrt(richness / np.pi)
        d = distance(r, s, both)
        m = max(r, s)
        ax.set_xlim(-r-.25*m, d+s+.25*m)
        ax.set_ylim(-1.06*m, 1.18*m)
        for i, (center, rad) in enumerate([(0, r), (d, s)]):
            ax.add_patch(Circle((center, 0), rad, color=COLORS[i], alpha=.55))
        if both and both < min(richness):
            ax.annotate(f"{both:,} shared", xy=((r+d-s)/2, 0),
                        xytext=(-.45*m, .85*m), weight="bold",
                        arrowprops=dict(arrowstyle="->", color=INK))
        for i, val in enumerate([f"{a} only   {richness[0]-both:,}", f"Both   {both:,}",
                                 f"{b} only   {richness[1]-both:,}"]):
            fig.text(.23+.27*i, .135, val, ha="center", size=13,
                     weight="bold", color=[COLORS[0], INK, COLORS[1]][i])
        export(pdf, out, fig, "01_euler",
               f"Circle area represents distinct pairs. Shared pairs account for {p[shared,0].sum():.2%} of {a} reads and {p[shared,1].sum():.2%} of {b} reads.")

        fig, ax = panel(2, "Rank–abundance curves",
                        "Each sample is ranked independently, from the most abundant pair to the rarest.", names)
        notes = []
        for i, v in enumerate(p.T):
            y = np.sort(v[v > 0])[::-1] * 100
            ax.step(np.arange(1, len(y)+1), y, where="mid", color=COLORS[i], lw=2)
            ax.scatter([1, len(y)], [y[0], y[-1]], color=COLORS[i], s=30)
            notes.append(f"{names[i]}   {y[:5].sum():.2f}%")
        ax.set(xscale="log", yscale="log", xlabel="Rank within sample (log scale)",
               ylabel="Share of reads (%, log scale)")
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_formatter(StrMethodFormatter("{x:g}"))
        export(pdf, out, fig, "02_rank", "Share of reads in the top five pairs      " + "      /      ".join(notes))

        fig, ax = panel(3, "Expected richness at equal sampling depth",
                        f"At {n:,} reads     •     {a}  {matched[0]:,.2f} pairs     •     {b}  {matched[1]:,.2f} pairs", names)
        ax.set_position([.105, .21, .355, .465])
        zoom = fig.add_axes([.57, .21, .36, .465])
        ax.set_ylabel("Expected distinct pairs")
        for axis, depth, peak, title in [
            (ax, max(totals), max(richness), "A   Full sampling range"),
            (zoom, n, max(matched), "B   Common sampling range")
        ]:
            axis.set_title(title, loc="left", weight="bold", color=INK, pad=12)
            axis.set_axisbelow(True)
            axis.grid(color=GRID, lw=.7)
            axis.axvline(n, ls="--", color=GRAY, lw=1.2)
            for i, v in enumerate(x.T):
                end = min(depth, totals[i])
                k = np.unique(np.r_[np.linspace(0, end, 501, dtype=int), n])
                axis.plot(k, rare(v, k), lw=2.3, color=COLORS[i])
                axis.scatter([n], [matched[i]], color=COLORS[i], zorder=4, s=48)
                if axis is zoom:
                    offset = 9 if i == matched.index(max(matched)) else -34
                    axis.annotate(f"{names[i]}  {matched[i]:,.0f}", (n, matched[i]),
                                  xytext=(-6, offset), textcoords="offset points",
                                  ha="right", color=COLORS[i], weight="bold", size=10)
            axis.set(xlabel="Reads sampled", xlim=(0, depth*1.04), ylim=(0, peak*1.15))
            for ticks in (axis.xaxis, axis.yaxis):
                ticks.set_major_locator(mpl.ticker.MaxNLocator(nbins=5, integer=True))
                ticks.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
        export(pdf, out, fig, "03_rarefaction",
               "Sampling without replacement. Dashed lines mark the common depth. Panel B shows rounded endpoint estimates.")

        diversity_panels(pdf, out, x, names, stats, draws, seed)
        abundance_panels(pdf, out, x, names, stats)
        if mapping is not None:
            mapping_figure(pdf, out, names, mapping, stats)
        if quality is not None:
            quality_figure(pdf, out, names, quality)
    return stats


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--columns", nargs=2, required=True)
    parser.add_argument("--labels", nargs=2, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--draws", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--mapping", type=Path, help="Mapping output directory or aggregate JSON for Figure 6")
    parser.add_argument("--quality", type=Path, help="QC summary JSON for Figure 7 (requires --mapping)")
    args = parser.parse_args()
    if args.draws < 1 or args.seed < 0:
        parser.error("Use positive draws and a non-negative seed")
    data = read_counts(args.csv, args.columns)
    mapping = mapping_data(args.mapping, args.columns, hashlib.sha256(args.csv.read_bytes()).hexdigest()) if args.mapping else None
    quality = json.loads(args.quality.read_text()) if args.quality else None
    report = plot(data, args.labels, args.out, args.draws, args.seed, mapping, quality)
    report.update(columns=args.columns, input_sha256=hashlib.sha256(args.csv.read_bytes()).hexdigest(),
                  script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  python=platform.python_version(), numpy=np.__version__,
                  scipy=scipy.__version__, matplotlib=mpl.__version__)
    (args.out / "metrics.json").write_text(json.dumps(report, indent=2)+"\n")
