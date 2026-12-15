"""Generate five figures from two Step 04 count columns. See README.md."""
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
    fig.text(.07, .936, f"LUCSIB    /    PAIRED CDR3     •     {number:02d} / 05",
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


def plot(x, names, out):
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
    with PdfPages(out / "paired_CDR3_figures.pdf") as pdf:
        fig, ax = panel(1, "Exact overlap of paired CDR3 sequences",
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

        fig, ax = panel(4, "Diversity as abundance gains weight",
                        "Order 0 counts distinct pairs. Order 1 is effective Shannon diversity. Order 2 is inverse Simpson diversity.", names)
        orders = np.linspace(0, 3, 301)
        for i, v in enumerate(x.T):
            ax.plot(orders, [hill(v, q) for q in orders], color=COLORS[i], lw=2.6)
            ax.scatter([0, 1, 2], stats["hill_q012"][i], s=48, color=COLORS[i])
        ax.set(yscale="log", xlabel="Diversity order (q)", ylabel="Effective number of pairs (log scale)")
        ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
        note = "Full sample depths. Larger q places more weight on abundant pairs."
        diff = lambda q: hill(x[:, 0], q) - hill(x[:, 1], q)
        if diff(1)*diff(2) < 0:
            q = brentq(diff, 1, 2)
            stats["crossing_q_1_to_2"] = q
            ax.annotate(f"Equal diversity at q ≈ {q:.2f}", (q, hill(x[:, 0], q)),
                        xytext=(20, 85), textcoords="offset points", arrowprops=dict(arrowstyle="->", color=GRAY))
        export(pdf, out, fig, "04_hill", note)

        fig, ax = panel(5, "Relative abundance of every observed pair",
                        "The diagonal marks equal abundance. Zero counts occupy separate margins outside the log scales.", names)
        unique, freq = np.unique(x, axis=0, return_counts=True)
        pct = unique / totals * 100
        low = int(np.floor(np.log10(pct[pct > 0].min())))
        high = max(low+1, int(np.ceil(np.log10(pct.max()))))
        zero = low - 1
        u, v = np.log10(pct, out=np.full_like(pct, zero), where=pct > 0).T
        ax.axvspan(zero-.48, zero+.48, color="#edf2f5")
        ax.axhspan(zero-.48, zero+.48, color="#edf2f5")
        ax.plot([low, high], [low, high], color=GRAY, lw=1, ls="--")
        hues = np.where(u == zero, COLORS[1], np.where(v == zero, COLORS[0], "#67449b"))
        ax.scatter(u, v, s=27+32*np.log10(freq), c=hues, alpha=.85, edgecolor="white", linewidth=.45)
        ticks = np.arange(zero, high+1)
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_ticks(ticks, ["0"] + [f"{10.**k:g}" for k in ticks[1:]])
        ax.set(xlim=(zero-.48, high+.2), ylim=(zero-.48, high+.2),
               xlabel=f"{a} (% of reads)", ylabel=f"{b} (% of reads)")
        export(pdf, out, fig, "05_abundance", "Purple marks shared pairs. Identical count combinations share one marker. Area increases with log multiplicity.")
    return stats


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path)
    parser.add_argument("--columns", nargs=2, required=True)
    parser.add_argument("--labels", nargs=2, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    data = read_counts(args.csv, args.columns)
    report = plot(data, args.labels, args.out)
    report.update(columns=args.columns, input_sha256=hashlib.sha256(args.csv.read_bytes()).hexdigest(),
                  script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  python=platform.python_version(), numpy=np.__version__,
                  scipy=scipy.__version__, matplotlib=mpl.__version__)
    (args.out / "metrics.json").write_text(json.dumps(report, indent=2)+"\n")
