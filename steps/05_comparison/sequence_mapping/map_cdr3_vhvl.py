"""Audit exact paired CDR3 to paired aligned VH/VL associations in Step 04."""
import argparse
import csv
import hashlib
import json
import platform
import tempfile
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path

CDR = ("VH_cdr3_aa", "VL_cdr3_aa")
ALIGN = ("VH_sequence_alignment_aa", "VL_sequence_alignment_aa")
INPUTS = ("filt_df.csv", "CDR3s.csv", "VH_VL.csv")
TOTAL = "total_nt_qual"


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_rows(path, fields, samples, check_total):
    """Preserve literal alignment symbols and the valid amino-acid string NA."""
    csv.field_size_limit(16 * 1024 * 1024)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        header = next(reader, [])
        required = fields + samples + ((TOTAL,) if check_total else ())
        for name in required:
            if header.count(name) != 1:
                raise ValueError(f"{path.name}: expected one {name} field")
        indices = [header.index(name) for name in required]
        for line, row in enumerate(reader, 2):
            where = f"{path.name} record {line}"
            if len(row) != len(header):
                raise ValueError(f"{where}: wrong field count")
            values = [row[i] for i in indices]
            key = tuple(values[:len(fields)])
            if any(not v or any(c.isspace() for c in v) for v in key):
                raise ValueError(f"{where}: missing sequence or whitespace")
            counts = []
            for token in values[len(fields):]:
                try:
                    value = Decimal(token)
                    if not value.is_finite() or value < 0 or value != value.to_integral_value():
                        raise ValueError
                    counts.append(int(value))
                except (ArithmeticError, ValueError):
                    raise ValueError(f"{where}: invalid count") from None
            if check_total and sum(counts[:2]) != counts[2]:
                raise ValueError(f"{where}: total mismatch")
            yield key, counts[:2]


def compare_reference(path, fields, samples, check_total, observed):
    seen = set()
    for key, counts in read_rows(path, fields, samples, check_total):
        if key in seen:
            raise ValueError(f"{path.name}: duplicate key")
        seen.add(key)
        if counts != observed.get(key, [0, 0]):
            raise ValueError(f"{path.name}: per-sample counts disagree with filt_df.csv")
    if observed.keys() - seen:
        raise ValueError(f"{path.name}: missing keys")


def overlap(table):
    a, b = [{key for key, counts in table.items() if counts[i]} for i in range(2)]
    shared = a & b
    totals = [sum(v[i] for v in table.values()) for i in range(2)]
    if not all(totals):
        raise ValueError("Both samples need positive read counts")
    reads = [sum(table[k][i] for k in shared) for i in range(2)]
    return dict(unique=[len(a), len(b)], union=len(a | b), shared=len(shared),
                exclusive=[len(a-b), len(b-a)], jaccard=len(shared)/len(a | b),
                reads=totals, shared_reads=reads,
                shared_read_pct=[100*r/t for r, t in zip(reads, totals)])


def write_tsv(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def run(tables, samples, out, check_total=True):
    samples = tuple(samples)
    if len(set(samples)) != 2 or set(samples) & set(CDR + ALIGN + (TOTAL,)):
        raise ValueError("Choose two distinct sample columns")
    if out.exists():
        raise FileExistsError(f"Choose a new output directory: {out}")
    hashes = {name: digest(tables / name) for name in INPUTS}
    edges, cdr, align = {}, {}, {}
    forward, reverse = defaultdict(set), defaultdict(set)
    records = used = 0
    for key, counts in read_rows(tables / INPUTS[0], CDR + ALIGN, samples, check_total):
        records += 1
        if not any(counts):
            continue
        used += 1
        c, v = key[:2], key[2:]
        forward[c].add(v)
        reverse[v].add(c)
        for group, k in ((edges, key), (cdr, c), (align, v)):
            values = group.setdefault(k, [0, 0])
            for i in range(2):
                values[i] += counts[i]
    compare_reference(tables / INPUTS[1], CDR, samples, check_total, cdr)
    compare_reference(tables / INPUTS[2], ALIGN, samples, check_total, align)
    if any(digest(tables / name) != hashes[name] for name in INPUTS):
        raise ValueError("Input changed during analysis")
    report = dict(samples=samples, records=records, records_used=used,
                  paired_cdr3=overlap(cdr), paired_alignment=overlap(align),
                  joint_keys=overlap(edges), check_total=check_total,
                  input_sha256=hashes, script_sha256=digest(Path(__file__)),
                  python=platform.python_version())
    stats = Counter()
    summary = []
    for c in sorted(cdr):
        variants = forward[c]
        a, b = [{v for v in variants if edges[c+v][i]} for i in range(2)]
        if a and b:
            status = "shared_with_common_alignment" if a & b else "shared_without_common_alignment"
        else:
            status = "A_only" if a else "B_only"
        stats[status] += 1
        summary.append((*c, status, *cdr[c], len(a), len(b), len(variants), len(a & b),
                        len(a-b), len(b-a), sum(len(reverse[v]) > 1 for v in variants)))
    common = stats["shared_with_common_alignment"]
    disjoint = stats["shared_without_common_alignment"]
    if common + disjoint != report["paired_cdr3"]["shared"]:
        raise ValueError("Shared CDR3 partition failed")
    reverse_multiple = {v for v in align if len(reverse[v]) > 1}
    cross_only = {v for v, counts in align.items() if all(counts)
                  and not any(all(edges[c+v]) for c in reverse[v])}
    report.update(cdr3_one_alignment=sum(len(v)==1 for v in forward.values()),
                  cdr3_multiple_alignments=sum(len(v)>1 for v in forward.values()),
                  shared_cdr3_with_common_alignment=common,
                  shared_cdr3_without_common_alignment=disjoint,
                  alignments_with_multiple_cdr3=len(reverse_multiple),
                  shared_alignments_without_common_cdr3=len(cross_only))
    out.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as temp:
        dest = Path(temp)
        header = CDR + ("status", "reads_A", "reads_B", "variants_A", "variants_B",
                        "variants_union", "variants_shared", "variants_A_only",
                        "variants_B_only", "variants_with_multiple_cdr3")
        write_tsv(dest/"cdr3_summary.tsv", header, summary)
        write_tsv(dest/"shared_cdr3.tsv", header, (r for r in summary if r[3] and r[4]))
        write_tsv(dest/"associations.tsv", CDR + ALIGN + ("reads_A", "reads_B", "cdr3_per_alignment"),
                  ((*k, *edges[k], len(reverse[k[2:]])) for k in sorted(edges)))
        write_tsv(dest/"reverse_check.tsv", ALIGN + ("cdr3_count", "shared_without_common_cdr3"),
                  ((*v, len(reverse[v]), int(v in cross_only)) for v in sorted(reverse_multiple)))
        report["output_sha256"] = {p.name: digest(p) for p in sorted(dest.glob("*.tsv"))}
        (dest/"summary.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
        dest.rename(out)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, required=True)
    parser.add_argument("--samples", nargs=2, required=True, metavar=("A", "B"))
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--multi-sample", action="store_true",
                        help="Totals include other samples. Still check selected counts in both tables.")
    args = parser.parse_args()
    result = run(args.tables, args.samples, args.out, not args.multi_sample)
    print(json.dumps({k: v for k, v in result.items() if "sha256" not in k}, indent=2))
