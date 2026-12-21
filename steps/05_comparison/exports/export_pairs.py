"""Step 05. Exact paired CDR3 exports from one multi-sample Step 04 table."""
import argparse
import csv
import hashlib
import io
import json
import platform
from pathlib import Path

COLUMNS = {"H460": "batch2a-barcode03-H460-R4", "huAEC": "batch1-barcode12-AEC-R4"}
DESIGNS = {1: (("H460",), "huAEC"), 2: (("H460",), "PCNB"),
           3: (("H460", "PCNB"), "huAEC"), 4: (("huAEC",), "PCNB")}
KEY = ["VH_cdr3_aa", "VL_cdr3_aa"]


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_counts(data, columns):
    reader = csv.reader(io.StringIO(data.decode("utf-8-sig"), newline=""), strict=True)
    header = next(reader, [])
    if len(set(header)) != len(header) or not all(header):
        raise ValueError("Duplicate or blank header")
    missing = (set(KEY + list(columns.values()) + ["total_nt_qual"]) - set(header))
    if missing:
        raise ValueError(f"Missing columns {sorted(missing)}. Available columns: {header}")
    samples = [k for k in header if k not in KEY + ["total_nt_qual"]]
    result = {}
    for fields in reader:
        row = dict(zip(header, fields))
        if len(fields) != len(header) or any(not row[k].isascii() or not row[k].isdigit()
                                            for k in samples + ["total_nt_qual"]):
            raise ValueError(f"Invalid record or count at line {reader.line_num}")
        pair = tuple(row[k] for k in KEY)
        if pair in result or any(not s or s.strip() != s for s in pair):
            raise ValueError(f"Duplicate or invalid pair at line {reader.line_num}")
        if sum(int(row[k]) for k in samples) != int(row["total_nt_qual"]):
            raise ValueError(f"Count mismatch at line {reader.line_num}")
        result[pair] = {label: int(row[name]) for label, name in columns.items()}
    return result


def compare(a, b):
    shared = a & b
    def pct(n, d):
        return 100 * n / d if d else None
    return dict(A=len(a), B=len(b), shared=len(shared), union=len(a | b),
                A_only=len(a-b), B_only=len(b-a),
                jaccard=len(shared)/len(a | b) if a | b else None,
                A_shared_pct=pct(len(shared), len(a)), B_shared_pct=pct(len(shared), len(b)),
                A_only_pct=pct(len(a-b), len(a)), B_only_pct=pct(len(b-a), len(b)))


def export(source, out, experiment, minimum=2, pcnb_column=None):
    left, right = DESIGNS[experiment]
    names = (*left, right)
    if minimum < 1:
        raise ValueError("Minimum reads must be positive")
    if "PCNB" in names:
        if not pcnb_column or pcnb_column in [*COLUMNS.values(), *KEY, "total_nt_qual"]:
            raise ValueError("Supply the distinct Step 04 PCNB header with --pcnb-column")
    elif pcnb_column is not None:
        raise ValueError("Exp1 does not use --pcnb-column")
    columns = {n: (pcnb_column if n == "PCNB" else COLUMNS[n]) for n in names}
    data = source.read_bytes()
    rows = read_counts(data, columns)
    totals = {n: sum(r[n] for r in rows.values()) for n in names}
    if not all(totals.values()):
        raise ValueError("A requested sample has zero reads. Check sample availability.")
    # Exp3 thresholds apply within each source before taking the union.
    def support(k):
        return max(rows[k][n] for n in left)
    a = {k for k in rows if support(k)}
    b = {k for k in rows if rows[k][right]}
    strong_a = {k for k in a if support(k) >= minimum}
    strong_b = {k for k in b if rows[k][right] >= minimum}
    prefix = f"Exp{experiment}_R4"
    label = "_or_".join(left)
    outputs = {}
    out.mkdir(parents=True, exist_ok=False)

    def write(stem, keys, primary, zero=None):
        path = out / f"{prefix}_{stem}_CDR3.csv"
        order = (*primary, *(n for n in names if n not in primary))
        pct_names = [n for n in order if n != zero]
        with path.open("w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(KEY + [n+"_reads" for n in order] +
                       [f"{n}_pct_of_{totals[n]}_reads" for n in pct_names])
            for k in sorted(keys, key=lambda k: (-max(rows[k][n] for n in primary), k)):
                w.writerow([*k, *(rows[k][n] for n in order),
                            *(f"{100*rows[k][n]/totals[n]:.6f}" for n in pct_names)])
        outputs[path.name] = dict(pairs=len(keys), sha256=digest(path.read_bytes()),
                                  reads={n: sum(rows[k][n] for k in keys) for n in names})

    write("shared", a & b, left)
    write(label+"_only", a-b, left)
    write(right+"_only", b-a, (right,))
    if minimum > 1:
        write(f"{label}_ge{minimum}_{right}_0", strong_a-b, left, right)
        write(f"{right}_ge{minimum}_{label}_0", strong_b-a, (right,),
              left[0] if len(left) == 1 else None)
    report = dict(experiment=experiment, columns=columns, A=left, B=right, reads=totals,
                  input_sha256=digest(data), script_sha256=digest(Path(__file__).read_bytes()),
                  python=platform.python_version(), baseline=compare(a, b), minimum=minimum,
                  threshold_per_source=compare(strong_a, strong_b), files=outputs)
    (out / "summary.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--experiment", type=int, choices=DESIGNS, required=True)
    parser.add_argument("--input", type=Path, required=True, help="Step 04 CDR3s.csv")
    parser.add_argument("--out", type=Path, required=True, help="New run directory")
    parser.add_argument("--min-reads", type=int, default=2)
    parser.add_argument("--pcnb-column", help="Literal Batch 1 BC09 R4 header for Exp2–4")
    args = parser.parse_args()
    try:
        report = export(args.input, args.out, args.experiment, args.min_reads, args.pcnb_column)
    except (ValueError, OSError, csv.Error) as exc:
        parser.error(str(exc))
    for filename, info in report["files"].items():
        print(f"{filename}: {info['pairs']} pairs, reads {info['reads']}")
    print(args.out / "summary.json")
