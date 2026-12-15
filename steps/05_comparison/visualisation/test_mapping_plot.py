"""Synthetic local input tests for optional Figure 6."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

from plot_pairs import mapping_data, partitions


class TestMapping(unittest.TestCase):
    def test_from_directory(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            table = root / "cdr3_summary.tsv"
            table.write_text("variants_union\tvariants_shared\treads_A\treads_B\n"
                             "1\t1\t1\t1\n2\t1\t3\t2\n3\t0\t2\t2\n1\t0\t0\t1\n")
            info = dict(samples=["A", "B"], input_sha256={"CDR3s.csv": "demo"},
                        output_sha256={table.name: hashlib.sha256(table.read_bytes()).hexdigest()},
                        alignments_with_multiple_cdr3=0,
                        paired_alignment=dict(union=7, shared=2, shared_reads=[3, 2]))
            (root/"summary.json").write_text(json.dumps(info))
            data = mapping_data(root, ["A", "B"], "demo")
            self.assertEqual(data["bins"][:3], [2, 1, 1])
            self.assertEqual(data["groups"]["none"], [1, 2, 2])
            stats = dict(union=4, shared=3, shared_reads=[6, 5], totals=[6, 6])
            self.assertEqual(partitions(data, stats).tolist(), [[3, 3, 0], [2, 3, 1]])
            with self.assertRaises(ValueError):
                mapping_data(root, ["B", "A"], "demo")
            table.write_text("changed")
            with self.assertRaises(ValueError):
                mapping_data(root, ["A", "B"], "demo")

    def test_reject_inconsistent_totals(self):
        data = dict(groups=dict(all=[1, 1, 1], partial=[0]*3, none=[0]*3))
        with self.assertRaisesRegex(ValueError, "totals"):
            partitions(data, dict(shared=2, shared_reads=[1, 1]))
