import csv
from pathlib import Path
import tempfile
import unittest

from map_cdr3_vhvl import ALIGN, CDR, INPUTS, TOTAL, run


class MappingTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.out = self.root / "output"
        self.samples = ("A-1", "B-2")
        self.table(0, CDR + ALIGN, [
            ("NA", "V", "QNA", "AV", 2, 0),
            ("NA", "V", "QNA", "AV", 1, 1),
            ("NA", "V", "QNA-", "AV", 0, 2),
            ("F", "L", "AF", "TL", 1, 0),
            ("F", "L", "EF", "TL", 0, 3),
            ("T", "S", "GT", "RS", 2, 0),
            ("G", "S", "GT", "RS", 0, 1)])
        self.table(1, CDR, [("NA", "V", 3, 3), ("F", "L", 1, 3),
                            ("T", "S", 2, 0), ("G", "S", 0, 1)])
        self.table(2, ALIGN, [("QNA", "AV", 3, 1), ("QNA-", "AV", 0, 2),
                              ("AF", "TL", 1, 0), ("EF", "TL", 0, 3), ("GT", "RS", 2, 1)])

    def table(self, index, fields, rows):
        with (self.root/INPUTS[index]).open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(fields+self.samples+(TOTAL,))
            for row in rows:
                w.writerow((*row, sum(row[-2:])))

    def test_mapping(self):
        r = run(self.root, self.samples, self.out)
        self.assertEqual(r["shared_cdr3_with_common_alignment"], 1)
        self.assertEqual(r["shared_cdr3_without_common_alignment"], 1)
        self.assertEqual(r["alignments_with_multiple_cdr3"], 1)
        self.assertEqual(r["shared_alignments_without_common_cdr3"], 1)
        self.assertEqual(r["joint_keys"]["shared_reads"], [3, 1])
        self.assertEqual(r["paired_alignment"]["shared"], 2)
        with (self.out/"shared_cdr3.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[1]["variants_union"], "2")
        with self.assertRaises(FileExistsError):
            run(self.root, self.samples, self.out)

    def test_mismatch(self):
        self.table(1, CDR, [("NA", "V", 2, 4)])
        with self.assertRaisesRegex(ValueError, "disagree"):
            run(self.root, self.samples, self.out)
        self.assertFalse(self.out.exists())

    def test_bad_sequence(self):
        self.table(0, CDR + ALIGN, [("F", "", "AV", "TL", 2, 3)])
        with self.assertRaisesRegex(ValueError, "missing sequence"):
            run(self.root, self.samples, self.out)

    def test_duplicate_reference(self):
        self.table(2, ALIGN, [("AF", "TL", 1, 0)] * 2)
        with self.assertRaisesRegex(ValueError, "duplicate key"):
            run(self.root, self.samples, self.out)


if __name__ == "__main__":
    unittest.main()
