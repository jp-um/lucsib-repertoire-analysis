import csv
import tempfile
import unittest
from pathlib import Path

from export_pairs import COLUMNS, KEY, export


class ExportTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.src = self.root / "CDR3s.csv"
        self.header = KEY + [COLUMNS["huAEC"], "PCNB-test", COLUMNS["H460"], "total_nt_qual"]
        self.rows = [["A","A",0,0,3,3], ["A","B",1,0,2,3], ["B","A",2,3,0,5],
                     ["C","C",0,1,1,2], ["D","D",0,2,0,2], ["E","E",4,0,0,4]]
        self.save()

    def save(self):
        with self.src.open("w", newline="") as f:
            csv.writer(f).writerows([self.header] + self.rows)

    def run_exp(self, n, minimum=2):
        self.out = self.root / str(n)
        return export(self.src, self.out, n, minimum, "PCNB-test" if n != 1 else None)

    def table(self, pattern):
        with next(self.out.glob(pattern)).open(newline="") as f:
            return list(csv.DictReader(f))

    def test_strict_absence(self):
        r = self.run_exp(1)
        self.assertEqual(r["threshold_per_source"]["A_only"], 2)
        strict = self.table("*H460_ge2_huAEC_0*")
        self.assertEqual(len(strict), 1)
        self.assertEqual(strict[0]["H460_pct_of_6_reads"], "50.000000")
        self.assertEqual(r["baseline"]["union"], 5)
        self.assertEqual(self.table("*shared*")[0]["VL_cdr3_aa"], "B")

    def test_designs_and_reconstruction(self):
        for n, counts in enumerate([(2,1,2),(2,1,2),(3,2,1),(2,1,2)], 1):
            r = self.run_exp(n)
            sets = [{tuple(row[k] for k in KEY) for row in self.table(pattern)}
                    for pattern in ["*"+("_or_".join(r["A"]))+"_only_*",
                                    "*shared*", "*"+r["B"]+"_only_*"]]
            self.assertEqual(tuple(map(len, sets)), counts)
            self.assertEqual(len(set.union(*sets)), sum(counts))
            self.assertEqual(r["baseline"]["A"], len(sets[0] | sets[1]))
            self.assertEqual(r["baseline"]["B"], len(sets[1] | sets[2]))
        self.assertEqual(self.table("*huAEC_ge2_PCNB_0*")[0]["VH_cdr3_aa"], "E")

    def test_union_before_and_after_threshold(self):
        self.run_exp(3)
        rows = self.table("*H460_or_PCNB_only*")
        self.assertEqual([(r["H460_reads"],r["PCNB_reads"]) for r in rows],
                         [("3","0"),("0","2"),("1","1")])
        self.assertEqual(len(self.table("*H460_or_PCNB_ge2*")), 2)
        self.assertEqual(len(self.table("*huAEC_ge2*")), 1)

    def test_undefined_ratios(self):
        r = self.run_exp(1, 100)
        self.assertIsNone(r["threshold_per_source"]["jaccard"])
        self.assertEqual(self.table("*H460_ge100*"), [])

    def test_bad_input(self):
        for bad in [self.rows[0], ["F","G",1,0,0,9], ["F","G",1,0,-1,0],
                    ["","G",1,0,0,1], ["F","G",1,0,"1.5",2]]:
            self.rows.append(bad)
            self.save()
            with self.assertRaises(ValueError):
                self.run_exp(1)
            self.rows.pop()

    def test_missing_or_reused_column(self):
        for name in [None, "missing", COLUMNS["H460"]]:
            with self.assertRaises(ValueError):
                export(self.src, self.root / "bad", 2, 2, name)

    def test_no_overwrite(self):
        self.run_exp(1, 1)
        self.assertEqual(len(list(self.out.glob("*.csv"))), 3)
        with self.assertRaises(FileExistsError):
            self.run_exp(1)


if __name__ == "__main__":
    unittest.main()
