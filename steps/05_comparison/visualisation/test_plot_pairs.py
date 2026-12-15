"""Small synthetic checks, no project data required."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from plot_pairs import distance, hill, rare, read_counts


class Tests(unittest.TestCase):
    def test_import(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "toy.csv"
            head = "VH_cdr3_aa,VL_cdr3_aa,a-1,b-2,total_nt_qual\n"
            valid = "A,C,1,2,3\nA,D,0,1,1\n"
            path.write_text(head + valid)
            cols = ["b-2", "a-1"]
            np.testing.assert_array_equal(read_counts(path, cols), [[2, 1], [1, 0]])
            for row in ["A,C,1,1,2", "D,C,1,1,3", "D,C,-1,2,1", "D,,1,1,2"]:
                path.write_text(head + valid + row)
                with self.assertRaises(ValueError):
                    read_counts(path, cols)

    def test_rarefaction(self):
        x = np.array([0, 2, 1, 1])
        np.testing.assert_allclose(rare(x, range(5)), [0, 1, 11/6, 2.5, 3])

    def test_hill(self):
        for q in (0, 1, 1.5, 2):
            self.assertAlmostEqual(hill(np.array([3, 0, 3, 3]), q), 3)
        self.assertAlmostEqual(hill(np.array([1, 1, 2]), 2), 8/3)

    def test_euler(self):
        self.assertGreater(distance(1, 1, 0), 2)
        self.assertAlmostEqual(distance(1, 2, np.pi), 1)
        self.assertAlmostEqual(distance(2, 2, 8*np.pi/3 - 2*np.sqrt(3)), 2)


if __name__ == "__main__":
    unittest.main()
