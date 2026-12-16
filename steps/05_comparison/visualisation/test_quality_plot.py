"""Aggregate checks for the optional quality page."""
import unittest
import numpy as np
from plot_pairs import validate_quality


class TestQC(unittest.TestCase):
    def setUp(self):
        self.x = np.array([[1, 0], [2, 1], [0, 3]])
        self.m = dict(columns=["A","B"], input_sha256="fixture",
                      aligned_pairs=5, aligned_shared=1)
        self.q = dict(columns=["A","B"], input_sha256="fixture",
                      minimum_reads=[1], eligible_pairs=[[2],[2]],
                      rho=[[1],[1]], variants=[[3],[3]], singletons=[[3],[2]],
                      records=[3,4], complete=[2,4], productive=[3,4],
                      both=[2,4], incomplete_vh=[1,0], incomplete_vl=[0,0],
                      inconsistent_start_vh=[1,0], incomplete_and_inconsistent_vh=[1,0],
                      vh_under_100=[1,0], vh_under_70=[0,0])
        self.q["pooled"] = {k:sum(v) for k,v in self.q.items()
                            if isinstance(v, list) and isinstance(v[0],int)}
        self.q["pooled"]["variants"] = 5

    def test_consistent(self):
        validate_quality(self.q, self.x, self.m)

    def test_wrong_depth(self):
        self.q["eligible_pairs"][0][0] = 3
        with self.assertRaises(ValueError):
            validate_quality(self.q, self.x, self.m)

    def test_invalid_flags(self):
        self.q["both"][0] = 3
        self.q["pooled"]["both"] = 7
        with self.assertRaises(ValueError):
            validate_quality(self.q, self.x, self.m)
