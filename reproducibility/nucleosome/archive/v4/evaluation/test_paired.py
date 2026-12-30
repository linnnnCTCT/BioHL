"""Synthetic audit of resampling, group multiplicities, rank ties and transfer mapping."""
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from scipy.stats import spearmanr

from freeze_predictions import aggregate, write_new
from paired_results import (ci, draw_blocks, draw_chrom, pair_credit, rank_stats,
                            schnepf_groups, weighted_concordance)


class PairedTests(unittest.TestCase):
    def test_rerank_including_ties(self):
        z = np.array([[1, 2, 3], [2, 2, 5], [1, 7, 0], [2, 6, 8], [5, 1, 2]])
        for sample in [z, z[[1, 2, 2, 2, 3, 0]]]:
            a, b = [spearmanr(sample[:, 0], sample[:, j]).statistic for j in (1, 2)]
            np.testing.assert_allclose(rank_stats(sample), [a, b, b-a], atol=1e-14)

    def test_degenerate(self):
        self.assertEqual(ci(np.array([np.nan, .2, .2])), dict(lo=.2, hi=.2, invalid=1))
        self.assertEqual(ci(np.array([np.nan])), dict(lo=None, hi=None, invalid=1))

    def test_units(self):
        c = np.array([1, 1, 1, 2, 2, 2, 2])
        g = np.array([4, 4, 5, 8, 8, 8, 7])
        self.assertEqual(len(list(draw_chrom(c))), 4)
        for rows in draw_blocks(c, g, 40):
            n = np.bincount(rows, minlength=len(c))
            self.assertEqual(n[0], n[1])
            self.assertEqual(n[0]+n[2], 2)
            self.assertEqual(n[3], n[4])
            self.assertEqual(n[3], n[5])
            self.assertEqual(n[3]+n[6], 2)

    def test_unordered_pairs(self):
        s = ["AAAC", "TGTT", "AATG", "ACAA", "TTGT"]
        z = np.array([[1, 2, 3], [2, 2, 5], [1, 7, 0], [2, 6, 8], [5, 1, 2]])
        g = np.array([0, 0, 1, 2, 2])
        w = np.array([[1, 1, 1], [2, 0, 1], [0, 1, 2], [3, 0, 0]], dtype=float)
        for strict in (True, False):
            i, j, credit, _ = pair_credit(s, z, strict)
            weighted = weighted_concordance(i, j, credit, g, w)
            for row, got in zip(w, weighted):
                expanded = np.repeat(np.arange(len(g)), row[g].astype(int))
                _, _, full, _ = pair_credit([s[k] for k in expanded], z[expanded], strict)
                a, b = full.mean(axis=0)
                np.testing.assert_allclose(got, [a, b, b-a], atol=1e-14)

    def test_40mer_bridge(self):
        seqs = ["A"*40, "G"*40, "T"*40+"C"*40, "AT"*25]
        self.assertEqual(schnepf_groups(seqs).tolist(), [0, 0, 0, 3])

    def test_stable_window_scaling(self):
        self.assertEqual(aggregate([5.]), 5.)
        self.assertEqual(aggregate([1000.]*20), 1000.)
        self.assertAlmostEqual(aggregate([.25, .5, 1.]), np.log(np.exp([.25, .5, 1.]).mean()))
        self.assertAlmostEqual(aggregate([.25, .5, 1.]), aggregate([.25, .5, 1.]*3))

    def test_exclusive(self):
        with TemporaryDirectory() as tmp:
            latch = Path(tmp)/"open"
            write_new(latch, b"first")
            self.assertRaises(FileExistsError, write_new, latch, b"second")
            self.assertEqual(latch.read_bytes(), b"first")


if __name__ == "__main__":
    unittest.main()
