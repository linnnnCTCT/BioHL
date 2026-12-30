"""Unit tests with deterministic fixtures, no assay files."""

import random
import tempfile
import unittest
from pathlib import Path
import numpy as np
from scipy import stats

import data
import metrics
import observations as obs
import policy
import release
import verify
from bench import visible
from zero import score


def fixtures():
    rng = random.Random(952)
    return ["".join(rng.choices("ACGT", k=150)) for _ in range(90)]


class Study(unittest.TestCase):
    def test_complement(self):
        self.assertEqual(data.rc("GACTT"), "AAGTC")
        for s in fixtures()[:8]:
            self.assertEqual(data.rc(data.rc(s)), s)
            self.assertEqual(data.canonical(s), data.canonical(data.rc(s)))
            self.assertAlmostEqual(score(s), score(data.rc(s)), places=12)
        with self.assertRaises(ValueError):
            score("AN")

    def test_edit_and_local_links(self):
        a, b, c = fixtures()[:3]
        mutated = list(a)
        for k in range(4, 150, 10):
            mutated[k] = "C" if a[k] != "C" else "G"
        near = data.rc("".join(mutated))
        indel = a[5:] + a[:5]
        u, counts = data.connect([a, near, indel, b, c[:110] + data.rc(b[:40])])
        self.assertEqual(u.find(0), u.find(1))
        self.assertEqual(u.find(0), u.find(2))
        self.assertNotEqual(u.find(1), u.find(3))
        self.assertEqual(u.find(3), u.find(4))
        self.assertGreater(counts["edit_additional_unions"], 0)

    def test_kmer_totals(self):
        seqs = fixtures()
        for k, n in zip((2, 3, 4, 5), (10, 32, 136, 512)):
            x = obs.words(seqs, [k])
            self.assertEqual(x.shape, (90, n))
            np.testing.assert_equal(x.sum(axis=1), 151 - k)
            np.testing.assert_equal(x, obs.words([data.rc(s) for s in seqs], [k]))

    def test_one_at_a_time(self):
        s = fixtures()
        y = np.linspace(-1, 1, len(s))
        for name in ("table", "mechanics", "edge", "patch", "ranks", "lean"):
            fit, _ = policy.fit(name, s, y)
            z = policy.predict(name, fit, s)
            for i in [17, 50]:
                self.assertAlmostEqual(
                    z[i], policy.predict(name, fit, [data.rc(s[i])])[0], 10
                )

    def test_shared_ridge(self):
        s = fixtures()
        y = np.linspace(-1, 1, len(s))
        preds = [
            policy.predict(n, policy.fit(n, s, y)[0], s) for n in ["patch", "mlsame"]
        ]
        np.testing.assert_allclose(*preds, atol=1e-11)

    def test_ties_and_negative(self):
        x = np.array([0.0, 1.0, 1.0, 1.0, 2.0, 3.0])
        y = np.array([9.0, 1.0, 5.0, 5.0, 2.0, 3.0])
        self.assertEqual(verify.ranks(x), [1, 3, 3, 3, 5, 6])
        a = metrics.metrics(x, y)
        self.assertAlmostEqual(a["spearman"], stats.spearmanr(x, y).statistic)
        self.assertAlmostEqual(a["pearson"], stats.pearsonr(x, y).statistic)
        self.assertLess(verify.compare(verify.manual(x.tolist(), y.tolist()), a), 1e-12)
        self.assertAlmostEqual(metrics.metrics(x, -x)["spearman"], -1)

    def test_interval_and_pairing(self):
        y = np.arange(12, dtype=float)
        p = np.column_stack([y, -y, y])
        chrom = np.repeat([1, 2], 6)
        g = np.repeat(np.arange(6), 2)
        lock = dict(
            selections={"hl": "p"},
            contestants=["p", "reverse", "same"],
            bootstrap_seed=23,
            resamples=30,
        )
        out = release.report(y, p, chrom, g, lock)
        self.assertEqual(out["blocks"], 6)
        self.assertEqual(out["hl_minus"]["same"]["ci95"], [0.0, 0.0])
        self.assertAlmostEqual(out["hl_minus"]["reverse"]["ci95"][0], 2.0)
        with self.assertRaises(ValueError):
            release.blocks(chrom, g % 3)

    def test_latch(self):
        with tempfile.TemporaryDirectory() as temp:
            release.latch(Path(temp))
            with self.assertRaises(FileExistsError):
                release.latch(Path(temp))
        with self.assertRaises(ValueError):
            visible("test")


if __name__ == "__main__":
    unittest.main()
