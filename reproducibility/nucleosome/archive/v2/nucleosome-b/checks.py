"""Data boundary and frozen prediction tests. No other evaluation partitions."""

import json
import unittest
from pathlib import Path

import numpy as np
from prepare import rc
from metrics import load, folds
from freeze import audit
from submission import fit, predict


class Checks(unittest.TestCase):
    def test_access(self):
        for tag in ("test", "unknown", "../train"):
            with self.assertRaises(ValueError):
                load(tag)
        x, _, c, g = load("train")
        v, _, cc, gg = load("dev")
        self.assertEqual((x.shape, v.shape), ((8347, 150), (1849, 150)))
        self.assertTrue(set(c).isdisjoint(cc) and set(g).isdisjoint(gg))
        flags = list(folds(c, g))
        self.assertTrue((np.array(flags).sum(0) == 1).all())
        for flag in flags:
            self.assertTrue(set(g[flag]).isdisjoint(g[~flag]))
            self.assertTrue(set(c[flag]).isdisjoint(c[~flag]))

    def test_history(self):
        decision = json.loads(Path("freeze.json").read_text())
        self.assertEqual(audit(), decision)
        self.assertEqual(decision["candidate"], "30b")

    def test_api(self):
        m = fit()
        # Artificial strings only. Test orientation, order, ties and batch invariance.
        a = "ACATG" * 30
        b = "AACCGT" * 25
        p = predict(m, [a, b, rc(a), a])
        self.assertTrue(np.isfinite(p).all())
        np.testing.assert_allclose(
            p[[0, 0, 1]], predict(m, [rc(a), a, rc(b)]), atol=1e-10
        )
        np.testing.assert_allclose(p[[2, 3]], predict(m, [a])[0], atol=1e-10)
        self.assertEqual(predict(m, []).size, 0)
        for bad in ([a + "T", b[1:]], ["A" * 149 + "N"], [None]):
            with self.assertRaises(ValueError):
                predict(m, bad)


if __name__ == "__main__":
    unittest.main()
