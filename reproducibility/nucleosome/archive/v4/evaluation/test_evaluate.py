"""Synthetic checks only. No rule or study labels are loaded."""
from contextlib import redirect_stdout
import io
import json
import math
from pathlib import Path
import tempfile
from unittest.mock import patch
import random
import unittest

from scipy.stats import pearsonr, spearmanr

import evaluate as ev


class EvaluationChecks(unittest.TestCase):
    def test_midrank(self):
        self.assertEqual(ev.ranks([9., 1., 9., 2., 2.]), [4.5, 1, 4.5, 2.5, 2.5])

    def test_scipy_oracle(self):
        rng = random.Random(13622)
        a = [rng.randrange(12) for _ in range(170)]
        b = [rng.randrange(32) for _ in a]
        seqs = ["".join(rng.choices("ACGT", k=12)) for _ in a]
        m = ev.metrics(seqs, a, b)
        self.assertAlmostEqual(m["spearman"], spearmanr(a, b).statistic, places=13)
        self.assertAlmostEqual(m["pearson"], pearsonr(a, b).statistic, places=13)
        self.assertAlmostEqual(m["rmse_raw"], math.dist(a, b)/len(a)**.5, places=13)

    def test_matched(self):
        s = ["AAAC", "TGTT", "AATG", "GGGG"]
        y, p = [3., 2., 2., 5.], [2., 2., 1., 3.]
        self.assertEqual(ev.matched(s, y, p, True),
                         dict(sequences=2, pairs=1, score_ties=1, outcome_ties=0,
                              concordance=.5))
        self.assertEqual(ev.matched(s, y, p, False),
                         dict(sequences=3, pairs=2, score_ties=1, outcome_ties=1,
                              concordance=.75))
        self.assertIsNone(ev.matched(s, [1.]*4, p, True)["concordance"])

    def test_invalid(self):
        for p in ([1.], [1., 1.], [1., math.nan], [-math.inf, 1.]):
            with self.assertRaises(ValueError):
                ev.metrics(["AAA", "AAC"], [1., 2.], p)

    def test_worker(self):
        # Stub constant only checks isolated transport. It cannot pass metrics().
        self.assertEqual(ev.predict(b"def score(s): return 0.0", ["ACGT", "AAAA"]), [0., 0.])


    def test_cli_outputs(self):
        # All four rows and the prediction vector are synthetic fixtures.
        fixture = (["w", "x", "y", "z"], ["AAAC", "TGTT", "AATG", "GGGG"], [3., 2., 2., 5.])
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / "stub.py"
            source.write_bytes(b"# placeholder")
            out = Path(tmp) / "residuals.tsv"
            args = ["evaluate.py", str(source), "--residuals", str(out)]
            with (patch("sys.argv", args), patch.object(ev, "load_dev", return_value=fixture),
                  patch.object(ev, "predict", return_value=[2., 2., 1., 3.]),
                  redirect_stdout(io.StringIO()) as log):
                ev.main()
                self.assertRaises(FileExistsError, ev.main)
            result = json.loads(log.getvalue())
            self.assertEqual(result["n"], 4)
            self.assertEqual(result["same_gc"]["concordance"], .75)
            self.assertEqual(len(out.read_text().splitlines()), 5)
            self.assertEqual(out.read_text().splitlines()[1].split(chr(9))[-2:], ["-1.0", "-0.5"])


if __name__ == "__main__":
    unittest.main()
