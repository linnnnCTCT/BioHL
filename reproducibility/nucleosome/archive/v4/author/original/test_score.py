"""Analytic checks and synthetic thought experiments only. No measurement data."""

import math
import subprocess
import sys
import unittest
from pathlib import Path

import score as model
from score import score


def cycle(pattern, length=147):
    return (pattern * length)[:length]


def substitute(background, base, *positions):
    letters = list(background)
    for i in positions:
        letters[i] = base
    return "".join(letters)


def reverse_complement(seq):
    complement = dict(A="T", T="A", C="G", G="C")
    return "".join(complement[b] for b in reversed(seq))


def direct_work(core=None):
    """Independent check using sign boundaries and a numerical moment balance."""
    blocks = []
    stiffness = 3 * 50 / (4 * 0.34)
    for i in range(146):
        angle = 2 * math.pi * (i - 72.5) / (146 / 14)
        c, s = -math.cos(angle), math.sin(angle)
        if i == 0 or c * blocks[-1][-1][0] < 0:
            blocks.append([])
        kr, kt = stiffness, 2 * stiffness
        if core is not None:
            pair = core[i : i + 2]
            if pair in ("CA", "CG", "TA", "TG"):
                kr -= stiffness / 2
            collisions = ("GG", "CC", "GC", "CG") if c > 0 else ("TT", "AA")
            if pair in collisions:
                kr += stiffness / 2
            if core[max(0, i - 1) : i + 3] in ("AAAA", "AAAT", "AATT", "ATTT", "TTTT"):
                kr += stiffness
                kt += 2 * stiffness
        blocks[-1].append((c, s, kr, kt))

    work = 0.0
    for block in blocks:
        target = 2 * math.pi * 1.65 * len(block) / 146

        def bending(moment):
            inward = cost = 0.0
            for c, s, kr, kt in block:
                roll = moment * c / kr
                tilt = moment * s / kt
                inward += c * roll + s * tilt
                cost += (kr * roll**2 + kt * tilt**2) / 2
            return inward, cost

        lo, hi = 0.0, 1.0
        while bending(hi)[0] < target:
            hi *= 2
        for _ in range(60):
            mid = (hi + lo) / 2
            if bending(mid)[0] < target:
                lo = mid
            else:
                hi = mid
        work += bending(hi)[1]
    return work


class MechanicalPredictions(unittest.TestCase):
    def test_minor_groove_amine(self):
        seq = cycle("CA")
        central = substitute(seq, "G", 73)
        displaced = substitute(seq, "G", 79)
        self.assertGreater(score(central), score(displaced))
        self.assertAlmostEqual(score(central), score(seq), places=12)

    def test_major_groove_methyl(self):
        seq = cycle("TC")
        self.assertLess(score(substitute(seq, "T", 73)), score(substitute(seq, "T", 79)))
        self.assertEqual(score(substitute(seq, "T", 79)), 0.0)

    def test_hinge_projection(self):
        seq = cycle("TC")
        center = score(substitute(seq, "A", 73))
        side = score(substitute(seq, "A", 75))
        self.assertGreater(center, side)
        self.assertGreater(side, score(seq))

    def test_cooperative_water(self):
        seq = cycle("TC")
        together = score(substitute(seq, "T", 77, 79))
        apart = score(substitute(seq, "T", 77, 89))
        self.assertLess(together, apart)
        self.assertEqual(apart, 0.0)

    def test_water_needs_both_flanks_and_no_ta(self):
        self.assertFalse(model._hydrated("A" * 147, 0))
        self.assertFalse(model._hydrated("T" * 147, 145))
        self.assertTrue(model._hydrated(cycle("AATT"), 1))
        self.assertFalse(model._hydrated(cycle("ATAT"), 1))

    def test_work_from_independent_moment_balance(self):
        reference = direct_work()
        for motif in ("TC", "A", "CG", "TA", "TGGCAATTCTAG", "TTTCCGCAAAATAT"):
            core = cycle(motif)
            with self.subTest(motif=motif):
                self.assertAlmostEqual(score(core), reference - direct_work(core), places=10)


class ScoreContract(unittest.TestCase):
    def test_reference_and_single_window(self):
        for length in (147, 150):
            self.assertEqual(score(cycle("TC", length)), 0.0)
        core = cycle("TACGCAAATT")
        self.assertAlmostEqual(score(core), model._window_score(core), places=12)

    def test_four_registers_in_weight_space(self):
        seq = cycle("CATTTTGCCTAAAGC", 150)
        values = [score(seq[k : k + 147]) for k in range(4)]
        self.assertLess(min(values), max(values))
        self.assertAlmostEqual(score(seq), math.log(sum(map(math.exp, values)) / 4), places=12)
        self.assertLess(score(seq), max(values))
        self.assertGreater(score(seq), min(values))

    def test_reverse_complement_before_and_after_canonicalization(self):
        for length in (147, 150):
            for motif in ("GAACCCTATTT", "TTTCCCCAGATG", "ATAGGCCAATT", "GT", "AC"):
                seq = cycle(motif, length)
                rc = reverse_complement(seq)
                self.assertEqual(score(seq), score(rc))
                if length == 147:
                    self.assertAlmostEqual(
                        model._window_score(seq), model._window_score(rc), places=12
                    )

    def test_finite_and_within_elastic_bounds(self):
        reference = direct_work()
        for length in (147, 150):
            for motif in ("A", "T", "C", "G", "AT", "CG", "AGCT", "TAAGTTTTGCCA"):
                value = score(cycle(motif, length))
                self.assertIsInstance(value, float)
                self.assertTrue(math.isfinite(value))
                self.assertTrue(-1.5 * reference <= value <= 0.5 * reference)

    def test_invalid_input(self):
        for seq in (None, 0, b"A" * 147, ["C"] * 150):
            with self.assertRaises(TypeError):
                score(seq)
        for n in (0, 1, 146, 148, 149, 151):
            with self.assertRaises(ValueError):
                score("T" * n)
        for suffix in ("N", "a", " ", "\n", "U", "-"):
            with self.assertRaises(ValueError):
                score("G" * 149 + suffix)

    def test_command_line(self):
        command = [sys.executable, "-B", str(Path(model.__file__).resolve())]
        for length in (147, 150):
            seq = cycle("TAAACGTTG", length)
            result = subprocess.run(command + [seq], capture_output=True, text=True, check=True)
            self.assertEqual(result.stdout, str(score(seq)) + "\n")
            self.assertEqual(result.stderr, "")
        error = subprocess.run(command + ["A" * 148], capture_output=True, text=True)
        self.assertEqual(error.returncode, 2)
        self.assertEqual(error.stdout, "")
        self.assertIn("147 or 150", error.stderr)


if __name__ == "__main__":
    unittest.main()
