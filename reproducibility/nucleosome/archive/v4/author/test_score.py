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
    circumference = 146*.34/1.65
    sine = -2.3/circumference
    theta = math.tau*1.65/146*math.sqrt(1-sine*sine)
    omega = math.tau/10.5 - math.tau*.34*sine/circumference
    for i in range(146):
        angle = omega * (i - 72.5)
        c, s = -math.cos(angle), math.sin(angle)
        if i == 0 or c * blocks[-1][-1][0] < 0:
            blocks.append([])
        kr, kt = stiffness, 2 * stiffness
        if core is not None:
            pair = core[i : i + 2]
            clamped = i > 0 and i < 145 and set(core[i-1:i+3:3]) <= set("CG")
            if pair in ("CA", "CG", "TG") or pair == "TA" and clamped:
                kr -= stiffness / 2
            collisions = ("GC",) if c > 0 else ("TT", "AA")
            if pair in collisions:
                kr += stiffness / 2
            if core[max(0, i - 1) : i + 3] in ("AAAA", "AAAT", "AATT", "ATTT", "TTTT"):
                kr = 2 * stiffness
                kt += 2 * stiffness
        blocks[-1].append((c, s, kr, kt))

    work = 0.0
    start = 0
    for block in blocks:
        if core and block[0][0] < 0:
            pos = min(b[0] for b in block)
            group = [start+j for j,b in enumerate(block) if abs(pos-b[0])<1e-13]
            for j in group:
                if set(core[j:j+2]) <= set("CG"):
                    x,y = [(math.pi/6 if b == "G" else -math.pi/6)
                           for b in core[j:j+2]]
                    delta = math.tau/10.5+y-x
                    distance2 = .34**2+2*.60**2*(1-math.cos(delta))
                    r = math.sqrt(.09+distance2/4)
                    work -= max(0.,.7*(math.exp(-r)/r-math.exp(-.6)/.6))/len(group)
        start += len(block)
        target = theta*len(block)

        def bending(moment):
            inward = cost = 0.0
            for c, s, kr, kt in block:
                roll = moment * c / kr
                tilt = moment * s / kt
                if c > 0 and math.isclose(kr,1.5*stiffness):
                    kr = stiffness
                    roll = moment*c/kr
                    if roll > 0.1:
                        roll = (roll+0.05)/1.5
                        cost += stiffness*(roll-0.1)**2/4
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


def fixed(core):
    return model._work(model._flex(core), model._PHASES[0])


class MechanicalPredictions(unittest.TestCase):
    def test_minor_groove_amine(self):
        seq = cycle("CA")
        central = substitute(seq, "G", 73)
        displaced = substitute(seq, "G", 79)
        self.assertGreaterEqual(fixed(central)+1e-12, fixed(displaced))
        self.assertGreater(fixed(central),fixed(seq))

    def test_major_groove_methyl(self):
        seq = cycle("TC")
        self.assertLess(fixed(substitute(seq, "T", 73)), fixed(substitute(seq, "T", 79)))
        self.assertEqual(fixed(substitute(seq, "T", 79)), 0.0)

    def test_hinge_projection(self):
        seq = cycle("TC")
        center = fixed(substitute(seq, "G", 73))
        side = fixed(substitute(seq, "G", 75))
        self.assertGreater(center, side)
        self.assertGreater(side, fixed(seq))

    def test_cooperative_water(self):
        seq = cycle("TC")
        together = fixed(substitute(seq, "T", 77, 79))
        apart = fixed(substitute(seq, "T", 77, 89))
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
                self.assertAlmostEqual(fixed(core), reference - direct_work(core), places=10)


    def test_opposite_walls_loaded(self):
        def roll(s):
            return model._compliance("C"+s+"C", 1, True, 1., 0.)
        self.assertEqual(roll("GG"), roll("AG"))
        self.assertEqual(roll("GG"), roll("CC"))
        self.assertLess(roll("GC"), roll("GG"))

    def test_intact_hinge(self):
        def roll(s):
            return model._compliance("C"+s+"T", 1, True, 1., 0.)
        self.assertEqual(roll("TA"), roll("AT"))
        self.assertGreater(roll("CA"), roll("TA"))
        self.assertEqual(roll("CA"), roll("TG"))

    def test_two_arm_average(self):
        seq = cycle("TACGCTAAGT")
        flex = model._flex(seq)
        z = z0 = 0.
        for i,left in enumerate(model._PHASES):
            for j,right in enumerate(model._PHASES):
                torsion = -75/(146*.34)*math.remainder((i-j)*math.tau/10,math.tau)**2
                for start in (0,10):
                    for stop in (136,146):
                        a = model._work(flex,model._clip(left,start,73))
                        b = model._work(flex,model._clip(right,73,stop))
                        z += math.exp(a+b+torsion)
                        z0 += math.exp(torsion)
        self.assertAlmostEqual(score(seq),math.log(z/z0))

    def test_preformed_groove(self):
        def flex(s):
            return model._compliance(s,1,False,1.,0.)
        self.assertEqual(flex("AAAA"),flex("AATT"))
        self.assertLess(flex("CAAC"),flex("CATC"))

    def test_flanges(self):
        def flex(s,r=1,t=0):
            return model._compliance(s,1,True,r,t)
        self.assertGreater(flex("CTAG"),flex("CTAT"))
        self.assertEqual(flex("ATAG"),flex("CTAT"))
        self.assertEqual(flex("CTAG",0,1),flex("CTAT",0,1))

    def test_n2_stagger_loaded(self):
        def roll(pair, minor=True):
            return model._compliance("C"+pair+"C",1,minor,1.,0.)
        self.assertEqual(roll("CG"), roll("CA"))
        self.assertLess(roll("GC"), roll("GG"))
        self.assertEqual(roll("GC",False),roll("GG",False))

    def test_close_gap(self):
        k,g = model._K, model._GAP
        for r in (0.5*g,g,g*1.5):
            work = model._contact_work(r,1/k,[(k*g,1.,1/k)])
            expected = k*r*r/2+k*max(0.,r-g)**2/4
            self.assertAlmostEqual(work,expected,places=12)
        eps = 1e-7
        def f(x):
            return model._contact_work(x,1/k,[(k*g,1.,1/k)])
        self.assertAlmostEqual((f(g+eps)-f(g))/eps,(f(g)-f(g-eps))/eps,places=4)

    def test_peeling(self):
        g = model._PHASES[0]
        leaf = substitute(cycle("TC"),"T",1)
        f = model._flex(leaf)
        self.assertLess(model._work(f,g),0.)
        self.assertEqual(model._work(f,model._clip(g,10,146)),0.)
        for core in (leaf,cycle("TCAAATGC"),cycle("TC")):
            f = model._flex(core)
            for g,p in zip(model._PHASES,model._STATES):
                x = [model._work(f,model._clip(g,a,b)) for a in (0,10) for b in (136,146)]
                self.assertAlmostEqual(model._breathe(f,p),model._log_mean_exp(x))

    def test_bidentate(self):
        b = cycle("AT")
        central,side = substitute(b,"G",73,74),substitute(b,"G",75,76)
        self.assertEqual(sorted(central),sorted(side))
        self.assertAlmostEqual(fixed(central),model._binding("GG")/2)
        self.assertEqual(fixed(side),0.)

    def test_both_walls(self):
        contact = model._binding
        self.assertGreater(contact("GC"),contact("GG"))
        self.assertGreater(contact("GG"),contact("CG"))
        self.assertEqual(contact("CC"),contact("GG"))
        self.assertEqual(contact("GA"),0.)

    def test_twist(self):
        a = [1.] + [0.]*9
        b = a[5:]+a[:5]
        self.assertGreater(model._couple(a,a),model._couple(a,b))
        self.assertAlmostEqual(model._couple(a,a),model._couple(b,b))
        self.assertEqual(model._couple([0.]*10,[0.]*10),0.)

    def test_helical_frame(self):
        self.assertLess(model._WRAP,math.tau*1.65/146)
        self.assertGreater(model._TWIST,math.tau/10.5)
        def tangent(s):
            a = s/model._ARC
            return [-model._RADIUS*math.sin(a)/model._ARC,
                    model._RADIUS*math.cos(a)/model._ARC,model._AXIAL/model._ARC]
        eps = 1e-5
        k = math.dist(tangent(eps),tangent(-eps))/(2*eps)
        self.assertAlmostEqual(.34*k,model._WRAP,places=10)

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
                self.assertTrue(-1.5 * reference <= value <= 0.5 * reference + 15*model._GAIN)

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
