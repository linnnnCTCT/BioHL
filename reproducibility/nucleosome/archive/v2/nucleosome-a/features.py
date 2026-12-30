"""Sequence-local descriptors. Each block must preserve the reverse-complement orbit."""

from functools import cached_property, lru_cache
import numpy as np


def cols(*xs):
    return np.column_stack(xs).astype(float, copy=False)


def slide(x, w):
    s = np.pad(np.cumsum(x, axis=1), ((0, 0), (1, 0)))
    return s[:, w:] - s[:, :-w]


@lru_cache(None)
def rc_lookup(k):
    numbers = np.arange(4**k)
    v = numbers.copy()
    rc = np.zeros_like(v)
    for _ in range(k):
        rc = rc * 4 + 3 - v % 4
        v //= 4
    _, ids = np.unique(np.minimum(numbers, rc), return_inverse=True)
    return ids.astype(np.int32), len(_)


def count_hist(code, n, weights=None):
    addresses = np.arange(code.shape[0])[:, None] * n + code
    wt = (
        None
        if weights is None
        else np.broadcast_to(weights, code.shape).astype(float).ravel()
    )
    return (
        np.bincount(addresses.ravel(), weights=wt, minlength=code.shape[0] * n)
        .reshape(-1, n)
        .astype(float)
    )


def moments(x):
    return cols(x.min(1), x.max(1), x.std(1))


class DNA:
    def __init__(self, seqs):
        if not len(seqs) or any(len(s) != 150 for s in seqs):
            raise ValueError("Expect 150 nt")
        lut = np.full(256, -1, dtype="i")
        lut[list(b"ACGT")] = np.arange(4)
        self.x = lut[np.frombuffer("".join(seqs).encode("ascii"), dtype="u1")].reshape(
            -1, 150
        )
        if self.x.min() < 0:
            raise ValueError("Unambiguous DNA required")
        self.gc = ((self.x == 1) | (self.x == 2)).astype(float)
        self.g = self.gc.mean(1)
        self.memo = {}

    def code(self, k):
        if k not in self.memo:
            x = self.x
            seq = x[:, : 151 - k].copy()
            for i in range(1, k):
                seq = 4 * seq + x[:, i : i + 151 - k]
            self.memo[k] = seq
        return self.memo[k]

    def word(self, k, weights=None):
        lut, size = rc_lookup(k)
        return count_hist(lut[self.code(k)], size, weights)

    @cached_property
    def runs(self):
        # Count maximal, uninterrupted A or T strings once at their actual length.
        change = self.x[:, 1:] != self.x[:, :-1]
        row, left = np.where(np.pad(change, ((0, 0), (1, 0)), constant_values=True))
        right = np.where(np.pad(change, ((0, 0), (0, 1)), constant_values=True))[1] + 1
        use = self.gc[row, left] == 0
        return row[use], left[use], right[use]

    @cached_property
    def tract(self):
        row, a, b = self.runs
        length = b - a
        mx = np.zeros(len(self.x))
        np.maximum.at(mx, row, length)

        def total(z):
            return np.bincount(row, weights=z, minlength=len(self.x))

        return cols(
            mx,
            total((length - 3).clip(0, 5)),
            total(length >= 4),
            total(length >= 7),
            total(np.maximum(length - 3, 0) ** 2),
        )

    @cached_property
    def wwss(self):
        return 1 - self.gc[:, 1:] - self.gc[:, :-1]

    @cached_property
    def shape(self):
        return cols(
            self.g,
            (self.g - 0.4) ** 2,
            np.minimum(self.tract[:, 0], 10),
            self.tract[:, 1:4],
            *[moments(slide(self.gc, w)) for w in (8, 24, 60)],
            *[self.gc[:, w:-w].mean(1) - self.g for w in (15, 40)],
        )

    def block(self, key):
        if key in self.memo:
            return self.memo[key]
        if key.startswith("word") and key[4:].isdigit():
            out = self.word(int(key[4:]))
        elif key == "patch5":
            out = self.shape[:, [1, 3, 4, 11, 14]]
        elif key == "prior":
            u = self.wwss @ np.exp(2j * np.pi * np.arange(149) / 10.3)
            out = cols(
                4 * (self.g - 0.45) - 1.2 * self.tract[:, 4] / 150 + 2 * np.abs(u) / 149
            )
        else:
            out = getattr(self, key)
        out = np.asarray(out, dtype=float).reshape(len(self.x), -1)
        if not np.isfinite(out).all():
            raise ValueError("Non-finite descriptor")
        self.memo[key] = out
        return out

    @property
    def gc_spline(self):
        return np.maximum(self.g[:, None] - np.arange(0.23, 0.60, 0.04), 0)

    @property
    def gc_tails(self):
        out = []
        for w in (12, 32, 60):
            a = slide(self.gc, w) / w
            out += [np.maximum(q - a, 0).mean(1) for q in (0.15, 0.25, 0.35)]
            out += [np.maximum(a - q, 0).mean(1) for q in (0.45, 0.55, 0.65)]
        return cols(*out)

    @property
    def run_hist(self):
        row, a, b = self.runs
        length = (b - a).clip(0, 10)
        return np.bincount(11 * row + length, minlength=11 * len(self.x)).reshape(
            -1, 11
        )[:, 2:]

    @property
    def gc_modes(self):
        phase = 2 * np.pi * (np.arange(150) + 0.5) / 150
        return self.gc @ np.cos(phase[:, None] * np.arange(1, 13))

    @property
    def gc_caps(self):
        return cols(
            *[self.gc[:, k:-k].mean(1) - self.g for k in (2, 5, 10, 15, 20, 30, 45, 55)]
        )

    @property
    def word_center(self):
        return cols(
            *[
                self.word(
                    k, -np.cos(2 * np.pi * (np.arange(151 - k) + 0.5) / (151 - k))
                )
                for k in (2, 3)
            ]
        )

    def channels(self):
        r = self.code(2)
        return (
            self.wwss,
            (r == 0) | (r == 15),
            (r == 12) | (r == 6) | (r == 4) | (r == 14),
        )

    @property
    def helical(self):
        a = (
            2
            * np.pi
            * np.arange(-74, 75)[:, None]
            / np.array([9.6, 10, 10.3, 10.6, 11.0])
        )
        return cols(*[np.abs(v @ np.exp(1j * a)) for v in self.channels()])

    @property
    def dyad(self):
        t = np.arange(-74, 75)
        a = 2 * np.pi * t[:, None] / np.array([9.9, 10.3, 10.7])
        return cols(
            *[
                v @ (np.cos(a) * w[:, None])
                for v in self.channels()
                for w in (np.ones(149), np.exp(-0.5 * (t / 34) ** 2))
            ]
        )

    @property
    def halves(self):
        t = np.arange(-74, 75)
        out = []
        for v in self.channels():
            for period in (10, 10.4, 10.8):
                w = np.exp(2j * np.pi * t / period)
                left = v @ (w * (t < 0))
                right = v @ (w * (t > 0))
                cross = left * right.conjugate()
                out.extend((np.abs(left) + np.abs(right), cross.real, cross.imag))
        return cols(*out)

    @property
    def gc_pairs(self):
        return self.word(2) * (self.g[:, None] - 0.4)

    @property
    def gc_tri(self):
        return self.word(3) * np.tanh((self.g[:, None] - 0.4) * 18)

    @property
    def gc_runs(self):
        a = self.tract[:, [1, 2, 3]] ** 0.5
        delta = self.g[:, None] - 0.4
        return cols(a, a * delta, a * np.abs(delta))

    @property
    def fray(self):
        out = []
        for w in (6, 15, 35):
            left, right = self.gc[:, :w].mean(1), self.gc[:, -w:].mean(1)
            out.extend(
                [
                    np.minimum(left, right),
                    np.abs(left - right),
                    np.maximum(0.25 - left, 0) + np.maximum(0.25 - right, 0),
                    left * right,
                ]
            )
        return cols(*out)

    @property
    def soft_spots(self):
        from scipy.special import logsumexp

        out = []
        for w in (10, 25, 50):
            a = slide(self.gc, w) / w - self.g[:, None]
            out.extend([logsumexp(k * a, axis=1) for k in (-20, 20)])
            out.append(np.mean(a**3, axis=1))
        return cols(*out)

    @property
    def run_position(self):
        r, a, b = self.runs
        w = np.minimum(np.maximum(b - a - 3, 0), 6)
        d = np.abs(a + b - 150) / 150
        return cols(
            *[
                np.bincount(r, weights=w * v, minlength=len(self.x))
                for v in (
                    d,
                    d * d,
                    d < 0.3,
                    d > 0.8,
                    np.cos((a + b - 150) * np.pi / 10.3),
                )
            ]
        )

    @property
    def tile_fields(self):
        # Dimensionless, illustrative potentials. No measured energy parameters.
        gc = self.gc.reshape(-1, 15, 10).mean(2)
        v = (self.code(2) == 0) | (self.code(2) == 15)
        aa = np.pad(v.astype(float), ((0, 0), (1, 1)))
        stiff = (aa[:, :-1] + aa[:, 1:]).reshape(-1, 15, 10).mean(2)
        return (gc - 0.4) * 4, stiff

    @property
    def contacts(self):
        gc, stiff = self.tile_fields
        out = []
        for d in (gc, gc - stiff):
            for coupling in (0.6, 1.8):
                free = np.zeros(len(d))
                fixed = d[:, 0]
                for value in d.T[1:]:
                    free, fixed = (
                        np.logaddexp(free, fixed - coupling),
                        value + np.logaddexp(fixed, free - coupling),
                    )
                out.append(np.logaddexp(free, fixed))
        return cols(*out)

    @property
    def wrap_states(self):
        from scipy.special import logsumexp

        gc, stiff = self.tile_fields
        out = []
        for d in (gc, gc - stiff):
            subset = cols(*[slide(d, w) for w in range(11, 16)])
            lost = np.concatenate([np.full(16 - w, 15 - w) for w in range(11, 16)])
            for penalty in (0.0, 0.75):
                norm = logsumexp(subset - penalty * lost, axis=1)
                out.extend((norm - d.sum(1), np.exp(d.sum(1) - norm)))
        return cols(*out)

    @property
    def rotation_cost(self):
        out = []
        for v in self.channels()[:2]:
            for w in (31, 63):
                phase = np.exp(2j * np.pi * np.arange(149) / 10.35)
                amp = np.abs(slide(v * phase, w)) / w
                out.extend([amp.mean(1), amp.std(1), amp.max(1)])
        return cols(*out)

    @property
    def markov4(self):
        # Expected tetragrams under a plug-in second-order Markov approximation.
        # Match both orientations by computing counts from all triple positions.
        tri = count_hist(self.code(3), 64).reshape(-1, 4, 16) + 0.5
        before = tri
        after = tri.reshape(-1, 16, 4)
        mass = before.sum(1) + after.sum(2)
        expected = (
            2 * before[:, :, :, None] * after[:, None, :, :] / mass[:, None, :, None]
        ).reshape(-1, 256)
        lut, n = rc_lookup(4)
        return self.word(4) - expected @ np.eye(n)[lut]

    @property
    def entropy(self):
        out = []
        for k in range(1, 5):
            h = count_hist(self.code(k), 4**k) / (151 - k)
            out.extend(
                (
                    -(h * np.log(np.maximum(h, 1e-12))).sum(1),
                    np.sum(h * h, axis=1),
                    h.max(1),
                    (h > 0).sum(1),
                )
            )
        return cols(*out)

    @property
    def base_skew(self):
        a, c, g, t = count_hist(self.x, 4).T / 150
        u, v = a - t, g - c
        return cols(
            self.entropy[:, :4],
            np.abs(u),
            np.abs(v),
            u * v,
            u * u,
            v * v,
            np.abs(u + v),
            np.abs(u - v),
        )

    @property
    def high_entropy(self):
        return self.entropy[:, 4:]

    @property
    def rarity(self):
        out = []
        for k in range(2, 6):
            h = count_hist(self.code(k), 4**k)
            out.extend(
                [
                    (h > 0).sum(1),
                    (h == 1).sum(1),
                    (h == 2).sum(1),
                    np.maximum(h - 3, 0).sum(1),
                ]
            )
        return cols(*out)

    @cached_property
    def bases(self):
        return count_hist(self.x, 4) / 150

    @property
    def base_hinges(self):
        a, c, g, t = self.bases.T
        knots = np.arange(0.08, 0.48, 0.035)

        def f(x):
            return np.maximum(x[:, None] - knots, 0)

        return cols(f(a) + f(t), f(g) + f(c))

    @property
    def skew_polynomial(self):
        a, c, g, t = self.bases.T
        u = (a - t) / (a + t + 0.05)
        v = (g - c) / (g + c + 0.05)
        z = cols(np.abs(u), np.abs(v), u * u, v * v, u * v, np.abs(u * v))
        return cols(z, z * (self.g[:, None] - 0.4), z * np.abs(self.g[:, None] - 0.4))

    @property
    def simplex(self):
        # Smooth basis tied across complement-related centers.
        out = []
        for g in (0.25, 0.35, 0.45, 0.55):
            for h in (0.0, 0.12, 0.24):
                for v in (-0.09, 0.0, 0.09):
                    if h == 0 and v < 0:
                        continue
                    center = 0.5 * np.array([1 - g + h, g - v, g + v, 1 - g - h])

                    def f(z):
                        return np.exp(-np.sum((self.bases - z) ** 2, 1) / (0.08**2 * 2))

                    out.append(f(center) + f(center[::-1]))
        return cols(*out)

    @property
    def local_entropy(self):
        out = []
        for w in (10, 25, 50):
            value = 0
            for j in range(4):
                h = slide(self.x == j, w) / w
                value -= h * np.log(np.maximum(h, 1e-10))
            out.extend(
                [
                    value.min(1),
                    value.mean(1),
                    value.std(1),
                    np.maximum(1.0 - value, 0).mean(1),
                ]
            )
        return cols(*out)

    @property
    def drift(self):
        out = []
        for mask in (self.gc, self.x == 0, self.x == 3, self.x == 1, self.x == 2):
            u = mask.astype(float)
            walk = (u - u.mean(1, keepdims=True)).cumsum(1)
            out.append(
                cols(np.abs(walk).max(1), np.ptp(walk, axis=1), np.mean(walk**2, 1))
            )
        return cols(out[0], out[1] + out[2], out[3] + out[4])

    @property
    def split_divergence(self):
        out = []
        for k in (1, 2):
            code = self.code(k)
            for w in (15, 40, 65):
                a = count_hist(code[:, :w], 4**k) / w
                b = count_hist(code[:, -w:], 4**k) / w
                c = count_hist(code[:, w:-w], 4**k) / (code.shape[1] - 2 * w)
                out.extend(
                    [
                        np.abs(a - b).sum(1),
                        np.abs(c - 0.5 * (a + b)).sum(1),
                        ((a - b) ** 2).sum(1),
                    ]
                )
        return cols(*out)

    def imbalance(self, k):
        v = self.code(k)
        h = count_hist(v, 4**k)
        u = np.arange(4**k)
        t = u.copy()
        rc = np.zeros_like(u)
        for _ in range(k):
            rc = 4 * rc + 3 - t % 4
            t //= 4
        return h[:, u < rc] - h[:, rc[u < rc]]

    @property
    def dimer_orbits(self):
        z = self.imbalance(2)
        i, j = np.triu_indices(z.shape[1])
        return cols(np.abs(z), z[:, i] * z[:, j])

    @property
    def trimer_orbits(self):
        z = self.imbalance(3)
        u, v = self.imbalance(1).T
        return cols(np.abs(z), z * u[:, None], z * v[:, None])

    @property
    def odd_modes(self):
        x = self.x
        t = (np.arange(150) - 74.5) / 150
        basis = np.sin(np.pi * t[:, None] * [1, 3, 5, 7, 9])
        return cols(*[((x == i).astype(float) - (x == 3 - i)) @ basis for i in (0, 1)])

    def signed_basis(self, k, basis):
        z = self.code(k)
        u = np.arange(4**k)
        rc = np.zeros_like(u)
        t = u.copy()
        for _ in range(k):
            rc = 4 * rc + 3 - t % 4
            t //= 4
        return cols(
            *[((z == i).astype(float) - (z == rc[i])) @ basis for i in u[u < rc]]
        )

    @property
    def ramp(self):
        return self.signed_basis(1, np.arange(150) - 74.5)

    @property
    def end_contrast(self):
        t = np.arange(150) - 74.5
        return self.signed_basis(
            1,
            cols(
                *[
                    np.sign(t) * (np.abs(t) > 75 - w)
                    for w in (2, 5, 10, 20, 35, 50, 60, 75)
                ]
            ),
        )

    @property
    def pair_modes(self):
        t = (np.arange(149) - 74) / 149
        return self.signed_basis(2, np.sin(np.pi * t[:, None] * [1, 3, 5, 7]))

    @property
    def terminal_at(self):
        return self.end_contrast[:, :8]

    @property
    def terminal_cg(self):
        return self.end_contrast[:, 8:]

    @property
    def end_log(self):
        out = []
        for w in (2, 5, 10, 20, 35, 50, 60, 75):
            a = np.log(1.0 + count_hist(self.x[:, :w], 4))
            b = np.log(1.0 + count_hist(self.x[:, -w:], 4))
            d = b - a
            out.extend((d[:, 0] - d[:, 3], d[:, 1] - d[:, 2]))
        return cols(*out)

    @property
    def sat_ramp(self):
        z = self.ramp / 400
        return cols(np.tanh(z), np.abs(z), np.maximum(np.abs(z) - 1, 0))

    @property
    def coupled(self):
        u, v = self.ramp.T / 400
        return cols(
            *[
                np.exp(-((u - a) ** 2 + (v - b) ** 2) / 1.5)
                for a in (-2, -1, 0, 1, 2)
                for b in (-2, -1, 0, 1, 2)
            ]
        )

    @property
    def end_gc(self):
        return self.end_contrast * np.tanh(12 * (self.g[:, None] - 0.4))

    @property
    def ramp_tensor(self):
        knots = np.arange(0.23, 0.61, 0.05)
        basis = np.exp(-0.5 * ((self.g[:, None] - knots) / 0.06) ** 2)
        r = cols(self.ramp, self.end_contrast[:, [4, 12]])
        return (r[:, :, None] * basis[:, None, :]).reshape(len(r), -1)

    @property
    def mode_tensor(self):
        knots = np.arange(0.25, 0.56, 0.06)
        basis = np.exp(-0.5 * ((self.g[:, None] - knots) / 0.065) ** 2)
        z = self.odd_modes
        return (z[:, :, None] * basis[:, None, :]).reshape(len(z), -1)

    @property
    def ramp_skew(self):
        a, c, g, t = self.bases.T
        u, v = a - t, c - g
        z = cols(np.abs(u), np.abs(v), np.abs(u + v), np.abs(u - v))
        return (self.ramp[:, :, None] * z[:, None, :]).reshape(len(u), -1)

    @property
    def three_phase(self):
        out = []
        for k in (1, 2):
            code = self.code(k)
            mats = np.stack([count_hist(code[:, a::3], 4**k) for a in range(3)], axis=1)
            contrasts = mats.var(1)
            lut, n = rc_lookup(k)
            out.extend([contrasts @ np.eye(n)[lut], contrasts.sum(1), contrasts.max(1)])
        return cols(*out)

    @property
    def phase_by_gc(self):
        z = cols(self.helical, self.dyad)
        return cols(z, z * np.tanh((self.g[:, None] - 0.4) * 12))

    @property
    def energy_gate(self):
        u = cols(self.contacts, self.wrap_states, self.rotation_cost)
        return cols(u, u * (self.g[:, None] - 0.4))

    def varying_ramp(self, weight):
        t = np.arange(150) - 74.5
        return cols(
            *[
                (((self.x == i).astype(float) - (self.x == 3 - i)) * weight) @ t
                for i in (0, 1)
            ]
        )

    @property
    def local_signed(self):
        out = []
        for w in (7, 21, 41):
            k = w // 2
            u = slide(np.pad(self.gc, ((0, 0), (k, k)), mode="reflect"), w) / w
            out.extend(
                [
                    self.varying_ramp(u - self.g[:, None]),
                    self.varying_ramp(np.maximum(0.3 - u, 0)),
                ]
            )
        return cols(*out)

    @property
    def pair_gate(self):
        z = self.pair_modes
        return cols(z, z * np.tanh(12 * (self.g[:, None] - 0.4)))

    @property
    def run_ramp(self):
        out = []
        for k in (2, 6, 14):
            z = 0
            for i in range(4):
                local = slide(
                    np.pad(self.x == i, ((0, 0), (k, k)), mode="reflect"), 2 * k + 1
                ) / (2 * k + 1)
                z += local**2
            out.append(self.varying_ramp(z))
        return cols(*out)

    def recurrence(self, invert):
        out = []
        for k in (3, 5):
            raw = self.code(k)
            other = raw
            if invert:
                v = np.arange(4**k)
                r = np.zeros_like(v)
                for _ in range(k):
                    r = r * 4 + 3 - v % 4
                    v //= 4
                other = r[raw]
            for lo, hi in ((5, 16), (16, 40), (40, 85), (85, 146)):
                total = np.zeros(len(raw))
                best = np.zeros(len(raw))
                for gap in range(lo, hi):
                    count = (raw[:, :-gap] == other[:, gap:]).sum(1)
                    total += count
                    best = np.maximum(best, count)
                out.extend([total, best])
        return cols(*out)

    @property
    def repeat_geometry(self):
        return self.recurrence(False)

    @property
    def inverse_geometry(self):
        return self.recurrence(True)

    @property
    def lag_contrast(self):
        out = []
        for arr in self.channels():
            z = arr - arr.mean(1, keepdims=True)

            def corr(k):
                return (z[:, :-k] * z[:, k:]).mean(1)

            for lag in (10, 21, 31, 41, 52):
                out.append(corr(lag) - 0.5 * (corr(lag - 4) + corr(lag + 4)))
        return cols(*out)

    @property
    def inverse_centered(self):
        p = self.bases
        prob = (p * p[:, ::-1]).sum(1)
        out = []
        z = self.inverse_geometry
        for i, k in enumerate((3, 5)):
            for j, (lo, hi) in enumerate(((5, 16), (16, 40), (40, 85), (85, 146))):
                expected = prob**k * sum(151 - k - g for g in range(lo, hi))
                observed = z[:, 8 * i + 2 * j]
                out.extend(
                    (
                        (observed - expected) / np.sqrt(0.5 + expected),
                        np.log1p(observed) - np.log1p(expected),
                    )
                )
        return cols(*out)

    @property
    def reflection(self):
        # Local complement agreement about the center or nearby offsets.
        out = []
        for size in (12, 36, 60):
            sim = cols(
                *[
                    (
                        self.x[:, c - size : c] == 3 - self.x[:, c : c + size][:, ::-1]
                    ).mean(1)
                    for c in range(60, 91)
                ]
            )
            out.extend((sim.mean(1), sim.std(1), sim.max(1), sim[:, 15]))
        return cols(*out)
