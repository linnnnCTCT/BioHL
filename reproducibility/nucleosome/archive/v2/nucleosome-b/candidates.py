"""Append-only programs. Each source section defines three distinct estimators."""

import numpy as np
from core import (
    FIXED,
    Linear,
    words,
    codes,
    k1,
    k2,
    k3,
    k4,
    k5,
    k6,
    reverse,
    hist,
    folded,
    blocks,
    ridge,
    SEED,
)

PLANS = {"ref": ("Fixed canonical spectrum ridge", Linear(FIXED))}


def linear(name, idea, spec):
    PLANS[name] = (idea, Linear(spec))


# Round 01
def composition(x):
    gc = ((x == 1) | (x == 2)).sum(1)
    return np.column_stack([gc, abs(gc - 60), np.maximum(0, 50 - gc) ** 2 / 10])


def imbalance(x):
    a = (x == 0).sum(1) - (x == 3).sum(1)
    b = (x == 1).sum(1) - (x == 2).sum(1)
    return np.column_stack([abs(a), abs(b), a * b / 10, (a**2 + b**2) / 20])


def transition(x):
    parts = []
    for m in (x // 2, x % 2, (x == 1) | (x == 2)):
        r = m[:, 1:] != m[:, :-1]
        parts.extend([r.sum(1), (r[:, 1:] & r[:, :-1]).sum(1)])
    return np.stack(parts, 1)


linear("01a", "Piecewise GC response around 50 and 60 bases", ((composition, 100),))
linear(
    "01b",
    "Complementary strand imbalance plus dinucleotide counts",
    ((k2, 150), (imbalance, 200)),
)
linear(
    "01c",
    "Purine, amino and weak/strong switching on a trinucleotide background",
    ((k3, 400), (transition, 300)),
)


# Round 02
def signed_tracks(x):
    u = x.astype(float)
    return np.stack(
        [
            (u == 0) * 1.0 - (u == 3),
            (u == 1) * 1.0 - (u == 2),
            ((u == 1) | (u == 2)) * 1.0 - 0.4,
        ],
        axis=-1,
    )


def directed(x):
    y = signed_tracks(x)
    d = (y * np.linspace(-1, 1, 150)[None, :, None]).sum(1)
    return np.column_stack([d[:, :2], abs(d), d[:, 2, None] * y.sum(1)[:, :2] / 10])


PAIR = ((k2, 150),)
IMB = PAIR + ((imbalance, 200),)
linear("02a", "Dinucleotide only ablation", PAIR)
linear(
    "02b",
    "Complement balance with linear GC, omitting adjacency",
    ((k1, 100), (imbalance, 200)),
)
linear(
    "02c",
    "Strand-equivariant first moments and skew products",
    IMB + ((directed, 400),),
)


# Round 03
MOM = IMB + ((directed, 400),)


def ends(x):
    z = x[:, :10]
    w = reverse(x[:, -10:])
    return np.column_stack(
        [
            words(z, 2) + words(w, 2),
            np.eye(4)[z[:, 0]] + np.eye(4)[w[:, 0]],
            np.eye(4)[z].sum(1) + np.eye(4)[w].sum(1),
        ]
    )


def mirrors(x):
    a = signed_tracks(x).reshape(len(x), 10, 15, 3).sum(2)
    b = a[:, ::-1] * np.array([-1, -1, 1])
    return np.column_stack(
        [(a + b)[:, :5].reshape(len(x), -1), abs(a - b)[:, :5].reshape(len(x), -1)]
    )


def wave(x):
    t = np.arange(150) - 74.5
    m = signed_tracks(x)
    out = []
    for period in (10, 10.5, 11):
        h = m.transpose(0, 2, 1) @ np.exp(2j * np.pi * t / period)
        out.extend([np.abs(h), h[:, 2].real, h[:, :2].imag])
    return np.column_stack(out)


linear("03a", "Ten-base ends and terminal base identity", MOM + ((ends, 800),))
linear(
    "03b", "Mirrored 15-nt windows with absolute differences", MOM + ((mirrors, 1800),)
)
linear(
    "03c",
    "Spiral frequencies near ten bases, phase and amplitude",
    MOM + ((wave, 1800),),
)


# Round 04
def rolling(a, w):
    b = np.cumsum(a, axis=1, dtype=float)
    b[:, w:] -= b[:, :-w]
    return b[:, w - 1 :]


def tracts(x):
    z = []
    for aa in ((x == 0, x == 3), (x == 1, x == 2)):
        lengths = np.zeros_like(x, dtype=int)
        for b in aa:
            last = np.maximum.accumulate(np.where(~b, np.arange(150), -1), 1)
            lengths += np.arange(150) - last
        z.extend([lengths.max(1), *((lengths >= k).sum(1) for k in [3, 4, 5, 7])])
    return np.column_stack(z)


def almost(x):
    out = []
    for u, v in ((0, 3), (1, 2)):
        for w in [6, 10, 15]:
            b = np.maximum(rolling(x == u, w), rolling(x == v, w))
            out.extend([b.max(1), np.maximum(0, b - w * 0.68).sum(1)])
    return np.column_stack(out)


def gc_scan(x):
    z = []
    for w in (8, 20, 40, 75):
        a = rolling((x == 1) | (x == 2), w)
        z.extend([a.max(1), a.min(1), a.std(1)])
    return np.column_stack(z)


linear("04a", "Exact A/T and G/C tract length spectrum", MOM + ((tracts, 300),))
linear(
    "04b",
    "Interrupted homopolymer excess over a density threshold",
    MOM + ((almost, 500),),
)
linear("04c", "GC scan extrema and texture at four scales", MOM + ((gc_scan, 500),))


# Round 05
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.preprocessing import SplineTransformer, PolynomialFeatures
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

COMPACT = MOM + ((tracts, 300),)


class Tabular:
    def __init__(self, spec, model):
        self.spec = spec
        self.model = model

    def fit(self, x, y):
        z = blocks(x, self.spec)
        self.model.fit(z, y)
        self.complexity = {"features": z.shape[1]}
        if hasattr(self.model, "steps"):
            self.complexity["slopes"] = self.model[-1].coef_.size
        elif hasattr(self.model, "_predictors"):
            self.complexity["nodes"] = sum(
                t[0].nodes.size for t in self.model._predictors
            )
        else:
            self.complexity["nodes"] = sum(
                t.tree_.node_count for t in self.model.estimators_
            )
        return self

    def predict(self, x):
        return self.model.predict(blocks(x, self.spec))


def smooth():
    return make_pipeline(
        StandardScaler(),
        SplineTransformer(n_knots=5, degree=2, knots="uniform", include_bias=False),
        Ridge(alpha=30.0),
    )


def quad():
    return make_pipeline(
        StandardScaler(), PolynomialFeatures(2, include_bias=False), Ridge(alpha=3000.0)
    )


def boost():
    return HistGradientBoostingRegressor(
        max_iter=95,
        learning_rate=0.055,
        max_leaf_nodes=6,
        min_samples_leaf=90,
        l2_regularization=25.0,
        early_stopping=False,
        random_state=SEED,
    )


PLANS["05a"] = ("Curved additive B-spline marginals", Tabular(COMPACT, smooth()))
PLANS["05b"] = (
    "Quadratic interactions of compact descriptors",
    Tabular(COMPACT, quad()),
)
PLANS["05c"] = ("Shallow boosted threshold partitions", Tabular(COMPACT, boost()))


# Round 06
def axes(x):
    a, b, g = signed_tracks(x).sum(1).T
    return np.stack((a, b, a + b, a - b, 2 * a - b), axis=1)


def skew_basis(x):
    s = abs(axes(x))
    return np.column_stack(
        (s, np.maximum(0, s - 10), np.maximum(0, s - 25), np.minimum(5, s))
    )


def local_axes(x):
    a, b, g = signed_tracks(x).transpose(2, 0, 1)
    out = []
    for q in [a, b, a + b, a - b]:
        w = rolling(q, 45)
        out.extend([np.abs(w).mean(1), np.abs(w).max(1), np.ptp(w, axis=1)])
    return np.column_stack(out)


def selected_products(x):
    a, b, g = signed_tracks(x).sum(1).T
    f = directed(x)[:, :2]
    return (
        np.column_stack(
            [
                a * a,
                b * b,
                g * g,
                g * abs(a),
                g * abs(b),
                f * g[:, None],
                f * abs(a[:, None]),
            ]
        )
        / 10
    )


linear(
    "06a",
    "Hinge bank over signed composition projections",
    COMPACT + ((skew_basis, 2500),),
)
linear(
    "06b",
    "Local strand imbalance envelopes across overlapping 45-mers",
    COMPACT + ((local_axes, 1200),),
)
linear(
    "06c",
    "Selected skew squares and composition-gated gradients",
    COMPACT + ((selected_products, 3000),),
)


# Round 07
from scipy.stats import rankdata, norm

PRODUCT = COMPACT + ((selected_products, 3000),)


class Response:
    def __init__(self, spec, mode):
        self.spec = spec
        self.mode = mode

    def fit(self, x, y):
        z = blocks(x, self.spec)
        self.mu = z.mean(0)
        z -= self.mu
        n = len(y)
        self.base = y.mean()
        target = y - self.base
        if self.mode == "huber":
            b = ridge(z, target)
            for _ in range(5):
                r = target - z @ b
                w = np.minimum(1, 0.95 / (abs(r) + 1e-8)) ** 0.5
                b = ridge(z * w[:, None], target * w)
        elif self.mode == "pair":
            rng = np.random.default_rng(SEED)
            a, c = rng.integers(0, n, (2, n * 12))
            b = ridge(z[a] - z[c], np.sign(target[a] - target[c]), 24.0)
        else:
            b = ridge(z, norm.ppf((rankdata(target) - 0.5) / n))
        fitted = z @ b
        self.beta = b * (fitted @ target) / (fitted @ fitted)
        self.complexity = dict(features=z.shape[1], slopes=len(b))
        return self

    def predict(self, x):
        return (blocks(x, self.spec) - self.mu) @ self.beta + self.base


PLANS["07a"] = (
    "Iteratively reweighted bounded residual influence",
    Response(PRODUCT, "huber"),
)
PLANS["07b"] = ("Sampled pairwise preference least squares", Response(PRODUCT, "pair"))
PLANS["07c"] = ("Normal scores of within-fit label ranks", Response(PRODUCT, "gauss"))


# Round 08
def robust(key, description, extras):
    PLANS[key] = (description, Response(PRODUCT + extras, "huber"))


def areas(x):
    a, b, g = signed_tracks(x).transpose(2, 0, 1)
    out = []
    for m, n in ((a, g), (b, g), (a, b)):
        area = ((np.cumsum(m, 1) * n - np.cumsum(n, 1) * m).sum(1)) / 10
        out.append(abs(area))
        if n is g:
            out.append(area)
        else:
            out.append(area * np.sign((a + b).sum(1)))
    return np.column_stack(out)


def bridges(x):
    z = signed_tracks(x)
    b = np.cumsum(z - z.mean(1, keepdims=True), axis=1)
    return np.column_stack(
        [
            np.ptp(b, 1),
            np.abs(b).max(1),
            np.abs(b).mean(1),
            b[:, :, :2].max(1),
            b[:, :, :2].min(1),
        ]
    )


def lag_bins(x):
    a, b, g = signed_tracks(x).transpose(2, 0, 1)
    out = []
    for lo, hi in [(2, 6), (6, 16), (16, 40), (40, 80), (80, 130)]:
        for m in (a, b, a + b, g):
            s = np.pad(m, ((0, 0), (0, hi)))
            q = rolling(s[:, lo:], hi - lo)[:, :150]
            out.append((m * q).sum(1) / (hi - lo) ** 0.5)
    return np.column_stack(out)


robust("08a", "Signed areas of cumulative composition paths", ((areas, 1500),))
robust("08b", "Detrended random-walk excursion and range", ((bridges, 1500),))
robust(
    "08c",
    "Separation-binned pair correlations over four channels",
    ((lag_bins, 12000),),
)


# Round 09
def multi_lag(x, mode):
    a, b, g = signed_tracks(x).transpose(2, 0, 1)
    streams = np.stack((a, b, a + b, g), axis=1)
    if mode == "frequency":
        power = abs(np.fft.rfft(streams, axis=-1)) ** 2 / 15
        return np.column_stack(
            [
                power[:, :, lo:hi].sum(2) / np.sqrt(hi - lo)
                for lo, hi in (
                    (1, 3),
                    (3, 8),
                    (8, 13),
                    (13, 17),
                    (17, 30),
                    (30, 55),
                    (55, 76),
                )
            ]
        )
    p = abs(np.fft.rfft(streams, n=300, axis=-1)) ** 2
    ac = np.fft.irfft(p, n=300, axis=-1)[:, :, 2:150]
    decay = np.exp(-np.arange(148)[:, None] / np.array([1.5, 6, 24, 60]))
    return ac @ (decay / np.linalg.norm(decay, axis=0))


def smooth_lag(x):
    return multi_lag(x, "smooth")


def spectrum(x):
    return multi_lag(x, "frequency")


def skipped(x):
    m = folded(2)
    return np.column_stack(
        [
            hist(m[x[:, :-d] * 4 + x[:, d:]], 10)
            for d in (2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12)
        ]
    )


robust("09a", "Mixture of exponential autocorrelation scales", ((smooth_lag, 12000),))
robust(
    "09b",
    "Integrated power within nonoverlapping frequency bands",
    ((spectrum, 18000),),
)
robust(
    "09c",
    "All strand-collapsed spaced pairs at separations 2 to 12",
    ((skipped, 9000),),
)


# Round 10
def peaks(x):
    a, b, g = signed_tracks(x).transpose(2, 0, 1)
    out = []
    for u in (a, b, a + b, g):
        w = rolling(u, 30)
        out.extend(
            [
                np.max(np.abs(w), 1),
                np.abs(w[:, ::10]).sum(1) / 5,
                np.sqrt((w * w).mean(1)),
            ]
        )
    return np.column_stack(out)


def persistence(x):
    a, b, g = signed_tracks(x).transpose(2, 0, 1)
    out = []
    for w in (10, 25, 50):
        for u in (a, b, a + b, g):
            z = u.reshape(len(u), -1, w).sum(2)
            sign = np.sign(z)
            out.extend(
                [
                    (sign[:, 1:] * sign[:, :-1]).sum(1),
                    abs(sign.sum(1)),
                    (abs(z).sum(1) - abs(z.sum(1))) / 4,
                ]
            )
    return np.column_stack(out)


def disjoint(x):
    a, b, g = signed_tracks(x).transpose(2, 0, 1)
    out = []
    for u in (a, b, a + b, g):
        halves = u.reshape(len(x), 2, -1).sum(2)
        l = rolling(u, 25)
        past = np.maximum.accumulate(l, axis=1)[:, :-25]
        future = np.maximum.accumulate(-l[:, ::-1], axis=1)[:, ::-1][:, 25:]
        out.extend([halves.prod(1) / 10, abs(halves).min(1), (past + future).max(1)])
    return np.column_stack(out)


robust("10a", "Order statistics of overlapping channel excess", ((peaks, 600),))
robust(
    "10b",
    "Sign persistence and cancellation across multiple partitions",
    ((persistence, 1500),),
)
robust(
    "10c",
    "Ordered extrema on disjoint intervals and split-half agreement",
    ((disjoint, 3500),),
)


# Round 11
from scipy.spatial.distance import cdist
from scipy.linalg import cholesky, solve_triangular

LAGS = PRODUCT + ((lag_bins, 12000),)
SIGN = PRODUCT + ((persistence, 1500),)


class Landmarks:
    def __init__(self, metric):
        self.metric = metric

    def kernel(self, a):
        if self.metric == "min":
            d = cdist(a, self.pr, "cityblock") / a.shape[1]
            return (a.mean(1)[:, None] + self.pr.mean(1) - d) / 2.0
        if self.metric == "laplace":
            return np.exp(-cdist(a, self.pr, "cityblock") / a.shape[1])
        return np.exp(-cdist(a, self.pr, "sqeuclidean") / (3 * a.shape[1]))

    def project(self, z):
        a = np.clip((z - self.center) / self.scale, -4, 4)
        if self.metric == "min":
            a = a + 4
        return a

    def design(self, z):
        k = self.kernel(self.project(z))
        q = solve_triangular(self.chol, k.T, lower=True).T
        return np.column_stack([z, q / np.sqrt(15.0)])

    def fit(self, x, y):
        z = blocks(x, PRODUCT)
        self.center = z.mean(0)
        self.scale = np.maximum(z.std(0), 1e-6)
        self.pr = self.project(z)[
            np.random.default_rng(SEED).choice(len(x), 300, replace=False)
        ]
        self.chol = cholesky(
            self.kernel(self.pr) + np.eye(len(self.pr)) * 1e-5, lower=True
        )
        f = self.design(z)
        self.mean = f.mean(0)
        self.base = y.mean()
        self.coef = ridge(f - self.mean, y - self.base)
        self.complexity = dict(
            features=z.shape[1], landmarks=len(self.pr), slopes=len(self.coef)
        )
        return self

    def predict(self, x):
        return self.base + (self.design(blocks(x, PRODUCT)) - self.mean) @ self.coef


PLANS["11a"] = (
    "Gaussian landmark residual in compact descriptor space",
    Landmarks("gauss"),
)
PLANS["11b"] = (
    "Laplace similarity residual with absolute distances",
    Landmarks("laplace"),
)
PLANS["11c"] = (
    "Additive intersection kernel on shifted clipped values",
    Landmarks("min"),
)


# Round 12
class Fusion(Landmarks):
    def __init__(self, spec, mask):
        super().__init__("laplace")
        self.spec = spec
        self.mask = mask

    def project(self, z):
        v = super().project(z)
        if self.mask == "core":
            return v[:, : self.width]
        if self.mask == "group":
            return np.column_stack([v[:, : self.width], v[:, self.width :] * 0.5])
        return v

    def fit(self, x, y):
        # Reuse composition blocks for both distance and linear terms.
        z = blocks(x, PRODUCT)
        self.width = z.shape[1]
        z = np.column_stack([z, blocks(x, self.spec)])
        self.center = z.mean(0)
        self.scale = np.maximum(z.std(0), 1e-6)
        self.pr = self.project(z)[
            np.random.default_rng(SEED).choice(len(x), 300, replace=False)
        ]
        self.chol = cholesky(
            self.kernel(self.pr) + np.eye(len(self.pr)) * 1e-5, lower=True
        )
        f = self.design(z)
        self.mean = f.mean(0)
        self.base = y.mean()
        self.coef = ridge(f - self.mean, y - self.base)
        self.complexity = dict(
            features=z.shape[1],
            kernel_axes=self.pr.shape[1],
            landmarks=len(self.pr),
            slopes=len(self.coef),
        )
        return self

    def predict(self, x):
        return (
            self.base
            + (self.design(blocks(x, PRODUCT + self.spec)) - self.mean) @ self.coef
        )


PLANS["12a"] = (
    "Linear lag plus compact nonlinear distance",
    Fusion(((lag_bins, 12000),), "core"),
)
PLANS["12b"] = (
    "Joint similarity of compact descriptors and lag profiles",
    Fusion(((lag_bins, 12000),), "all"),
)
PLANS["12c"] = (
    "Partially weighted sign-persistence coordinates in joint distance",
    Fusion(((persistence, 1500),), "group"),
)


# Round 13
def vocabulary(x):
    z = []
    for w in (2, 3, 4, 5):
        h = hist(codes(x, w), 4**w)
        z.extend(
            [(h > 0).sum(1), h.max(1), (h * np.log1p(h)).sum(1) / 5, (h == 1).sum(1)]
        )
    return np.column_stack(z)


def repeats(x):
    z = []
    for w in (2, 3, 4, 5, 6, 9, 10, 11):
        b = x[:, :-w] == x[:, w:]
        match = np.arange(b.shape[1]) - np.maximum.accumulate(
            np.where(~b, np.arange(b.shape[1]), -1), axis=1
        )
        z.extend([match.max(1), (match >= 4).sum(1)])
    return np.column_stack(z)


def phases(x):
    b = np.eye(4)[x].reshape(len(x), 50, 3, 4).sum(1)
    out = [b.std(1)[:, :2] + b.std(1)[:, 3:1:-1], b.std(1).sum(1)]
    for ids in ([48, 50, 56], [60, 28, 52]):
        # TAA,TAG,TGA and reverse complements TTA,CTA,TCA on either strand.
        h = np.isin(codes(x, 3), ids)
        counts = np.column_stack([h[:, p::3].sum(1) for p in range(3)])
        out.extend([counts.min(1), counts.std(1)])
    return np.column_stack(out)


def supplement(name, idea, extra):
    PLANS[name] = (idea, Fusion(((lag_bins, 12000),) + extra, "core"))


supplement(
    "13a",
    "Vocabulary occupancy and concentration by word length",
    ((vocabulary, 20000),),
)
supplement(
    "13b",
    "Longest periodic runs and imperfect tandem duplication burden",
    ((repeats, 3500),),
)
supplement(
    "13c",
    "Triplet-phase dispersion and stop-word depletion by frame",
    ((phases, 1200),),
)


# Round 14
def centers(x):
    u = x[:, :75]
    v = reverse(x[:, 75:])
    b = u == v
    z = []
    for a in [
        b,
        (u % 2 == v % 2),
        ((u // 2) == (v // 2)),
        ((u == 1) | (u == 2)) == ((v == 1) | (v == 2)),
    ]:
        z.extend([a.sum(1), rolling(a, 12).max(1), a[:, -20:].sum(1)])
    return np.column_stack(z)


def inverted(x):
    z = []
    for w in [3, 4, 5]:
        a = hist(codes(x, w), 4**w)
        b = hist(codes(reverse(x), w), 4**w)
        z.extend(
            [np.minimum(a, b).sum(1), np.abs(a - b).max(1), np.sqrt((a * b).sum(1))]
        )
    return np.column_stack(z)


def dyads(x):
    z = []
    for w in [12, 27, 53]:
        c = x[:, 75 - w : 75 + w]
        a, b, g = signed_tracks(c).sum(1).T
        z.extend([abs(a), abs(b), g, abs(a + b), np.abs(a - b)])
    return np.column_stack(z)


supplement(
    "14a",
    "Reflected matches and near-symmetry at the fixed midpoint",
    ((centers, 5000),),
)
supplement("14b", "Inverted-word matches and directional excess", ((inverted, 8000),))
supplement(
    "14c", "Nested central composition and imbalance contrasts", ((dyads, 7000),)
)


# Round 15
def directional_pairs(x):
    u = hist(codes(x, 2), 16)
    v = hist(codes(reverse(x), 2), 16)
    delta = (u - v)[:, [0, 1, 2, 4, 5, 8]]
    a, b, g = signed_tracks(x).sum(1).T
    return np.column_stack(
        [abs(delta), delta * a[:, None] / 15, delta * b[:, None] / 15]
    )


def overlap(x):
    z = []
    for w in [2, 3, 4, 5]:
        a = hist(codes(x, w), 4**w)
        b = hist(codes(reverse(x), w), 4**w)
        z.extend(
            [
                np.sqrt(a * b).sum(1),
                np.minimum(a, b).sum(1),
                np.sqrt(((a - b) ** 2).sum(1)),
            ]
        )
    return np.column_stack(z)


def conditional(x):
    u = hist(codes(x, 1), 4) / 150
    a = hist(codes(x, 2), 16).reshape(len(x), 4, 4)
    expected = 149 * u[:, None, :] * u[:, :, None]
    z = (a - expected) / np.sqrt(expected + 1.0)
    v = z[:, ::-1, ::-1].transpose(0, 2, 1)
    return np.column_stack(
        [
            np.linalg.norm(z, axis=(1, 2)),
            np.abs(z - v).sum((1, 2)),
            np.abs(z + v).sum((1, 2)),
            (z + v).reshape(len(x), -1),
        ]
    )


supplement(
    "15a",
    "Strand-swapping dinucleotide differences and skew coupling",
    ((directional_pairs, 4000),),
)
supplement(
    "15b",
    "Raw and square-root overlaps of forward and reverse vocabularies",
    ((overlap, 14000),),
)
supplement(
    "15c",
    "Adjacent residuals against within-oligo independence",
    ((conditional, 1200),),
)


# Round 16
from sklearn.discriminant_analysis import QuadraticDiscriminantAnalysis
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.linear_model import LogisticRegression


class Slices:
    def __init__(self, method):
        self.method = method

    def fit(self, x, y):
        z = blocks(x, PRODUCT)
        self.std = StandardScaler()
        z = self.std.fit_transform(z)
        n, d = z.shape
        q = np.quantile(y, np.arange(1, 5) / 5)
        code = np.digitize(y, q)
        self.values = np.array([y[code == j].mean() for j in range(5)])
        if self.method == "quadratic":
            self.disc = QuadraticDiscriminantAnalysis(reg_param=0.18).fit(z, code)
            self.complexity = dict(features=d, groups=5, covariance_entries=5 * d * d)
        else:
            self.tail = [
                LogisticRegression(C=0.035, max_iter=200, random_state=SEED).fit(
                    z, code > k
                )
                for k in range(4)
            ]
            self.complexity = dict(features=d, groups=5, slopes=4 * d)
        return self

    def predict(self, x):
        z = self.std.transform(blocks(x, PRODUCT))
        if self.method == "quadratic":
            return self.disc.predict_proba(z) @ self.values
        return self.values[0] + np.column_stack(
            [m.predict_proba(z)[:, 1] for m in self.tail]
        ) @ np.diff(self.values)


PLANS["16a"] = (
    "Five response-density slices with regularized covariance",
    Slices("quadratic"),
)
PLANS["16b"] = (
    "Four cumulative logits with expected-bin reconstruction",
    Slices("ordinal"),
)
PLANS["16c"] = (
    "Randomized regression partitions over compact summaries",
    Tabular(
        PRODUCT,
        ExtraTreesRegressor(
            n_estimators=90,
            max_features=0.65,
            min_samples_leaf=40,
            n_jobs=1,
            random_state=SEED,
        ),
    ),
)


# Round 17
MATCH = ((lag_bins, 12000), (conditional, 1200))


class Geometry(Fusion):
    def __init__(self, kind):
        super().__init__(MATCH, "core")
        self.kind = kind

    def kernel(self, a):
        if self.kind == "rank":
            # Only the landmark distribution defines the empirical ranks.
            def ranks(z):
                return np.stack(
                    [np.searchsorted(np.sort(t), v) for v, t in zip(z.T, self.pr.T)], 1
                ) / len(self.pr)

            return np.exp(
                -3 * cdist(ranks(a), ranks(self.pr), "cityblock") / a.shape[1]
            )
        if self.kind == "add":
            bounds = [0, 10, 14, 21, 31, 40]
            return (
                sum(
                    np.exp(-cdist(a[:, i:j], self.pr[:, i:j], "cityblock") / (j - i))
                    for i, j in zip(bounds, bounds[1:])
                )
                / 5
            )
        if self.kind == "angle":
            unit = lambda z: z / np.maximum(
                np.linalg.norm(z, axis=1, keepdims=True), 1e-6
            )
            return np.exp(unit(a) @ unit(self.pr).T - 1)


PLANS["17a"] = (
    "Separate additive kernels for five descriptor families",
    Geometry("add"),
)
PLANS["17b"] = ("Rank-distance kernel using within-fit landmark CDFs", Geometry("rank"))
PLANS["17c"] = (
    "Angular similarity of standardized sequence profiles",
    Geometry("angle"),
)


# Round 18
class Hybrid(Geometry):
    def kernel(self, a):
        def sphere(v):
            return v / np.maximum(np.linalg.norm(v, axis=1, keepdims=True), 1.0e-6)

        def ranks(v):
            return (
                np.column_stack(
                    [np.searchsorted(np.sort(t), u) for u, t in zip(v.T, self.pr.T)]
                )
                / len(self.pr)
                - 0.5
            )

        p, q = ranks(a), ranks(self.pr)
        if self.kind == "copula":
            return np.exp(sphere(p) @ sphere(q).T - 1)
        angle = sphere(a) @ sphere(self.pr).T - 1
        penalty = -3 * cdist(p, q, "cityblock") / a.shape[1]
        if self.kind == "interaction":
            return np.exp(0.5 * angle + 0.5 * penalty)
        return 0.5 * np.exp(angle) + 0.5 * np.exp(penalty)


PLANS["18a"] = ("Add two similarity kernels before projection", Hybrid("sum"))
PLANS["18b"] = (
    "Multiplicative interaction of angle and rank similarity",
    Hybrid("interaction"),
)
PLANS["18c"] = ("Spherical kernel on centered marginal rank vectors", Hybrid("copula"))


# Round 19
class RankMap(Fusion):
    def __init__(self, kind):
        super().__init__(MATCH, "core")
        self.kind = kind

    def project(self, z):
        v = z[:, : self.width]
        if not hasattr(self, "cdf"):
            self.cdf = np.sort(v, axis=0).T.copy()

        def midpoint(c, u):
            return (
                0.5 + c.searchsorted(u, "left") * 0.5 + c.searchsorted(u, "right") * 0.5
            ) / (len(c) + 1.0)

        p = np.column_stack([midpoint(c, u) for c, u in zip(self.cdf, v.T)])
        p = norm.ppf(p) if self.kind == "normal" else p - 0.5
        return p / np.maximum(np.linalg.norm(p, axis=1, keepdims=True), 1.0e-8)

    def kernel(self, a):
        u = a @ self.pr.T
        if self.kind == "pairs":
            return ((u + 1) / 2) ** 2
        return np.exp(u - 1)


PLANS["19a"] = ("Full-fit midranks for discrete counts on a sphere", RankMap("mid"))
PLANS["19b"] = (
    "Gaussianized marginals followed by spherical projection",
    RankMap("normal"),
)
PLANS["19c"] = ("Second-order polynomial kernel on angular midranks", RankMap("pairs"))


# Round 20
class Scatter(Geometry):
    def project(self, z):
        v = super().project(z)
        if self.kind == "robust":
            if not hasattr(self, "mad"):
                self.med = np.median(v, axis=0)
                self.mad = np.maximum(0.3, np.median(abs(v - self.med), axis=0))
            return np.arcsinh((v - self.med) / self.mad)
        if not hasattr(self, "map"):
            eig, rot = np.linalg.eigh(np.cov(v.T))
            if self.kind == "decorrelate":
                self.map = rot / np.sqrt(eig + 0.25)
            else:
                self.map = rot[:, eig > 0.8]
        return v @ self.map

    def kernel(self, a):
        def unit(z):
            return z / np.maximum(np.linalg.norm(z, axis=1, keepdims=True), 1e-6)

        return np.exp(unit(a) @ unit(self.pr).T - 1)


PLANS["20a"] = ("Regularized whitening in compact distance", Scatter("decorrelate"))
PLANS["20b"] = ("Principal subspace angle instead of all summaries", Scatter("pca"))
PLANS["20c"] = ("Soft-clipped median absolute deviation and angle", Scatter("robust"))


# Round 21
class Regimes(RankMap):
    def __init__(self, gate):
        super().__init__("normal")
        self.gate = gate

    def project(self, z):
        angles = super().project(z)
        # Use within-fit standardized k-mer columns to derive an auxiliary covariate.
        v = (z[:, : self.width] - self.center[: self.width]) / self.scale[: self.width]
        s = v[:, 0] if self.gate == "AA" else v[:, 10]
        if self.gate == "radial":
            s = np.linalg.norm(v, axis=1) / 2.0 - 3.0
        return np.column_stack([angles, s])

    def kernel(self, a):
        p = self.pr
        base = np.exp(a[:, :-1] @ p[:, :-1].T - 1)
        if self.gate == "AA":
            h = (a[:, -1, None] > 0) == (p[:, -1] > 0)
        elif self.gate == "imbalance":
            weight = lambda x: np.tanh(x)
            h = (1 + np.outer(weight(a[:, -1]), weight(p[:, -1]))) / 2.0
        else:
            h = np.exp(-((a[:, -1, None] - p[:, -1]) ** 2) / 2.0)
        return base * (0.4 + 0.6 * h)


PLANS["21a"] = ("Shared and AA/TT-stratum-specific similarity experts", Regimes("AA"))
PLANS["21b"] = (
    "Overlapping experts for weak and strong A/T imbalance",
    Regimes("imbalance"),
)
PLANS["21c"] = (
    "Vary smooth similarity with overall standardized atypicality",
    Regimes("radial"),
)


# Round 22
class RobustMap(RankMap):
    def __init__(self, objective):
        super().__init__("normal")
        self.objective = objective

    def design(self, z):
        f = super().design(z)
        if not hasattr(self, "coef"):
            self.fit_design = f
        return f

    def fit(self, x, y):
        super().fit(x, y)
        f = self.fit_design - self.mean
        del self.fit_design
        t = y - y.mean()
        b = self.coef
        if self.objective == "rank":
            b = ridge(f, rankdata(t) / len(t) - 0.5)
        elif self.objective == "soft":
            b = ridge(f, np.tanh(t / 1.25))
        else:
            for _ in range(4):
                e = t - f @ b
                w = (1 + (e / 1.25) ** 2) ** (-0.25)
                b = ridge(f * w[:, None], t * w)
        p = f @ b
        self.coef = b * ((t @ p) / (p @ p))
        return self


PLANS["22a"] = (
    "Centered empirical rank regression with fit-only rescaling",
    RobustMap("rank"),
)
PLANS["22b"] = (
    "Smoothly bounded label contrast with linear calibration",
    RobustMap("soft"),
)
PLANS["22c"] = (
    "Continuous bounded influence in the projected space",
    RobustMap("pseudo"),
)


# Round 23
class Tensor(RankMap):
    def __init__(self, mode):
        super().__init__("normal")
        self.mode = mode

    def design(self, z):
        u = self.project(z)
        if self.mode == "individual":
            v = np.column_stack([u, u**2, 3 * u**3, 6 * u**4])
        else:
            i, j = np.triu_indices(u.shape[1])
            if self.mode == "cross":
                groups = np.repeat([0, 1, 2, 3, 4], [10, 4, 7, 10, 9])
                mask = groups[i] != groups[j]
                i, j = i[mask], j[mask]
            h = u[:, i] * u[:, j] * np.sqrt(2.0 - (i == j))
            v = np.column_stack([u, h * 0.70710678])
        return np.column_stack([z, v / np.sqrt(30)])

    def fit(self, x, y):
        z = blocks(x, PRODUCT)
        self.width = z.shape[1]
        f = self.design(np.column_stack([z, blocks(x, self.spec)]))
        self.mean = f.mean(0)
        self.base = y.mean()
        f -= self.mean
        b = ridge(f, rankdata(y) / len(y) - 0.5)
        p = f @ b
        self.coef = b * ((y - self.base) @ p) / (p @ p)
        self.complexity = dict(features=f.shape[1], slopes=len(b))
        return self


PLANS["23a"] = ("Complete finite angular quadratic without landmarks", Tensor("full"))
PLANS["23b"] = ("Cross-family interactions only on the rank sphere", Tensor("cross"))
PLANS["23c"] = ("Coordinate-wise quartics on the rank sphere", Tensor("individual"))


# Round 24
class Residual(RobustMap):
    def __init__(self, rule):
        super().__init__("rank")
        self.rule = rule

    def fit(self, x, y):
        super().fit(x, y)
        p = super().predict(x)
        z = self.variables(x, p)
        self.corrector = HistGradientBoostingRegressor(
            max_leaf_nodes=3 if self.rule == "conditional" else 2,
            learning_rate=0.04,
            max_iter=45,
            min_samples_leaf=150,
            l2_regularization=80,
            early_stopping=False,
            random_state=SEED,
        )
        self.corrector.fit(z, y - p)
        self.complexity.update(
            residual_features=z.shape[1],
            nodes=sum(i[0].nodes.size for i in self.corrector._predictors),
        )
        return self

    def variables(self, x, p):
        if self.rule == "conditional":
            return np.column_stack([p, imbalance(x), k2(x)])
        if self.rule == "composition":
            return np.column_stack(
                [composition(x), gc_scan(x), skew_basis(x), tracts(x)]
            )
        return np.column_stack([k3(x), k4(x)])

    def predict(self, x):
        p = super().predict(x)
        return p + self.corrector.predict(self.variables(x, p))


PLANS["24a"] = (
    "Second-stage low-order conditional residual trees",
    Residual("conditional"),
)
PLANS["24b"] = (
    "Boosted marginal threshold correction on composition scans",
    Residual("composition"),
)
PLANS["24c"] = (
    "Greedy three- or four-letter word threshold correction",
    Residual("words"),
)


# Round 25
class Compression(RobustMap):
    def __init__(self, kind):
        super().__init__("rank")
        self.compression = kind

    def project(self, z):
        v = z[:, : self.width]
        if self.compression == "logistic":
            u = (v - self.center[: self.width]) / self.scale[: self.width]
            a = np.tanh(0.65 * u)
        else:
            t = np.linspace(0.01, 0.99, 49)
            if not hasattr(self, "knots"):
                self.knots = np.quantile(v, t, axis=0).T

            def interp(q, j):
                vals, idx, n = np.unique(q, return_counts=True, return_index=True)
                return np.interp(j, vals, (t[idx] + t[idx + n - 1]) * 0.5)

            u = np.column_stack([interp(q, j) for q, j in zip(self.knots, v.T)])
            a = (
                norm.ppf(u)
                if self.compression == "compressed"
                else np.sin(np.pi * (u - 0.5))
            )
        return a / np.maximum(np.linalg.norm(a, axis=1, keepdims=True), 1.0e-8)


PLANS["25a"] = (
    "Piecewise quantile compression before normal projection",
    Compression("compressed"),
)
PLANS["25b"] = (
    "Bounded sine transform on interpolated quantile knots",
    Compression("sine"),
)
PLANS["25c"] = (
    "Parametric logistic saturation in standardized coordinates",
    Compression("logistic"),
)


# Round 26
def chain_error(x):
    # Expected triple table under the within-fragment first-order chain.
    a = hist(codes(x, 3), 64).reshape(len(x), 4, 4, 4)
    l = a.sum(axis=3, keepdims=True)
    r = a.sum(axis=1, keepdims=True)
    expected = l * r / np.maximum(1.0, l.sum(axis=1, keepdims=True))
    e = (a - expected) / np.sqrt(expected + 0.5)
    return (e + e[:, ::-1, ::-1, ::-1].transpose(0, 3, 2, 1)).reshape(len(x), -1)


def chain_tails(x):
    z = chain_error(x)
    return np.column_stack(
        [
            abs(z).mean(1),
            abs(z).max(1),
            np.square(z).sum(1) / 10,
            np.maximum(abs(z) - 1.5, 0).sum(1),
        ]
    )


def junctions(x):
    a, b, g = signed_tracks(x).transpose(2, 0, 1)
    out = []
    for b in (a, b, a + b, g):
        u = rolling(b, 12)
        v = u[:, 12:] - u[:, :-12]
        out.extend([abs(v).max(1), v.std(1), np.maximum(abs(v) - 5, 0).sum(1) / 10])
    return np.column_stack(out)


class Extended(RobustMap):
    def __init__(self, f, p):
        super().__init__("rank")
        self.spec = MATCH + ((f, p),)


PLANS["26a"] = (
    "Collapsed trigram departure from a fitted local Markov chain",
    Extended(chain_error, 12000),
)
PLANS["26b"] = (
    "Scalar tails of within-sequence Markov residuals",
    Extended(chain_tails, 1000),
)
PLANS["26c"] = (
    "Edge strength between adjacent local composition windows",
    Extended(junctions, 5500),
)


# Round 27
def pooled_chain(x):
    a = hist(codes(x, 3), 64).reshape(len(x), 4, 4, 4)
    a = a + a[:, ::-1, ::-1, ::-1].transpose(0, 3, 2, 1)
    l = a.sum(3, keepdims=True)
    r = a.sum(1, keepdims=True)
    expected = l * r / np.maximum(1, l.sum(1, keepdims=True))
    return ((a - expected) / np.sqrt(expected + 1)).reshape(len(x), -1)


def second_order(x):
    a = hist(codes(x, 4), 256).reshape(len(x), 4, 16, 4)
    l = a.sum(3, keepdims=True)
    r = a.sum(1, keepdims=True)
    expected = l * r / np.maximum(1, l.sum(1, keepdims=True))
    e = ((a - expected) / np.sqrt(0.5 + expected)).reshape(len(x), 4, 4, 4, 4)
    return (e + e[:, ::-1, ::-1, ::-1, ::-1].transpose(0, 4, 3, 2, 1)).reshape(
        len(x), -1
    )


def binary_chain(x):
    z = []
    for b in (x % 2, x // 2, ((x == 1) | (x == 2)).astype(int)):
        w = b[:, :-4].astype(np.int32)
        for k in range(1, 5):
            w = w * 2 + b[:, k : 146 + k]
        t = hist(w, 32)
        z.extend([t + t[:, ::-1], np.sqrt(t + 0.5)])
    return np.column_stack(z)


PLANS["27a"] = (
    "Pool orientations before estimating triple expectations",
    Extended(pooled_chain, 12000),
)
PLANS["27b"] = (
    "Four-base second-order conditional residual tensor",
    Extended(second_order, 20000),
)
PLANS["27c"] = (
    "Binary alphabet five-word spectrum and count stabilization",
    Extended(binary_chain, 90000),
)


# Round 28
def orientation_switch(x):
    a, b, g = signed_tracks(x).transpose(2, 0, 1)
    z = []
    for u in (a, b, g, a + b):
        s = rolling(u, 15)
        for gap in (15, 45):
            l = s[:, :-gap]
            r = s[:, gap:]
            z.extend(
                [((l * r) < 0).mean(1) * 10, np.sqrt(np.maximum(0, -l * r)).mean(1)]
            )
    return np.column_stack(z)


class Joint(RobustMap):
    def __init__(self, extra):
        super().__init__("rank")
        self.spec = MATCH + ((pooled_chain, 12000),) + extra


PLANS["28a"] = (
    "Combine pooled residuals with local adjacent-window edges",
    Joint(((junctions, 5500),)),
)
PLANS["28b"] = (
    "Combine pooled residuals with sign reversals across gaps",
    Joint(((orientation_switch, 1000),)),
)
PLANS["28c"] = (
    "Combine pooled residuals with cancellation across partitions",
    Joint(((persistence, 6000),)),
)


# Round 29
CHANGES = ((pooled_chain, 12000), (junctions, 5500))


def ablate(key, idea, spec):
    obj = RobustMap("rank")
    obj.spec = spec
    PLANS[key] = (idea, obj)


ablate(
    "29a",
    "Remove lag dependence, keep pair and triple residuals",
    ((conditional, 1200),) + CHANGES,
)
ablate(
    "29b",
    "Remove pair residuals, keep lag and triple residuals",
    ((lag_bins, 12000),) + CHANGES,
)
ablate(
    "29c", "Use only triple residuals and local edges beside compact geometry", CHANGES
)


# Round 30
def joint_spec(model):
    model.spec = MATCH + CHANGES
    return model


PLANS["30a"] = (
    "Joint feature set with compressed quantile geometry",
    joint_spec(Compression("compressed")),
)
PLANS["30b"] = (
    "Joint feature set with exact quadratic angular expansion",
    joint_spec(Tensor("full")),
)
PLANS["30c"] = (
    "Robust linear joint fit with no spherical map",
    Response(PRODUCT + MATCH + CHANGES, "huber"),
)
