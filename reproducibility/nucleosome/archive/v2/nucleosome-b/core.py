"""Shared sequence primitives and linear estimators. No I/O."""

import numpy as np
from scipy import linalg

SEED = 13622


def encode(strings):
    a = np.frombuffer("".join(strings).encode("ascii"), dtype=np.uint8).reshape(
        len(strings), 150
    )
    lookup = np.full(256, 255, dtype=np.uint8)
    lookup[list(b"ACGT")] = np.arange(4)
    x = lookup[a]
    if (x > 3).any():
        raise ValueError("Unknown base")
    return x


def reverse(x):
    return 3 - x[:, ::-1]


def codes(x, k):
    w = x.shape[1] + 1 - k
    v = x[:, :w].astype(np.int32)
    for s in range(1, k):
        v *= 4
        v += x[:, s : s + w]
    return v


def folded(k):
    a = np.arange(4**k)
    b = a.copy()
    r = a * 0
    for _ in range(k):
        r = r * 4 + 3 - (b % 4)
        b //= 4
    return np.unique(np.minimum(a, r), return_inverse=True)[1].astype(np.int32)


def hist(index, size, weights=None):
    n = len(index)
    j = index + np.arange(n, dtype=np.int32)[:, None] * size
    w = None if weights is None else np.broadcast_to(weights, index.shape).ravel()
    return (
        np.bincount(j.ravel(), weights=w, minlength=n * size)
        .reshape(n, size)
        .astype(float, copy=False)
    )


def words(x, k, weights=None):
    m = folded(k)
    return hist(m[codes(x, k)], int(m.max()) + 1, weights)


def blocks(x, spec):
    xs = []
    for fn, pen in spec:
        v = np.asarray(fn(x), float).reshape(len(x), -1)
        xs.append(v / np.sqrt(pen))
    return np.column_stack(xs)


def ridge(x, y, alpha=1.0):
    a = x.T @ x
    a.flat[:: len(a) + 1] += alpha
    return linalg.solve(
        a, x.T @ y, assume_a="pos", overwrite_a=True, check_finite=False
    )


class Linear:
    def __init__(self, spec):
        self.spec = spec

    def fit(self, x, y):
        z = blocks(x, self.spec)
        self.mu = z.mean(0)
        self.base = y.mean()
        self.coef = ridge(z - self.mu, y - self.base)
        self.complexity = dict(features=z.shape[1], slopes=len(self.coef))
        return self

    def predict(self, x):
        return (blocks(x, self.spec) - self.mu) @ self.coef + self.base


def k1(x):
    return words(x, 1)


def k2(x):
    return words(x, 2)


def k3(x):
    return words(x, 3)


def k4(x):
    return words(x, 4)


def k5(x):
    return words(x, 5)


def k6(x):
    return words(x, 6)


FIXED = ((k1, 100), (k2, 200), (k3, 400), (k4, 800), (k5, 1600))
