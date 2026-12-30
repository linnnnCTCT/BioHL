"""Strand-invariant numerical descriptions. No learned representations."""

import itertools
import numpy as np


def encode(seqs):
    if not seqs or any(len(s) != 150 for s in seqs):
        raise ValueError("expected a batch of 150-base observations")
    table = np.full(256, -1, dtype=np.int16)
    table[list(b"ACGT")] = np.arange(4)
    x = table[np.frombuffer("".join(seqs).encode("ascii"), np.uint8)].reshape(-1, 150)
    if x.min() < 0:
        raise ValueError("ambiguous sequence")
    return x


def counts(x):
    return ((x == 1) | (x == 2)).astype(float)


def tracts(seqs):
    vals = []
    for s in seqs:
        a = np.array([len(list(g)) for base, g in itertools.groupby(s) if base in "AT"])
        vals.append(
            [
                a.max(initial=0),
                np.minimum(np.maximum(a - 3, 0), 5).sum(),
                (a >= 4).sum(),
                (a >= 7).sum(),
            ]
        )
    return np.array(vals)


def coarse(seqs):
    x = counts(encode(seqs))
    gc = x.sum(axis=1).astype(int)
    longest = tracts(seqs)[:, 0]
    return gc, np.searchsorted([4, 5, 6, 8, 11], longest, side="right")


def shape(seqs, phased=True):
    x = encode(seqs)
    gc = counts(x)
    g = gc.mean(axis=1)
    tr = tracts(seqs)
    out = [g, (g - 0.40) ** 2, np.minimum(tr[:, 0], 10), *tr[:, 1:].T]
    cs = np.pad(gc.cumsum(axis=1), ((0, 0), (1, 0)))
    for k in (8, 24, 60):
        local = cs[:, k:] - cs[:, :-k]
        out.extend([local.min(axis=1), local.max(axis=1), local.std(axis=1)])
    # Additional center vs edge readouts, invariant to strand exchange.
    for k in (15, 40):
        out.append(gc[:, k:-k].mean(axis=1) - g)
    if phased:
        pair = 1.0 - gc[:, 1:] - gc[:, :-1]
        same = (x[:, 1:] == x[:, :-1]).astype(float)
        for period in (9.5, 10, 10.3, 10.6, 11):
            phase = np.exp(2j * np.pi * np.arange(149) / period)
            for a in (pair, same):
                out.append(np.abs(a @ phase))
    return np.column_stack(out)


def codes(x, k):
    """Rolling radix-four codes and the index of the RC orbit for each."""
    raw = np.arange(4**k)
    rev = np.zeros(4**k, dtype=int)
    for _ in range(k):
        rev = 4 * rev + 3 - raw % 4
        raw //= 4
    _, lookup = np.unique(np.minimum(np.arange(4**k), rev), return_inverse=True)
    v = x[:, : 151 - k].copy()
    for j in range(1, k):
        v = 4 * v + x[:, j : j + 151 - k]
    return lookup[v], int(lookup.max() + 1)


def hist(words, n):
    idx = np.arange(len(words))[:, None] * n + words
    return (
        np.bincount(idx.ravel(), minlength=n * len(words))
        .reshape(len(words), n)
        .astype(float)
    )


def words(seqs, sizes, edges=None):
    x = encode(seqs)
    terms = []
    for k in sizes:
        w, n = codes(x, k)
        terms.append(hist(w, n))
        if edges:
            terms.append(hist(np.column_stack([w[:, :edges], w[:, -edges:]]), n))
    return np.column_stack(terms)
