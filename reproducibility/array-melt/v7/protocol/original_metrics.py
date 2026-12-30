"""Frozen, dependency-free metrics. The caller supplies complete paired vectors."""
from collections import Counter
from math import fsum, isfinite, sqrt


def midranks(x):
    first, lookup = 1, {}
    for value, count in sorted(Counter(x).items()):
        lookup[value] = first + (count - 1) / 2
        first += count
    return [lookup[z] for z in x]


def centered(x):
    mean = fsum(x) / len(x)
    return [z - mean for z in x]


def norm2(x):
    return fsum(z * z for z in x)


def correlation(y, p):
    a, b = centered(y), centered(p)
    u, v = sqrt(norm2(a)), sqrt(norm2(b))
    if not u or not v:
        return None
    return max(-1.0, min(1.0, fsum((x/u) * (z/v) for x, z in zip(a, b))))


def score(y, p):
    y, p = list(map(float, y)), list(map(float, p))
    if not y or len(y) != len(p) or not all(isfinite(z) for z in y + p):
        raise ValueError('nonempty aligned finite vectors required')
    n = len(y)
    err = [v - u for u, v in zip(y, p)]
    sse, sst = norm2(err), norm2(centered(y))
    if not isfinite(sse) or not isfinite(sst):
        raise ValueError('arithmetic overflow')
    return dict(n=n, mae=fsum(map(abs, err)) / n, rmse=sqrt(sse/n),
                pearson=correlation(y, p), spearman=correlation(midranks(y), midranks(p)),
                r2=1 - sse/sst if sst else None)
