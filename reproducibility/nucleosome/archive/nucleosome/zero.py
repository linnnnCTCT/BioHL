"""Prior for relative nucleosome binding, frozen before data discovery."""
from itertools import groupby
from math import pi, cos, sin, sqrt


def components(seq):
    """Return signed contributions. Coordinates are dimensionless."""
    seq = seq.upper()
    n = len(seq)
    if n < 2 or set(seq) - set('ACGT'):
        raise ValueError('expected unambiguous DNA, length >= 2')
    gc = (seq.count('C') + seq.count('G')) / n
    stiff = sum(max(0, len(list(run)) - 3) ** 2
                for b, run in groupby(seq) if b in 'AT') / n
    x = y = 0.0
    for i in range(n - 1):
        p = seq[i:i + 2]
        sign = int(p[0] in 'AT' and p[1] in 'AT') - int(p[0] in 'GC' and p[1] in 'GC')
        a = 2 * pi * i / 10.3
        x += sign * cos(a)
        y += sign * sin(a)
    return 4 * (gc - 0.45), -1.2 * stiff, 2 * sqrt(x*x + y*y) / (n - 1)


def score(seq):
    return sum(components(seq))
