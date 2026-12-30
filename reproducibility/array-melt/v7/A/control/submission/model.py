"""Track A, frozen label-free reference 00. Energy in kcal/mol.

Uses only the supplied pair graph and its observed bases. All local terms
are in units of RT until the final multiplication. See REPORT.md.
"""

from math import exp, fsum, hypot, log, pi, sqrt

_RT = 8.31446261815324 * 310.15 / 4184.0
_LN2 = log(2.0)
_DEBYE_NM = 0.30 / sqrt(0.088)


def _repulsion():
    # One site per repeat against nearby sites of the opposite backbone.
    radius = round(_DEBYE_NM / 0.34)
    terms = []
    for offset in range(-radius, radius + 1):
        distance = hypot(1.8, offset * 0.34)
        terms.append(0.72 * exp(-distance / _DEBYE_NM) / distance)
    return fsum(terms)


_SALT = _repulsion()


def _turn_cost(h):
    # Gaussian return density, capture within half a segment, 60-degree cone.
    capture = (4.0 * pi / 3.0) * (0.5 ** 3) * 0.25
    return 1.5 * log((2.0 * pi / 3.0) * (h + 1)) - log(capture)


def _cap(seq, i, j):
    h = j - i - 1
    cost = _turn_cost(h) + 0.75 * max(0, 4 - h)
    if h >= 2:
        a, b = seq[i + 1], seq[j - 1]
        cost -= 0.5 * ((a in "AG") + (b in "AG"))
        if h <= 4 and {a, b} == {"A", "G"}:
            cost -= 1.0
    return cost


def _opposed(a, b):
    # Local packing of opposed unpaired residues, without adding graph edges.
    if {a, b} == {"G", "T"}:
        return -2.0
    if {a, b} == {"A", "G"}:
        return -1.0
    return 0.5 if (a in "AG") == (b in "AG") else 0.0


def _junction(seq, i, j, k, m):
    # (i,j) encloses (k,m). The left and right gap counts are nonnegative.
    left, right = k - i - 1, j - m - 1
    total = left + right
    g = ({seq[i], seq[j]} == {"C", "G"}) + ({seq[k], seq[m]} == {"C", "G"})
    switch = (seq[i] in "AG") != (seq[k] in "AG")
    q = (g - 1) * (1 if switch else -1)
    stack = -(1.5 + g + 0.25 * q)
    if total == 0:
        return _SALT + stack
    if min(left, right) == 0:
        extrusion = 5.0 * _LN2 + 1.5 * log(total)
        return _SALT + extrusion + (stack if total == 1 else 0.0)
    # Two-sided gaps have two faces. For a singleton they coincide.
    outside = _opposed(seq[i + 1], seq[j - 1])
    inside = _opposed(seq[k - 1], seq[m + 1])
    registration = min(total, 4) * _LN2 + 1.5 * log(total / 2.0)
    return (_SALT + registration + 0.5 * abs(left - right)
            - 0.5 * g + 0.5 * (outside + inside))


def predict(sequence: str, structure: str) -> float:
    """Sum terms for one supplied dot-bracket record, with the open state at 0."""
    if len(sequence) != len(structure):
        raise ValueError("inconsistent lengths")
    pending = []
    terms = []
    for j, mark in enumerate(structure):
        if mark == "(":
            pending.append((j, []))
        elif mark == ")":
            if not pending:
                raise ValueError("unmatched closing bracket")
            i, children = pending.pop()
            if not children:
                terms.append(_cap(sequence, i, j))
            elif len(children) == 1:
                k, m = children[0]
                terms.append(_junction(sequence, i, j, k, m))
            else:
                # Conservative fallback for a branching graph.
                free = j - i - 1 - sum(b - a + 1 for a, b in children)
                terms.append(_turn_cost(free))
            if pending:
                pending[-1][1].append((i, j))
        elif mark != ".":
            raise ValueError("invalid mark")
    if pending:
        raise ValueError("unmatched opening bracket")
    return _RT * fsum(terms)


def load(directory: str):
    """No assets, fitted parameters, data files or mutable cache."""
    return predict
