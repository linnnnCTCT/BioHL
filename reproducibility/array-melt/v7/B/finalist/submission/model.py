"""Track B candidate 29. Local, conditional folding energy in kcal/mol at 37 C.

Only the supplied marked structure is traversed. No files, fitted parameters,
mutable caches, external programs or other records are involved.
"""

from math import exp, fsum, log, log1p

_T = 310.15
_RT = 0.00198720425864083 * _T
_SALT = -_T * 0.000368 * log(0.088)
_WEAK = -1.00
_STRONG = -1.84
_CONTACT = _WEAK - _STRONG
_MID = (_WEAK + _STRONG) / 2
_END = 0.05


def _strong(a, b):
    return (a == "G" and b == "C") or (a == "C" and b == "G")


def _weak(a, b):
    return (a == "A" and b == "T") or (a == "T" and b == "A")


def _missing(a, b):
    """Number of missing effective contacts out of two within a compact defect."""
    if a == "G" or b == "G" or _weak(a, b):
        return 0
    if a == b and a in "AT":
        return 1
    return 2


def _anchor(a, b):
    if _strong(a, b):
        return _STRONG
    if _weak(a, b):
        return _WEAK
    return _WEAK + _CONTACT * _missing(a, b)


def _stack(a, b, c, d):
    """The outer pair is (a,b). Its enclosed neighbor is (c,d)."""
    base = (_anchor(a, b) + _anchor(c, d)) / 2
    if _strong(a, b) and _strong(c, d) and a != c:
        return base - _CONTACT / 2
    if _weak(a, b) and _weak(c, d) and a == "T" and c == "A":
        return base + _CONTACT / 2
    return base


def _face(a, b, x, y):
    count = (x in "AG") + (y in "AG")
    return _anchor(a, b) / 2 - (count - 1) * _CONTACT / 4


def _ledge(a, b, x):
    """One occupied side of the exposed face."""
    return _anchor(a, b) / 4 - ((x in "AG") - 0.5) * _CONTACT / 4


def _extension(size, reference):
    return 1.75 * _RT * log(max(size, reference) / reference)


def _cap(seq, i, j):
    size = j - i - 1
    cost = 3.5 + _extension(size, 4)
    if size >= 4:
        if size == 4 and seq[i] in "AG" and seq[i+1] in "AG":
            # The crowded entering arm cannot take a ledge contact.
            cost += _ledge(seq[i], seq[j], seq[j - 1])
        else:
            cost += _face(seq[i], seq[j], seq[i + 1], seq[j - 1]) + _SALT
    elif size == 3 and _weak(seq[i], seq[j]):
        cost += _CONTACT / 2
    if size in (3, 4) and seq[i + 1] == "G" and seq[j - 1] == "A":
        if size == 3 or (seq[j - 2] in "AG" and seq[i] in "CT"):
            cost -= _RT * log(2)
    return cost


def _multiplicity(seq, structure, position, arm):
    count = 1
    for direction in (-1, 1):
        index = position + direction
        while (0 <= index < len(seq) and structure[index] == arm
               and seq[index] == seq[position]):
            count += 1
            index += direction
    return count


def _combine(first, second):
    """Stable negative RT times log of the two Boltzmann weights' sum."""
    return min(first, second) - _RT * log1p(exp(-abs(first - second) / _RT))


def _link(seq, structure, i, j, k, l):
    """Energy between two marked pairs, excluding the common salt work."""
    left, right = k - i - 1, j - l - 1
    a, b, c, d = seq[i], seq[j], seq[k], seq[l]
    if left == 0 or right == 0:
        size = left + right
        if size == 0:
            return _stack(a, b, c, d)
        if size == 1:
            position, arm = (i + 1, "(") if left else (j - 1, ")")
            count = _multiplicity(seq, structure, position, arm)
            return 4.0 + _stack(a, b, c, d) - _RT * log(count)
        ends = _weak(a, b) + _weak(c, d)
        near = seq[i+1] if left else seq[j-1]
        far = seq[k-1] if left else seq[l+1]
        # The bend can sit on either edge. Only one adjacent residue stacks.
        contact = _combine(_ledge(a, b, near), _ledge(c, d, far)) + _RT * log(2)
        return 2.9 + _extension(size, 2) + _END * ends + contact

    def compact():
        missing = sum(_missing(seq[i + n], seq[j - n]) for n in range(1, left + 1))
        return (_anchor(a, b) + _anchor(c, d)) / 2 - _MID + _CONTACT * missing

    exposed = (
        3.6 + _face(a, b, seq[i + 1], seq[j - 1])
        + _face(c, d, seq[k - 1], seq[l + 1])
        + _extension(left + right, 4) + (_CONTACT / 2) * abs(left - right)
    )
    if left == right and left in (1, 2):
        return _combine(exposed, compact())
    return exposed


def predict(sequence, structure):
    """Sum local energies in one postorder traversal of the supplied pairs."""
    if not sequence or len(sequence) != len(structure):
        raise ValueError("invalid lengths")
    terms = []
    pending = []
    for j, symbol in enumerate(structure):
        if sequence[j] not in "ACGT":
            raise ValueError("invalid base")
        if symbol == ".":
            continue
        if symbol == "(":
            pending.append((j, []))
            continue
        if symbol != ")" or not pending:
            raise ValueError("invalid structure")
        i, children = pending.pop()
        if pending:
            pending[-1][1].append((i, j))
        elif _weak(sequence[i], sequence[j]):
            terms.append(_END)
        if not children:
            terms.append(_cap(sequence, i, j))
        else:
            terms.append(_SALT * len(children))
            if len(children) == 1:
                k, l = children[0]
                terms.append(_link(sequence, structure, i, j, k, l))
                # One additional opposed phosphate step per aligned rung at a defect.
                terms.append(_SALT * min(k - i - 1, j - l - 1))
            else:
                unpaired = j - i - 1 - sum(l - k + 1 for k, l in children)
                terms.append(3.5 + _extension(unpaired, 4))
    if pending:
        raise ValueError("invalid structure")
    return fsum(terms)


def load(directory):
    """The fixed scalar constants require no directory or runtime assets."""
    return predict
