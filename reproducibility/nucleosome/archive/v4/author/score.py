"""Fixed, sequence-only mechanical score for a 147 or 150 bp duplex."""

import argparse
import math

__all__ = ("score",)

_CORE = 147
_STEPS = _CORE - 1
_RISE = 0.34                     # nm
_ARC = _STEPS*_RISE/(math.tau*1.65)
_AXIAL = -2.30/math.tau
_RADIUS = math.sqrt(_ARC**2 - _AXIAL**2)
_WRAP = _RISE*_RADIUS/_ARC**2
_SPIN = math.tau/10.5
_TWIST = _SPIN-_RISE*_AXIAL/_ARC**2
_TURNS = _TWIST*_STEPS/math.tau
_PERSISTENCE = 50.0              # nm
_K = 3.0 * _PERSISTENCE / (4.0 * _RISE)  # kBT / radian**2
_GAP = (_RISE - 2*0.155)/0.30  # rad
_GAIN = 0.7*(math.exp(-0.30)/0.30-math.exp(-0.60)/0.60)
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _binding(pair):
    """One aligned donor above two carbonyls, distances in nm."""
    a, b = pair
    if a not in "CG" or b not in "CG":
        return 0.
    wall = math.asin(0.30/0.60)
    delta = (wall if b == "G" else -wall) - (wall if a == "G" else -wall)
    half_chord = 0.60 * math.sin((_SPIN + delta)/2)
    r = math.sqrt(0.30**2 + (_RISE/2)**2 + half_chord**2)
    return max(0., 0.7*(math.exp(-r)/r-math.exp(-0.60)/0.60))


_PAIR_ENERGY = {a+b:_binding(a+b) for a in "ACGT" for b in "ACGT"}


def _geometry(offset):
    """Group step projections by half-turn. Geometry is sequence independent."""
    groups = {}
    for i in range(_STEPS):
        x = i + 0.5 - _STEPS / 2
        phase = _TWIST * x + offset
        sector = round(phase / math.pi)
        c = -math.cos(phase)
        s = math.sin(phase)
        roll = c * c / _K
        tilt = s * s / (2 * _K)
        groups.setdefault(sector, []).append((i, c > 0, roll, tilt))

    for steps in groups.values():
        demand = (len(steps) * _WRAP) ** 2 / 2
        reference = 0.
        for _, _, roll, tilt in steps:
            reference += roll + tilt
        peak = max(r for _,_,r,_ in steps)
        sites = [i for i,m,r,t in steps if not m and math.isclose(r,peak,rel_tol=1e-13)]
        yield demand, reference, tuple(
            (i,m,r,t,1./len(sites) if i in sites else 0.) for i,m,r,t in steps)


_COUNT = round(_STEPS / _TURNS)
_PHASES = tuple(tuple(_geometry(math.tau * j / _COUNT)) for j in range(_COUNT))


def _hydrated(core, i):
    """An uninterrupted minor-groove water chain supported on both sides."""
    if i == 0 or i + 2 >= _CORE:
        return False
    span = core[i - 1 : i + 3]
    return "G" not in span and "C" not in span and "TA" not in span


def _multipliers(core, i, minor):
    """Dimensionless roll and tilt compliances under positive inward moment."""
    left, right = core[i], core[i + 1]
    anchor = left in "GC" or right in "GC"
    clamp = (0 < i and i + 2 < len(core)
             and core[i-1] in "GC" and core[i+2] in "GC")
    weak_stack = left in "CT" and right in "AG" and (anchor or clamp)
    if minor:
        crowded = left == "G" and right == "C"  # converging opposing N2
    else:
        crowded = left == right and left in "AT"  # same-strand thymine methyls
    water = _hydrated(core, i)
    crowded = crowded and not water
    return 1 / (1 - weak_stack / 2 + crowded / 2 + water), 1 / (1 + water)


def _compliance(core, i, minor, roll, tilt):
    u, v = _multipliers(core, i, minor)
    return roll*u + tilt*v


def _flex(core):
    """Unit responses for each direction, reused only within this window."""
    return [[(*_multipliers(core, i, m),_PAIR_ENERGY[core[i:i+2]])
             for i in range(_STEPS)] for m in (False, True)]


def _contact_work(angle, compliance, contacts):
    """Eliminate λ on each active piece of the convex contact potential."""
    constant = 0.
    for threshold, c, roll in sorted(contacts):
        if angle <= threshold * compliance:
            break
        compliance -= roll/3
        angle -= c*_GAP/3
        constant += _K*_GAP**2/6
    return angle**2/(2*compliance)+constant


def _work(flex, sectors):
    saved = []
    for demand, reference, steps in sectors:
        compliance = 0.
        contacts = []
        for i, minor, roll, tilt, gain in steps:
            u, v, acceptor = flex[minor][i]
            if acceptor and gain:
                saved.append(gain * acceptor)
            if minor and u < 1 and v == 1:  # only converging GC
                c = math.sqrt(roll * _K)
                contacts.append((_K*_GAP/c,c,roll))
                u = 1.
            compliance += roll*u + tilt*v
        if contacts:
            saved.append(demand/reference -
                         _contact_work(len(steps)*_WRAP,compliance,contacts))
        else:
            saved.append(demand * (1 / reference - 1 / compliance))
    return math.fsum(saved)


def _log_mean_exp(values):
    peak = max(values)
    return peak + math.log(math.fsum(math.exp(v - peak) for v in values) / len(values))


def _clip(sectors, start, stop):
    result = []
    for _, _, steps in sectors:
        steps = tuple(x for x in steps if start <= x[0] < stop)
        if steps:
            ref = 0.
            for _, _, roll, tilt, _ in steps:
                ref += roll+tilt
            result.append(((len(steps)*_WRAP)**2/2, ref, steps))
    return tuple(result)


def _partition(sectors):
    left = tuple(s for s in sectors if s[2][0][0] < _COUNT)
    right = tuple(s for s in sectors if s[2][-1][0] >= _STEPS-_COUNT)
    middle = sectors[len(left):-len(right)]
    return (middle, left, _clip(left, _COUNT, _STEPS),
            right, _clip(right, 0, _STEPS-_COUNT))


_STATES = tuple(map(_partition, _PHASES))
_ARMS = tuple((_clip(m,0,73),_clip(m,73,146),l,lo,r,ro)
              for m,l,lo,r,ro in _STATES)
_TORSION = tuple(75/(2*73*_RISE)*(math.tau*min(i,_COUNT-i)/_COUNT)**2
                 for i in range(_COUNT))
_FREE = _log_mean_exp([-e for e in _TORSION]*_COUNT)


def _breathe(flex, parts):
    middle,l,lo,r,ro = parts
    return (_work(flex,middle) +
            _log_mean_exp([_work(flex,l),_work(flex,lo)]) +
            _log_mean_exp([_work(flex,r),_work(flex,ro)]))


def _couple(left, right):
    return _log_mean_exp([a+b-_TORSION[i-j] for i,a in enumerate(left)
                          for j,b in enumerate(right)]) - _FREE


def _window_score(core):
    flex = _flex(core)
    left = []
    right = []
    for ml,mr,l,lo,r,ro in _ARMS:
        left.append(_work(flex,ml)+_log_mean_exp([_work(flex,l),_work(flex,lo)]))
        right.append(_work(flex,mr)+_log_mean_exp([_work(flex,r),_work(flex,ro)]))
    return _couple(left,right)


def score(seq: str) -> float:
    """Relative log binding weight, higher for easier wrapping. See PRIOR.md."""
    if not isinstance(seq, str):
        raise TypeError("seq must be a string")
    if len(seq) not in (_CORE, 150) or any(base not in "ACGT" for base in seq):
        raise ValueError("expected exactly 147 or 150 uppercase A/C/G/T bases")

    # The energy is mirror symmetric. Canonical order also fixes rounding order.
    seq = min(seq, seq.translate(_COMPLEMENT)[::-1])
    if len(seq) == _CORE:
        return _window_score(seq)
    windows = [_window_score(seq[j : j + _CORE]) for j in range(4)]
    return _log_mean_exp(windows)


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seq", help="5'-to-3' sequence in uppercase A/C/G/T")
    args = parser.parse_args()
    try:
        value = score(args.seq)
    except ValueError as exc:
        parser.error(str(exc))
    print(value)


if __name__ == "__main__":
    _main()
