"""Fixed, sequence-only mechanical score for a 147 or 150 bp duplex."""

import argparse
import math

__all__ = ("score",)

_CORE = 147
_STEPS = _CORE - 1
_WRAP = math.tau * 1.65 / _STEPS  # radians of inward bending per step
_TURNS = 14                      # duplex turns in the wrapped segment
_TWIST = math.tau * _TURNS / _STEPS
_RISE = 0.34                     # nm
_PERSISTENCE = 50.0              # nm
_K = 3.0 * _PERSISTENCE / (4.0 * _RISE)  # kBT / radian**2
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _geometry():
    """Group step projections by half-turn. Geometry is sequence independent."""
    groups = {}
    for i in range(_STEPS):
        x = i + 0.5 - _STEPS / 2
        sector = round(2 * _TURNS * x / _STEPS)
        phase = _TWIST * abs(x)  # only the square of the sine enters
        c = -math.cos(phase)
        s = math.sin(phase)
        roll = c * c / _K
        tilt = s * s / (2 * _K)
        groups.setdefault(sector, []).append((i, c > 0, roll, tilt))

    for steps in groups.values():
        demand = (len(steps) * _WRAP) ** 2 / 2
        reference = math.fsum(roll + tilt for _, _, roll, tilt in steps)
        yield demand, reference, tuple(steps)


_SECTORS = tuple(_geometry())


def _hydrated(core, i):
    """An uninterrupted minor-groove water chain supported on both sides."""
    if i == 0 or i + 2 >= _CORE:
        return False
    span = core[i - 1 : i + 3]
    return "G" not in span and "C" not in span and "TA" not in span


def _compliance(core, i, minor, roll, tilt):
    """Inward compliance of one step under a shared positive bending moment."""
    left, right = core[i], core[i + 1]
    weak_stack = left in "CT" and right in "AG"
    if minor:
        crowded = left in "CG" and right in "CG"  # guanine N2
    else:
        crowded = left == right and left in "AT"  # same-strand thymine methyls
    water = _hydrated(core, i)
    return roll / (1 - weak_stack / 2 + crowded / 2 + water) + tilt / (1 + water)


def _window_score(core):
    work_saved = []
    for demand, reference, steps in _SECTORS:
        compliance = math.fsum(
            _compliance(core, i, minor, roll, tilt) for i, minor, roll, tilt in steps
        )
        work_saved.append(demand * (1 / reference - 1 / compliance))
    return math.fsum(work_saved)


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
    peak = max(windows)
    return peak + math.log(math.fsum(math.exp(v - peak) for v in windows) / 4)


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
