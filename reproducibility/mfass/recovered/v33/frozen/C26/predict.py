"""V33 HL C26 v1.0.0. Test transfer of the co-occurrence condition to the acceptor.

Retrospective ranking of observed single-variant pairs only.
All parameters are fixed here. Based on frozen C24.
"""

import argparse
import csv
import os

FIELDS = ("row_id", "wt", "obs", "pos", "left", "right")

# The last code means unavailable or ambiguous. No missing base is filled in.
A, C, G, T, UNKNOWN = range(5)
SYMBOL = {"A": A, "C": C, "G": G, "T": T, "U": T}
PURINE = (A, G)
PYRIMIDINE = (C, T)


def base(s, i):
    if 0 <= i < len(s):
        return SYMBOL.get(s[i].upper(), UNKNOWN)
    return UNKNOWN


# Offsets are relative to a zero-based half-open boundary coordinate.
# Entries are hand-assigned support points in the order A, C, G, T, unknown.
DONOR = (
    (-3, (2, 2, 1, 0, 0)),
    (-2, (5, 1, 0, 1, 0)),
    (-1, (2, 0, 10, 1, 0)),
    (2, (5, 0, 4, 1, 0)),
    (3, (5, 0, 1, 2, 0)),
    (4, (1, 0, 10, 1, 0)),
    (5, (1, 1, 1, 4, 0)),
)
ACCEPTOR = (
    (-3, (2, 9, 0, 9, 0)),
    (0, (3, 1, 5, 0, 0)),
    (1, (0, 1, 0, 1, 0)),
)
TRACT = (1, 4, 0, 5, 0)
D_MAX = sum(max(points) for _, points in DONOR)
A_MAX = sum(max(points) for _, points in ACCEPTOR) + 15


def donor(s, b):
    """Return anchor factor and unnormalized nearby support."""
    anchor = 0.0
    if base(s, b) == G:
        second = base(s, b + 1)
        if second == T:
            anchor = 1.0
        elif second == C:
            anchor = 0.25
    points = sum(table[base(s, b + offset)] for offset, table in DONOR)
    return anchor, points


def acceptor(s, b):
    anchor = float(base(s, b - 2) == A and base(s, b - 1) == G)
    points = sum(table[base(s, b + offset)] for offset, table in ACCEPTOR)
    # The twenty upstream positions have weights 20 through 1.
    tract = sum((24 - j) * TRACT[base(s, b - j)] for j in range(4, 24))
    return anchor, points + 15.0 * tract / (5 * 210)


def susceptibility(q):
    """A stronger remaining local context can buffer a contact loss."""
    return 1.5 - 0.75 * q


def native_change(before, after, maximum):
    anchor_loss = 25.0 * (before[0] - after[0])
    contact_loss = before[1] - after[1]
    return anchor_loss + contact_loss * susceptibility(after[1] / maximum)


def branch_scores(s, left):
    """P00 branch positions and their original supports."""
    for distance in range(18, 41):
        j = left - distance
        if base(s, j) != A:
            continue
        points = 1 + 3 * (base(s, j - 2) == T)
        points += base(s, j - 3) in PURINE
        points += base(s, j - 4) in PYRIMIDINE
        points += base(s, j - 1) in PYRIMIDINE
        points += base(s, j + 1) in PYRIMIDINE
        location = 1.0 if 20 <= distance <= 34 else 0.75
        yield j, location * points / 8.0


def branch_support(s, left):
    return max((value for _, value in branch_scores(s, left)), default=0.0)


def competition(wt, obs, p, left, right, qa, qd):
    """Consider only local junctions whose core or contact can change.

    The score is the largest increase at a competing boundary. No candidate
    observations are constructed. Both strengths use the supplied pair.
    """
    best = 0.0
    for site, boundary, offsets, maximum, native_q in (
        (donor, right, range(-3, 6), D_MAX, qd),
        (acceptor, left, range(-3, 2), A_MAX, qa),
    ):
        for offset in offsets:
            b = p - offset
            if b == boundary:
                continue
            if site is donor:
                if b <= left or b + 1 >= len(obs):
                    continue
                span = b - left
            else:
                if b < 2 or b >= right:
                    continue
                span = right - b
            new_anchor, new_points = site(obs, b)
            if not new_anchor:
                continue
            old_anchor, old_points = site(wt, b)
            gain = new_anchor * (new_points / maximum) ** 4
            gain -= old_anchor * (old_points / maximum) ** 4
            locality = 50.0 / (50 + abs(b - boundary))
            support = min(1.0, span / 18.0) * locality
            best = max(best, gain * support * susceptibility(native_q))
    return 8.0 * best


def first_intervening_ag(s, j, left):
    """First observed AG after j and strictly before the native AG."""
    for i in range(j + 1, left - 2):
        if base(s, i) == A and base(s, i + 1) == G:
            return i
    return None


def ordered_competition(wt, obs, p, left, right, qa, qd):
    """C12. Check accessibility before ranking reference branch supports."""
    prior = competition(wt, obs, p, left, right, qa, qd)
    if p >= left - 2 or not acceptor(wt, left)[0] or not acceptor(obs, left)[0]:
        return prior
    candidates = [(j, value) for j, value in branch_scores(wt, left)
                  if first_intervening_ag(wt, j, left) is None]
    if not candidates:
        return prior
    top = max(value for _, value in candidates)
    tied = [j for j, value in candidates if value == top]
    counts = {}
    for j in tied:
        i = first_intervening_ag(obs, j, left)
        if i is None or p not in (i, i + 1):
            continue
        b = i + 2
        counts[b] = counts.get(b, 0) + 1
    best = prior
    for b, votes in counts.items():
        share = votes / len(tied)
        span = min(1.0, (right - b) / 18.0)
        locality = 50.0 / (50 + abs(b - left))
        evidence = 8.0 * share * susceptibility(qa) * span * locality
        best = max(best, evidence)
    return best


def exon_support(s, p, left, right):
    """Mean purine enrichment of complete affected six-base windows."""
    total = count = 0
    for start in range(max(left, p - 5), min(p, right - 6) + 1):
        n = sum(base(s, i) in PURINE for i in range(start, start + 6))
        total += max(0, n - 3) ** 2
        count += 1
    return total / (9.0 * max(1, count))


def exon_cluster(s, p, left, right):
    """Presence of a G triplet overlapping the changed exonic position."""
    for start in range(max(left, p - 2), min(p, right - 3) + 1):
        if all(base(s, i) == G for i in range(start, start + 3)):
            return 1.0
    return 0.0


def neighboring_support(wt, p, left, right):
    """Only the two adjacent windows that do not contain the altered site."""
    best = 0.0
    for start in (p - 6, p + 1):
        if start < left or start + 6 > right:
            continue
        count = 0
        for i in range(start, start + 6):
            symbol = base(wt, i)
            if symbol == UNKNOWN:
                break
            count += symbol in PURINE
        else:
            best = max(best, max(0, count - 3) ** 2 / 9.0)
    return best


def buffered_exon_loss(wt, obs, p, left, right):
    """C05. The unchanged adjacent support is a floor on both observations."""
    floor = neighboring_support(wt, p, left, right)
    before = exon_support(wt, p, left, right)
    after = exon_support(obs, p, left, right)
    return max(before, floor) - max(after, floor)


def flank_change(wt, obs, p, left, right, before):
    """C06. Only the side opposite the affected donor contact sets buffering."""
    after = donor(obs, right)
    prior = native_change(before, after, D_MAX)
    changed = p - right
    if (right - left < 3 or right + 5 >= len(wt)
            or before[0] != 1.0 or after[0] != 1.0
            or changed not in (-3, -2, -1, 2, 3, 4, 5)):
        return prior
    opposite = maximum = 0
    for offset, table in DONOR:
        w = base(wt, right + offset)
        o = base(obs, right + offset)
        if UNKNOWN in (w, o):
            return prior
        if (offset < 0) != (changed < 0):
            opposite += table[o]
            maximum += max(table)
    anchor_loss = 25.0 * (before[0] - after[0])
    contact_loss = before[1] - after[1]
    return anchor_loss + contact_loss * susceptibility(opposite / maximum)


def score(wt, obs, p, left, right):
    if len(wt) != len(obs) or not 0 <= p < len(wt) or not 0 <= left < right <= len(wt):
        raise ValueError("invalid paired lengths or coordinates")
    w, o = base(wt, p), base(obs, p)
    if UNKNOWN in (w, o) or w == o:
        return 0.0

    aw, dw = acceptor(wt, left), donor(wt, right)
    qa, qd = aw[1] / A_MAX, dw[1] / D_MAX
    fragility = susceptibility(min(qa, qd))
    signals = [
        flank_change(wt, obs, p, left, right, dw),
        native_change(aw, acceptor(obs, left), A_MAX),
        ordered_competition(wt, obs, p, left, right, qa, qd),
    ]
    if 17 <= left - p <= 44:
        signals.append(4.0 * (branch_support(wt, left) - branch_support(obs, left)))

    if left <= p < right:
        distance = min(p - left, right - 1 - p)
        background = 0.35 + 1.2 / (1 + distance)
        loss = buffered_exon_loss(wt, obs, p, left, right)
        gain = exon_cluster(obs, p, left, right) - exon_cluster(wt, p, left, right)
        signals.extend((3.0 * fragility * loss, 1.5 * fragility * gain))
    else:
        distance = left - p if p < left else p - right + 1
        background = 0.2 / (1 + distance / 8.0)

    # C21. Preserve the input order of all retained signals. On a tie,
    # list.index keeps the first maximum. Background remains separate.
    # signals[2] is the unmodified competition signal.
    if (((p in (right, right + 1) and dw[0] > donor(obs, right)[0])
         or (p in (left - 2, left - 1) and aw[0] > acceptor(obs, left)[0]))
            and signals[2] > 0.0 and sum(value > 0.0 for value in signals) >= 2):
        first_peak = signals.index(max(signals))
        signals = [value for i, value in enumerate(signals)
                   if value <= 0.0 or i == first_peak]
    peak = max(0.0, max(signals))
    return fragility * background + 0.75 * peak + 0.25 * sum(signals)


def predict(input_path, output_path):
    if os.path.exists(output_path) and os.path.samefile(input_path, output_path):
        raise ValueError("input and output must differ")
    with open(input_path, encoding="utf-8-sig", newline="") as source:
        rows = csv.DictReader(source, delimiter="\t")
        header = rows.fieldnames or ()
        if len(header) != len(FIELDS) or set(header) != set(FIELDS):
            raise ValueError("expected exactly six V33 input columns")
        with open(output_path, "w", encoding="utf-8", newline="") as target:
            result = csv.writer(target, delimiter="\t", lineterminator="\n")
            result.writerow(("row_id", "score"))
            for row in rows:
                if None in row or None in row.values() or not row["row_id"]:
                    raise ValueError("invalid input row")
                value = score(row["wt"], row["obs"], int(row["pos"]),
                              int(row["left"]), int(row["right"]))
                result.writerow((row["row_id"], format(value, ".8f")))


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    predict(args.input, args.output)


if __name__ == "__main__":
    main()
