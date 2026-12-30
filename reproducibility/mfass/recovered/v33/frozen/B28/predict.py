"""V33 HL B28, version 1.0.0. Independent ranking of supplied paired observations.

All assumptions are fixed in this file. Only individual symbols of the two
observed strings are inspected. There is no reference database or fitting.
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


def donor_loss_buffer(wt, obs, p, right, before):
    """B24. Use the opposing donor block only to buffer a contact loss."""
    after = donor(obs, right)
    offset = p - right
    if (before[0] == after[0] and before[0] > 0.0 and before[1] > after[1]
            and any(offset == j for j, _ in DONOR)
            and all(base(s, right + j) != UNKNOWN
                    for s in (wt, obs) for j, _ in DONOR)):
        other = [(j, table) for j, table in DONOR if j * offset < 0]
        capacity = sum(max(table) for _, table in other)
        points = sum(table[base(obs, right + j)] for j, table in other)
        return (before[1] - after[1]) * susceptibility(points / capacity)
    return native_change(before, after, D_MAX)


def continuous_acceptor(s, left, anchor):
    """B05. A run of length m contributes m*(m-1)/2 endpoint pairs."""
    pairs = run = 0
    for i in range(left - 23, left - 3):
        if base(s, i) in PYRIMIDINE:
            pairs += run
            run += 1
        else:
            run = 0
    contacts = sum(table[base(s, left + j)] for j, table in ACCEPTOR)
    return anchor, contacts + 15.0 * pairs / 190


def acceptor_change(wt, obs, p, left, before):
    """Change just the native term, leaving all competition scores intact."""
    after = acceptor(obs, left)
    if (left - 23 <= p < left - 3
            and all(base(s, i) != UNKNOWN
                    for s in (wt, obs) for i in range(left - 23, left - 3))):
        before = continuous_acceptor(wt, left, before[0])
        after = continuous_acceptor(obs, left, after[0])
    # B25. Buffer observed losses with the unchanged acceptor block.
    adjacent = tuple(j for j, _ in ACCEPTOR)
    upstream = range(-23, -3)
    offset = p - left
    if (before[0] == after[0] and before[0] > 0.0 and before[1] > after[1]
            and (offset in adjacent or offset in upstream)
            and all(base(s, left + j) != UNKNOWN
                    for s in (wt, obs) for j in (*adjacent, *upstream))):
        contacts = sum(table[base(obs, left + j)] for j, table in ACCEPTOR)
        # B28. Use run continuity for the unchanged upstream buffer.
        if offset in adjacent:
            other = continuous_acceptor(obs, left, after[0])[1] - contacts
        else:
            other = contacts
        return (before[1] - after[1]) * susceptibility(other / 15.0)
    return native_change(before, after, A_MAX)


def branch_support(s, left):
    """Use the best supported observed position, allowing for redundancy."""
    best = 0.0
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
        best = max(best, location * points / 8.0)
    return best


def shared_tract(wt, obs, left):
    """Require a known proximal tract with no reference acceptor core.

    Examine only symbols already present in the paired observations. Both
    positions of each tested core must be inside [left - 23, left - 3).
    """
    if left < 23:
        return False
    for s in (wt, obs):
        if base(s, left - 2) != A or base(s, left - 1) != G:
            return False
        if any(base(s, i) == UNKNOWN for i in range(left - 23, left - 3)):
            return False
    return not any(base(wt, i) == A and base(wt, i + 1) == G
                   for i in range(left - 23, left - 4))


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
        # B13. Only a new core exceeding existing local alternatives counts.
        incumbent = challenger = 0.0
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
            locality = 50.0 / (50 + abs(b - boundary))
            support = min(1.0, span / 18.0) * locality
            old_anchor, old_points = site(wt, b)
            if old_anchor:
                # Reference competition includes a core even if it disappears.
                strength = old_anchor * (old_points / maximum) ** 4
                incumbent = max(incumbent, strength * support)
                continue
            new_anchor, new_points = site(obs, b)
            if not new_anchor:
                continue
            # B01. Give single-contact support only to a newly observed
            # acceptor in an otherwise core-free reference tract.
            if (site is acceptor and left - 21 <= b <= left - 3
                    and not old_anchor and shared_tract(wt, obs, left)):
                gain = new_anchor * (new_points / maximum)
            else:
                gain = new_anchor * (new_points / maximum) ** 4
            challenger = max(challenger, gain * support)
        if challenger > incumbent:
            best = max(best, challenger * susceptibility(native_q))
    return 8.0 * best


def exon_support(s, p, left, right):
    """B09. Keep the strongest complete local window, including flanks."""
    best = 0
    for start in range(max(left, p - 6), min(p + 1, right - 6) + 1):
        n = sum(base(s, i) in PURINE for i in range(start, start + 6))
        best = max(best, max(0, n - 3) ** 2)
    return best / 9.0


def exon_cluster(s, p, left, right):
    """Presence of a G triplet overlapping the changed exonic position."""
    for start in range(max(left, p - 2), min(p, right - 3) + 1):
        if all(base(s, i) == G for i in range(start, start + 3)):
            return 1.0
    return 0.0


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
        donor_loss_buffer(wt, obs, p, right, dw),
        acceptor_change(wt, obs, p, left, aw),
        competition(wt, obs, p, left, right, qa, qd),
    ]
    if 17 <= left - p <= 44:
        signals.append(4.0 * (branch_support(wt, left) - branch_support(obs, left)))

    if left <= p < right:
        # B19. Keep the exonic background floor without a proximity bonus.
        background = 0.35
        loss = exon_support(wt, p, left, right) - exon_support(obs, p, left, right)
        gain = exon_cluster(obs, p, left, right) - exon_cluster(wt, p, left, right)
        signals.extend((3.0 * fragility * loss, 1.5 * fragility * gain))
    else:
        distance = left - p if p < left else p - right + 1
        background = 0.2 / (1 + distance / 8.0)

    # Count the strongest adverse signal once and secondary changes by a
    # quarter. Strengthening of native support can decrease the final score.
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
