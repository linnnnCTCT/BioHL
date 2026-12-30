"""MS1-v1, C/HL 26. Rotamer differences at fixed WT opening cost. Fixed sequence priors for the supplied measurements only."""
import argparse
import csv
import math
from functools import lru_cache

# Author's rounded priors. One row per residue, no assay data or fitted values.
#       face   vol  bury   polar  ion   helix  sheet
AA = {
    "A": ( .25, 1.0,  .65,  .00,   0,   .00,   .40),
    "C": ( .60, 1.8, 1.15,  .00,   0,   .45,   .25),
    "D": (-.95, 2.0,  .00, 1.00,  -1,   .50,   .60),
    "E": (-.95, 3.0,  .10, 1.00,  -1,   .15,   .55),
    "F": (1.00, 4.4, 2.20,  .00,   0,   .35,   .10),
    "G": (-.30, 0.0,  .00,  .00,   0,  1.00,   .95),
    "H": ( .00, 3.3,  .55,  .80,   0,   .40,   .35),
    "I": (1.00, 4.0, 2.15,  .00,   0,   .30,   .00),
    "K": (-.95, 4.0,  .20, 1.00,   1,   .20,   .45),
    "L": (1.00, 4.0, 2.15,  .00,   0,   .15,   .25),
    "M": ( .80, 3.8, 1.85,  .00,   0,   .10,   .30),
    "N": (-.65, 2.2,  .00, 1.00,   0,   .55,   .50),
    "P": (-.30, 2.1,  .65,  .00,   0,  1.40,  1.15),
    "Q": (-.65, 3.1,  .15, 1.00,   0,   .20,   .45),
    "R": (-.85, 4.5,  .30, 1.00,   1,   .20,   .40),
    "S": (-.40, 1.3,  .05,  .60,   0,   .50,   .45),
    "T": (-.15, 2.3,  .40,  .60,   0,   .55,   .10),
    "V": ( .85, 3.0, 1.65,  .00,   0,   .45,   .00),
    "W": (1.00, 6.1, 2.45,  .25,   0,   .35,   .15),
    "Y": ( .70, 4.8, 1.95,  .35,   0,   .45,   .10),
}

# Residue offsets 1..8 include two full helical turns.
WINDOW = (1.0, 1.0, 1.0, 1.0, .75, .50, .50, .25)


@lru_cache(maxsize=8192)
def environment(seq, i):
    """Latent helix, strand, burial and end weights from WT only. i is zero-based."""
    mass = mean = hc = hs = bc = ha = ba = 0.0
    for d, w in enumerate(WINDOW, 1):
        theta = math.radians(100 * d)
        for sign in (-1, 1):
            j = i + sign * d
            if 0 <= j < len(seq):
                x, _, _, _, _, a, b = AA[seq[j]]
                mass += w
                mean += w * x
                hc += w * x * math.cos(theta)
                hs += w * x * sign * math.sin(theta)
                bc += w * x * (-1)**d
                ha += w * (.35 - a)
                ba += w * (.35 - b)

    # Phase-independent order evidence, excluding the substituted residue.
    scale = math.sqrt(1 + mass)
    eh = math.exp(-.30 + 1.10 * math.hypot(hc, hs) / scale + .70 * ha)
    eb = math.exp(-.65 + 1.10 * abs(bc) / scale + .70 * ba)
    h, b = eh / (1 + eh + eb), eb / (1 + eh + eb)

    # Signed phase now matters. A positive projection points toward a nonpolar face.
    face = h * hc / math.sqrt(1 + mass / 2) + b * bc / scale
    end = min(1.0, (1 + min(i, len(seq) - 1 - i)) / 4)
    odds = (-.75 + 2.0 * AA[seq[i]][0] + .55 * mean / (1 + mass)
            + .95 * face - 1.40 * (1 - end))
    buried = 1 / (1 + math.exp(-odds))
    return h, b, buried, end


def backbone(wt, mut, h, b):
    """Treat P and G separately, since WT can already accommodate a special turn."""
    loop = 1 - h - b

    def energy(aa):
        if aa in "PG":
            return .35 * (h + b)
        return h * AA[aa][5] + b * AA[aa][6]

    cost = energy(mut) - energy(wt)
    if mut == "P":
        cost += .45 + 2.30 * h + 1.90 * b
    elif mut == "G":
        cost += .40 + .60 * h + .55 * b
    if wt == "P":
        cost += .85 + .55 * loop
    elif wt == "G":
        cost += .18 + 1.10 * loop + .30 * (mut in "ITV")
    return cost


def flank_support(seq, i, direction):
    """A turn-capable residue halves the continuity weight beyond each step."""
    transmission = 1.0
    total = 0.0
    for d in range(1, 7):
        j = i + direction * d
        if not 0 <= j < len(seq):
            break
        if seq[j] in "GP":
            transmission *= .5
        total += transmission
    return total / 6.0


@lru_cache(maxsize=8192)
def open_multiplicity(seq, i):
    """Compare actual GP transmission with boundary-only support at this WT site."""
    actual = math.sqrt(flank_support(seq, i, -1) * flank_support(seq, i, 1))
    left = min(i, 6) / 6.0
    right = min(len(seq) - 1 - i, 6) / 6.0
    baseline = math.sqrt(left * right)
    return (.25 + .75 * baseline) / (.25 + .75 * actual)


# For each role, allowable covalent bond counts from C-alpha to a side-chain
# N/O atom. These are coarse topological proxies, not spatial coordinates.
# Columns are donor, acceptor. Histidine can switch the roles of its nitrogens.
ROLES = {
    "S": ({2}, {2}), "T": ({2}, {2}),
    "N": ({3}, {3}), "Q": ({4}, {4}),
    "H": ({3, 4}, {3, 4}), "Y": ({6}, {6}), "W": ({4}, set()),
    "D": (set(), {3}), "E": (set(), {4}),
    "K": ({5}, set()), "R": ({4, 6}, set()),
}


def contact_cost(wt, mut, p, rt):
    """Return closed-state role loss, then the WT cost of losing all roles."""
    r0, q0 = AA[wt][3:5]
    r1 = AA[mut][3]
    if q0 != 0 or wt not in ROLES:
        return (.24 + .36 * p) * max(r0 - r1, 0), (.24 + .36 * p) * r0
    original = ROLES[wt]
    other = ROLES.get(mut, (set(), set()))
    possible = sum(bool(a) for a in original)
    shared = sum(bool(a & b) for a, b in zip(original, other))
    all_lost = rt * r0 * math.log1p(possible)
    return all_lost - rt * r0 * math.log1p(shared), all_lost


# Furthest heavy atom in a side chain, in bonds from C-alpha. The proline
# ring admits the shorter path through the peptide nitrogen.
REACH = {
    "A": 1, "C": 2, "D": 3, "E": 4, "F": 5,
    "G": 0, "H": 4, "I": 3, "K": 5, "L": 3,
    "M": 4, "N": 3, "P": 2, "Q": 4, "R": 6,
    "S": 2, "T": 2, "V": 2, "W": 6, "Y": 6,
}


@lru_cache(maxsize=8192)
def solvent_ratio(seq, i):
    """Relative local opportunity for hydration versus additional contacts."""
    water = contacts = 1.0
    for d in range(1, 7):
        # Fraction of six nested windows that contain this neighbor.
        w = (7 - d) / 6.0
        for j in (i - d, i + d):
            if 0 <= j < len(seq) and seq[j] not in "GP":
                x = AA[seq[j]][0]
                water += w * (1 - x) / 2
                contacts += w * (1 + x) / 2
    return water / contacts


# Counts of side-chain heavy atoms by shortest bond distance from C-alpha.
# Zeros beyond the last occupied shell are implicit.
SHELLS = {
    "A": (1,), "C": (1, 1), "D": (1, 1, 2), "E": (1, 1, 1, 2),
    "F": (1, 1, 2, 2, 1), "G": (), "H": (1, 1, 2, 2),
    "I": (1, 2, 1), "K": (1, 1, 1, 1, 1), "L": (1, 1, 2),
    "M": (1, 1, 1, 1), "N": (1, 1, 2), "P": (1, 2), "Q": (1, 1, 1, 2),
    "R": (1, 1, 1, 1, 1, 2), "S": (1, 1), "T": (1, 2), "V": (1, 2),
    "W": (1, 1, 2, 3, 2, 1), "Y": (1, 1, 2, 2, 1, 1),
}


def displaced(wt, mut):
    """Number of atoms that cannot retain depth, excluding net size change."""
    a, b = SHELLS[wt], SHELLS[mut]
    retained = sum(min(x, y) for x, y in zip(a, b))
    return min(sum(a), sum(b)) - retained


# Number of effective side-chain torsions. The proline ring has no
# independent freely rotatable side-chain bond in this approximation.
CHI = {
    "A": 0, "C": 1, "D": 2, "E": 3, "F": 2, "G": 0, "H": 2,
    "I": 2, "K": 4, "L": 2, "M": 3, "N": 2, "P": 0, "Q": 3,
    "R": 4, "S": 1, "T": 1, "V": 1, "W": 2, "Y": 2,
}


def immobilization(aa, p, rt):
    """Entropy loss for a reference rotamer and one alternative per torsion."""
    k = CHI[aa]
    return rt * (math.log1p(k) - math.log1p((1 - p) * k))


def ddg(seq, i, mut):
    wt = seq[i]
    h, b, p, end = environment(seq, i)
    _, v0, t0, r0, q0, _, _ = AA[wt]
    _, v1, t1, r1, q1, _, _ = AA[mut]
    dv = v1 - v0
    transfer = (.10 + .90 * p) * (t0 - t1)
    packing = (p * (.28 * max(-dv, 0) + .64 * max(dv, 0))
               + .08 * (1 - p) * abs(dv)
               + .35 * p * (wt in "FYW" and mut not in "FYW"))
    # A longer polar tip can extend beyond the WT envelope. Include the
    # shared backbone origin so the native glycine limit remains finite.
    inside = min(1.0, (1 + REACH[wt]) / (1 + REACH[mut]))
    unsatisfied = p * inside * (.65 * max(r1 - r0, 0) + max(abs(q1) - abs(q0), 0))
    rt = 0.00198720425864083 * 300.0
    # One binary packing constraint per displaced atom in the closed state.
    packing += p * rt * math.log(2) * displaced(wt, mut)
    loss_closed, loss_open = contact_cost(wt, mut, p, rt)
    lost = loss_closed + (.20 + .35 * p) * max(q0 * (q0 - q1), 0)
    closed = transfer + packing + unsatisfied + lost + backbone(wt, mut, h, b)
    # A locally released segment loses its native contacts once. This route
    # can relieve side-chain crowding, burial of charge and backbone strain together.
    opening = (p * (t0 + .35 * (wt in "FYW")) + loss_open
               + (.20 + .35 * p) * abs(q0) + .35 * (h + b))
    residual = (.08 * abs(dv) + .40 * (mut == "G") + .45 * (mut == "P")
                + .85 * (wt == "P") + .18 * (wt == "G"))
    # Treat the WT opening cost as an effective free energy including
    # the original side chain. Add only the differential closure penalty.
    closed += immobilization(mut, p, rt) - immobilization(wt, p, rt)
    # Both WT and the measured substitution share the same open-state multiplicity.
    # C13 hydration and C14 reach affect different energy terms.
    opening -= rt * math.log(open_multiplicity(seq, i) * solvent_ratio(seq, i))
    d_free = closed - rt * (math.log1p(math.exp((closed - opening - residual) / rt))
                            - math.log1p(math.exp(-opening / rt)))
    # Boundary-only C03 support, without a second GP attenuation.
    left = min(i, 6) / 6.0
    right = min(len(seq) - 1 - i, 6) / 6.0
    return (.25 + .75 * math.sqrt(left * right)) * d_free


def predict(row):
    seq, observed = row["wt_seq"], row["mut_seq"]
    i, wt, mut = int(row["pos"]) - 1, row["wt"], row["mut"]
    # Verify an existing single-substitution pair without creating any sequences.
    if not (len(seq) == len(observed) and 0 <= i < len(seq)
            and wt in AA and mut in AA and wt != mut
            and seq[i] == wt and observed[i] == mut
            and seq[:i] == observed[:i] and seq[i+1:] == observed[i+1:]):
        raise ValueError("Expected a measured pair with one consistent substitution")
    value = ddg(seq, i, mut)
    if not math.isfinite(value):
        raise ValueError("Non-finite prediction")
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    with open(args.input, encoding="utf-8-sig", newline="") as src, open(
        args.output, "w", encoding="utf-8", newline=""
    ) as dst:
        reader = csv.DictReader(src)
        writer = csv.writer(dst, lineterminator="\n")
        writer.writerow(("id", "ddg"))
        for row in reader:
            writer.writerow((row["id"], repr(predict(row))))


if __name__ == "__main__":
    main()
