"""MS1-v1, C/HL 00. Fixed sequence priors for the supplied measurements only."""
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
    unsatisfied = p * (.65 * max(r1 - r0, 0) + max(abs(q1) - abs(q0), 0))
    lost = ((.24 + .36 * p) * max(r0 - r1, 0)
            + (.20 + .35 * p) * max(q0 * (q0 - q1), 0))
    return (.35 + .65 * end) * (
        transfer + packing + unsatisfied + lost + backbone(wt, mut, h, b)
    )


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
