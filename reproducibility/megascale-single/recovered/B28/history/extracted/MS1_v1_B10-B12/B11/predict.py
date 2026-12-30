"""B11. Retrospective scores for supplied, measured single substitutions only."""
import argparse
import csv
import math
from functools import lru_cache

# Author's coarse priors: methyl-sized volume units above Gly, and signed
# transfer preference in thermal units. Positive means dry environment favored.
CHEM = {
    "A": (1.00,  1), "C": (2.00,  2), "D": (2.25, -3), "E": (3.25, -3),
    "F": (5.00,  4), "G": (0.00,  0), "H": (3.50,  0), "I": (4.00,  4),
    "K": (4.00, -3), "L": (4.00,  4), "M": (4.00,  3), "N": (2.25, -1),
    "P": (2.25,  1), "Q": (3.25, -1), "R": (4.50, -3), "S": (1.25, -1),
    "T": (2.25,  0), "V": (3.00,  3), "W": (6.50,  5), "Y": (5.25,  3),
}
RT = 0.00198720426 * 298.15  # kcal / mol
LOG2, LOG3 = math.log(2), math.log(3)
DONOR, ACCEPTOR = "HKNQRSTWY", "DEHNQSTY"
AROMATIC, BETA_BRANCH = "FHWY", "ITV"


def charge(a):
    return int(a in "KR") - int(a in "DE")


@lru_cache(maxsize=8192)
def context(seq, i):
    """WT-only dry-state probability and regular-backbone occupancy."""
    n = len(seq)

    def affinity(j):
        if j < 0 or j >= n:
            return 0.0
        f = CHEM[seq[j]][1]
        return f / (1 + abs(f))

    def pair(k):
        return affinity(i - k) + affinity(i + k)

    helix = (pair(3) + pair(4) + 0.5 * pair(7)) / 5
    strand = (pair(2) + 0.5 * pair(4)) / 3
    faces = (math.exp(2 * helix) + math.exp(2 * strand)) / 2
    end = max(0, 4 - min(i, n - 1 - i)) / 4
    odds = 0.5 * math.exp(CHEM[seq[i]][1] / 2 - end * LOG2) * faces
    regular = 1 + sum(0 <= j < n and seq[j] not in "GP"
                      for j in (i - 3, i - 2, i - 1, i + 1, i + 2, i + 3))
    return odds / (1 + odds), regular / 8


def transfer(wild, observed, dv):
    """Loss of dry surface and new uncompensated polar burial."""
    fw, fm = CHEM[wild][1], CHEM[observed][1]
    loss = max(fw, 0) - max(fm, 0)
    if loss < 0:
        loss *= math.exp(-abs(dv))
    polar = max(0, max(-fm, 0) - max(-fw, 0))
    return loss + polar


def packing(wild, observed, dv):
    mismatch = sum((wild in group) != (observed in group)
                   for group in (AROMATIC, BETA_BRANCH))
    return max(dv, 0) + 0.5 * max(-dv, 0) + 0.5 * mismatch


def native_contacts(wild, observed):
    lost = sum(wild in group and observed not in group
               for group in (DONOR, ACCEPTOR))
    q = charge(wild)
    return 0.5 * (lost + (abs(q - charge(observed)) if q else 0))


def backbone(wild, observed, regular):
    entropy = LOG2 * ((observed == "G") - (wild == "G"))
    entropy += LOG3 * ((wild == "P") - (observed == "P"))
    strain = 4 * (regular * (observed == "P") + (1 - regular) * (wild == "G"))
    return entropy + strain


@lru_cache(maxsize=512)
def contact_occupancy(seq, wild):
    # Equal exchange over all sites of the same native residue in this WT.
    # Neither substitutions present in the table nor record frequencies enter.
    states = [context(seq, j)[0] for j, aa in enumerate(seq) if aa == wild]
    return math.fsum(states) / len(states)


@lru_cache(maxsize=256)
def constrained_core(seq):
    """Condition the entire WT's burial indicators on a geometric core count."""
    n = len(seq)
    size = math.floor((math.cbrt(n) - 1) ** 3 + 0.5)
    if size == 0:
        return (0.0,) * n
    probs = [context(seq, j)[0] for j in range(n)]

    def count_distributions(values):
        # Coefficients of products of (1-p) + p*z, truncated above size.
        table = [[1.0] + [0.0] * size]
        for p in values:
            row = table[-1]
            table.append([(1 - p) * row[0]] +
                         [(1 - p) * row[k] + p * row[k - 1]
                          for k in range(1, size + 1)])
        return table

    left = count_distributions(probs)
    right = count_distributions(reversed(probs))
    z = left[n][size]
    return tuple(p * math.fsum(left[i][k] * right[n-i-1][size-1-k]
                               for k in range(size)) / z
                 for i, p in enumerate(probs))


def score(seq, i, observed):
    wild = seq[i]
    _, regular = context(seq, i)
    dry = constrained_core(seq)[i]
    dv = CHEM[observed][0] - CHEM[wild][0]
    interior = transfer(wild, observed, dv) + packing(wild, observed, dv)
    # Apply the count constraint only to the interior term. Keep B08 contacts.
    shared = contact_occupancy(seq, wild)
    return RT * (dry * interior + shared * native_contacts(wild, observed)
                 + backbone(wild, observed, regular))


def measured_row(row):
    seq, variant = row["wt_seq"], row["mut_seq"]
    i = int(row["pos"]) - 1
    if not (len(variant) == len(seq) and 0 <= i < len(seq)
            and all(a in CHEM for a in seq) and variant[i] in CHEM
            and seq[i] == row["wt"] and variant[i] == row["mut"]
            and seq[i] != variant[i] and seq[:i] == variant[:i]
            and seq[i + 1:] == variant[i + 1:]):
        raise ValueError("Expected an existing, consistent single-substitution record")
    return score(seq, i, variant[i])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    seen = set()
    results = []
    with open(args.input, encoding="utf-8-sig", newline="") as src:
        reader = csv.DictReader(src)
        if not {"id", "wt_seq", "mut_seq", "pos", "wt", "mut"} <= set(reader.fieldnames or ()):
            raise ValueError("Missing required fields")
        for row in reader:
            key = row["id"]
            if not key or key in seen:
                raise ValueError("Missing or repeated identifier")
            seen.add(key)
            value = measured_row(row)
            if not math.isfinite(value):
                raise ArithmeticError("Non-finite score")
            results.append((key, repr(value)))
    with open(args.output, "w", encoding="utf-8", newline="") as dst:
        writer = csv.writer(dst, lineterminator="\n")
        writer.writerow(("id", "ddg"))
        writer.writerows(results)


if __name__ == "__main__":
    main()
