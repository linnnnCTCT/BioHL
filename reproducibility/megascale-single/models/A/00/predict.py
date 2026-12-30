"""HL 00. Fixed, label-free prior for retrospective MS1 single-substitution records."""
import argparse
import csv
import math
from functools import lru_cache
from pathlib import Path
from typing import NamedTuple


class Residue(NamedTuple):
    volume: float
    interior: float
    transfer: float
    helix: float
    strand: float
    charge: float


# Rounded, hand-specified scales. 'interior' is a context-free prior.
# transfer is positive for a residue that prefers a nonaqueous environment.
# helix and strand are dimensionless preferences relative to a neutral residue.
R = {
    #               vol    p0      t      h      e      q
    'A': Residue(  89,   .40,    .83,   .85,  -.18,    0),
    'C': Residue( 109,   .56,   1.30,  -.30,   .38,    0),
    'D': Residue( 111,   .12,   -.96,  -.17,  -.56,   -1),
    'E': Residue( 138,   .10,   -.90,   .72,  -.40,   -1),
    'F': Residue( 190,   .76,   2.16,   .05,   .58,    0),
    'G': Residue(  60,   .28,    .00,  -.97,  -.65,    0),
    'H': Residue( 153,   .30,    .27,   .01,   .08,   .15),
    'I': Residue( 167,   .76,   2.02,  -.07,   .90,    0),
    'K': Residue( 169,   .07,  -1.00,   .45,  -.26,    1),
    'L': Residue( 167,   .73,   2.00,   .58,   .16,    0),
    'M': Residue( 163,   .60,   1.66,   .55,   .10,    0),
    'N': Residue( 114,   .17,   -.24,  -.36,  -.30,    0),
    'P': Residue( 113,   .20,    .39, -1.50, -1.12,    0),
    'Q': Residue( 144,   .18,   -.20,   .48,  -.07,    0),
    'R': Residue( 173,   .12,   -.68,   .28,  -.04,    1),
    'S': Residue(  89,   .23,    .00,  -.28,  -.06,    0),
    'T': Residue( 116,   .32,    .40,  -.37,   .58,    0),
    'V': Residue( 140,   .69,   1.70,  -.26,  1.00,    0),
    'W': Residue( 228,   .71,   2.44,   .07,   .45,    0),
    'Y': Residue( 194,   .56,   1.65,  -.20,   .59,    0),
}


@lru_cache(maxsize=8192)
def environment(seq, i):
    """Local mixture weights and signed charge field, conditional on the WT."""
    center = R[seq[i]]
    edge = math.exp(-min(i, len(seq) - 1 - i) / 1.80)
    window = {j - i: R[seq[j]] for j in range(max(i - 7, 0), min(i + 8, len(seq)))}
    inner = [v for k, v in window.items() if abs(k) <= 4]
    h = sum(v.helix for v in inner) / len(inner)
    e = sum(v.strand for v in inner) / len(inner)

    # Use only neighbors for hydrophobic density and same-face evidence.
    hydro = {k: (v.interior - .36) / .40 for k, v in window.items() if k}
    density = sum(z for k, z in hydro.items() if abs(k) <= 5) / 10
    helix_face = sum(z * math.cos(math.radians(100 * k)) *
                     (1 if abs(k) <= 4 else .45) for k, z in hydro.items()) / 6
    strand_face = sum(z * (-1) ** abs(k) for k, z in hydro.items()
                      if abs(k) <= 4) / 8

    # Effective propensities, not a secondary-structure assignment.
    breaks = sum((seq[i+k] == 'P') + .50 * (seq[i+k] == 'G')
                 for k in window if 0 < abs(k) <= 2)
    helix = math.exp(.24 + 2.8 * h + .42 * center.helix +
                     1.25 * abs(helix_face) - .63 * breaks - 1.75 * edge)
    strand = math.exp(.08 + 2.8 * e + .50 * center.strand +
                      1.20 * abs(strand_face) - .43 * breaks - 1.50 * edge)
    total = 1 + helix + strand
    ph, pe, pc = helix / total, strand / total, 1 / total

    face = (helix * helix_face + strand * strand_face) / (helix + strand)
    prior = center.interior
    logit = math.log(prior / (1 - prior)) + 1.45 * density + 1.65 * face
    burial = 1 / (1 + math.exp(-logit))
    field = sum(v.charge * (.00, .085, .040 + .070 * pe, .035 + .090 * ph,
                              .030 + .085 * ph + .035 * pe)[abs(k)]
                for k, v in window.items() if 0 < abs(k) <= 4)
    return burial, ph, pe, pc, field, edge


def backbone(w, m, ph, pe, pc):
    """Account separately for restrictions associated with Gly and Pro."""
    a, b = R[w], R[m]
    if w == 'G':
        loss = .22 + .90 * pc + .43 * (m in 'IVT') + .22 * (m in 'FYW')
        return loss + (1.15 if m == 'P' else 0)
    if w == 'P':
        return .50 + .48 * pc + .38 * (m == 'G')
    if m == 'P':
        return 2.76 * ph + 2.24 * pe + .25 * pc
    if m == 'G':
        return .97 * ph + .67 * pe + .12 * pc
    return .50 * ph * (a.helix - b.helix) + .38 * pe * (a.strand - b.strand)


def estimate(seq, i, m):
    """Return measured-record estimate in kcal/mol, positive for destabilization."""
    w = seq[i]
    a, b = R[w], R[m]
    burial, ph, pe, pc, field, edge = environment(seq, i)
    transfer_loss = a.transfer - b.transfer
    volume_gain = b.volume - a.volume
    dq = b.charge - a.charge
    polar_loss = (w in 'DENQHKRSTY') * (1.0 if m not in 'DENQHKRSTY' else .40)
    ring_loss = (w in 'FYW') and (m not in 'FYW')
    same_family = any(w in g and m in g for g in ('ILVM', 'FYW', 'DE', 'KR', 'ST', 'NQ'))
    baseline = (.045 if same_family else .14) + .05 * abs(transfer_loss)
    transfer = .88 * max(transfer_loss, 0) + .28 * min(transfer_loss, 0)
    packing = .013 * max(-volume_gain, 0) + .017 * max(volume_gain, 0)
    if w == 'G':
        packing *= .48  # the separate Gly term already accounts for crowding
    interior = (transfer + packing + .47 * polar_loss + .42 * ring_loss
                + .39 * max(abs(b.charge) - abs(a.charge), 0) + .18 * abs(dq))
    exposed = (-.055 * transfer_loss + .08 * polar_loss + .09 * ring_loss
               + .085 * abs(dq) + .0009 * max(volume_gain, 0))
    side = burial * interior + (1 - burial) * exposed
    conformation = backbone(w, m, ph, pe, pc)
    return (1 - .75 * edge) * (baseline + side + conformation + dq * field)


def predict(source, target):
    if source.resolve() == target.resolve():
        raise ValueError('input and output must differ')
    seen = set()
    required = {'id', 'wt_seq', 'mut_seq', 'pos', 'wt', 'mut'}
    with source.open('r', encoding='utf-8-sig', newline='') as src, \
            target.open('w', encoding='utf-8', newline='') as dst:
        rows = csv.DictReader(src)
        if not required.issubset(rows.fieldnames or []):
            raise ValueError('missing required MS1 columns')
        out = csv.writer(dst, lineterminator='\n')
        out.writerow(('id', 'ddg'))
        for row in rows:
            key = row['id']
            if not key or key in seen:
                raise ValueError('blank or duplicate input ID')
            seen.add(key)
            seq, alt = row['wt_seq'], row['mut_seq']
            i, w, m = int(row['pos']) - 1, row['wt'], row['mut']
            if not (0 <= i < len(seq) == len(alt) and w != m and m in R
                    and w == seq[i] and m == alt[i] and set(seq) <= R.keys()
                    and seq[:i] == alt[:i] and seq[i+1:] == alt[i+1:]):
                raise ValueError('inconsistent single-substitution record')
            y = estimate(seq, i, m)
            if not math.isfinite(y):
                raise ArithmeticError('non-finite prediction')
            out.writerow((key, format(y, '.12g')))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', required=True, type=Path)
    p.add_argument('--output', required=True, type=Path)
    args = p.parse_args()
    predict(args.input, args.output)
