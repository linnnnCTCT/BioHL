"""Descriptive rank-error checks only. Never imported by score.py."""
import csv
import math
import statistics
import sys
from pathlib import Path


def table(path):
    with Path(path).open(encoding="ascii") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def features(seq):
    # Strand-invariant flags. Center and ends are two equal halves of 150 bp.
    pairs = list(zip(seq, seq[1:]))
    mask = [a in "CG" for a in seq]
    h = [not any(mask[i-1:i+3]) and "TA" not in seq[i-1:i+3]
         for i in range(1, len(seq)-2)]
    phase = [math.cos(math.tau*14*(i-74)/146) for i in range(149)]
    adj = [a in "CG" and b in "CG" for a,b in pairs]
    same = [a == b and a in "GC" for a,b in pairs]
    hinge = [a in "CT" and b in "AG" for a,b in pairs]
    methyl = [a == b and a in "AT" for a,b in pairs]
    w = [a in "AT" and b in "AT" for a,b in pairs]
    return dict(
        gc_check=sum(mask),
        inner_outer_gc=sum(mask[38:-38])-sum(mask[:37])-sum(mask[-37:]),
        n2=sum(adj), n2_same=sum(same), methyl=sum(methyl),
        yr=sum(hinge), ta=seq.count('TA'), at=seq.count('AT'),
        cg=seq.count('CG'), gc_step=seq.count('GC'), water=sum(h),
        long_mono=max(len(x) for b in "AT" for x in ''.join(
            a if a==b else ' ' for a in seq).split(' ')),
        inner_outer_water=sum(h[37:-37])-sum(h[:36])-sum(h[-36:]),
        n2_major=sum(p*x for p,x in zip(phase,adj)),
        ww_major=sum(p*x for p,x in zip(phase,w)),
        yr_major=sum(p*x for p,x in zip(phase,hinge)))


def ranks(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    result = [None]*len(values)
    i = 0
    while i < len(values):
        j = i+1
        while j < len(values) and values[order[j]] == values[order[i]]:
            j += 1
        for k in order[i:j]:
            result[k] = (i+j+1)/2
        i = j
    return result


def diagnose(data, residuals):
    rows, res = table(data), table(residuals)
    assert len(rows)==len(res)==1849
    assert all(a['id']==b['id'] for a,b in zip(rows,res))
    fs = [features(r["sequence"]) for r in rows]
    errors = [float(r['rank_pred_minus_obs']) for r in res]
    pred = ranks([float(r["predicted"]) for r in res])
    obs = ranks([float(r["observed"]) for r in res])
    assert all(a-b == c for a,b,c in zip(pred,obs,errors))
    print("Pearson correlation with rank error (pred - obs), predicted rank, observed rank")
    for key in fs[0]:
        print(key, *(format(statistics.correlation([f[key] for f in fs],v),".5f") for v in (errors,pred,obs)))


if __name__ == "__main__":
    diagnose(*sys.argv[1:])
