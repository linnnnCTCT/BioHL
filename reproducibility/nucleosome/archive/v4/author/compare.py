"""Diagnostic signs in matched pairs only. No candidate scoring or estimation."""
import sys
from collections import defaultdict
from itertools import combinations
from diagnose import features, table


def signs(seq):
    aux = features(seq)
    h = [i for i in range(1,len(seq)-2) if set(seq[i-1:i+3])<=set('AT')
         and 'TA' not in seq[i-1:i+3]]
    products = [i for i in range(len(seq)-1) if seq[i:i+2] in ('CA','TG','CG')]
    return dict(
        water=aux["water"], long_mono=aux["long_mono"], methyl=aux["methyl"],
        ta=aux["ta"], at=aux["at"], yr=aux["yr"], hinge=len(products),
        n2_same=aux["n2_same"], n2_opp=aux["n2"]-aux["n2_same"],
        wet_units=sum(i-1 not in h for i in h),
        close_hinges=sum(i-2 in products for i in products),
        ww=aux["methyl"]+aux['ta']+aux['at'],
        inner_water=aux["inner_outer_water"], inner_gc=aux["inner_outer_gc"])


def direction(data, residual):
    bins = defaultdict(list)
    for row,res in zip(table(data),table(residual),strict=True):
        assert row["id"] == res["id"]
        s = row["sequence"]
        bins[s.count("C")+s.count("G")].append(
            (float(res['observed']),float(res['predicted']),signs(s)))
    counts = defaultdict(lambda:[0,0,0])
    for group in bins.values():
        for (x,y,a),(u,v,b) in combinations(group,2):
            if x==u:
                continue
            for key,value in a.items():
                if value==b[key]:
                    continue
                record=counts[key]
                record[0] += 1
                record[1] += (value>b[key])==(x>u)
                record[2] += 0.5 if y==v else (value>b[key])==(y>v)
    print("Equal GC pairs unequal in feature and observed outcome. Higher feature has higher rank")
    print("feature n observed predicted")
    for k,(n,o,p) in counts.items():
        print(k,n,round(o/n,4),round(p/n,4))


if __name__ == "__main__":
    direction(*sys.argv[1:])
