"""A19 through A21. Reference-only covariates for an individual observed pair."""
import math

import a11_score
import features as f
import prior


def composition(wt, start, stop):
    """Summary of the recorded interval, omitting unknown symbols from proportions."""
    counts=[0]*4
    n_pairs=n_repeats=run=longest=0
    last=None
    for i in range(max(0,start),min(stop,len(wt))):
        code=prior.base(wt,i)
        if code==prior.UNKNOWN:
            run=0
            last=None
            continue
        counts[code]+=1
        if last is not None:
            n_pairs+=1
            n_repeats+=int(code==last)
        run=run+1 if code==last else 1
        longest=max(longest,run)
        last=code
    n=max(1,sum(counts))
    fractions=[count/n for count in counts]
    a,c,g,t=fractions
    return dict(A=a,C=c,G=g,T=t,GC=g+c,purine=a+g,
                entropy=-math.fsum(x*math.log2(x) for x in fractions if x),
                repeat=n_repeats/max(1,n_pairs),longest=longest)


def profile(wt,left,right):
    """No observations from any other row enter this reference profile."""
    anchor_a,points_a=prior.acceptor(wt,left)
    anchor_d,points_d=prior.donor(wt,right)
    a=points_a/prior.A_MAX
    d=points_d/prior.D_MAX
    result=dict(exon_length=right-left,acceptor=a,donor=d,
                acceptor_anchor=anchor_a,donor_anchor=anchor_d,
                weaker=min(a,d),imbalance=abs(a-d),branch=prior.branch_support(wt,left))
    for width in (10,20,35):
        x=composition(wt,left-3-width,left-3)
        result[f"upstream_py_{width}"]=x["C"]+x["T"]
    blocks=dict(up=composition(wt,0,left),exon=composition(wt,left,right),
                down=composition(wt,right,len(wt)))
    for name,x in blocks.items():
        for key,value in x.items():
            result[f"{name}_{key}"]=value
    for key in ("GC","purine","entropy","repeat"):
        for side in ("up","down"):
            result[f"contrast_{side}_{key}"]=blocks["exon"][key]-blocks[side][key]
    return result


def apply(row,score,layer):
    if f.direct(row):
        return score
    wt,_,_,left,right=row
    ratio=a11_score.forest_mean(profile(wt,left,right),layer)
    c=math.sqrt(max(.25,min(4.,ratio)))
    return c*score/(1.+(c-1.)*score)
