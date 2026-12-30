"""Separate feature modules for the V33 A05 and A06 retrospective comparisons."""
import math
import features as f

# Support is measured only within each recorded observation.
def core(s,b,side):
    if side=="acceptor":
        return float(b>=2 and s[b-2:b]=="AG")
    return {"GT":1.0, "GC":.25}.get(s[b:b+2],0.0)


def competitive_state(s,left,right,side,tables):
    acceptor=side=="acceptor"
    center=left if acceptor else right
    table=tables[side]
    offsets=f.SIDE_OFFSETS[side]
    def mass(b,anchor):
        strength=f.site_value(s,b,table,side)[2]
        return anchor*2.0**(strength/2.0)
    native=mass(center,core(s,center,side))
    upstream=downstream=largest=0.0
    nearest=37
    for b in range(center-36,center+37):
        if b==center or b+offsets[0]<0 or b+offsets[-1]>=len(s):
            continue
        if (acceptor and b>=right) or (not acceptor and b<=left):
            continue
        anchor=core(s,b,side)
        if not anchor:
            continue
        distance=abs(b-center)
        weight=mass(b,anchor)*24.0/(24.0+distance)
        nearest=min(nearest,distance)
        largest=max(largest,weight)
        if b<center:
            upstream+=weight
        else:
            downstream+=weight
    other=upstream+downstream
    denom=native+other+1e-9
    return {"share":native/denom,
            "log_total":math.log2(1.+other),
            "margin":math.log2((native+1e-6)/(largest+1e-6)),
            "nearest":nearest,
            "up":upstream/denom,
            "down":downstream/denom}


def competition(row,tables):
    w,o,p,l,r=row
    x={}
    for side,center in (("acceptor",l),("donor",r)):
        a=competitive_state(w,l,r,side,tables)
        off=f.SIDE_OFFSETS[side]
        b=competitive_state(o,l,r,side,tables) if center-36+off[0]<=p<=center+36+off[-1] else a
        for key in ("share","log_total","margin","nearest"):
            x[f"{side}_existing_{key}"]=a[key]
            x[f"{side}_remaining_{key}"]=b[key]
            x[f"{side}_change_{key}"]=a[key]-b[key]
        x[side+"_change_up"]=b["up"]-a["up"]
        x[side+"_change_down"]=b["down"]-a["down"]
    return x


# Each index uses bases from a real window; never enumerate or construct strings.
PATTERNS=((0,1,2,3,4), (0,1,2,3,4,5), (0,1,3,4), (0,1,4,5), (0,1,5,6))
START=(0,1024,5120,5376,5632)
DIM=5888


def terms(row):
    if f.direct(row):
        return ()
    w,o,p,l,r=row
    lo,hi=(0,l) if p<l else ((l,r) if p<r else (r,len(w)))
    observed=[]
    for t,offsets in enumerate(PATTERNS):
        for i in offsets:
            start=p-i
            if start<lo or start+offsets[-1]>=hi:
                continue
            a=b=0
            for j in offsets:
                u=f.prior.base(w,start+j)
                v=f.prior.base(o,start+j)
                if max(u,v)>3:
                    break
                a=4*a+u
                b=4*b+v
            else:
                observed.append((t,START[t]+a,START[t]+b))
    return observed


def long_effect(row,positions,coefficients):
    z=[0.]*len(PATTERNS)
    beta=coefficients[f.region(row)]
    for k,a,b in positions:
        z[k]+=beta[b]-beta[a]
    x={f"long_{j}":v for j,v in enumerate(z)}
    x.update(long_full=z[0]+z[1], long_spaced=sum(z[2:]),long_overall=sum(z))
    return x
