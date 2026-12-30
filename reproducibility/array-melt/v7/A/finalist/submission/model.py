"""Track A. Record-local sparse representation and frozen linear estimates."""
import json
from pathlib import Path
import numpy as np

def word(xs):
    n=1
    for x in xs:n=n*4+x
    return n

def pair_gc(a):return int(a in (1,2))
def pur(a):return int(a in (0,2))

def describe(seq,db):
    v=tuple("ACGT".index(x) for x in seq)
    first=[i for i,d in enumerate(db) if d=="("]
    last=[i for i,d in enumerate(db) if d==")"][::-1]
    if not first or first[-1]>=last[-1]:return v,(),(),{}
    arm=tuple(v[i] for i in first)
    cap=v[first[-1]+1:last[-1]]
    holes={}
    for i in range(len(first)-1):
        a,b=first[i],first[i+1]
        c,d=last[i+1],last[i]
        if b-a>1 or d-c>1:holes[i]=(v[a+1:b],v[c+1:d][::-1])
    return v,arm,cap,holes

def features(seq,db,blocks):
    v,p,c,gaps=describe(seq,db)
    out={}
    def put(family,*atoms,value=1):
        key=family+":"+",".join(map(str,atoms))
        if value:out[key]=out.get(key,0)+value
    n,h=len(p),len(c)
    put("bias")
    if not n:
        put("empty")
        return out
    put("N",value=n)
    put("strong",value=sum(map(pair_gc,p)))
    put("length",h)
    if h:
        put("edge",value=pur(c[0])+pur(c[-1]))
        put("mixed",value=int({c[0],c[-1]}=={0,2}))
    put("terminal",0,value=pair_gc(p[0]))
    put("terminal",1,value=pair_gc(p[-1]))
    if "nn" in blocks:
        put("end",0,p[0])
        put("end",1,p[-1])
    if "turn" in blocks and 2<=h<=4:
        for j,t in enumerate(c):put("baseC",h,j,t)
        put("endsC",h,c[0],c[-1])
        put("cap",word(c))
    if "position" in blocks:
        put("lengthP",n,h)
        put("geometry",db)
    kind=0 if not gaps else 99 if len(gaps)>1 else next(10*len(x)+len(y) for x,y in gaps.values())
    if "closure" in blocks and 2<=h<=4:
        put("tip",h,p[-1],c[0],c[-1])
        for j,t in enumerate(c):
            put("closeBase",h,p[-1],j,t)
        put("capContact",p[-1],word(c))
        if n>=2:
            put("firstStep",n,p[0],p[1])
            put("lastStep",h,p[-2],p[-1])
    total_gc=sum(map(pair_gc,p))
    if "segment" in blocks and n>=3:
        for side,z in enumerate((p[:3],p[-3:])):
            put("seg3",kind,side,word(z))
            put("general3",side,word(z))
        for j,t in enumerate(p):
            put("placed",kind,n,j,t)
    if "balance" in blocks:
        mid=n//2
        front=sum(map(pair_gc,p[:mid]))
        put("share",kind,front,total_gc-front)
        put("allgc",kind,total_gc)
        put("gcSide",kind,value=front)
        put("concentrate",kind,value=abs(2*front-total_gc))
    if "tip" in blocks and 2<=h<=4 and n>=2:
        put("tipTwo",p[-2],p[-1],word(c))
        put("tipPair",h,p[-2],p[-1],c[0],c[-1])
        put("closeGC",word(c),value=pair_gc(p[-1]))
        put("closePolar",word(c),value=pur(p[-1]))
    if "windows" in blocks:
        for w in (3,4):
            for pos in range(len(v)-w+1):
                put("word",word(v[pos:pos+w]))
    for i,(a,b) in enumerate(zip(p,p[1:])):
        if "couple" in blocks:
            if not i:
                put("interceptK",kind)
                put("pairK",kind,value=sum(map(pair_gc,p)))
                put("topK",kind,p[0])
                put("bottomK",kind,p[-1])
            if i not in gaps:put("stepK",kind,min(4*a+b,4*(3-b)+(3-a)))
        if i not in gaps:
            if "nn" in blocks:
                put("stack",min(4*a+b,4*(3-b)+(3-a)))
            continue
        x,y=gaps[i]
        l,r=len(x),len(y)
        typ=10*l+r
        put("type",typ)
        if "position" in blocks:
            put("outerGap",typ,i)
            put("innerGap",typ,n-i-2)
        if "local" in blocks:
            for arm,z in enumerate((x,y)):
                if z:
                    put("gapSide",typ,arm,word(z))
                    for j,t in enumerate(z):put("gapBase",typ,arm,j,t)
            if l and r:
                put("joint",typ,word(x+y))
                put("opposition",typ,x[0],y[0])
                put("opposition",typ,x[-1],y[-1])
        if "flank" in blocks:
            put("boundary",typ,0,a)
            put("boundary",typ,1,b)
            put("enclose",typ,a,b)
            put("face",typ,0,a,word(x[:1]),word(y[:1]))
            put("face",typ,1,b,word(x[-1:]),word(y[-1:]))
        if "site" in blocks:
            put("site",typ,n,i,word(x+y))
            put("siteOuter",typ,n,i,a)
            put("siteInner",typ,n,i,b)
            for side,z in enumerate((x,y)):
                if z:
                    put("sArm",typ,n,i,side,word(z))
        if "register" in blocks and not (l and r):
            z=x or y
            prev,nxt=(a,b) if x else (3-a,3-b)
            def contact(u,v):
                if u==v:return 2
                if {u,3-v}=={2,3}:return 1
                return 0
            match=(int(prev in z),int(nxt in z),len(set(z)))
            put("repeat",typ,*match)
            put("repeatShared",len(z),*match)
            put("exact",len(z),int(z[0]==prev),int(z[-1]==nxt))
            put("alternate",len(z),contact(z[0],prev),contact(z[-1],nxt))
            for j,t in enumerate(z):
                put("register",len(z),j,contact(t,prev),contact(t,nxt))
                put("stackAcross",len(z),j,t,prev,nxt)
        if "full" in blocks and l+r<=2:
            put("both",typ,a,b,word(x+y))
            if l==r==1:
                put("align",i,x[0],y[0],a)
                put("align2",i,x[0],y[0],b)
            if l*r==0:
                put("sameArm",l+r,a if l else 3-a,b if l else 3-b,word(x or y))
        if "balance" in blocks:
            before=sum(map(pair_gc,p[:i+1]))
            put("siteStr",kind,i,before,total_gc-before)
            put("siteN",kind,i,total_gc)
            put("gapN",typ,word(x+y),total_gc)
            put("whichSide",typ,word(x+y),value=before-(total_gc-before))
        if "bridge3" in blocks:
            pre=p[max(i-2,0):i+1]
            post=p[i+1:i+4]
            for side,z in enumerate((x,y)):
                if z:
                    put("preContact",typ,side,word(pre),z[0])
                    put("postContact",typ,side,word(post),z[-1])
        if "boundary2" in blocks or ("restricted" in blocks and l*r==0 and l+r==2):
            pre=p[max(i-1,0):i+1]
            post=p[i+1:i+3]
            put("preLocal",typ,word(pre),word(x+y))
            put("postLocal",typ,word(post),word(x+y))
            if l+r<=2:
                put("preCombined",typ,word(pre),b,word(x+y))
                put("postCombined",typ,a,word(post),word(x+y))
        if "specific" in blocks and (l==2 or r==2) and l*r==0:
            put("preLong",typ,word(p[max(0,i-2):i+1]),word(x+y))
            put("postLong",typ,word(p[i+1:i+4]),word(x+y))
        if "opposed3" in blocks and l==r==1:
            put("opposedOuter",word(p[max(i-2,0):i+1]),word(x+y))
            put("opposedInner",word(p[i+1:i+4]),word(x+y))
            put("siteFlanked",i,a,b,word(x+y))
        if "commonFace" in blocks and l and r:
            # Express both faces in a common frame, using existing base codes.
            for u,vv,flank in ((x[0],y[0],a),(y[-1],x[-1],3-b)):
                put("commonFace",u,vv,flank)
                put("commonOpp",u,vv)
                cls=2 if u+vv==3 else 1 if {u,vv}=={2,3} else 0
                put("chem",typ,cls,flank)
                put("bulk",typ,pur(u),pur(vv),flank)
            if l==r==2:
                put("crossSide",x[0],y[1])
                put("crossSide",y[0],x[1])
                put("sharedArm",x[0],x[1])
                put("sharedArm",y[1],y[0])
                put("bothOpp",x[0]+y[0]==3,x[1]+y[1]==3)
    return out

def cdf_median(scores,thresholds):
    # Equal-weight isotonic projection of a set of local CDF estimates.
    pools=[]
    for v in scores:
        pools.append((float(v),1))
        while len(pools)>1 and pools[-2][0]*pools[-1][1]>pools[-1][0]*pools[-2][1]:
            a,n=pools.pop()
            b,m=pools.pop()
            pools.append((a+b,n+m))
    cdf=[min(1.,max(0.,s/n)) for s,n in pools for _ in range(n)]
    return float(np.interp(0.5,cdf,thresholds))

def combine(scores,recipe):
    mode=recipe.get("target","direct")
    if mode=="distribution":return cdf_median(scores,recipe["thresholds"])
    if mode=="asinh":return float(0.60*np.sinh(scores[0]))
    if mode=="entropy":return float(scores[0]*(scores[1]-37.0))
    if mode=="aux":return float(scores[0]*(1-310.15/(273.15+scores[1])))
    return float(scores[0])

def load(directory: str):
    root=Path(directory)
    recipe=json.loads((root/'recipe.json').read_text())
    state=json.loads((root/'coefficients.json').read_text())
    coef={k:np.array(t,dtype=float) for k,t in state['coefficients'].items()}
    blocks=frozenset(recipe["blocks"])
    def predict(sequence: str, structure: str) -> float:
        x=features(sequence,structure,blocks)
        raw=np.zeros(state['outputs'])
        for k,t in x.items():
            if k in coef:raw+=t*coef[k]
        if recipe.get("target")=="sideRoot":
            gaps=describe(sequence,structure)[3]
            if len(gaps)==1 and any(not x or not y for x,y in gaps.values()):
                raw[0]=-(raw[2]**2)
            return float(raw[0]*(1-310.15/(273.15+raw[1])))
        return combine(raw,recipe)
    return predict
