"""Existing measured, annotated simple hairpins only. No sequence construction or search."""
import csv, math, hashlib, io, json
from pathlib import Path
from collections import Counter, namedtuple
import numpy as np
RT = 310.15*0.00198720425864083
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load_inputs(p):
    with open(p,newline='',encoding='ascii') as f:
        rows=csv.reader(f,strict=True)
        if next(rows)!=['id','sequence','structure']:raise ValueError('Only the three input columns are accepted')
        obs={}
        for u,s,t in rows:
            if not u or u in obs or not s or set(s)-set('ACGT') or len(s)!=len(t): raise ValueError('invalid record')
            obs[u]=(s,t)
        if not obs:raise ValueError('no records')
        return obs
def save_predictions(p,obs,z):
    if len(obs)!=len(z) or not np.isfinite(z).all():raise ValueError('incomplete or invalid')
    with open(p,'x',newline='',encoding='ascii') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['id','dg37'])
        w.writerows((k,repr(float(v))) for k,v in zip(obs,z))
def read_predictions(p,obs):
    with open(p,newline='',encoding='ascii') as f:
        r=csv.reader(f)
        if next(r)!=['id','dg37']:raise ValueError('header')
        a=list(r); d=dict(a)
    if len(a)!=len(obs) or d.keys()!=obs.keys():raise ValueError('prediction coverage')
    z=np.array([float(d[k]) for k in obs])
    if not np.isfinite(z).all(): raise ValueError('bad value')
    return z
def vienna(obs):
    import RNA
    if RNA.__version__!='2.8.0' or RNA.params_load_DNA_Mathews2004()!=1:raise RuntimeError('require ViennaRNA 2.8.0 DNA')
    cols=[]
    for T,na in [(37,.088),(37,.075),(0,1.),(37,1.),(50,1.)]:
        md=RNA.md()
        md.temperature=float(T); md.salt=na; md.dangles=2; md.noGU=md.noGUclosure=0; md.special_hp=1
        if abs(md.helical_rise-3.4)>1e-5 or abs(md.backbone_length-6.76)>1e-5:raise ValueError('geometry')
        cols.append([float(RNA.fold_compound(s,md).eval_structure(t)) for s,t in obs.values()])
    return np.asarray(cols).T
def physical(obs,cache=None):
    if cache is None: a=vienna(obs)
    else:
        with open(cache) as f:
            r=csv.reader(f); next(r); data={k:tuple(map(float,v)) for k,*v in r}
        if data.keys()!=obs.keys():raise ValueError('cache coverage')
        a=np.array([data[k] for k in obs])
    if not (np.isfinite(a).all() and (abs(a)<100).all()):raise ValueError('outside physical domain')
    V,W,g0,g37,g50=a.T
    S=(g0-g50)/50.
    H=g0+273.15*S
    frac=np.array([(s.count('G')+s.count('C'))/len(s) for s,t in obs.values()])
    lnc=math.log(.088)
    delta=(4.29*frac-3.95)*1e-5*lnc+9.4e-6*lnc**2
    K=H-310.15*(S+H*delta)
    return dict(K88=K,V88=V,V75=W,H=H,g37=g37)
Defect=namedtuple('Defect','d e x y kind flank slide travel')
class Hairpin:
    def __init__(self,s,t):
        if set(t)-set('().'):raise ValueError('structure')
        l=[i for i,c in enumerate(t) if c=='('];r=[i for i,c in enumerate(t) if c==')'][::-1]
        self.l=l;self.r=r;self.s=s;self.t=t
        m=self.m=len(l)
        self.rich=Counter();self.compact=Counter();self.gaps=[];self.steps=[]
        self.P=[s[i]+s[j] for i,j in zip(l,r)]
        self.gc=[int(p in ('GC','CG')) for p in self.P]
        self.cap=''; self.lab='U'
        if len(r)!=m:raise ValueError('unbalanced annotation')
        if not m:return
        if l[0] or r[0]!=len(s)-1 or l[-1]+3>=r[-1]:raise ValueError('simple nested hairpins only')
        def common(k):
            self.rich[k]+=1;self.compact[k]+=1
        R=self.rich;C=self.compact
        common(('terminal',*self.P[0]))
        for d,(i,j,a,b) in enumerate(zip(l,r,l[1:],r[1:]),1):
            x,y=s[i+1:a],s[b+1:j]
            flank=(s[i],s[a],s[b],s[j])
            u,v=len(x),len(y); slide=0; travel=[0,0]
            if u+v==0:
                common(('stack',*flank))
                self.steps.append((d,1+0.5*(self.gc[d-1]+self.gc[d])))
                continue
            if u*v==0 and u+v<=2:
                kind='B'+str(u+v)
                R[('bulge_context',x,y,*flank)]+=1
                C[('bulge_size',u+v)]+=1
                if u+v==1:C[('stack',*flank)]+=1
                else:
                    C[('terminal',s[i],s[j])]+=1;C[('terminal',s[b],s[a])]+=1
                # Exact repeat-equivalence of existing pairs, without changing any input.
                strand=l if x else r
                side=1 if x else -1
                for step,k,lim in [(-1,d-1,d),(1,d,m-d)]:
                    for q in range(lim):
                        z=strand[k+step*q]
                        if s[z]!=s[z-step*side*(u+v)]:break
                        slide+=1; travel[int(step>0)]+=1
            elif u==v and u in (1,2):
                kind='I'+str(u)
                if u==1:
                    R[('single_internal',x,y,*flank)]+=1
                    C[('mismatch_flanks',*flank)]+=1
                else:
                    R[('double_internal',x,y)]+=1; R[('double_flanks',*flank)]+=1
                C[('inner_mismatch',y[-1],s[j],s[i],x[0])]+=1
                C[('inner_mismatch',x[-1],s[a],s[b],y[0])]+=1
            else:raise ValueError('gap outside measurement domain')
            self.gaps.append(Defect(d,m-d,x,y,kind,flank,slide,tuple(travel)))
        self.lab='multi' if len(self.gaps)>1 else self.gaps[0].kind if self.gaps else 'P'
        i,j=l[-1],r[-1]
        cap=self.cap=s[i+1:j]
        common(('closing_mismatch',s[j-1],s[j],s[i],s[i+1]))
        if len(cap) in (3,4):
            R[('loop',cap)]+=1
            C[('loop_middle',cap[1:-1])]+=1
        else:common(('long_loop',))
class Cohort:
    def __init__(self,obs,cache=None):
        self.obs=obs; self.rows=[Hairpin(s,t) for s,t in obs.values()]
        self.E=physical(obs,cache)
        self.active=np.array([h.m>0 for h in self.rows])
