"""Private retrospective analysis of already assayed human observations in MFASS-LOCO-R1."""
import numpy as np
from scipy.special import expit
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

def _matrix(cols,n):
    x=np.column_stack(cols).astype(np.float64,copy=False)
    assert x.shape[0]==n and np.isfinite(x).all()
    return x

def _basic(x,u,c):
    cols=[]
    for k in [0,-1,1,-2,2,-3,3,-4,4,-5,5,-6,6]:
        cols.extend(x[:,c+k]==z for z in range(4))
    cols.extend(u==z for z in range(4))
    cols.extend(x[:,c]*4+u==z for z in range(16) if z%5)
    for w in (6,24,80,300,2000):
        for b in (x[:,c-w:c],x[:,c+1:c+1+w]):
            cols.extend((b==z).mean(1) for z in range(4))
    return cols

# Integer compatibility values encode qualitative, fixed positional hypotheses.
_D=np.array([[1,2,0,0],[3,0,0,0],[0,0,5,0],[0,0,14,0],[0,0,0,14],
             [3,-1,2,-1],[3,0,0,0],[0,0,4,0],[0,0,0,2]],float)
_A=np.array([[0,1,0,1]]*15+[[0,2,2,2],[-1,3,-3,2],[14,0,0,0],[0,0,14,0],[1,0,2,0],[0,0,0,1]],float)

def _margins(x,u,c,isD):
    m,l,k=(_D,-3,0) if isD else (_A,-19,-2)
    n=len(x);r=np.arange(l,l+len(m))
    v=x[:,c+np.arange(r.min()-r.max(),r.max()-r.min()+1)]
    val=np.zeros((n,len(m)))
    for j in range(len(m)):val+=m[j,v[:,j:j+len(m)][:,::-1]]
    delta=m[:,u].T-m[:,x[:,c]].T
    # eligibility for the canonical pair, before and after the observed substitution
    target=(2,3) if isD else (0,2)
    ok=np.ones_like(val,dtype=bool); ok2=ok.copy()
    for off,z in enumerate(target,k):
        t=x[:,c+off-r]
        ok&=t==z
        ok2&=np.where(r[None,:]==off,(u==z)[:,None],t==z)
    if not isD:
        # upstream competing AG count, correcting only the two affected indicators
        for p in range(-18,-3):
            q=c+p-r
            ref=(x[:,q]==0)&(x[:,q+1]==2)
            val-=4*ref
            for off,t,nb in [(p,0,x[:,c+1]==2),(p+1,2,x[:,c-1]==0)]:
                if l<=off<=r[-1]:
                    delta[:,off-l]-=4*((nb&(u==t))*1.-(nb&(x[:,c]==t)))
    val-=28
    return r,val,delta,ok,ok2

def _local(x,u,c):
    cols=[]
    for isD in (True,False):
        r,val,delta,ok,ok2=_margins(x,u,c,isD)
        after=val+delta
        for sel,v in [(ok,val),(ok2,after),(ok&~ok2,val),(~ok&ok2,after),
                      (ok&(delta<0),val),(ok2&(delta>0),after)]:
            cols.append(np.where(sel,v,-20).max(1))
        cols.extend([np.where(ok,-delta,0).max(1),np.where(ok2,delta,0).max(1)])
        for j in range(len(r)):
            if not isD and r[j]<-5:continue
            cols.extend((np.where(ok[:,j],val[:,j],-20),np.where(ok[:,j],delta[:,j],0)))
    return cols

def _top(n,i,v,fill=-1000.):
    t=np.full(n,fill)
    np.maximum.at(t,i,v)
    return t
def _sum(n,i,v):
    return np.bincount(i,weights=v,minlength=n)
def _edges(x,c,span=160):
    b=x[:,c-span-2:c+span+2]
    i,j=np.nonzero((b[:,:-3]==0)&(b[:,1:-2]==2))
    r,s=np.nonzero((b[:,2:-1]==2)&(b[:,3:]==3))
    return (i,j-span),(r,s-span)
def _pairs(aa,dd,mode=1):
    i,a=aa;j,d=dd
    amin,amax,ext=(15,150,50) if not mode else (15,99,50)
    ix=np.where(a<=ext)[0]
    first=i[ix]*8192;keys=j*8192+d
    l=np.searchsorted(keys,first+np.maximum(a[ix]+amin,1-ext))
    h=np.searchsorted(keys,first+a[ix]+amax+1)
    m=np.maximum(h-l,0)
    ai=np.repeat(ix,m)
    di=np.arange(len(ai))+np.repeat(l-(m.cumsum()-m),m)
    if mode:
        # Structural prior only. No sample statistics or score weights are stored.
        keep=((d[di]-a[ai])%3==0)&(np.abs(a[ai]+d[di]-1)<=150)
        ai=ai[keep];di=di[keep]
    return ai,di

def _edge_margin(x,u,c,edge,isD):
    i,t=edge
    m,l=(_D,-3) if isD else (_A,-19)
    val=np.full(len(i),-28.)
    for j in range(len(m)):val+=m[j,x[i,c+t+l+j]]
    pos=np.clip(-t-l,0,len(m)-1)
    delta=(m[pos,u[i]]-m[pos,x[i,c]])*((t+l<=0)&(t+l+len(m)>0))
    if not isD:
        for p in range(-18,-3):
            val-=4*((x[i,c+t+p]==0)&(x[i,c+t+p+1]==2))
        for off,z,nb in [(0,0,x[i,c+1]==2),(-1,2,x[i,c-1]==0)]:
            delta-=4*((off-t>=-18)&(off-t<=-4)&nb)*((u[i]==z)*1.-(x[i,c]==z))
    return val,delta

def _fixed(x,u,c,mode):
    n=len(x)
    aa,dd=_edges(x,c)
    ai,di=_pairs(aa,dd,int(mode>=2))
    ac,da=_edge_margin(x,u,c,aa,False)
    do,ddel=_edge_margin(x,u,c,dd,True)
    i=aa[0][ai];a=aa[1][ai];d=dd[1][di]
    av=ac[ai];dv=do[di];ad=da[ai];de=ddel[di]
    w=(av+dv)*0.5
    mx=_top(n,i,w)
    cols=[_top(n,aa[0],ac),_top(n,dd[0],do),np.maximum(mx,-5)]
    for cond in (np.isin(a,[1,2]),np.isin(d,[0,-1]),(a>=-1)&(a<=19),(d>=-5)&(d<=3),
                 (de<0),(ad<0),(d>0)&(a<=0),(a>0),(d<=0)):
        s=_top(n,i[cond],w[cond])
        cols.extend((np.maximum(s,-5),np.clip(s-mx,-20,0)))
    if mode==3:
        e=np.exp(w-mx[i])
        mass=_sum(n,i,e)
        p=e/(mass[i]+np.exp(15-mx[i]))
        vals=[np.ones_like(w),av,dv,ad,de,ad+av,de+dv,d-a,a,d,
              np.maximum(-ad,0),np.maximum(-de,0),np.abs(a),np.abs(d),
              (a>0),(d<=0),(a<=0)&(d>0),(de!=0),(ad!=0),(ad<0),(de<0)]
        vals.extend(d==j for j in range(-5,4))
        vals.extend(a==j for j in range(-1,6))
        cols.extend(_sum(n,i,p*v) for v in vals)
        cols.append(_top(n,i,p,0.))
    return cols

def _train_data(ref,alt):
    return [(ref,alt,2997),(3-ref[:,::-1],3-alt,2996)]
def _fixed_x(x,u,c,t):
    cols=_basic(x,u,c) if t==1 else _local(x,u,c)
    if t>=3:cols+=_fixed(x,u,c,t-2)
    return _matrix(cols,len(x))
def _tree(seed,leaves=7,rate=.085,it=90,minimum=24,l2=2):
    return HistGradientBoostingClassifier(loss='log_loss',max_iter=it,learning_rate=rate,
                max_leaf_nodes=leaves,min_samples_leaf=minimum,l2_regularization=l2,
                early_stopping=False,random_state=seed)
def _fixed_fit(ref,alt,y,block,seed,t):
    v=np.vstack([_fixed_x(x,u,c,t) for x,u,c in _train_data(ref,alt)])
    target=np.tile(y,2)
    weight=np.full(len(v),.5)
    if t==1:
        model=make_pipeline(StandardScaler(),LogisticRegression(C=.01,max_iter=500,random_state=seed))
        return model.fit(v,target,logisticregression__sample_weight=weight,standardscaler__sample_weight=weight)
    return _tree(seed).fit(v,target,sample_weight=weight)


def _geometry(x,u,c):
    n=len(x)
    aa,dd=_edges(x,c,152)
    i,a=aa;j,d=dd
    ix=np.where(a<=80)[0]
    first=i[ix]*8192;keys=j*8192+d
    l=np.searchsorted(keys,first+np.maximum(a[ix]+12,-70))
    h=np.searchsorted(keys,first+a[ix]+100)
    m=np.maximum(h-l,0)
    ai=np.repeat(ix,m)
    di=np.arange(len(ai))+np.repeat(l-(m.cumsum()-m),m)
    length=d[di]-a[ai];mid=a[ai]+d[di]-1
    keep=(length%3==0)&(mid>=-140)&(mid<=160)
    ai,di=ai[keep],di[keep]
    i,a,d=i[ai],a[ai],d[di]
    length=d-a
    av,ad=_edge_margin(x,u,c,(i,a),False)
    dv,de=_edge_margin(x,u,c,(i,d),True)
    stops=np.zeros(len(i),int);newstop=np.zeros(len(i),int)
    for t in range(0,99,3):
        r=a+t
        code=x[i,c+r].astype(int)*16+x[i,c+r+1]*4+x[i,c+r+2]
        affected=(r<=0)&(r>=-2)&(t<length)
        stops+=np.isin(code,[48,50,56])&(t<length)
        if affected.any():
            ix=i[affected]
            correction=(u[ix]*1-x[ix,c].astype(int))*np.left_shift(1,4+2*r[affected])
            newstop[affected]=np.isin(code[affected]+correction,[48,50,56])
    return n,i,a,d,av,dv,ad,de,stops,newstop

def _mass(n,i,w,base):
    mx=np.maximum(base,_top(n,i,w))
    e=np.exp(w-mx[i])
    r=e/(_sum(n,i,e)[i]+np.exp(base-mx[i]))
    return mx,r
def _prior(g):
    n,i,a,d,av,dv,ad,de,stops,newstop=g
    return (av+dv)*.53-8*(stops>0)+np.log((d-a)/75.)*2
def _dist(g,p):
    n,i,a,d,av,dv,ad,de,stops,newstop=g
    dc=(d==0)|(d==-1)
    ac=(a==1)|(a==2)
    core=dc|ac
    dnear=(d>=-5)&(d<=3)
    anear=(a>=-1)&(a<=19)
    ex=(a<=0)&(d>0)
    near=anear|dnear
    return dc,ac,core,dnear,anear,ex,near
def _summaries(g,p,mode=1):
    n,i,a,d,av,dv,ad,de,stops,newstop=g
    dc,ac,core,dnear,anear,ex,near=_dist(g,p)
    dn=(dnear&~dc);an=(anear&~ac)
    ma=av+ad;md=dv+de
    cols=[_sum(n,i,p),_top(n,i,p,0.),_sum(n,i,p*p)]
    for v in [dc,ac,core,dnear,anear,ex,near,(a>0),(d<=0),(ad<0),(de<0),
              core|(dn&(de<0)),newstop,((d==-4)&(de<0)),(ad<0)|(de<0)]:
        cols.append(_sum(n,i,p*v))
    for v in (av,dv,ad,de,ma,md,ad+de,np.minimum(ad,0),np.minimum(de,0),
              np.minimum(ad+de,0),np.maximum(0,ad+de),np.minimum(ma,md),a,d,d-a):
        cols.append(_sum(n,i,p*v))
    if mode>=2:
        for v in [d==j for j in range(-5,4)]+[a==j for j in range(-1,6)]:
            cols.append(_sum(n,i,p*v))
        for v in (ad,de,ma,md,np.minimum(ad+de,0),np.maximum(ad+de,0),av,dv,np.minimum(av,dv)):
            cols.append(_sum(n,i,p*v)/np.maximum(cols[0],1e-12))
        for v in (dc,ac,core,dnear,anear,near,dn&(de<0),an&(ad<0)):
            cols.extend((_top(n,i,p*v,0.),_sum(n,i,p*v*(av+dv)),_sum(n,i,p*v*(ad+de))))
    return cols

def _competition(x,u,c,g,p):
    n,i,a,d,av,dv,ad,de,stops,newstop=g
    cols=[]
    # weighted availability of an overlapping edge matching the recorded alternative
    for isD in (True,False):
        r,val,delta,ok,ok2=_margins(x,u,c,isD)
        for m in ((~ok)&ok2,ok2&(delta>0)):
            best=np.where(m,val+delta,-50)
            arg=r[np.argmax(best,axis=1)]
            hit=m.any(1)
            z=-arg[i]
            change=best.max(1)[i]
            comp=d if isD else a
            other=a if isD else d
            prior=dv if isD else av
            allowed=((z>other+3) if isD else (z<other-3))&hit[i]
            prob=p*allowed
            score=expit((change-prior)/2)
            if isD:dist=z-d
            else:dist=a-z
            for q in (1,change,change-prior,score,dist<0,dist>0,
                      change*(dist<0),change*(dist>0),score*(dist<0),score*(dist>0),
                      (np.abs(dist)<=25),np.exp(-np.abs(dist)/25.),dist%3!=0):
                cols.append(_sum(n,i,prob*q))
    # position- and nucleotide-specific effects of the observed change
    cur=x[:,c]
    py=((u==1)|(u==3))*1.-((cur==1)|(cur==3))
    pur=(u==2)*1.-(cur==2)
    for m in ((a>2)&(a<=25),(a>=-5)&(a<=0),(d>0)&(d<=5),(a<=0)&(d>0)):
        for b in (py,pur):cols.append(_sum(n,i,p*m*b[i]))
    # coarse location summaries
    for q in (np.exp(-np.abs(a)/10),np.exp(-np.abs(d)/10),np.minimum(np.abs(a),np.abs(d)),
              (a>0)&(a<25),(d<=0)&(d>-15),a%3==0,a%3==1):
        cols.append(_sum(n,i,p*q))
    return cols

def _phase_x(x,u,c,t):
    g=_geometry(x,u,c)
    n,i=g[:2]
    w=_prior(g)
    mx,p=_mass(n,i,w,14.)
    cols=_local(x,u,c)+_summaries(g,p,1 if t==6 else 2)
    if t>=8:cols+=_competition(x,u,c,g,p)
    return _matrix(cols,n)


# Soft assignment of reference intervals. Training tables are transient fit state.
def _positions(side):
    return tuple(range(-25,6)) if side==0 else tuple(range(-6,10))
def _links(side):
    if side==0:return [(j,j+1) for j in range(-21,1) if j not in (-3,-2,-1)]
    return [(j,k) for j in (-3,-2,-1,2,3,4,5) for k in (-3,-2,-1,2,3,4,5) if j<k]

def _tables(x,c,g,kind):
    _,i,a,d=g[:4]
    codes=[];stops=g[-2]
    for side,t in enumerate([a,d]):
        single={j:x[i,c+t+j] for j in _positions(side)}
        codes.extend(single.values())
        if kind>=3:codes.extend(single[j]*4+single[k] for j,k in _links(side))
    words=[]
    if kind>=2:
        for j in range(0,99,3):
            r=c+a+j
            val=x[i,r]*16+x[i,r+1]*4+x[i,r+2]
            words.append(np.where(j<d-a,val,np.uint8(64)))
    return codes,words

def _hist(codes,words,p):
    # each direction has half of a row's original weight
    a=np.stack([np.bincount(z,weights=p*.5,minlength=16) for z in codes])
    b=np.zeros(64)
    for z in words:b+=np.bincount(z,weights=p*.5,minlength=65)[:64]
    return a,b

def _contrast(tot,select):
    total,bgt=tot;chosen,sigt=select
    # shrink towards the context background to stabilize sparse cells
    baseline=(total+1)/(total.sum(1,keepdims=True)+16)
    learned=(chosen+180*baseline)/(chosen.sum(1,keepdims=True)+180)
    base=(bgt+1)/(bgt.sum()+64)
    sig=(sigt+3000*base)/(sigt.sum()+3000)
    return np.log(learned/baseline),np.r_[np.clip(np.log(sig/base),-.9,.9),0.]

def _value(g,tables,stats,kind):
    _,i,a,d,av,dv,ad,de,stops,newstop=g
    codes,words=tables;tab,cod=stats
    scores=[];idx=0
    for side in range(2):
        pos=_positions(side)
        rows={j:tab[idx+t] for t,j in enumerate(pos)}
        val=sum(rows[j][codes[idx+t]] for t,j in enumerate(pos))
        idx+=len(pos)
        if kind>=3:
            for j,k in _links(side):
                corr=tab[idx]-(rows[j][:4,None]+rows[k][:4]).ravel()
                val=val+(.7 if side==0 else .45)*corr[codes[idx]]
                idx+=1
        scores.append(val)
    coding=np.zeros(len(i))
    for z in words:coding+=cod[z]
    # initial compatibility remains a weak regularizing term in log space
    w=(scores[0]+scores[1])*.8+.16*(av+dv)+.63*coding-11*(stops>0)+np.log((d-a)/75)*1.6
    return w,scores[0],scores[1],coding

def _intercept(gs,ws):
    # Match a prior expected half of views containing a target, using training only.
    logs=[]
    for g,w in zip(gs,ws):
        n,i=g[:2]
        logs.append(np.log(np.maximum(_sum(n,i,np.exp(np.clip(w,-80,80))),1.e-35)))
    logs=np.concatenate(logs);lo,hi=-30.,40.
    for j in range(36):
        mid=(lo+hi)/2
        if expit(logs-mid).mean()>.5:lo=mid
        else:hi=mid
    return mid

def _pool(hist):
    return tuple(sum(v) for v in zip(*hist))

def _estimate(views,kind):
    gs=[_geometry(*v) for v in views]
    tables=[_tables(x,c,g,kind) for (x,u,c),g in zip(views,gs)]
    ps=[_mass(*g[:2],_prior(g),14.)[1] for g in gs]
    total=_pool([_hist(*t,np.ones_like(p)) for t,p in zip(tables,ps)])
    for _ in range(3):
        selected=_pool([_hist(*t,p) for t,p in zip(tables,ps)])
        stats=_contrast(total,selected)
        vals=[_value(g,t,stats,kind) for g,t in zip(gs,tables)]
        base=_intercept(gs,[v[0] for v in vals])
        ps=[_mass(*g[:2],v[0],base)[1] for g,v in zip(gs,vals)]
    return (kind,stats,base),gs,vals

def _effects(x,u,c,g,profile):
    kind,(tab,cod),base=profile
    n,i,a,d=g[:4]
    cols=[];idx=0
    for side,t in enumerate([a,d]):
        pos=_positions(side)
        rows={j:tab[idx+k] for k,j in enumerate(pos)}
        v=np.zeros(len(i))
        for j in pos:
            sel=t==-j;ix=i[sel]
            v[sel]+=rows[j][u[ix]]-rows[j][x[ix,c]]
        idx+=len(pos)
        if kind>=3:
            for j,k in _links(side):
                corr=tab[idx]-(rows[j][:4,None]+rows[k][:4]).ravel()
                for col,adj,m in [(j,k,4),(k,j,1)]:
                    sel=t==-col;ix=i[sel]
                    fixed=(4//m)*x[ix,c+adj-col]
                    v[sel]+=(.7 if side==0 else .45)*(corr[m*u[ix]+fixed]-corr[m*x[ix,c]+fixed])
                idx+=1
        cols.append(v)
    return cols

def _profile_features(x,u,c,profile,t,g=None,vals=None):
    kind,stats,base=profile
    if g is None:g=_geometry(x,u,c)
    if vals is None:vals=_value(g,_tables(x,c,g,kind),stats,kind)
    n,i,a,d,av,dv,ad,de,stops,newstop=g
    w,aa,dd,coding=vals
    mx,p=_mass(n,i,w,base)
    cols=_local(x,u,c)+_summaries(g,p,2)+_competition(x,u,c,g,p)
    if t>=14:
        ea,ed=_effects(x,u,c,g,profile)
        dc,ac,core,dnear,anear,ex,near=_dist(g,p)
        for v in (ea,ed,ea+ed,np.minimum(ea+ed,0),aa,dd,coding,aa+ea,dd+ed,aa*ea,dd*ed,
                  (ed<0)&dnear,(ea<0)&anear,core*(aa+dd),near*(aa+dd),
                  (ea<-.5)*anear,(ed<-.5)*dnear,(ea<-1)*anear,(ed<-1)*dnear,
                  expit(-ed*2)*dnear,expit(-ea*2)*anear):
            cols.append(_sum(n,i,p*v))
    return _matrix(cols,n)
def _logistic(v,y,seed,C=.005):
    weight=np.full(len(v),.5)
    return make_pipeline(StandardScaler(),LogisticRegression(C=C,max_iter=500,random_state=seed)).fit(
        v,np.tile(y,2),logisticregression__sample_weight=weight,standardscaler__sample_weight=weight)


from scipy.sparse import csr_matrix,hstack
from sklearn.model_selection import GroupKFold
def _composition(x,u,c,g,p):
    n,i,a,d,av,dv,ad,de,stops,newstop=g
    dc,ac,core,dnear,anear,ex,near=_dist(g,p)
    inside=_sum(n,i,p*ex)
    tract=_sum(n,i,p*((a>=3)&(a<=35)))
    cols=[]
    for L in [4,10,24,55]:
        window=x[:,c-L:c+L+1]
        for alphabet in [(0,2),(1,2),(2,),(3,)]:
            fraction=np.isin(window,alphabet).mean(1)
            effect=np.isin(u,alphabet)*1.-np.isin(x[:,c],alphabet)
            cols.extend([fraction*inside,(effect*fraction)*inside])
            if L<=10:cols.extend([fraction*tract,effect*fraction*tract])
    # Existing observation relative to run lengths and local reference composition.
    for vals in ((0,2),(1,3)):
        left=np.isin(x[:,c-12:c],vals)[:,::-1].cumprod(1).sum(1)
        right=np.isin(x[:,c+1:c+13],vals).cumprod(1).sum(1)
        change=np.isin(u,vals)*1.-np.isin(x[:,c],vals)
        for gate in (inside,tract):
            cols.extend([gate*change*(left+right),gate*change*np.minimum(left,right)])
    return cols

def _code(x,r,k):
    q=np.zeros(len(x),dtype=np.int32)
    for z in range(k):q=q*4+x[:,r+z]
    return q

def _observed_codes(x,u,c,k):
    move=(u.astype(np.int32)-x[:,c])
    for j in range(k):
        ref=_code(x,c-j,k)
        # lookup-index offset only for the recorded central allele
        yield ref,ref+move*(4**(k-1-j))
def _counts(x,c,g,p,k):
    n,i,a,d=g[:4]
    use=p>.005
    i,a,d,p=[v[use] for v in (i,a,d,p)]
    # Reference counts, averaged within each interval, using interior and nearby exterior.
    left=np.arange(-68,-12-k+1)
    right=np.arange(10,66-k+1)
    hist=np.zeros((2,4**k))
    def update(ix,pos,weights,b):
        q=np.zeros(len(ix),dtype=np.int32)
        for j in range(k):q=q*4+x[ix,c+pos+j]
        hist[b]+=np.bincount(q,weights=weights,minlength=4**k)
    width=np.maximum(0,d-a-k-7)
    for j in range(0,99-k-7):
        m=width>j
        update(i[m],a[m]+4+j,.5*p[m]/width[m],0)
    for t in left:update(i,a+t,.5*p/(len(left)+len(right)),1)
    for t in right:update(i,d+t,.5*p/(len(left)+len(right)),1)
    return hist
def _word_fit(views,gs,vals,profile,ks):
    stats={}
    for k in ks:
        table=sum(_counts(x,c,g,_mass(*g[:2],v[0],profile[-1])[1],k) for (x,u,c),g,v in zip(views,gs,vals))
        freq=(table+320/(4**k))/(table.sum(1,keepdims=True)+320)
        stats[k]=np.log(freq[0]/freq[1])
    return stats

def _word_x(x,u,c,g,p,stats,full):
    n,i,a,d,av,dv,ad,de,stops,newstop=g
    dc,ac,core,dnear,anear,ex,near=_dist(g,p)
    interior=_sum(n,i,p*ex)
    tract=_sum(n,i,p*((a>=3)&(a<=32)))
    weak=_sum(n,i,p*ex*expit((32-av-dv)/3))
    other=_sum(n,i,p*(~near&~ex))
    cols=[]
    for k,tab in stats.items():
        r,h=[np.stack([tab[q] for q in qlist],axis=1) for qlist in zip(*_observed_codes(x,u,c,k))]
        dif=h-r
        effect=dif.mean(1)
        for value in (r.mean(1),h.mean(1),effect,dif.min(1),dif.max(1)):
            cols.append(interior*value)
        cols.extend([effect*tract,effect*other,effect*weak])
        if full:
            flank=sum(tab[_code(x,c+off,k)] for off in [*range(-16,-k+1),*range(1,18-k)])/(2*(17-k))
            cols.extend([flank*interior,flank*effect*interior,(r.mean(1)-flank)*interior,
                (effect<0)*effect*interior,effect*interior*r.max(1),effect*interior*h.min(1)])
    return cols

def _hashed_words(x,u,c,bins=128):
    n=len(x);idx=[];coefs=[]
    for k in (3,4,5):
        for r,h in _observed_codes(x,u,c,k):
            for values,sign in ((r,-1.),(h,1.)):
                key=values.astype(np.int64)+4**k
                hashed=(key*2654435761)%4294967296
                idx.append((hashed*bins)//4294967296)
                coefs.append(sign*np.where((hashed//2048)%2,1.,-1.)/k)
    return csr_matrix((np.concatenate(coefs),(np.tile(np.arange(n),len(idx)),np.concatenate(idx))),shape=(n,bins))
def _sparse_words(x,u,c):
    n=len(x);mats=[]
    for k in (3,4,5):
        a,b=zip(*_observed_codes(x,u,c,k))
        row=np.tile(np.arange(n),k)
        mats.append(csr_matrix((np.ones(n*k)/np.sqrt(k),(row,np.concatenate(b))),shape=(n,4**k))-
                    csr_matrix((np.ones(n*k)/np.sqrt(k),(row,np.concatenate(a))),shape=(n,4**k)))
    return hstack(mats,format='csr')
def _stack_fit(views,y,block,seed):
    from scipy.sparse import vstack
    X=vstack([_sparse_words(*v) for v in views],format='csr')
    yy=np.tile(y,2);blocks=np.tile(block,2)
    def train(idx):
        if np.unique(yy[idx]).size<2:return None
        return LogisticRegression(C=.25,max_iter=500,random_state=seed).fit(
            X[idx],yy[idx],sample_weight=np.full(len(idx),.5))
    splits=min(4,len(np.unique(blocks)))
    pred=np.zeros(len(yy))
    if splits>1:
        for tr,va in GroupKFold(n_splits=splits).split(X,yy,blocks):
            model=train(tr)
            if model is not None:pred[va]=model.decision_function(X[va]) - model.intercept_[0]
    return train(np.arange(len(yy))),np.split(pred,2)

def _surround(row,profile,stats,t,g=None,vals=None,stack=None):
    x,u,c=row
    if g is None:g=_geometry(x,u,c)
    if vals is None:vals=_value(g,_tables(x,c,g,profile[0]),profile[1],profile[0])
    p=_mass(*g[:2],vals[0],profile[-1])[1]
    cols=[_profile_features(x,u,c,profile,14,g,vals)]
    if t in (21,23,24):cols+=_composition(x,u,c,g,p)
    if t!=21:cols+=_word_x(x,u,c,g,p,stats,t in (23,24))
    if t==25:
        ex=_dist(g,p)[5]
        interior=_sum(len(x),g[1],p*ex)
        cols.extend([stack,stack*interior,stack*_sum(len(x),g[1],p)])
    return _matrix(cols,len(x))

def _fixed_surround(ref,alt,center,t):
    row=(ref,alt,center)
    g=_geometry(*row)
    p=_mass(*g[:2],_prior(g),14.)[1]
    cols=[_phase_x(*row,8)]
    if t in (21,23,24):cols+=_composition(*row,g,p)
    if t!=21:cols.append(_hashed_words(*row).toarray())
    return _matrix(cols,len(ref))


from sklearn.metrics import average_precision_score
from sklearn.ensemble import ExtraTreesClassifier

def _residual(row,g,p,vals=None,profile=None):
    x,u,c=row
    n,i,a,d,av,dv,ad,de,stops,newstop=g
    dc,ac,core,dnear,anear,ex,near=_dist(g,p)
    if profile is None:
        aa=(av-11)*.5;dd=(dv-11)*.5;ea=ad*.5;ed=de*.5
    else:
        aa=vals[1];dd=vals[2]
        ea,ed=_effects(*row,g,profile)
    dn=dnear&~dc;an=anear&~ac
    ld=np.maximum(-ed,0)*dn;la=np.maximum(-ea,0)*an
    wd=expit(1.5-dd);wa=expit(2.5-aa)
    rd=expit(1.5-dd-ed);ra=expit(2.5-aa-ea)
    vals=[(d==-1)&(u[i]==1),dc*wa,ac*wd,(rd-wd)*dn,(ra-wa)*an,rd*ld,ra*la,
          ld*wa,la*wd,rd*dn,ra*an,wd*wa,wd*wa*ex,near*(d-a),core*(d-a),
          wd*ex,wa*ex,wd*(d-a),wa*(d-a),
          (d==-4)*ld,(d==1)*ld,(d==-2)*ld,(a==3)*la,(a==0)*la,
          (a==3)&(u[i]==2),(d==-2)&np.isin(u[i],[1,3]),
          (d==-4)&(x[i,c]==2),(d==1)&(x[i,c]==2)]
    return _matrix([_sum(n,i,p*v) for v in vals],n)

def _represent(row,profile,stats,local=None,stk=None,g=None,vals=None):
    x,u,c=row
    if g is None:g=_geometry(*row)
    if vals is None:vals=_value(g,_tables(x,c,g,profile[0]),profile[1],profile[0])
    v=_surround(row,profile,stats,23,g,vals)
    p=_mass(*g[:2],vals[0],profile[-1])[1]
    if CHOICE==26:
        if stk is None:
            stk=local.decision_function(_sparse_words(*row))-local.intercept_[0] if local is not None else np.zeros(len(x))
        ex=_dist(g,p)[5]
        more=_matrix([stk,stk*_sum(len(x),g[1],p*ex),stk*_sum(len(x),g[1],p)],len(x))
    else:more=_residual(row,g,p,vals,profile)
    return np.column_stack([v,more])

def features(ref,alt,center):
    row=ref,alt,center
    baseline=_fixed_surround(*row,23)
    if CHOICE==26:return baseline
    g=_geometry(*row);p=_mass(*g[:2],_prior(g),14.)[1]
    return np.column_stack([baseline,_residual(row,g,p)])

def _heads(v,y,seed):
    yy=np.tile(y,2);weight=np.full(len(v),.5)
    if CHOICE==29:
        rf=ExtraTreesClassifier(n_estimators=140,max_depth=12,max_features=.22,min_samples_leaf=10,
                                n_jobs=1,random_state=seed).fit(v,yy,sample_weight=weight)
        return [(_logistic(v,y,seed),None),(rf,None)]
    if CHOICE in (26,27):
        tree=_tree(seed,leaves=5,rate=.055,it=150,minimum=24,l2=1.8).fit(v,yy,sample_weight=weight)
        return [(_logistic(v,y,seed),None),(tree,None)]
    lean=slice(None,-28)
    full=_logistic(v,y,seed,C=.0025)
    tree=_tree(seed,leaves=5,rate=.055,it=150,minimum=24,l2=1.8).fit(v,yy,sample_weight=weight)
    base=_logistic(v[:,lean],y,seed,C=.01)
    return [(full,None),(tree,None),(base,lean)]
def _fit_heads(ref,alt,y,block,seed):
    views=_train_data(ref,alt)
    profile,gs,vals=_estimate(views,3)
    stats=_word_fit(views,gs,vals,profile,(3,5,6))
    local,stk=_stack_fit(views,y,block,seed) if CHOICE==26 else (None,[None,None])
    v=np.vstack([_represent(r,profile,stats,local,s,g,val) for r,g,val,s in zip(views,gs,vals,stk)])
    return profile,stats,local,_heads(v,y,seed)
def _head_scores(state,row):
    profile,stats,local,heads=state
    v=_represent(row,profile,stats,local)
    return np.column_stack([h.predict_proba(v if sl is None else v[:,sl])[:,1] for h,sl in heads])
def _weights(ref,alt,y,block,seed):
    # Calibration is a finite inner search over strictly positive mixtures, confined to FIT blocks.
    nsplit=min(4,len(np.unique(block)))
    if nsplit<2:return np.full(3,1/3)
    held1=np.empty((len(y),3));held2=held1.copy()
    for tr,va in GroupKFold(n_splits=nsplit).split(ref,y,block):
        if np.unique(y[tr]).size<2:return np.full(3,1/3)
        m=_fit_heads(ref[tr],alt[tr],y[tr],block[tr],seed)
        x=ref[va];u=alt[va]
        held1[va]=_head_scores(m,(x,u,2997))
        held2[va]=_head_scores(m,(3-x[:,::-1],3-u,2996))
        del m
    best=-1.
    for a in range(1,9):
        for b in range(1,10-a):
            mix=np.array([a,b,10-a-b])*.1
            pred=(held1@mix+held2@mix)*.5
            ap=average_precision_score(y,pred,pos_label=1)
            if ap>best:best=ap;chosen=mix
    return chosen
def fit(ref,alt,y,block,seed):
    if CHOICE==30:weights=_weights(ref,alt,y,block,seed)
    elif CHOICE==28:weights=np.full(3,1/3)
    else:weights=np.full(2,.5)
    return _fit_heads(ref,alt,y,block,seed),weights
def score(state,ref,alt,center):
    heads,weights=state
    return _head_scores(heads,(ref,alt,center))@weights


CHOICE = 26
