"""MFASS-LOCO-R1 B. Only retrospective use with the protocol's measured observations."""
import numpy as np
C0=2997

def _views(ref,alt):
    yield ref,alt,C0
    yield 3-ref[:,::-1],3-alt,ref.shape[1]-1-C0

def _logistic(t):
    return 1./(1.+np.exp(-np.clip(t,-50.,50.)))

def _cols(n,*z):
    return np.column_stack([np.broadcast_to(a,(n,)) for a in z])

def _sum(n,i,v):
    return np.bincount(i,weights=v,minlength=n).astype(float,copy=False)

def _priors():
    # Entry = dimensionless favorable contact energy (minus free energy/kT).
    # Fixed relative propensities, not imported scores. Obligatory pair is the zero.
    d=np.log(4*np.array([
        [.31,.36,.17,.16],[.60,.13,.15,.12],[.10,.035,.80,.065],
        [.25]*4,[.25]*4,[.61,.035,.31,.045],[.70,.07,.10,.13],
        [.08,.05,.78,.09],[.17,.16,.19,.48]]))
    d[3]=[-8,-8,0,-8]
    d[4]=[-8,-4,-8,0]
    h=np.linspace(.605,.785,17)
    a=np.log(4*np.vstack([np.column_stack([.56*(1-h),.48*h,.44*(1-h),.52*h]),
                          [.03,.66,.006,.304],[.25]*4,[.25]*4,
                          [.24,.14,.49,.13],[.27,.21,.24,.28]]))
    a[18]=[0,-8,-8,-8]
    a[19]=[-8,-8,0,-8]
    return dict(a=a,d=d,exclusion=3.5,low=-90.,high=90.,cap=120,lower=15,null=900.,
                slope=1.25,cut=1.6)

def _sites(ref,alt,c,st,kind):
    lo,hi,first,last,atom1,atom2=((-145,85,-20,1,0,2) if kind=='a' else (-85,145,-3,5,2,3))
    k=-2 if kind=='a' else 0
    x=ref[:,c+lo+k:c+hi+k+2]
    i,j=np.nonzero((x[:,:-1]==atom1)&(x[:,1:]==atom2))
    pos=j+lo
    grid=np.arange(first,last+1)
    nts=ref[i[:,None],c+pos[:,None]+grid]
    e=st[kind][np.arange(grid.size),nts].sum(1)
    delta=np.zeros(len(i))
    use=(-pos>=first)&(-pos<=last)
    ci=-pos[use]-first
    ii=i[use]
    delta[use]=st[kind][ci,ref[ii,c]]-st[kind][ci,alt[ii]]
    if kind=='a':
        # Earlier AG and the observed substitution's exact gain/loss of this obstruction.
        pre=((nts[:,:17]==0)&(nts[:,1:18]==2)).sum(1)
        e-=st['exclusion']*np.minimum(pre,1)
        change=np.zeros(len(i))
        for j0 in (-1,0):
            ok=(j0-pos>=-20)&(j0-pos<=-4)
            g=i[ok]
            left=ref[g,c+j0]
            right=ref[g,c+j0+1]
            before=(left==0)&(right==2)
            after=((alt[g] if j0==0 else left)==0)&((right if j0==0 else alt[g])==2)
            change[ok]+=after.astype(float)-before
        delta+=st['exclusion']*(np.minimum(pre+change,1)-np.minimum(pre,1))
    return i,pos,e,delta,nts

def _pairs(n,a,d):
    # Sparse within-record cross product. No mixing across rows.
    ia,id_=a[0],d[0]
    counts=np.bincount(id_,minlength=n)
    repeats=counts[ia]
    ai=np.repeat(np.arange(len(ia)),repeats)
    idx=np.cumsum(counts)-counts
    di=idx[ia[ai]]+np.arange(len(ai))-(np.cumsum(repeats)-repeats)[ai]
    return ai,di

def _fit_limits(st,ref,alt):
    # Detect density edges of paired high-contact anchors. A common 1/2 per view.
    lengths=np.zeros(61)
    offsets=np.zeros(241)
    for r,s,c in _views(ref,alt):
        aa,dd=[_sites(r,s,c,st,k) for k in 'ad']
        a=tuple(v[aa[2]>=3] for v in aa)
        d=tuple(v[dd[2]>=3] for v in dd)
        u,v=_pairs(len(r),a,d)
        L=d[1][v]-a[1][u]
        z=(a[1][u]+d[1][v])//2
        ok=(L>=15)&(L<=150)&(L%3==0)&(np.abs(z)<=110)
        lengths+=.5*np.bincount(L[ok]//3,minlength=61)
        offsets+=.5*np.bincount(z[ok]+120,minlength=241)
    def edge(profile,lo,hi,w,rising):
        contrast=[profile[t:t+w].sum()-profile[t-w:t].sum() for t in range(lo,hi+1)]
        return int(lo+np.argmax(np.array(contrast)*(1 if rising else -1)))
    st.update(low=edge(offsets,30,80,7,True)-120,high=edge(offsets,160,220,7,False)-120,
              cap=3*(edge(lengths,27,41,3,False)-1))

def _weights(n,st,a,d,framed):
    ai,di=_pairs(n,a,d)
    u,v=a[1][ai],d[1][di]
    L=v-u
    z=.5*(u+v)
    ok=(L>=st['lower'])&(L<=st['cap'])&(z>=st['low'])&(z<st['high'])
    if framed:
        ok&=L%3==0
    ai,di=ai[ok],di[ok]
    i=a[0][ai]
    # Favor longer exons under a soft polymer length/ascertainment prior.
    weight=np.exp(a[2][ai]+d[2][di])*(L[ok]/75.)**1.5
    return ai,di,i,weight

def _simple(n,st,a,d,mode):
    def local(site,cut):
        ix,_,e,delta,_=site
        w=np.exp(e)
        loss=-np.expm1(-np.maximum(delta,0.))
        z=_sum(n,ix,w)+cut
        return _sum(n,ix,w*loss)/z,_sum(n,ix,w*np.maximum(delta,0.))/z
    ld,dd=local(d,120.)
    if mode=='U1':
        return ld,_cols(n,ld,dd)
    la,da=local(a,180.)
    indep=1-(1-la)*(1-ld)
    if mode=='separate':
        return indep,_cols(n,ld,dd,la,da)
    ai,di,i,w=_weights(n,st,a,d,mode!='pair')
    z=_sum(n,i,w)+st['null']
    ad,dd0=a[3][ai],d[3][di]
    de=np.maximum(ad+dd0,0.)
    # Destabilized fraction or thresholded loss of commitment.
    loss=-np.expm1(-de)
    if mode=='threshold':
        h=np.minimum(a[2][ai],d[2][di])
        h2=np.minimum(a[2][ai]-ad,d[2][di]-dd0)
        loss=np.maximum(_logistic(st['slope']*(h-st['cut']))-_logistic(st['slope']*(h2-st['cut'])),0.)
    def mean(t):
        return _sum(n,i,w*t)/z
    return mean(loss),_cols(n,ld,dd,la,da,mean(1.),mean(de),mean(ad),mean(dd0),
        mean(a[2][ai]),mean(d[2][di]),mean(ad>0),mean(dd0>0))

def _initial():
    st=_priors()
    st.update(null=15.,ta=1.,td=1.,tp=-.8,coupling={},theta=.5)
    return st

def _contact_fit(st,ref,alt):
    # One pass. Estimate marginal propensities and residual contact coupling
    # on weighted canonical complexes. Per-observation view weights sum to one.
    idx={'d':((2,7),(1,6),(5,6),(6,7),(7,8),(1,2)),'a':((17,20),)}
    cnt={k:np.zeros_like(st[k]) for k in 'ad'}
    pairs={(k,l,m):np.zeros((4,4)) for k in 'ad' for l,m in idx[k]}
    for r,h,c in _views(ref,alt):
        a,d=(_sites(r,h,c,st,k) for k in 'ad')
        ai,di,i,w=_weights(len(r),st,a,d,True)
        p=.5*w/(_sum(len(r),i,w)[i]+st['null'])
        for site,k,ii in ((a,'a',ai),(d,'d',di)):
            wt=_sum(len(site[0]),ii,p)
            nt=site[-1]
            for j in range(nt.shape[1]):
                cnt[k][j]+=np.bincount(nt[:,j],weights=wt,minlength=4)
            for l,m in idx[k]:
                pairs[(k,l,m)]+=np.bincount(4*nt[:,l]+nt[:,m],weights=wt,minlength=16).reshape(4,4)
    for k in 'ad':
        old=st[k]
        p=cnt[k]+320.*np.exp(old)*.25
        new=np.log(4*p/p.sum(1)[:,None])
        core=slice(18,20) if k=='a' else slice(3,5)
        new[core]=old[core]
        st[k]=new
    if SPEC.get('link'):
        for (k,l,m),z in pairs.items():
            expected=z.sum(0)[None,:]*z.sum(1)[:,None]/max(z.sum(),1.e-9)
            st['coupling'][(k,l,m)]=.65*np.clip(np.log((z+5.)/(expected+5.)),-2.,2.)

def _contact(r,h,c,st,k):
    i,pos,e,delta,nt=_sites(r,h,c,st,k)
    first=-20 if k=='a' else -3
    for (kind,l,m),g in st['coupling'].items():
        if k!=kind:
            continue
        e+=g[nt[:,l],nt[:,m]]
        for j in (l,m):
            b=pos==-first-j
            delta[b]+=g[nt[b,l],nt[b,m]]-g[h[i[b]] if j==l else nt[b,l],
                                           h[i[b]] if j==m else nt[b,m]]
    return i,pos,e,delta,nt

def _complex(st,r,h,c):
    a,d=(_contact(r,h,c,st,k) for k in 'ad')
    ai,di,i,w=_weights(len(r),st,a,d,True)
    q=dict(i=i,u=-a[1][ai],v=-d[1][di],ea=a[2][ai],ed=d[2][di],
           da=a[3][ai],dd=d[3][di],w=w,n=len(r))
    return q

def _norm(q,st):
    q['p']=q['w']/(_sum(q['n'],q['i'],q['w'])[q['i']]+st['null'])

def _avg(q,v):
    return _sum(q['n'],q['i'],q['p']*v)

def _sat(d,e,cut,slope=1.):
    # Fraction of formerly occupied complexes lost, conditional on binding.
    return -np.expm1(-slope*np.maximum(d,0.))*_logistic(slope*(cut-e+d))

def _depletion(q,st):
    a,d=q['da'],q['dd']
    et,ed=q['ea'],q['ed']
    tract=q['u']<-3
    if SPEC.get('proof'):
        # Two inspections: release at either one aborts commitment.
        la=_sat(a,et,np.where(tract,st['tp'],st['ta']))
        ld=_sat(d,ed,st['td'])
        la=1-(1-la)**2
        ld=1-(1-ld)**2
    else:
        la=_sat(a,et,np.where(tract,st['tp'],st['ta']))
        ld=_sat(d,ed,st['td'])
    return 1.-(1.-la)*(1.-ld)

def _estimate_cut(st,ref,alt,y):
    # Moment balance on binding-damaging, non-obligate contacts. The two
    # directions carry 1/2 each. Soft weights suppress non-binding states.
    samples={k:[] for k in ('ta','td','tp')}
    for r,h,c in _views(ref,alt):
        q=_complex(st,r,h,c)
        _norm(q,st)
        for k,d,e,m in [
            ('ta',q['da'],q['ea'],(q['u']==-3)|(q['u']>=0)),
            ('tp',q['da'],q['ea'],q['u']<-3),
            ('td',q['dd'],q['ed'],(q['v']<0)|(q['v']>=2))]:
            sel=m&(d>.25)
            samples[k].append((d[sel],e[sel],.5*q['p'][sel]**2,y[q['i'][sel]]))
    for k,arr in samples.items():
        delta,energy,weight,target=map(np.concatenate,zip(*arr))
        def balance(t):
            loss=_sat(delta,energy,t)
            if SPEC.get('proof'):
                loss=1.-(1.-loss)**2
            return np.dot(weight,loss-target)+1.5*(t-st[k])
        lo,hi=-4.,5.
        for _ in range(32):
            mid=(lo+hi)/2
            if balance(mid)>0:
                hi=mid
            else:
                lo=mid
        st[k]=(lo+hi)/2

def _pair_features(q):
    u,v,ea,ed,da,dd=[q[k] for k in ('u','v','ea','ed','da','dd')]
    vals=[1,ea,ed,ea+ed,np.minimum(ea,ed),da,dd,np.maximum(da,0),np.maximum(dd,0),
          (u>=0)&(v<0),v<0,u<0,u-v]
    for offset,left,right,e,delta in [(u,-20,1,ea,da),(v,-3,5,ed,dd)]:
        for j in range(left,right+1):
            mask=offset==j
            vals.extend([mask,mask*delta,mask*e,mask*(e-delta)])
    return vals

def _at(r,h,c,rows,pos,k,st):
    # Only evaluate contacts on the two measured alleles, one atom at a time.
    first=-20 if k=='a' else -3
    def atom(j,obs):
        off=pos+j
        b=r[rows,c+off]
        return np.where(off==0,h[rows],b) if obs else b
    def energy(obs):
        core=-2 if k=='a' else 0
        l,m=(0,2) if k=='a' else (2,3)
        ok=(atom(core,obs)==l)&(atom(core+1,obs)==m)
        e=sum(st[k][j,atom(first+j,obs)] for j in range(len(st[k])))
        for (t,left,right),g in st['coupling'].items():
            if k==t:
                e+=g[atom(first+left,obs),atom(first+right,obs)]
        if k=='a':
            flag=np.zeros(e.shape,dtype=bool)
            for j in range(-20,-3):
                flag|=(atom(j,obs)==0)&(atom(j+1,obs)==2)
            e-=flag*st['exclusion']
        return np.where(ok,np.exp(e),0.)
    return energy(False),energy(True)

def _gain(q,r,h,c,st,k):
    # Increased affinity of other sites that share the perturbed atom.
    js=np.arange(-5,4) if k=='d' else np.arange(-1,21)
    w,z=_at(r,h,c,np.arange(len(r))[:,None],js[None,:],k,st)
    inc=np.maximum(z-w,0.)
    i,u,v=q['i'],q['u'],q['v']
    gain=np.zeros(len(i))
    formed=np.zeros(len(i))
    for j,pos in enumerate(js):
        dist=np.abs(pos+(v if k=='d' else u))
        span=(pos+u) if k=='d' else (-v-pos)
        geom=(dist>0)&(span>=15)&(span<=150)
        weight=geom*np.exp(-dist/55.)
        gain+=weight*inc[i,j]
        formed+=weight*inc[i,j]*(w[i,j]==0)
    denom=np.exp(q['e'+k]-q['d'+k])+np.exp(st['t'+k])
    return gain/(gain+denom),formed/(formed+denom)

def _bypass(q,r,h,c,st,k):
    # Nearby shifted sites within one to three codons can preserve part of inclusion.
    off=q['u'] if k=='a' else q['v']
    eligible=(q['d'+k]>0)&(np.abs(off)<=6)
    t=np.flatnonzero(eligible)
    shifts=np.array([-9,-6,-3,3,6,9])
    w,z=_at(r,h,c,q['i'][t,None],shifts[None,:]-off[t,None],k,st)
    wsum=(z*np.exp(-np.abs(shifts)/5.)).sum(1)
    rescue=np.zeros(len(off))
    rescue[t]=wsum/(wsum+np.exp(1.5))
    return rescue

def _branch(q,r,h,c):
    # Marginalize branch contacts over plausible distances, favoring intermediate spacing.
    i=q['i'];u=q['u']
    def atom(j,obs):
        off=j-u
        x=r[i,c+off]
        return np.where(off==0,h[i],x) if obs else x
    def total(obs):
        w=np.zeros(len(i))
        more=np.zeros(len(i),dtype=bool)
        prev=atom(-19,obs)
        for b in range(17,41):
            if b>20:
                last=atom(-b+1,obs)
                more|=(last==0)&(prev==2)
                prev=last
            left=atom(-b-3,obs)
            right=atom(-b+1,obs)
            pu=(left==1)|(left==3)
            pv=(right==1)|(right==3)
            ef=2.9*(atom(-b,obs)==0)+1.45*(atom(-b-2,obs)==3)+.55*pu+.65*pv
            w+=np.exp(ef-2.2*more-.5*((b-26)/7.)**2)
        return w
    w,z=total(False),total(True)
    return np.log((w+40.)/400.),np.log((w+40.)/(z+40.))

def _extra(q,r,h,c,st):
    if SPEC.get('branch'):
        b,delta=_branch(q,r,h,c)
        q['branch']=b
        q['db']=delta
        q['w']*=np.exp(.75*b)
        q['ea']+=.75*b
        q['da']+=1.8*delta
    if SPEC.get('race'):
        for k in SPEC['race']:
            q['gain'+k],q['new'+k]=_gain(q,r,h,c,st,k)
    if SPEC.get('bypass'):
        for k in 'ad':
            q['rescue'+k]=_bypass(q,r,h,c,st,k)

def _compete(q,loss):
    if SPEC.get('bypass'):
        loss=loss*(1-.75*q['rescuea'])*(1-.75*q['rescued'])
    for k in SPEC.get('race',''):
        loss=1.-(1.-loss)*(1.-.45*q['gain'+k])
    return loss

def _extra_features(q):
    return [q[k] for k in ('branch','db','gaind','newd','gaina','newa','rescuea','rescued') if k in q]

def _rbp(r,h,c):
    # Soft recognition of fixed biochemical contact families overlapping the observation.
    # A,C,G,U are encoded 0,1,2,3. Each tuple is a contact constraint.
    R=(0,2);S=(1,2);Y=(1,3);N=(0,1,2,3)
    A=(0,);G=(2,);U=(3,)
    sites=[(A,G,A,A),(G,G,A),(S,S,N,G),(R,R,R,R,R),
           (U,A,G,G),(G,G,G),(Y,Y,Y,Y,Y),(U,U,U,U)]
    def footprint(motif,obs):
        reg=np.arange(1-len(motif),1)
        penalty=np.zeros((len(r),len(reg)))
        for j,group in enumerate(motif):
            shift=reg+j
            atom=r[:,c+shift]
            if obs:
                atom=np.where(shift[None,:]==0,h[:,None],atom)
            ok=np.zeros(atom.shape,dtype=bool)
            for base in group:
                ok|=atom==base
            penalty+=(~ok)*(2.75 if len(group)==1 else 2.)
        # Overlapping registers mutually exclude each other within one factor family.
        w=np.exp(1.-penalty).sum(1)
        return w/(1.+w)
    return np.column_stack([footprint(m,False)-footprint(m,True) for m in sites])

def _regterms(q,r,h,c):
    u,v=q['u'],q['v']
    ex=(u>=0)&(v<0)
    downstream=(v>=6)&(v<50)
    change=_rbp(r,h,c)
    pos=np.maximum(change,0.)
    neg=np.maximum(-change,0.)
    E=(pos[:,:4]*np.array([1.,.7,.45,.85])).sum(1)[q['i']]*ex
    S=(neg[:,4:]*np.array([2.,.9,.6,.45])).sum(1)[q['i']]*ex
    I=(.7*pos[:,5]+pos[:,7])[q['i']]*downstream*np.exp(-np.maximum(v-6,0)/30.)
    if SPEC.get('reserve'):
        gate=.08+.92*_logistic((7.-q['ea']-q['ed'])/2.)
    else:
        gate=1.
    q['reg']=[E,S,I,gate*E,gate*S,gate*I]
    q['G']=gate
    q['ex']=ex
    return change

def _events(st,q):
    E,S,I=q['reg'][3:]
    events=st.get('ke',.11)*E
    if SPEC.get('silencer'):
        events=events+st.get('ks',.12)*S
    if SPEC.get('intron'):
        events=events+st.get('ki',.07)*I
    # Basal susceptibility to unmodeled regulatory changes, modulated by reserve.
    if SPEC.get('reserve'):
        events+=q['G']*np.where(q['ex'],.024,.007)
    return events

def _fit_reg(st,ref,alt,y):
    # For each pathway use mostly isolated opportunities, count excess failures
    # over basal and estimate a positive Poisson abort rate per lost/gained occupancy.
    pools={k:[] for k in ['ke','ks','ki']}
    for r,h,c in _views(ref,alt):
        q=_complex(st,r,h,c)
        _norm(q,st)
        _regterms(q,r,h,c)
        inside=(q['u']>=2)&(q['v']<-3)
        ext=(q['v']>=6)&(q['v']<50)
        E,S,I=q['reg'][3:]
        for k,x,mask in [('ke',E,inside&(S<.05)),('ks',S,inside&(E<.05)),('ki',I,ext)]:
            ok=mask&(x>.02)
            p=.5*q['p'][ok]**2
            b=q['G'][ok]*(.007 if k=='ki' else .024)
            pools[k].append((x[ok],p,b,y[q['i'][ok]]))
    for k,prior in [('ke',.11),('ks',.12),('ki',.07)]:
        x,p,b,t=map(np.concatenate,zip(*pools[k]))
        lo,hi=0.,.65
        for _ in range(32):
            rate=(lo+hi)/2
            residual=p@(-np.expm1(-b-rate*x)-t)+16.*(rate-prior)
            if residual<0:
                lo=rate
            else:
                hi=rate
        st[k]=(lo+hi)/2

def _stop(code):
    return (code==48)|(code==50)|(code==56)

def _codon(r,i,j):
    return 16*r[i,j]+4*r[i,j+1]+r[i,j+2]

def _codon_change(q,r,h,c):
    f=q['u']%3
    i=q['i']
    code=_codon(r,i,c-f).astype(int)
    seen=code+(h[i].astype(int)-r[i,c])*(4**(2-f))
    return (q['u']>=0)&(q['v']<0)&_stop(seen)&~_stop(code)

def _fit_context(st,ref,alt,y):
    # Compare aligned interior codons with triplets in paired intronic flanks.
    coding=np.full(64,24.)
    flank=np.full(64,24.)
    core=np.full(4,6.)
    control=np.full(2,12.)
    ptc_pos,ptc_total=1.,10.
    for r,h,c in _views(ref,alt):
        q=_complex(st,r,h,c)
        _norm(q,st)
        i,u,v,p=[q[k] for k in ('i','u','v','p')]
        probs=.5*p
        sel=p>.6
        if SPEC.get('codons'):
            for j in range(3,st['cap']-3,3):
                t=sel&(u-v>j+3)
                code=_codon(r,i[t],c-u[t]+j)
                coding+=np.bincount(code,weights=probs[t],minlength=64)
            for j in range(6,39,3):
                for z in (c-u[sel]-j-17,c-v[sel]+j):
                    flank+=np.bincount(_codon(r,i[sel],z),weights=probs[sel],minlength=64)
        if SPEC.get('ptc'):
            ok=_codon_change(q,r,h,c)&sel&(u>=2)&(v<-3)
            ptc_pos+=probs[ok]@y[i[ok]]
            ptc_total+=probs[ok].sum()
        if SPEC.get('ascertain'):
            for n,(offset,j) in enumerate([(u,-2),(u,-1),(v,0),(v,1)]):
                core[n]+=probs[offset==j].sum()
            control[0]+=probs[(u>=-16)&(u<=-5)].sum()/12.
            control[1]+=probs[(v>=7)&(v<=18)].sum()/12.
    if SPEC.get('codons'):
        st['coding']=np.clip(np.log((coding/coding.sum())/(flank/flank.sum())),-3.,1.5)
    if SPEC.get('ptc'):
        st['stop_rate']=np.clip(ptc_pos/ptc_total,0.,.8)
    if SPEC.get('ascertain'):
        st['selection']=np.clip(core/np.repeat(control,2),.1,1.)

def _context(q,r,h,c,st,rep):
    i,u,v=[q[k] for k in ('i','u','v')]
    length=u-v
    newstop=_codon_change(q,r,h,c)
    q['newstop']=newstop
    stops=np.zeros(len(i))
    strength=np.zeros(len(i))
    freq=np.zeros((len(r),64)) if rep else None
    for j in range(0,st['cap'],3):
        t=length>j
        code=_codon(r,i[t],c-u[t]+j)
        stops[t]+=_stop(code)
        if j>0 and 'coding' in st:
            strength[t]+=st['coding'][code]*(length[t]>j+3)
    if 'coding' in st:
        # Interior already accounts for stop avoidance. Keep an explicit terminal check.
        edge=_stop(_codon(r,i,c-u))|_stop(_codon(r,i,c-v-3))
        q['w']*=np.exp(np.clip(.7*strength-2.5*edge,-9.,9.))
    else:
        q['w']*=np.exp(np.clip(.04*(length/3)-3.*stops,-9.,4.))
    if 'selection' in st:
        for mult,mask in zip(st['selection'],[u==-2,u==-1,v==0,v==1]):
            q['w'][mask]*=mult
    q['stops']=stops
    if rep:
        _norm(q,st)
        for j in range(3,st['cap']-3,3):
            t=length>j+3
            code=_codon(r,i[t],c-u[t]+j)
            np.add.at(freq,(i[t],code),q['p'][t])
    return freq

def _attrition(q,st,loss):
    if SPEC.get('ptc'):
        return 1.-(1.-loss)*(1.-st.get('stop_rate',.1)*q['newstop'])
    return loss

def _skew(r,c):
    # Distant flanks only. No comparison of two views at inference.
    counts=[(r[:,c-2700:c-180]==b).sum(1)+(r[:,c+181:c+2701]==b).sum(1)
            for b in range(4)]
    a,h,g,t=counts
    return np.column_stack([(t-a)/np.maximum(t+a,1),(g-h)/np.maximum(g+h,1)])

def _fit_skew(st,ref,alt):
    tot=1.e-8
    first=np.zeros(2)
    second=np.zeros(2)
    for r,h,c in _views(ref,alt):
        q=_complex(st,r,h,c)
        _context(q,r,h,c,st,False)
        _norm(q,st)
        p=_avg(q,1.)
        w=.5*p*(p>.8)
        x=_skew(r,c)
        tot+=w.sum()
        first+=w@x
        second+=w@(x*x)
    mean=first/tot
    var=np.maximum(.001,second/tot-mean**2)
    st['field']=np.clip(2.*np.maximum(mean,0.)/var,0.,50.)

def _handoff(q,r,h,c):
    # Direct contacts at the donor during the handoff. The two early
    # exonic positions are not inspected again.
    i=q['i'];v=q['v']
    base=r[i,c];observed=h[i]
    damage=np.zeros(len(i))
    for j,atom,energy in [(-1,2,1.2),(2,0,1.3),(3,0,.65),(4,2,1.35),(5,3,.55)]:
        damage+=energy*((v==j)&(base==atom)&(observed!=atom))
    core=(v==0)|((v==1)&(observed!=1))|(q['u']==-2)|(q['u']==-1)
    q['handoff']=damage
    q['core']=core

def _tract(q,r,h,c):
    # Loss of favorable overlapping six-contact U2AF registers spanning the center.
    i=q['i'];u=q['u']
    s=r[:,c-5:c+6]
    y=(s==1)|(s==3)
    diff=((h==1)|(h==3)).astype(float)-y[:,5]
    old=np.zeros(len(i));new=np.zeros(len(i))
    for j in range(6):
        count=y[:,j:j+6].sum(1)
        ok=(u+j-5>=-20)&(u+j<=-4)
        w=np.exp(1.2*(count-5.))
        old+=ok*w[i]
        new+=ok*w[i]*np.exp(1.2*diff[i])
    q['trackloss']=np.maximum((old-new)/(1.+old),0.)
    ag=((h==0)&(r[:,c+1]==2))|((h==2)&(r[:,c-1]==0))
    q['earlier']=ag[i]&(u>=-19)&(u<=-4)

def _refine(q,r,h,c,st):
    if SPEC.get('field'):
        x=_skew(r,c)
        q['skew']=x
        if 'field' in st:
            field=(x*st['field']).sum(1)
            q['w']*=np.exp(np.clip(field[q['i']],-3.,3.))
    if SPEC.get('handoff'):
        _handoff(q,r,h,c)
    if SPEC.get('tract'):
        _tract(q,r,h,c)

def _commit(q,st):
    loss=_depletion(q,st)
    if SPEC.get('handoff'):
        # Extra release at late recognition, plus obligatory catalytic failure.
        late=.5*(-np.expm1(-q['handoff']))*_logistic((4.-q['ed']+q['dd'])/1.5)
        loss=1.-(1.-loss)*(1.-late)*(1.-.94*q['core'])
        # A decoy is only productive with appreciable absolute competing mass.
        g=q['gaind']
        support=(np.exp(q['ed']-q['dd'])+np.exp(st['td']))*g/np.maximum(1.e-12,1.-g)
        loss=1.-(1.-loss)*(1.-.45*g*support/(support+np.exp(3.)))
    else:
        loss=_compete(q,loss)
    if SPEC.get('tract'):
        penalty=.18*q['trackloss']*_logistic((5.-q['ea'])/2.)+.22*q['earlier']
        loss=1.-(1.-loss)*(1.-penalty)
    return loss

def fit(ref,alt,y,block,seed):
    st=_initial()
    _fit_limits(st,ref,alt)
    if SPEC.get('contacts'):
        _contact_fit(st,ref,alt)
    if SPEC.get('moment'):
        _estimate_cut(st,ref,alt,y)
    if SPEC.get("rates"):
        _fit_reg(st,ref,alt,y)
    _fit_context(st,ref,alt,y)
    if SPEC.get("field"):
        _fit_skew(st,ref,alt)
    return st

def _eval(st,r,h,c,rep):
    q=_complex(st,r,h,c)
    _extra(q,r,h,c,st)
    freq=_context(q,r,h,c,st,rep)
    _refine(q,r,h,c,st)
    _norm(q,st)
    change=_regterms(q,r,h,c)
    if rep:
        vals=_pair_features(q)+_extra_features(q)+q["reg"]+[q["stops"],q["newstop"]]
        vals+=[q[k] for k in ("handoff","core","trackloss","earlier") if k in q]
        add=[change]+([freq] if SPEC.get("codons") else [])
        if "skew" in q:
            add.append(q["skew"])
        return np.column_stack([_avg(q,z) for z in vals]+add)
    loss=_commit(q,st)
    return _avg(q,_attrition(q,st,1.-(1.-loss)*np.exp(-_events(st,q))))

def score(state,ref,alt,center):
    return _eval(state,ref,alt,center,False)

def features(ref,alt,center):
    return _eval(_initial(),ref,alt,center,True)

SPEC={'contacts': True, 'link': True, 'race': 'd', 'enhancer': True, 'silencer': True, 'reserve': True, 'intron': True, 'frame0': True, 'codons': True, 'ptc': True, 'ascertain': True, 'field': True, 'tract': True, 'handoff': True}
