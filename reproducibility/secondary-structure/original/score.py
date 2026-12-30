"""Fixed retrospective endpoints. This module takes labels in memory and emits only aggregates."""
from collections import defaultdict,Counter
import numpy as np, re,random
ALPH='HEC'
def parse_direct(payload,panel):
    rows={};bad=set();known={r['id']:r['L'] for r in panel}
    try:
        assert type(payload) is bytes and len(payload)<=50000
        for line in payload.decode('ascii').splitlines():
            z=line.split('\t');key=z[0]
            if key not in known:raise ValueError()
            if key in rows or key in bad or len(z)!=2:
                bad.add(key);continue
            n=0;out=[]
            for part in z[1].split(' '):
                m=re.fullmatch(r'([1-9][0-9]{0,2})([HEC])',part)
                if m is None or not n<int(m[1])<=known[key]:
                    bad.add(key);break
                out.append(m[2]*(int(m[1])-n));n=int(m[1])
            if n!=known[key]:bad.add(key)
            rows[key]=''.join(out)
    except (UnicodeError,ValueError,AssertionError):
        bad=set(known)
    return {k:(rows[k] if k in rows and k not in bad else '?'*n) for k,n in known.items()}
def f1(cm):
    tp=np.diag(cm[:,:3])
    counts=cm.sum(axis=1)+cm.sum(axis=0)[:3]
    return np.divide(2.*tp,counts,out=np.zeros(3,dtype=float),where=counts>0)
def single(x,ys,ps):
    y=ys[x['id']];p=ps[x['id']];s=x['seq']
    assert len(y)==len(p)==len(s) and (set(p)<=set(ALPH) or set(p)=={'?'})
    cm=np.zeros((3,4),dtype=np.int64); byaa=defaultdict(lambda:np.zeros((3,4),dtype=np.int64))
    for aa,t,z in zip(s,y,p):
        if t=='-':continue
        ix=(ALPH.index(t),(ALPH+'?').index(z));cm[ix]+=1;byaa[aa][ix]+=1
    n=cm.sum();assert n==x['count'] and n>0
    exp=sum(np.dot(r.sum(axis=1),r.sum(axis=0)[:3])/r.sum() for r in byaa.values())/n
    q3=np.trace(cm)/n;bias=(cm.sum(axis=0)[:3]-cm.sum(axis=1))/n
    return dict(cm=cm,n=n,q3=q3,f1=f1(cm).mean(),gain=q3-exp,bias=bias,group=x['group'],valid=int('?' not in p),
                length=x['length_bin'],structure=x['class'],background='focal' if x['tax']=='3702' else 'other')
def r6(z):return round(float(z),6)
def summary(items,include_strata=False):
    gs=defaultdict(list)
    for x in items:gs[x['group']].append(x)
    def mean(k,a):return np.mean([x[k] for x in a],axis=0)
    cm=sum(x['cm'] for x in items)
    a=dict(chains=len(items),valid=sum(x['valid'] for x in items),groups=len(gs),n=int(cm.sum()),
           residue_q3=r6(np.trace(cm)/cm.sum()),residue_f1=r6(f1(cm).mean()),
           protein_q3=r6(mean('q3',items)),protein_f1=r6(mean('f1',items)),
           group_q3=r6(np.mean([mean('q3',v) for v in gs.values()])),
           group_f1=r6(np.mean([mean('f1',v) for v in gs.values()])),
           protein_context_gain=r6(mean('gain',items)),class_f1=list(map(r6,f1(cm))),
           bias_HEC=list(map(r6,mean('bias',items))),mae_HEC=list(map(r6,np.abs([x['bias'] for x in items]).mean(axis=0))),
           confusion_HEC_by_HEC_invalid=cm.tolist())
    if include_strata:
        a['strata']={}
        for key in ['length','structure','background']:
            for value in sorted(set(x[key] for x in items)):
                subset=[x for x in items if x[key]==value]
                if len(set(x['group'] for x in subset))>=3:a['strata'][key+'_'+value]=summary(subset)
        valid=[x for x in items if x['valid']]
        if len(valid)<len(items) and len({x['group'] for x in valid})>=3:a['complete_case']=summary(valid)
    return a
def evaluate(data,gold,preds):
    assert len(set(r['id'] for r in data))==len(data)
    return summary([single(x,gold,preds) for x in data],True)
def paired(rows,ys,left,right):
    gs=defaultdict(list)
    for x in rows:
        a=single(x,ys,left);b=single(x,ys,right)
        gs[x['group']].append([a[k]-b[k] for k in ('q3','f1','gain')])
    assert len(gs)>=3
    m=np.asarray([np.sum(gs[k],axis=0) for k in sorted(gs)])
    n=np.asarray([len(gs[k]) for k in sorted(gs)])
    draws=np.random.default_rng(20261230).integers(len(n),size=(10000,len(n)))
    delta=m.sum(axis=0)/n.sum();dist=m[draws].sum(axis=1)/n[draws].sum(axis=1)[:,None]
    limits=np.quantile(dist,[.025,.975],axis=0)
    return {k:dict(delta=r6(delta[j]),ci95=list(map(r6,limits[:,j])),
                  group_WTL=[int(np.sum(m[:,j]>1e-12)),int(np.sum(np.abs(m[:,j])<=1e-12)),int(np.sum(m[:,j]<-1e-12))])
            for j,k in enumerate(['protein_q3','protein_f1','protein_context_gain'])}
