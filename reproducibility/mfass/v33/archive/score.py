"""Custodian scoring interface for fixed V33 observations. Never runs submitted code."""
from pathlib import Path
import argparse, csv, hashlib, io, json, math, sys
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

LOCK="14d4a481f8b07112e9307086dc4f89929e4972edb76b7f9801621cc1f9d21521"
EXPECTED={'DEV':(9664,358),'TEST':(9275,381)}
def need(ok,msg):
    if not ok:raise ValueError(msg)
def sha(b):
    return hashlib.sha256(b).hexdigest()
def read_locked(root,lock,filename):
    b=(root/filename).read_bytes()
    need(len(b)==lock[filename]['bytes'] and sha(b)==lock[filename]['sha256'],'custody checksum')
    return b
def ap(y,s,w=None):
    # Equal scores form one precision/recall threshold.
    idx=np.argsort(-s,kind='stable')
    block=np.r_[s[idx][1:]!=s[idx][:-1],True]
    w=np.ones(len(y),dtype=np.int64) if w is None else w
    n=np.cumsum(w[idx])[block]
    t=np.cumsum((w*y)[idx])[block]
    dt=np.diff(np.r_[0,t])
    if t[-1]==0 or n[-1]==t[-1]:return None
    return float(np.sum(dt*np.divide(t,n,out=np.zeros(len(n)),where=n>0))/t[-1])
def parse(raw,expected):
    need(len(raw)<4_000_000,'input too large')
    reader=csv.reader(io.StringIO(raw.decode('utf-8-sig')),delimiter='\t',strict=True)
    need(next(reader,None)==['row_id','score'],'expected two-column row_id / score TSV')
    scores={}
    for row in reader:
        need(len(row)==2 and row[0] in expected and row[0] not in scores,'unknown, duplicate or malformed row')
        v=float(row[1])
        need(math.isfinite(v),'non-finite score')
        scores[row[0]]=v
    need(set(scores)==expected,'incomplete coverage')
    return scores
def pair_auc(y,s,group):
    right=0.0
    pairs=0
    order=np.argsort(group)
    for a in np.split(order,np.where(np.diff(group[order]))[0]+1):
        pos=s[a[y[a]==1]];neg=s[a[y[a]==0]]
        if not len(pos) or not len(neg):continue
        right+=int((pos[:,None]>neg).sum())+0.5*int((pos[:,None]==neg).sum())
        pairs+=len(pos)*len(neg)
    return {'pair_count':pairs,'concordance':right/pairs if pairs else None}
def paired(y,s,ref,g):
    _,ix=np.unique(g,return_inverse=True)
    num=int(ix.max())+1
    def prep(v):
        idx=np.argsort(-v,kind='stable')
        end=np.r_[v[idx][1:]!=v[idx][:-1],True]
        return idx,end
    def value(r,weights):
        idx,end=r
        w=weights[idx]
        cum=np.cumsum(w)[end]
        hits=np.cumsum(w*y[idx])[end]
        if hits[-1]==0 or hits[-1]==cum[-1]:return None
        p=np.divide(hits,cum,out=np.zeros(len(cum)),where=cum>0)
        return float(np.dot(np.diff(np.r_[0,hits]),p)/hits[-1])
    a,b=prep(s),prep(ref)
    rng=np.random.Generator(np.random.PCG64(20261230))
    diffs=[]
    for _ in range(10000):
        w=np.bincount(rng.integers(0,num,size=num),minlength=num)[ix]
        aa,bb=value(a,w),value(b,w)
        if aa is not None and bb is not None:diffs.append(aa-bb)
    return {'resamples':10000,'groups':num,'invalid':10000-len(diffs),
            'percentiles_2_5_97_5':np.quantile(diffs,[.025,.975]).tolist() if diffs else None}
def evaluate(root,split,role,raw,program=None):
    data=(root/'locks.json').read_bytes()
    need(sha(data)==LOCK,'wrong cohort lock')
    lock=json.loads(data)
    x=pd.read_csv(io.BytesIO(read_locked(root,lock,split+'.tsv')),sep='\t',usecols=['row_id'],dtype=str)
    ids=set(x.row_id)
    need(len(ids)==len(x)==EXPECTED[split][0],'locked ID count')
    predictions=parse(raw,ids)
    if split=='TEST':
        # This record is issued only by the independent evaluator after a
        # single final code file/bundle and its signed review have been locked.
        receipt=json.loads((root/'final-selection.json').read_text())
        need(receipt['approved_for_one_final']==True and receipt['role']==role
             and receipt['cohort_lock']==LOCK and receipt['bundle_sha256']==sha(program.read_bytes())
             and receipt['scorer_sha256']==sha(Path(__file__).read_bytes()),'frozen selection mismatch')
        with (root/'final-consumed.json').open('x') as f:
            json.dump({'selection':receipt,'scores_sha256':sha(raw)},f,sort_keys=True)
    t=pd.read_csv(io.BytesIO(read_locked(root,lock,split+'-truth.tsv')),sep='\t',float_precision='round_trip')
    need(set(t.row_id)==ids and len(t)==len(ids),'ground truth keys')
    y=t.target.to_numpy(dtype=np.int64)
    need(set(y)=={0,1} and y.sum()==EXPECTED[split][1],'ground truth distribution')
    s=t.row_id.map(predictions).to_numpy()
    score=ap(y,s)
    need(abs(score-average_precision_score(y,s))<1e-12,'AP disagreement')
    result={'split':split,'role':role,'AP':score}
    if split=='DEV' and role=='C':
        result['group_AP']={key:ap(y[mask],s[mask]) for key,mask in t.groupby("label").indices.items()}
        result['within_background']=pair_auc(y,s,t.bg.to_numpy())
    if split=='TEST':
        ref=t.prediction.to_numpy(dtype=float)
        base=ap(y,ref)
        need(abs(base-.471729147066)<1e-11,'historical reference mismatch')
        result.update(N=len(y),reference_AP=base,paired_AP_difference=score-base,
                      cluster_bootstrap=paired(y,s,ref,t.cluster.to_numpy()))
        with (root/'final-aggregate.json').open('x') as f:json.dump(result,f,sort_keys=True)
    return result
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--custody',type=Path,required=True)
    p.add_argument('--role',choices=['A','B','C'],required=True)
    p.add_argument('--predictions',type=Path,required=True)
    p.add_argument('--final-bundle',type=Path,help='Custodian only, after selection. Defaults to DEV.')
    a=p.parse_args()
    split='TEST' if a.final_bundle is not None else 'DEV'
    if split=='TEST':need((a.custody/'final-selection.json').is_file(),'final is closed')
    r=evaluate(a.custody,split,a.role,a.predictions.read_bytes(),a.final_bundle)
    print(json.dumps(r,ensure_ascii=False,sort_keys=True,allow_nan=False))
if __name__=='__main__':
    try:main()
    except Exception as e:sys.exit('STOP: '+type(e).__name__+'; no partial score or row data released.')
