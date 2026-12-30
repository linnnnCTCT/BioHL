"""Recompute all R1-REF table entries from scores and the original published v2 measurements."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np
from sklearn.metrics import average_precision_score, auc, precision_recall_curve

from download import ROOT, digest, require
from archive.metrics import summarize as historical_summary
from rebuild import MANIFEST, CO, cohort, public_id, check_manifest

HEADERS=['record_id','A26_native','A26_common','B30_native','B30_common']
METRICS=['pooled_ap','macro_ap','weighted_ap','pooled_trap','macro_trap','weighted_trap']

def read_scores(p, expected):
    values={}
    with p.open(encoding='ascii',newline='') as f:
        src=csv.reader(f)
        require(next(src)==HEADERS,'Wrong prediction columns')
        for row in src:
            require(len(row)==5,'Wrong prediction row length')
            label=row[0]
            require(label not in values and label in expected,'Duplicate or unexpected ID')
            values[label]=[float(r) for r in row[1:]]
    require(len(values)==len(expected),'Missing IDs')
    out=np.array([values[i] for i in expected])
    require(np.isfinite(out).all() and (out>=0).all() and (out<=1).all(),'Invalid score')
    return out

def two_metrics(y,s):
    precision,recall,_=precision_recall_curve(y,s,pos_label=1,drop_intermediate=False)
    res=[float(average_precision_score(y,s,pos_label=1)),float(auc(recall,precision))]
    # Independent verification of tied scores and decreasing-recall conventions.
    order=np.argsort(-s,kind='stable')
    ends=np.flatnonzero(np.r_[np.diff(s[order])!=0,True])
    tp=np.cumsum(y[order])[ends]
    p=tp/(ends+1)
    dr=np.diff(np.r_[0.,tp])/float(tp[-1])
    loop=[(dr*p).sum(),(dr*(np.r_[1,p[:-1]]+p)*0.5).sum()]
    np.testing.assert_allclose(res,loop,atol=2e-13,rtol=0)
    return np.asarray(res)

def summarize(y,s,c):
    folds,weights=[],[]
    for chrom in np.unique(c):
        m=c==chrom
        if y[m].sum():
            folds.append(two_metrics(y[m],s[m]))
            weights.append(int(m.sum()))
    pp=two_metrics(y,s)
    mm=np.mean(folds,axis=0)
    ww=np.average(folds,axis=0,weights=weights)
    result=np.stack([pp,mm,ww]).T.ravel()
    original=historical_summary(y,s,c)
    require(original['defined']==len(weights) and original['total']==len(np.unique(c)),'Historical fold denominator')
    np.testing.assert_allclose(result,[original[key] for key in METRICS],rtol=0,atol=2e-13)
    return [len(y),int(y.sum()),float(y.mean()),len(np.unique(c)),len(weights),sum(weights)],result

def comparisons(cache,folder):
    check_manifest(cache)
    records,_,_=cohort(cache)
    truth={public_id(i):r[1] for i,r in records.items()}
    with MANIFEST.open() as f:
        rows=list(csv.DictReader(f))
    ids=[r['record_id'] for r in rows]
    chrom=np.asarray([r['loco_fold'] for r in rows])
    y=np.array([truth[i] for i in ids])
    held=np.isin(chrom,CO['split']['H'])
    require(len(ids)==len(set(ids))==27733 and held.sum()==7345,'Manifest coverage')
    require((y.sum(),y[held].sum())==(1050,246),'Label totals')
    hold=read_scores(folder/'H-replay.csv',dict.fromkeys(i for i,flag in zip(ids,held) if flag))
    full=read_scores(folder/'LOCO-replay.csv',dict.fromkeys(ids))
    hist=ROOT/'archive/MFASS-R1-REF.csv'
    require(digest(hist)=='a1f011a44043b3e3b693b9ec93ab24733657caa56fdc28e2fdad0a92381763db','Historical table integrity')
    with hist.open(encoding='utf-8-sig') as f:
        fields,*prior=csv.reader(f)
    require(len(prior)==18,'Historical row count')
    old={(r[2],r[3],r[4]):r for r in prior}
    result=[]
    for scope,scores,mask in [('H',hold,held),('LOCO',full,np.ones(len(y),bool)),('H-LOCO',full[held],held)]:
        cy,cc=y[mask],chrom[mask]
        for j,(readout,name) in enumerate([('native','原生'),('common','统一 L2 逻辑回归')]):
            a,b=scores[:,j],scores[:,j+2]
            stats,x=summarize(cy,a,cc)
            stats_b,z=summarize(cy,b,cc)
            require(stats==stats_b,'Unpaired denominators')
            for tag,values in [('A26',x),('B30',z),('A26 − B30',x-z)]:
                original=old[scope,name,tag]
                np.testing.assert_array_equal(np.asarray(stats),np.asarray(original[5:11],float))
                names=METRICS.copy()
                values=list(values)
                if tag=='A26 − B30' and scope=='H':
                    gaps=[]
                    for ch in CO['split']['H']:
                        m=cc!=ch
                        gaps.append(two_metrics(cy[m],a[m])[0]-two_metrics(cy[m],b[m])[0])
                    names+=['drop_one_min','drop_one_max']
                    values+=[min(gaps),max(gaps)]
                for k,(metric,value) in enumerate(zip(names,values,strict=True)):
                    past=float(original[11+k])
                    result.append([scope,readout,tag,metric,*stats,past,float(value),float(value-past)])
    return result

def write(rows,out):
    w=csv.writer(out,lineterminator='\n')
    w.writerow(['scope','readout','method','metric','n','positive','prevalence','chromosomes',
                'defined_chromosomes','weighted_n','historical_R1_REF','replay','replay_minus_historical'])
    w.writerows(rows)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cache',type=Path)
    p.add_argument('--scores',type=Path,default=ROOT/'results')
    p.add_argument('--output',type=Path,help='New file, or stdout if omitted')
    args=p.parse_args()
    result=comparisons(args.cache,args.scores)
    if args.output:
        with args.output.open('x',encoding='utf-8',newline='') as f:
            write(result,f)
    else:
        write(result,sys.stdout)
