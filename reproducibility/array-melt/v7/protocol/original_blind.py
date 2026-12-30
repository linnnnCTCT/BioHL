"""Custodian-only scoring of the four audited, immutable prediction files."""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import sys
import numpy as np
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'author/feedback'))
from metrics import score
from evaluate import read_values, aligned
from provenance import sha, savej, require

NAMES=('A_prior','A_final','B_prior','B_final')
REPS=10000
SEED=417923
EXPECTED_N=1438
BASELINES=('GNN','rich','dna24')

def paired_summary(y, predictions, classes, uv):
    y=np.asarray(y,dtype=float)
    names=list(predictions)
    pred=np.stack([predictions[k] for k in names],axis=1)
    require(pred.shape==(len(y),len(names)) and np.isfinite(pred).all(),'invalid panel')
    errors=np.abs(pred-y[:,None])
    classes=np.asarray(classes)
    uv=np.asarray(uv,dtype=bool)
    groups={s:np.flatnonzero(classes==s) for s in sorted(set(classes))}
    require(sum(map(len,groups.values()))==len(y),'groups')
    results={}
    rng=np.random.Generator(np.random.PCG64(SEED))
    samples=np.empty((REPS,len(names)))
    for start in range(0,REPS,100):
        width=min(100,REPS-start)
        totals=np.zeros((width,len(names)))
        for ids in groups.values():
            selected=rng.choice(ids,size=(width,len(ids)),replace=True)
            totals+=errors[selected].sum(axis=1)
        samples[start:start+width]=totals/len(y)
    def ci(series):
        return np.quantile(series,[0.025,0.975],method='linear').tolist()
    def subset(ix,j):
        return {'n':int(len(ix)), 'mae':float(errors[ix,j].mean()) if len(ix) else None}
    for j,name in enumerate(names):
        metrics=score(y,pred[:,j])
        metrics['mae_ci95']=ci(samples[:,j])
        metrics['series']={str(s):subset(ix,j) for s,ix in groups.items()}
        metrics['uv_sensitivity']={'appended':subset(np.flatnonzero(uv),j),
                                   'ordinary':subset(np.flatnonzero(~uv),j)}
        results[name]=metrics
    pairs=[('A_final','A_prior'),('B_final','B_prior'),('A_final','B_final'),('A_prior','B_prior')]
    pairs += [(a,b) for a in NAMES for b in BASELINES if b in predictions]
    contrasts={}
    for a,b in pairs:
        ia,ib=names.index(a),names.index(b)
        contrasts[a+' minus '+b]=dict(delta_mae=results[a]['mae']-results[b]['mae'],
                                      ci95=ci(samples[:,ia]-samples[:,ib]))
    return dict(results=results,paired_mae=contrasts,bootstrap=dict(
        replicates=REPS,seed=SEED,unit='variant within Series',method='paired percentile PCG64'))

def check_frozen():
    manifest=json.loads((ROOT/'manifest.json').read_text())
    for group in ('scoring','private_custody'):
        for name,item in manifest[group].items():
            require(sha((ROOT/name).read_bytes())==item['sha256'],'file drift '+name)
    return manifest

def panel(pred_dir):
    truth=read_values(ROOT/'private/test_labels.csv',['id','dg37','dh','tm'])
    require(len(truth)==EXPECTED_N,'wrong holdout size')
    with (ROOT/'private/test_groups.csv').open() as f:
        groups={r['id']:(r['series'],r['uv_overlap']=='1') for r in csv.DictReader(f)}
    require(list(truth)==list(groups),'group linkage')
    predictions={}
    receipts={}
    for name in NAMES+BASELINES:
        path=pred_dir/(name+'.csv')
        if name in BASELINES and not path.exists():
            continue
        require(path.is_file() and not path.is_symlink(),'missing regular file '+name)
        preds=read_values(path,['id','dg37'])
        y,p=aligned(truth,preds)
        predictions[name]=p
        receipts[name]=sha(path.read_bytes())
    return (y,predictions,[g[0] for g in groups.values()],[g[1] for g in groups.values()]),receipts


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pred_dir',type=Path)
    parser.add_argument('--approved-receipt',type=Path,required=True,
                        help='Signed-off JSON mapping from track/role to frozen prediction SHA256')
    args=parser.parse_args()
    check_frozen()
    arrays,receipts=panel(args.pred_dir)
    require(json.loads(args.approved_receipt.read_text())==receipts,'audit receipts do not match')
    with (ROOT/'private/blind_started.json').open('x') as f:
        json.dump(receipts,f,indent=2)
    results=paired_summary(*arrays)
    results['prediction_sha256']=receipts
    results['paper_reported_raw_mae']=json.loads((ROOT/'audit_numbers.json').read_text())['published_table_raw_MAE']
    savej(ROOT/'out/blind_aggregates.json',results)
    print('Aggregate report sealed. No example-level data released.')
