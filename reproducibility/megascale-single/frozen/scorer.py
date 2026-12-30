"""MS1-v1 strict scoring on the frozen records. No row-level output."""
from pathlib import Path
import csv, argparse, json, math, hashlib
import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT=Path(__file__).resolve().parent
def frozen(filename):
    p=ROOT/'private'/filename
    expected=json.loads((ROOT/'reports'/'sealed.json').read_text())[filename]
    if hashlib.sha256(p.read_bytes()).hexdigest()!=expected:raise ValueError("frozen file mismatch")
    return pd.read_csv(p,keep_default_na=False,float_precision="round_trip")

def predictions(path,ids):
    records={}
    with open(path,'r',encoding='utf-8',newline='') as f:
        reader=csv.reader(f,strict=True)
        if next(reader,None)!=['id','ddg']:raise ValueError("expected columns id,ddg")
        for row in reader:
            if len(row)!=2 or not row[0] or row[0] in records:raise ValueError('invalid row or repeated id')
            value=float(row[1])
            if not math.isfinite(value):raise ValueError('nonfinite prediction')
            records[row[0]]=value
    if set(records)!=set(ids) or len(records)!=len(ids):raise ValueError('incomplete or extra ids')
    return np.fromiter((records[i] for i in ids),dtype=np.float64,count=len(ids))

def corr(x,y):
    if np.ptp(x)==0 or np.ptp(y)==0:return None
    a=x-x.mean(); b=y-y.mean()
    return float(np.clip(np.sum(a*b)/np.sqrt(np.sum(a*a)*np.sum(b*b)),-1,1))

def metrics(y,p):
    e=p-y
    return dict(mae=float(np.abs(e).mean()),rmse=float(np.sqrt(np.mean(e**2))),
                pearson=corr(y,p),spearman=corr(rankdata(y,method='average'),rankdata(p,method='average')))

def aggregate(d,y,p):
    if len(d)!=len(y) or p.shape!=y.shape or not np.isfinite(y).all() or not np.isfinite(p).all():
        raise ValueError('invalid arrays')
    with np.errstate(over='raise',invalid='raise',divide='raise'):
        scores=metrics(y,p)
        m=[metrics(y[i],p[i]) for i in d.groupby('protein_id',sort=True).indices.values()]
        avg={};med={};defined={}
        for key in scores:
            vals=[x[key] for x in m if x[key] is not None]
            defined[key]=len(vals)
            avg[key]=float(np.mean(vals)) if len(vals)==len(m) else None
            med[key]=float(np.median(vals)) if len(vals)==len(m) else None
    return dict(n=len(y),proteins=len(m),clusters=d.cluster_id.nunique(),pooled=scores,protein_mean=avg,
                protein_median=med,defined_proteins=defined,primary=med['spearman'])

def load_rows(split):
    d=frozen(split+'.csv')
    z=frozen(split+'_labels.csv')
    if not d.id.is_unique or not d.id.equals(z.id):raise ValueError('frozen order invalid')
    return d,z.ddg.to_numpy(dtype=np.float64)

def score(path,split='DEV',feedback='overall'):
    if split not in {'DEV','TEST'} or feedback not in {'overall','C'}: raise ValueError('unknown mode')
    if split=='TEST' and feedback!='overall':raise ValueError('development feedback prohibited on TEST')
    d,y=load_rows(split)
    p=predictions(path,d.id)
    result=aggregate(d,y,p)
    if feedback=='C':
        from feedback import contrasts
        result['development']=contrasts(d,y,p)
    return result

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('path',type=Path)
    cli.add_argument('--feedback',choices=('overall','C'),default='overall')
    args=cli.parse_args()
    print(json.dumps(score(args.path,'DEV',args.feedback),indent=2,sort_keys=True,allow_nan=False))
