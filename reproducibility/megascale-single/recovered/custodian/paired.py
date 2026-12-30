"""Paired WT-cluster percentile intervals for already measured outcomes."""
import numpy as np
from scipy.stats import spearmanr
from scorer import load_rows,predictions

def paired(paths,split='DEV',seed=31017,n_boot=10000):
    if split not in ('DEV','TEST'): raise ValueError('Unknown split')
    d,y=load_rows(split)
    if len(paths)<2:raise ValueError('Need at least two models')
    p={k:predictions(path,d.id) for k,path in sorted(paths.items())}
    proteins=[ix for ix in d.groupby('protein_id',sort=True).indices.values()]
    rho=np.array([[spearmanr(y[ix],pred[ix]).statistic for ix in proteins] for pred in p.values()])
    if not np.isfinite(rho).all():raise ValueError('Undefined per-protein correlation')
    cluster=d.cluster_id.to_numpy()
    groups=np.array([cluster[ix[0]] for ix in proteins])
    indices=[np.flatnonzero(groups==c) for c in sorted(set(groups))]
    rng=np.random.default_rng(seed)
    boot=np.empty((n_boot,len(p)))
    for i,pick in enumerate(rng.integers(len(indices),size=(n_boot,len(indices)))):
        sampled=np.concatenate([indices[j] for j in pick])
        boot[i]=np.median(rho[:,sampled],axis=1)
    med=np.median(rho,axis=1)
    out=[]
    for i,a in enumerate(p):
        for j,b in enumerate(p):
            if i>=j: continue
            low,high=np.percentile(boot[:,i]-boot[:,j],[2.5,97.5],method='linear')
            out.append(dict(a=a,b=b,a_minus_b=float(med[i]-med[j]),low=float(low),high=float(high)))
    return dict(split=split,seed=seed,replicates=n_boot,clusters=len(indices),contrasts=out)
