"""Shared retrospective metrics. No generation or optimization of biological variants."""
import numpy as np,pandas as pd
from scipy.stats import rankdata
from pathlib import Path
import json
SEED=817203
BOOT=10000
def envelope(z,coeff=(1,-1,-1,1)):
 # Input of shape (n,k,3) ordered as center,low,high, each unique cell used once.
 a=np.asarray(z,float);v=np.array(coeff)[None,:]
 assert a.ndim==3 and a.shape[1:]==(len(coeff),3) and np.isfinite(a).all()
 assert np.all((a[:,:,1]<=a[:,:,0])&(a[:,:,0]<=a[:,:,2]))
 return np.column_stack([(v*a[:,:,0]).sum(1),(v*np.where(v>0,a[:,:,1],a[:,:,2])).sum(1),(v*np.where(v>0,a[:,:,2],a[:,:,1])).sum(1)])
def resolvable(a,h=0):
 return ((a[:,1]>h)|(a[:,2]<-h))&(np.abs(a[:,0])>=.3)
def correlation(x,y,rank=True):
 x=np.asarray(x,float);y=np.asarray(y,float)
 if len(x)<2 or np.ptp(x)==0 or np.ptp(y)==0:return np.nan
 if rank:x=rankdata(x);y=rankdata(y)
 return float(np.corrcoef(x,y)[0,1])
def summary(x,ci=True):
 x=np.array(x,float);x=x[np.isfinite(x)];n=len(x)
 stat={'n_groups':n,'mean':float(np.mean(x)) if n else None}
 if ci and n>=2:
  rng=np.random.default_rng(SEED)
  a=np.mean(x[rng.integers(n,size=(BOOT,n))],axis=1)
  stat['p025'],stat['p975']=np.quantile(a,[.025,.975]).tolist()
 return stat
def macro(z,ci=True):
 return {k:summary(v,ci) for k,v in pd.DataFrame(z).to_dict(orient='list').items()}
def paired(left,right):
 assert list(left.index)==list(right.index) and list(left.columns)==list(right.columns)
 return {k:summary(left[k]-right[k]) for k in left.columns}
def block_avg(v,b):
 return float(pd.DataFrame({'v':np.asarray(v),'b':np.asarray(b)}).groupby('b').v.mean().mean()) if len(b) else np.nan
def centered(x,b):
 x=pd.Series(np.asarray(x))
 return x-x.groupby(np.asarray(b)).transform('mean')
def interaction_table(cells,cycles):
 ctr=cells.set_index('uid')
 assert ctr.index.is_unique and cycles.ab.is_unique
 ids=cycles[['ab','a','b','wt']].to_numpy()
 assert (ctr.loc[ids.ravel(),'ref'].to_numpy().reshape(-1,4)==cycles.ref.to_numpy()[:,None]).all()
 assert (ctr.loc[ids.ravel(),'mut_n'].to_numpy().reshape(-1,4)==np.array([2,1,1,0])).all()
 assert np.all(ids[:,1]!=ids[:,2])
 out=cycles.copy()
 for c in 'gtc':
  z=ctr.loc[ids.ravel(),[c,c+'l',c+'h']].to_numpy().reshape(-1,4,3)
  a=envelope(z)
  out[[c,c+'l',c+'h']]=a;out[c+'ok']=resolvable(a)
 return out
def dump(d,p):
 def clean(x):
  if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
  if isinstance(x,(list,tuple)):return [clean(t) for t in x]
  if isinstance(x,np.generic):return clean(x.item())
  if isinstance(x,float) and not np.isfinite(x):return None
  return x
 Path(p).write_text(json.dumps(clean(d),sort_keys=True,indent=2,allow_nan=False,ensure_ascii=False)+'\n')
