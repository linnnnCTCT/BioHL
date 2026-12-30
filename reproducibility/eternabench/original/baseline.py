"""Frozen traditional train-only baseline. No external predictions enter the regression."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from collections import Counter
import numpy as np
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.isotonic import IsotonicRegression
from metrics import load_rows
from custody import put,P,O,h
BASE='ACGU'
def features(s,i):
    # Generic fixed-window sequence composition, context and position only.
    m=len(s)
    cat=[BASE.index(s[j]) if 0<=j<m else 4 for j in range(i-4,i+5)]
    f=cat+[25*cat[3]+5*cat[4]+cat[5],i,m-1-i,i/m]
    for d in (2,5,10,18,m):
        w=s[max(i-d,0):i+d+1]
        f.extend([w.count(b)/len(w) for b in BASE])
        f += [(w.count('G')+w.count('C'))/len(w),sum(a==b for a,b in zip(w,w[1:]))/len(w)]
    return f
def train():
    a=load_rows('train')
    counts=Counter(x['i'] for x in a)
    X=np.asarray([features(x['seq'],pos) for x in a for pos in x['pos']],float)
    y=np.asarray([v for x in a for v in x['y']],float)
    weight=np.array([1./(counts[x['i']]*len(x['pos'])) for x in a for pos in x['pos']])
    weight/=weight.mean()
    cat=[True]*10+[False]*(X.shape[1]-10)
    m=HistGradientBoostingRegressor(loss='absolute_error',learning_rate=0.07,max_iter=180,max_leaf_nodes=31,
        min_samples_leaf=24,l2_regularization=1.,categorical_features=cat,early_stopping=False,random_state=41019)
    m.fit(X,y,sample_weight=weight)
    # Optional scalar unit conversions, independent of the statistical model.
    maps={}
    for field in ('eternafold_B','vienna_2'):
        raw=[v for x in a for v in x[field]]
        maps[field]=IsotonicRegression(out_of_bounds='clip').fit(raw,y,sample_weight=weight)
    return m,maps
def predict(rows,model):
    m,maps=model
    all_x=np.array([features(x['seq'],z) for x in rows for z in x['pos']])
    values=m.predict(all_x)
    out={'HGB':{}}; k0=0
    for x in rows:
        k=x['k'];j=k0+len(x['pos'])
        out['HGB'][k]=values[k0:j].tolist();k0=j
        for name,unit in maps.items():
            out.setdefault(name+'_raw',{})[k]=x[name]
            out.setdefault(name+'_trainiso',{})[k]=unit.predict(x[name]).tolist()
    assert k0==len(values)
    return out
if __name__=='__main__':
    fit=train();r=load_rows('dev')
    b=predict(r,fit)
    assert len(b)==5 and all(len(d)==len(r) for d in b.values())
    digest=put(P/'baseline_dev.json',b)
    print('training and dev inference complete, no test invoked',len(r),digest)
