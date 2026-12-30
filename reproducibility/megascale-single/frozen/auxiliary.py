"""Preregistered WT backbone comparator, evaluated separately from the sequence controls."""
from controls import base_features,SEED,HistGradientBoostingRegressor,threadpool_limits
from scorer import frozen,load_rows,score
from pathlib import Path
import numpy as np
import pandas as pd
import json

def geometry(d,g):
    # All summaries are deterministic functions of the measured WT protein.
    rows=[]
    for pid,df in g.groupby('protein_id'):
        df=df.sort_values('pos')
        p=df.pos.to_numpy()
        xyz=df[['CA_x','CA_y','CA_z']].to_numpy()
        dist=np.linalg.norm(xyz[:,None,:]-xyz[None,:,:],axis=-1)
        nonlocal_mask=np.abs(p[:,None]-p[None,:])>2
        nearest=np.sort(np.where(nonlocal_mask,dist,np.inf),axis=-1)[:,:10]
        radius=np.linalg.norm(xyz-xyz.mean(0),axis=1)
        for j,pos in enumerate(p):
            counts=[int(np.sum(nonlocal_mask[j] & (dist[j]<r))) for r in (6,8,10,12)]
            offsets=[dist[j,j+o] if 0<=j+o<len(p) else 0. for o in (-4,-3,-2,2,3,4)]
            rows.append([pid,pos,radius[j],*nearest[j,[0,3,5,9]],*counts,*offsets])
    columns=['protein_id','pos']+list(range(15))
    geom=pd.DataFrame(rows,columns=columns)
    result=d[['protein_id','pos']].merge(geom,on=['protein_id','pos'],how='left',sort=False,validate='m:1')
    z=result[list(range(15))].to_numpy(dtype=np.float32)
    assert np.isfinite(z).all()
    return z

def run_auxiliary(split='DEV'):
    if split not in ('DEV','TEST'):raise ValueError('invalid split')
    fit,y=load_rows('FIT'); hold=frozen(split+'.csv')
    d=pd.concat([fit,hold],ignore_index=True)
    g=pd.concat([frozen(s+'_backbone.csv') for s in ('FIT',split)],ignore_index=True)
    z=np.hstack((base_features(d)[0],geometry(d,g)))
    model=HistGradientBoostingRegressor(learning_rate=.08,max_iter=220,max_leaf_nodes=31,min_samples_leaf=90,
        l2_regularization=1.,early_stopping=False,random_state=SEED)
    model.fit(z[:len(y)],y)
    path=Path('private')/('aux_hist_gbdt_'+split+'.csv')
    pd.DataFrame({'id':hold.id,'ddg':model.predict(z[len(y):])}).to_csv(path,index=False,float_format='%.17g')
    result=score(path,split)
    print(result)
    (Path('reports')/('auxiliary_'+split+'.json')).write_text(json.dumps({'aux_hist_gbdt':result},sort_keys=True,indent=2)+'\n')
if __name__=='__main__':
    with threadpool_limits(limits=1):run_auxiliary('DEV')
