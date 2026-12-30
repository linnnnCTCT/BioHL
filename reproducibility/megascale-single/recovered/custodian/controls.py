"""Locked retrospective controls. No free-form sequence input or saving models."""
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[var]='1'
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.neural_network import MLPRegressor
from threadpoolctl import threadpool_limits
from scorer import load_rows, frozen, score
import json
AA='ACDEFGHIKLMNPQRSTVWY'
SEED=31017
def base_features(d):
    # Measured substitution records only. No frequency features from missingness.
    wt=d.wt.map(AA.index).to_numpy()
    mu=d.mut.map(AA.index).to_numpy()
    sites=d[['protein_id','wt_seq','pos']].drop_duplicates().copy()
    x=[];win=[]
    for s,i in zip(sites.wt_seq,sites.pos):
        j=i-1
        feat=[len(s)/75,j/(len(s)-1),min(j,len(s)-i)/30]
        window=[AA.index(s[h]) if 0<=h<len(s) else 20 for h in range(j-5,j+6)]
        for r in (2,5,11,75):
            left=s[max(0,j-r):j]; right=s[i:i+r]
            counts=[left.count(a)+right.count(a) for a in AA]
            feat.extend([v/(len(left)+len(right)) for v in counts])
        win.append(window);x.append(feat)
    sites['site']=np.arange(len(x))
    idx=d[['protein_id','pos']].merge(sites[['protein_id','pos','site']],on=['protein_id','pos'],how='left',sort=False,validate='m:1').site.to_numpy()
    eye=np.eye(20,dtype='f4')
    design=np.hstack([eye[wt],eye[mu],np.array(x,'f4')[idx]])
    return design,np.array(win,np.int32)[idx]

def cnn(z,w,y,cut):
    # One width-3 shared convolution of the WT window, flatten, concatenate
    # measured substitution identity, hidden ReLU and a scalar regression head.
    rng=np.random.default_rng(SEED)
    eye=np.eye(21,dtype='f4')
    inp=z[:,:43]
    target=y.astype('f4')
    def weights(m,n):return rng.standard_normal((m,n),dtype='f4')*np.float32(np.sqrt(2/m))
    params=[weights(63,16),np.zeros(16,'f4'),weights(9*16+43,48),np.zeros(48,'f4'),weights(48,1),np.zeros(1,'f4')]
    m=[np.zeros_like(p) for p in params];v=[np.zeros_like(p) for p in params]
    def forward(ix):
        a,b,c,d,e,f=params
        rows=eye[w[ix]]
        t=np.concatenate([rows[:,j:j+9,:] for j in range(3)],axis=-1).reshape(-1,63)
        conv=np.maximum(t@a+b,0)
        h=np.hstack([conv.reshape(len(ix),-1),inp[ix]])
        h2=np.maximum(h@c+d,0)
        return (h2@e+f).ravel(),h2,h,conv,t
    step=0
    for epoch in range(12):
        order=rng.permutation(cut)
        for i in range(0,len(order),512):
            ix=order[i:i+512];step+=1
            pred,h2,h,conv,t=forward(ix)
            go=(2*(pred-target[ix])/len(ix))[:,None]
            g2=(go@params[4].T)*(h2>0)
            g1=(g2@params[2][:144].T).reshape(-1,16)*(conv>0)
            grad=[t.T@g1,g1.sum(0),h.T@g2,g2.sum(0),h2.T@go,go.sum(0)]
            lr=0.001*np.sqrt(1-.999**step)/(1-.9**step)
            for j,(p,g) in enumerate(zip(params,grad)):
                m[j]*=.9;m[j]+=.1*g
                v[j]*=.999;v[j]+=.001*g*g
                p-=np.float32(lr)*m[j]/(np.sqrt(v[j])+1e-8)
    return np.concatenate([forward(np.arange(i,min(i+1024,len(w))))[0] for i in range(cut,len(w),1024)])

def run_controls(split='DEV'):
    if split not in ('DEV','TEST'):raise ValueError('invalid split')
    fit,y=load_rows('FIT')
    hold=frozen(split+'.csv')
    cut=len(fit)
    d=pd.concat([fit,hold],ignore_index=True)
    out={}
    def record(name,p):
        filename=Path('private')/(name+'_'+split+'.csv')
        pd.DataFrame({'id':hold.id,'ddg':p}).to_csv(filename,index=False,float_format='%.17g')
        out[name]=score(filename,split)
        print(name,out[name]['primary'],out[name]['pooled']['mae'],flush=True)
    record('zero',np.zeros(len(hold)))
    record('fit_median',np.full(len(hold),np.median(y)))
    pair=fit.assign(value=y).groupby(['wt','mut']).value.agg(['sum','size'])
    lookup=(pair['sum']+20*y.mean())/(pair['size']+20)
    record('pair_mean',lookup.reindex(pd.MultiIndex.from_frame(hold[['wt','mut']])).fillna(y.mean()).to_numpy())
    z,w=base_features(d)
    model=HistGradientBoostingRegressor(learning_rate=.08,max_iter=220,max_leaf_nodes=31,min_samples_leaf=90,
        l2_regularization=1.,early_stopping=False,random_state=SEED)
    model.fit(z[:cut],y)
    record('hist_gbdt',model.predict(z[cut:]))
    net=MLPRegressor(hidden_layer_sizes=(96,48),activation='relu',solver='adam',alpha=.001,batch_size=512,
        learning_rate_init=.001,max_iter=15,shuffle=True,random_state=SEED,early_stopping=False,tol=0,n_iter_no_change=20)
    net.fit(z[:cut],y.astype('f4'))
    record('mlp',net.predict(z[cut:]))
    record('cnn',cnn(z,w,y,cut))
    dest=Path('reports')/('controls_'+split+'.json')
    dest.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+'\n')
if __name__=='__main__':
    with threadpool_limits(limits=1):run_controls('DEV')
