"""Matched finite-cohort baselines. Only the trusted caller supplies rows. No pretrained parameters."""
import numpy as np
from sklearn.linear_model import LogisticRegression
from threadpoolctl import threadpool_limits
AA='ACDEFGHIKLMNPQRSTVWY'
LABEL='HEC'
def enc(x):return np.array([AA.index(a) for a in x['seq']],dtype=np.int32)
def target(x,ys):return np.array([LABEL.find(y) for y in ys[x['id']]],dtype=np.int32)
def window(x):
    return np.lib.stride_tricks.sliding_window_view(np.pad(enc(x),8,constant_values=20),17)
def decode(m):return ''.join(LABEL[z] for z in m)
def statistics(train,ys):
    w=np.concatenate([window(x) for x in train]);t=np.concatenate([target(x,ys) for x in train]);idx=t>=0;t=t[idx];w=w[idx]
    cnt=np.ones((3,17,21))
    for z in range(17):np.add.at(cnt[:,z,:],(t,w[:,z]),1)
    prior=np.log((np.bincount(t,minlength=3)+1)/(len(t)+3))
    info=np.log(cnt/cnt.sum(axis=2,keepdims=True))
    with threadpool_limits(limits=1):
        design=np.eye(21,dtype=np.float64)[w].reshape(len(w),-1)
        lr=LogisticRegression(C=.2,solver='lbfgs',max_iter=500,tol=1e-6,random_state=20261230).fit(design,t)
    assert lr.n_iter_.max()<500
    return dict(cnt=cnt,prior=prior,info=info,W=lr.coef_,b=lr.intercept_)
def simple(model,rows):
    assert model['W'].shape==(3,17*21)
    out={n:{} for n in ['all_C','aa_only','info17','ridge17']}
    with threadpool_limits(limits=1):
        for x in rows:
            k=x['id'];w=window(x)
            out['all_C'][k]='C'*len(w)
            out['aa_only'][k]=decode(np.argmax(model['cnt'][:,8,:][:,w[:,8]],axis=0))
            evidence=model['info'][:,np.arange(17),w].sum(axis=2).T+model['prior']
            out['info17'][k]=decode(np.argmax(evidence,axis=1))
            X=np.eye(21,dtype=np.float64)[w].reshape(len(w),-1)
            out['ridge17'][k]=decode(np.argmax(X@model['W'].T+model['b'],axis=1))
    return out

# Fixed one-hot sequence model. No learned representations from outside the training split.
SEEDS=[7301,7302,7303]
EPOCHS=16
BATCH=8
PAD=560
def batchify(rows,ys=None):
    inp=np.zeros((len(rows),PAD,21),dtype=np.float32)
    y=np.full((len(rows),PAD),-1,np.int32)
    for i,x in enumerate(rows):
        u=enc(x);inp[i,np.arange(len(u)),u]=1;inp[i,:len(u),20]=1
        if ys is not None:y[i,:len(u)]=target(x,ys)
    return inp,y
def init(rng):
    def w(shape):
        return (rng.standard_normal(shape)*np.sqrt(2/np.prod(shape[:-1]))).astype(np.float32)
    p=[w((7,21,32)),np.zeros(32,np.float32)]
    for _ in range(4):p.extend([w((5,32,32)),np.zeros(32,np.float32)])
    return p+[w((32,3))*.2,np.zeros(3,np.float32)]
def forward(p,X,noise=None):
    import jax,jax.numpy as j
    mask=X[:,:,20:]
    def layer(i,x,d):
        z=jax.lax.conv_general_dilated(x,p[2*i],(1,),'SAME',rhs_dilation=(d,),dimension_numbers=('NWC','WIO','NWC'))+p[2*i+1]
        z=(z-z.mean(axis=2,keepdims=True))*jax.lax.rsqrt(z.var(axis=2,keepdims=True)+1e-5)
        return jax.nn.gelu(z)*mask
    h=layer(0,X,1)
    for i,d in enumerate((1,2,4,1),1):
        r=layer(i,h,d)
        if noise is not None:r=r*noise[i-1]
        h=h+.5*r
    return h@p[-2]+p[-1]
def train_cnn(train,ys,epochs=EPOCHS,seeds=SEEDS):
    import jax,jax.numpy as j
    def loss(p,x,y,noise):
        scores=jax.nn.log_softmax(forward(p,x,noise),axis=-1)
        truth=jax.nn.one_hot(y,3)
        return -(scores*truth).sum()/j.maximum(1.,(y>=0).sum())
    @jax.jit
    def step(p,x,y,noise,m,v,t,lr):
        val,grad=jax.value_and_grad(loss)(p,x,y,noise)
        m=[.9*a+.1*g for a,g in zip(m,grad)]
        v=[.999*b+.001*g*g for b,g in zip(v,grad)]
        scale=lr*j.sqrt(1-.999**t)/(1-.9**t)
        params=[(1.-lr*1e-4)*a-scale*b/(j.sqrt(c)+1e-8) for a,b,c in zip(p,m,v)]
        return val,params,m,v
    X,y=batchify(train,ys);pts=[]
    for seed in seeds:
        rng=np.random.default_rng(seed);p=init(rng)
        m=[np.zeros_like(a) for a in p];v=[np.zeros_like(a) for a in p]
        t=0
        for e in range(epochs):
            order=rng.permutation(len(train))
            lr=np.float32(.002 if e<12 else .0007)
            for start in range(0,len(order),BATCH):
                ids=order[start:start+BATCH];t+=1
                noise=(rng.random((4,len(ids),PAD,32),dtype=np.float32)>=.2).astype(np.float32)/.8
                val,p,m,v=step(p,X[ids],y[ids],noise,m,v,np.float32(t),lr)
            assert np.isfinite(float(val))
        pts.append([np.array(a) for a in p])
    return pts
def cnn(pts,rows):
    import jax,jax.numpy as j
    X,_=batchify(rows)
    apply=jax.jit(lambda p,x:jax.nn.softmax(forward(p,x),axis=-1))
    prob=sum(np.asarray(apply(p,X)) for p in pts)/len(pts)
    assert np.isfinite(prob).all() and np.max(abs(prob.sum(axis=-1)-1))<1e-5
    return {x['id']:decode(np.argmax(prob[i,:x['L']],axis=1)) for i,x in enumerate(rows)}
def fit_frozen():
    from gold import root,sign,new,canon,digest,stamp,Path,json,verify,pub,signer
    from custody import exclusive,log
    with exclusive():
        training=verify(json.loads((root/'train-only.json').read_text()),pub(signer()))
        assert training['cohort']==digest(root/'freeze.json') and training['gold']==digest(root/'gold-lock.json')
        tr,ys=training['inputs'],training['targets']
        assert {x['id'] for x in tr}==set(ys) and len(tr)==80
        st=statistics(tr,ys);pts=train_cnn(tr,ys)
        target_file=root/'train-weights.npz'
        with target_file.open('xb') as f:
            np.savez(f,**st,**{f'net_{k}_{j}':a for k,p in enumerate(pts) for j,a in enumerate(p)})
        m=dict(step='TRAIN-only',at=stamp(),source=digest(root/'cross-lock.json'),n=len(tr),sites=sum(x['count'] for x in tr),
               train_packet=digest(root/'train-only.json'),script=digest(Path(__file__)),model=digest(target_file),seeds=SEEDS,epochs=EPOCHS,batch=BATCH,
               dev_accessed_for_fit=0,test_accessed_for_fit=0,external_weights=0)
        new(root/'baseline-lock.json',canon(sign(m)))
        log('baseline-frozen',committed=digest(root/'baseline-lock.json'))
        print('TRAIN-only weights locked',digest(root/'baseline-lock.json'))
def predict_frozen(rows):
    from gold import root,pub,signer,verify,digest,Path,json
    m=verify(json.loads((root/'baseline-lock.json').read_text()),pub(signer()))
    assert digest(root/'train-weights.npz')==m['model'] and digest(Path(__file__))==m['script']
    with np.load(root/'train-weights.npz',allow_pickle=False) as f:
        st={k:f[k] for k in ('cnt','prior','info','W','b')}
        pts=[[f[f'net_{k}_{j}'] for j in range(12)] for k in range(3)]
    out=simple(st,rows);out['cnn3']=cnn(pts,rows)
    return out
if __name__=='__main__':fit_frozen()
