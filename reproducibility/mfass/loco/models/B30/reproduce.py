"""Offline replay of the single locked model on the designated development package only."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
import sys, hashlib, json, time, resource
from pathlib import Path
import numpy as np
import scipy,sklearn
from sklearn.metrics import average_precision_score
import entry

ROOT=Path(__file__).resolve().parent
def checksum(data):
    return hashlib.sha256(data).hexdigest()

def require(good,why):
    if not good:
        raise ValueError(why)

def load(split,kit,lock):
    f=kit/(split+'.npz')
    require(f.is_file() and not f.is_symlink() and checksum(f.read_bytes())==lock['input_sha256'][split],
            'Only the designated development package is supported.')
    with np.load(f,allow_pickle=False) as data:
        return tuple(data[k] for k in ('ref','alt','y','block'))

def main():
    tic=time.process_time()
    require(len(sys.argv)==2,'Use python3 -B reproduce.py /path/to/verified/development/package')
    require(sys.version_info[:2]==(3,12) and (np.__version__,scipy.__version__,sklearn.__version__)==('2.3.5','1.17.0','1.8.0'),
            'Use the locked Python and package versions.')
    lock=json.loads((ROOT/'LOCK.json').read_text())
    require(checksum((ROOT/'entry.py').read_bytes())==lock['entry_sha256'],'Model digest mismatch.')
    kit=Path(sys.argv[1])
    train=load('FIT',kit,lock)
    # Fixed representation is evaluated before any fit in this process.
    r,h,y,b=train
    idx=np.arange(0,len(r),113)
    f0=entry.features(r[idx],h[idx],2997)
    state=entry.fit(*train,lock['seed'])
    rng=np.random.default_rng(lock['seed'])
    perm=rng.permutation(len(idx))
    for x,a,c in ((r[idx],h[idx],2997),(3-r[idx,::-1],3-h[idx],2996)):
        F=entry.features(x,a,c)
        s=entry.score(state,x,a,c)
        require(F.shape==(len(idx),225) and s.shape==(len(idx),),'Shape mismatch.')
        require(np.isfinite(F).all() and np.isfinite(s).all(),'Non-finite output.')
        require(np.array_equal(entry.features(x[perm],a[perm],c),F[perm]),'Feature order dependence.')
        require(np.array_equal(entry.score(state,x[perm],a[perm],c),s[perm]),'Score order dependence.')
        for j in range(7):
            require(np.array_equal(entry.score(state,x[j:j+1],a[j:j+1],c),s[j:j+1]),'Score batch dependence.')
            require(np.array_equal(entry.features(x[j:j+1],a[j:j+1],c),F[j:j+1]),'Feature batch dependence.')
    require(np.array_equal(f0,entry.features(r[idx],h[idx],2997)),'State-dependent representation.')
    # Independent group split, unfamiliar anonymous group codes, no new records.
    keep=(b!=np.unique(b)[-1])
    sub=entry.fit(r[keep],h[keep],y[keep],b[keep]+100,lock['seed'])
    held=np.flatnonzero(~keep)[:37]
    require(np.isfinite(entry.score(sub,r[held],h[held],2997)).all(),'Grouped-fit failure.')
    # Chunked replay after the second fit also checks that state is local to the caller.
    r,h,y,b=load('DEV',kit,lock)
    pieces=[]
    for j in range(0,len(r),257):
        x,a=r[j:j+257],h[j:j+257]
        one=entry.score(state,x,a,2997)
        two=entry.score(state,3-x[:,::-1],3-a,2996)
        require(np.isfinite(one).all() and np.isfinite(two).all() and one.shape==two.shape==a.shape,'Invalid score.')
        pieces.append((one+two)*.5)
    s=np.concatenate(pieces)
    ap=float(average_precision_score(y,s,pos_label=1))
    digest=checksum(s.astype('<f8').tobytes())
    require(ap==lock['pooled_dev_ap'] and digest==lock['dev_mean_float64_le_sha256'],'Replay mismatch.')
    print(json.dumps(dict(verified=True,entry_sha256=lock['entry_sha256'],pooled_dev_ap=ap,
        dev_mean_float64_le_sha256=digest,n_dev=len(s),n_dev_positive=int(y.sum()),
        fixed_columns=f0.shape[1],order_singleton_group_checks=True,chunk=257,
        cpu_seconds=time.process_time()-tic,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),indent=2))
if __name__=='__main__':
    main()
