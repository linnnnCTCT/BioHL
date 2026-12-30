"""Offline re-estimation of the locked entry. Only the designated FIT and DEV files are accepted."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[k]='1'
import argparse,csv,hashlib,json,time,sys
from pathlib import Path
from importlib.metadata import version
import numpy as np
from sklearn.metrics import average_precision_score
here=Path(__file__).resolve().parent
def sha(data):return hashlib.sha256(data).hexdigest()
def inputs(root,name):
    raw={'FIT':'a17998527b6de7372fde9c7d1bd28cc9fb3df3cc68e2afac896e2839573e44d5',
         'DEV':'7e805918efae3a5e88fad00bcdcb9d5c0faf7ac6a2e9bca6709669e8b22a9a41'}
    path=root/(name+'.npz')
    assert sha(path.read_bytes())==raw[name]
    with np.load(path,allow_pickle=False) as f:
        return tuple(f[k] for k in ('ref','alt','y','block'))
def main():
    if sys.flags.optimize:raise RuntimeError('Assertions must remain enabled')
    parser=argparse.ArgumentParser()
    parser.add_argument('data',type=Path,help='Verified directory of assigned A package')
    args=parser.parse_args()
    assert sys.version_info[:2]==(3,12)
    versions={p:version(p) for p in ('numpy','scipy','scikit-learn','joblib','threadpoolctl')}
    for item in (here/'requirements.txt').read_text().splitlines():
        if item and item[0]!='#':
            name,v=item.split('==')
            assert versions[name]==v
    lock=json.loads((here/'LOCK.json').read_text())
    ledger=(here/'ledger.csv').read_bytes()
    assert sha(ledger)==lock['ledger_sha256']
    rows=list(csv.DictReader(ledger.decode('utf8').splitlines()))
    assert [int(z['candidate']) for z in rows]==list(range(1,31))
    assert len({z['score_digest'] for z in rows})==30
    selected=max(rows,key=lambda z:float(z['dev_ap']))
    assert int(selected['candidate'])==lock['winner']
    assert sha((here/'entry.py').read_bytes())==lock['entry_sha256']==selected['source_sha256']
    assert float(selected['dev_ap'])==lock['dev_ap']
    import entry
    train=inputs(args.data,'FIT')
    # Check the deterministic vector before constructing any estimator.
    x,u=train[:2]
    check=np.arange(0,len(x),93)
    fixed=entry.features(x[check],u[check],2997)
    assert fixed.ndim==2 and fixed.shape[0]==len(check) and 1<=fixed.shape[1]<=512
    assert np.isfinite(fixed).all()
    start=time.process_time()
    state=entry.fit(*train,lock['seed'])
    cost=time.process_time()-start
    xr,ur,y,_=inputs(args.data,'DEV')
    fwd=entry.score(state,xr,ur,2997)
    bwd=entry.score(state,3-xr[:,::-1],3-ur,2996)
    for out in (fwd,bwd):
        assert out.shape==y.shape and out.dtype.kind=='f' and np.isfinite(out).all()
    scores=(fwd+bwd)/2.
    ap=float(average_precision_score(y,scores,pos_label=1))
    bitmatch=sha(scores.astype('<f8').tobytes())==lock['pooled_f64le_sha256']
    assert ap==lock['dev_ap']
    np.testing.assert_array_equal(fixed,entry.features(x[check],u[check],2997))
    delta=[]
    for z,v,c in [(x[check],u[check],2997),(3-x[check,::-1],3-u[check],2996)]:
        feat=entry.features(z,v,c)
        assert feat.shape==fixed.shape and np.isfinite(feat).all()
        pred=entry.score(state,z,v,c)
        assert pred.shape==v.shape and np.isfinite(pred).all()
        for sel in [np.arange(len(v)-1,-1,-3),np.array([0]),np.array([len(v)-1])]:
            np.testing.assert_array_equal(feat[sel],entry.features(z[sel],v[sel],c))
            alone=entry.score(state,z[sel],v[sel],c)
            np.testing.assert_allclose(pred[sel],alone,rtol=1.e-12,atol=1.e-12)
            delta.append(float(np.abs(pred[sel]-alone).max()))
    print(json.dumps(dict(winner=lock['winner'],fit_n=len(x),dev_n=len(y),dev_ap=ap,pooled_digest_match=bitmatch,
                         vector_width=fixed.shape[1],row_order_size_check_fit_n=len(check),vector_exact=True,
                         max_abs_order_or_subset_diff=max(delta),fit_cpu_s=cost,python=sys.version.split()[0],versions=versions),
                     ensure_ascii=False,indent=2))
if __name__=='__main__':main()
