"""Fixed-seed replay of the two locked finalists, limited to the verified MFASS row set."""
import os
import sys

# One conservative target, selected from the historic custodian receipt before replay.
os.environ.update(OPENBLAS_CORETYPE='HASWELL',
                  NPY_DISABLE_CPU_FEATURES='AVX512F,AVX512_SKX,AVX512_CLX,AVX512_CNL,AVX512_ICL',
                  OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                  NUMEXPR_NUM_THREADS='1', BLIS_NUM_THREADS='1', LOKY_MAX_CPU_COUNT='1',
                  PYTHONHASHSEED='261100241')
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor,as_completed
from importlib.metadata import version
import importlib.util
import json
from multiprocessing import get_context
from pathlib import Path
import pickle
import platform
import traceback
import warnings

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_info,threadpool_limits
from download import ROOT, require, digest
from rebuild import CO, SPLITS, MANIFEST, CHROMS, check_manifest, rank

TAGS={'A26':381,'B30':225}
ENTRY={'A26':'4f05a43c9ca3d3f4b85400a099177d0560ad607c4d57362d11da4a9c71c65550',
       'B30':'cae532c99562785d9637b2b26912747e140e719f11d1dc6dcff89a89b15dc84e'}
SEED=261100241
H_REBUILD='9787953ad83783771200d5b2023deb0a1f0774c2160d074ecc99d88beb688d23'

def runtime():
    f=np._core._multiarray_umath.__cpu_features__
    require(f['AVX2'] and f['FMA3'] and not f['AVX512F'],'Requires AVX2 and FMA3 CPU, AVX512 dispatch disabled')
    libs=[(x['architecture'],x['version'],x['num_threads']) for x in threadpool_info() if x['user_api']=='blas']
    require(len(libs)==2 and all(x==('Haswell','0.3.30',1) for x in libs),'Unexpected BLAS runtime')
    return libs

def views(r,a):
    yield r,a,2997
    yield 3-r[:,::-1],3-a,2996

def worker(connection,tag,action,payload):
    try:
        with threadpool_limits(limits=1),warnings.catch_warnings():
            warnings.simplefilter('error')
            path=ROOT/'models'/tag/'entry.py'
            require(digest(path)==ENTRY[tag],'Frozen source changed')
            spec=importlib.util.spec_from_file_location('frozen_entry',path)
            m=importlib.util.module_from_spec(spec)
            spec.loader.exec_module(m)
            runtime()
            r,a,*args=payload
            n=len(r)
            require(r.shape==(n,5994) and a.shape==(n,),'Input dimensions')
            for val in payload:
                if isinstance(val,np.ndarray):
                    val.flags.writeable=False
            def features(v):
                x=np.asarray(m.features(*v),dtype=np.float64)
                require(x.shape==(n,TAGS[tag]) and np.isfinite(x).all(),'Invalid feature matrix')
                return x
            if action=='train':
                y,block=args
                state=m.fit(r,a,y,block,SEED)
                heads=[]
                for view in views(r,a):
                    scaler=StandardScaler()
                    matrix=scaler.fit_transform(features(view))
                    lr=LogisticRegression(C=1.,solver='newton-cholesky',l1_ratio=0.,class_weight='balanced',
                                          fit_intercept=True,tol=1e-4,max_iter=1000,random_state=SEED)
                    lr.fit(matrix,y)
                    require(list(lr.classes_)==[0,1] and 0<lr.n_iter_[0]<1000,'Logistic convergence')
                    heads.append((scaler,lr))
                    del matrix
                # Only an in-memory object from our own fresh training process.
                result=pickle.dumps((state,heads),protocol=5)
            else:
                require(action=='infer' and len(args)==1 and type(args[0]) is bytes,'Label-free inference only')
                state,heads=pickle.loads(args[0])
                native,common=[],[]
                for j,view in enumerate(views(r,a)):
                    native.append(np.asarray(m.score(state,*view),dtype=np.float64))
                    scaler,lr=heads[j]
                    common.append(lr.predict_proba(scaler.transform(features(view)))[:,1])
                result=np.vstack(((native[0]+native[1])*.5,(common[0]+common[1])*.5))
                require(result.shape==(2,n) and np.isfinite(result).all(),'Non-finite or missing score')
            connection.send((True,result))
    except BaseException:
        connection.send((False,traceback.format_exc()))
    finally:
        connection.close()

def isolated(tag,action,*payload):
    ctx=get_context('spawn')
    reader,writer=ctx.Pipe(duplex=False)
    process=ctx.Process(target=worker,args=(writer,tag,action,payload))
    process.start()
    writer.close()
    try:
        ok,data=reader.recv()
    finally:
        reader.close()
        process.join()
    require(process.exitcode==0,'Worker exited unsuccessfully')
    if not ok:
        raise RuntimeError(data)
    return data

def inputs(cache,phase):
    check_manifest(cache)
    with MANIFEST.open() as f:
        rows=list(csv.DictReader(f))
    blocks=sum([sorted([c for c in CHROMS if (c in CO['split']['H'])==held],key=lambda c:rank('block/'+c))
                for held in [False,True]],[])
    arrays={k:[] for k in ['ref','alt','block','y']}
    for split in SPLITS:
        p=cache/(split+'.npz')
        expected=H_REBUILD if split=='H' else CO['author_hashes'][p.name]
        require(digest(p)==expected,'Unexpected reconstructed input '+split)
        with np.load(p,allow_pickle=False) as blob:
            for k in arrays:
                if k=='y' and phase=='H' and split=='H':
                    continue
                arrays[k].append(blob[k])
    x={k:np.concatenate(v) for k,v in arrays.items()}
    chrom=np.array([q['loco_fold'] for q in rows])
    require(np.array_equal(chrom,np.asarray(blocks)[x['block']]),'Fold mismatch')
    require(len(x['y'])==(20388 if phase=='H' else 27733),'Wrong label scope')
    return rows,chrom,x

def replay(cache,out,jobs,phase):
    lock=out/'H.lock'
    if phase=='LOCO':
        require(lock.read_text().strip()==digest(out/'H-replay.csv'),'Missing or altered H lock')
    rows,chrom,x=inputs(cache,phase)
    target=np.isin(chrom,CO['split']['H']) if phase=='H' else np.ones(len(rows),bool)
    units=['H'] if phase=='H' else CHROMS
    def run(unit,tag):
        names=CO['split']['H'] if unit=='H' else [unit]
        test=np.isin(chrom,names)
        train=np.flatnonzero(~test)
        idx=np.flatnonzero(test)
        require(not set(x['block'][train])&set(x['block'][idx]),'Fold overlap')
        require(len(set(x['block'][train]))==(18 if unit=='H' else 23),'Training chromosome count')
        state=isolated(tag,'train',x['ref'][train],x['alt'][train],x['y'][train],x['block'][train])
        val=np.full((2,len(idx)),np.nan)
        for name in names:
            sel=chrom[idx]==name
            held=idx[sel]
            val[:,sel]=isolated(tag,'infer',x['ref'][held],x['alt'][held],state)
        require(np.isfinite(val).all(),'Invalid fold')
        return tag,idx,val

    compiled={t:np.full((2,len(rows)),np.nan) for t in TAGS}
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        tasks=[pool.submit(run,c,t) for c in units for t in TAGS]
        try:
            for i,future in enumerate(as_completed(tasks),1):
                t,index,v=future.result()
                require(np.isnan(compiled[t][:,index]).all(),'Repeated test ID')
                compiled[t][:,index]=v
                print(phase,i,'/',len(tasks),'complete',flush=True)
        except BaseException:
            for f in tasks:
                f.cancel()
            raise
    require(all(np.array_equal(np.isfinite(v).all(axis=0),target) for v in compiled.values()),'Row coverage')
    dest=out/(phase+'-replay.csv')
    with dest.open('x',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['record_id','A26_native','A26_common','B30_native','B30_common'])
        for i in np.flatnonzero(target):
            w.writerow([rows[i]['record_id']]+[repr(float(s)) for t in TAGS for s in compiled[t][:,i]])
    if phase=='H':
        with lock.open('x') as f:
            f.write(digest(dest)+'\n')
    print(phase,digest(dest),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cache',type=Path)
    p.add_argument('output',type=Path,help='Fresh private directory for regenerated scores')
    p.add_argument('--jobs',type=int,choices=range(1,5),default=2)
    args=p.parse_args()
    require(platform.machine()=='x86_64' and sys.version_info[:2]==(3,12),'Use x86_64 Python 3.12')
    for line in (ROOT/'requirements.txt').read_text().splitlines():
        if line and not line.startswith('#'):
            pkg,v=line.split('==')
            require(version(pkg)==v,'Version mismatch '+pkg)
    print('Numerical runtime',runtime(),flush=True)
    args.output.mkdir(mode=0o700,parents=True,exist_ok=False)
    replay(args.cache,args.output,args.jobs,'H')
    replay(args.cache,args.output,args.jobs,'LOCO')
