"""A10–A12. Reproduce the frozen A09 background and learn a non-direct specialist on FIT."""
import reference as ref
import foundation as base
import components as comp
import features as f
import second as sec
import contextual
from collections import defaultdict
from pathlib import Path
import argparse, json, time, gzip, hashlib
import numpy as np
from sklearn.ensemble import ExtraTreesRegressor
from threadpoolctl import threadpool_limits

VERSIONS=("A10","A11","A12")
A09_HASH="5f541cb73bb277f1b9d4018216a0e0b97bee443723c5b3b7c0d76693d7d12665"


def reproduce_primary(names,params,forest):
    model=dict(version="A09",names=names,trees=comp.export_continuous(forest),**params)
    payload=json.dumps(model,sort_keys=True,separators=(",",":"),allow_nan=False).encode("ascii")
    if hashlib.sha256(gzip.compress(payload,compresslevel=6,mtime=0)).hexdigest()!=A09_HASH:
        raise ValueError("A09 parameter bytes differ from the original training environment")
    return model


def adjusted_target(rows,idx,y,response,correct):
    # All locations and centers derived from training non-direct examples only.
    t=response[idx].copy()
    if correct:
        groups=defaultdict(list)
        for j,i in enumerate(idx):
            groups[rows[i][0]].append(j)
        median=np.median(t)
        for positions in groups.values():
            n=len(positions)
            t[positions]-=(n/(n+8.0))*(np.median(t[positions])-median)
    return .5*y[idx]+.5*np.clip((t-.20)/.60,0.,1.)


def local_forest(X,target):
    return ExtraTreesRegressor(n_estimators=160,criterion="squared_error",max_depth=14,
        min_samples_leaf=8,max_features=.65,bootstrap=False,random_state=3310,n_jobs=3).fit(X,target)


def run(args):
    start=time.monotonic()
    rows,y,response=base.load_fit(args.fit)
    args.out.mkdir(parents=True,exist_ok=True)
    all_rows=np.arange(len(rows))
    direct=np.array([f.direct(row) for row in rows])
    common=[f.baseline(r) for r in rows]
    short=[f.affected(r) for r in rows]
    design=base.design(short)
    observed=[sec.terms(r) for r in rows]
    long_inputs=(observed,comp.sparse_design(observed))
    if "A11" in args.versions:
        ctx=[contextual.context(r) for r in rows]
        keys=list(ctx[0])
        local=base.make_matrix(ctx,keys)
    if args.validate:
        splits=base.divide(rows,all_rows,"outer")
        predictions={v:np.full(len(rows),np.nan) for v in ("A09",*args.versions)}
        folds=np.zeros(len(rows),dtype=int)
    else:
        splits=[(all_rows,np.array([],dtype=int))]
    print("FIT",len(rows),"non-direct",int((~direct).sum()),flush=True)
    for fold,(train,val) in enumerate(splits,1):
        idx=train[~direct[train]]
        held=val[~direct[val]]
        matrices=ref.build_common(rows,train,val,response,common,short,design,long_inputs)
        names,X,params=matrices[True]
        print("fold",fold,"features ready",round(time.monotonic()-start,1),flush=True)
        main=comp.fit_continuous(X[train],y[train],response[train])
        if args.validate:
            folds[val]=fold
            subset=X[val]
            predictions["A09"][val]=np.mean([e.predict(subset) for family in main
                                              for e in family.estimators_],axis=0)
        else:
            primary=reproduce_primary(names,params,main)
            print("A09 bytes verified",flush=True)
        for v in args.versions:
            target=adjusted_target(rows,idx,y,response,v=="A12")
            Z=np.column_stack((X,local)) if v=="A11" else X
            specialist=local_forest(Z[idx],target)
            if args.validate:
                predictions[v][val]=predictions["A09"][val]
                predictions[v][held]=.5*(predictions[v][held]+specialist.predict(Z[held]))
            else:
                extension=dict(names=names+keys if v=="A11" else names,
                               trees=comp.export_continuous([specialist]))
                model=dict(primary,version=v,specialist=extension)
                base.save(model,args.out/(v+".json.gz"))
            print(v,"width",Z.shape[1],"elapsed",round(time.monotonic()-start,1),flush=True)
    if args.validate:
        masks=dict(all=np.ones(len(rows),dtype=bool),direct=direct,other=~direct)
        stats={}
        for v,s in predictions.items():
            assert np.isfinite(s).all() and (folds>0).all()
            assert np.array_equal(s[direct],predictions["A09"][direct])
            m={k:ref.conditional_ap(y,s,mask) for k,mask in masks.items()}
            m["folds"]=[ref.conditional_ap(y,s,folds==i) for i in range(1,6)]
            if v!="A09":
                m["difference_to_A09"]=m["all"]-stats["A09"]["all"]
                m["folds_above_A09"]=sum(a>b for a,b in zip(m["folds"],stats["A09"]["folds"]))
            stats[v]=m
        result=dict(fit_only=stats,group_sizes={k:int(m.sum()) for k,m in masks.items()},
                    direct_scores_equal=True)
        (args.out/"diagnostics.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
        print("grouped FIT diagnostics",result)


if __name__=="__main__":
    parser=argparse.ArgumentParser(allow_abbrev=False,description=__doc__)
    parser.add_argument("--fit",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--versions",nargs="+",choices=VERSIONS,default=VERSIONS)
    parser.add_argument("--validate",action="store_true")
    with threadpool_limits(limits=1,user_api="blas"):
        run(parser.parse_args())
