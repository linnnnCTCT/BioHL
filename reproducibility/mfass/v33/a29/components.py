"""Reproducible FIT-only fitting of the parallel A04, A05 and A06 comparisons."""
# Import the original A03 training module first so it pins BLAS thread counts.
import foundation as base
import argparse
from collections import defaultdict
import json
from pathlib import Path
import time

import numpy as np
from scipy import sparse
from scipy.linalg import solve
from sklearn.ensemble import ExtraTreesRegressor, RandomForestRegressor
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits

import features as f
import second as sec

VERSIONS=("A04","A05","A06")


def fit_continuous(X,y,response):
    target=.5*y+.5*np.clip((response-.20)/.60,0.,1.)
    common=dict(n_estimators=192,criterion="squared_error",max_depth=12,n_jobs=3)
    forest=RandomForestRegressor(random_state=3301,min_samples_leaf=8,max_features=.55,
                                 bootstrap=True,**common)
    extra=ExtraTreesRegressor(random_state=3302,min_samples_leaf=12,max_features=.75,
                             bootstrap=False,**common)
    return [forest.fit(X,target),extra.fit(X,target)]


def export_continuous(ensemble):
    trees=[]
    for group in ensemble:
        for est in group.estimators_:
            t=est.tree_
            nodes=[]
            for j in range(t.node_count):
                if t.children_left[j]<0:
                    nodes.append(float(t.value[j,0,0]))
                else:
                    nodes.append([int(t.feature[j]),float(t.threshold[j]),
                                  int(t.children_left[j]),int(t.children_right[j])])
            trees.append(nodes)
    return trees


def sparse_design(observed):
    rr,cc,dd=[],[],[]
    for i,terms in enumerate(observed):
        for _,a,b in terms:
            rr.extend((i,i))
            cc.extend((a,b))
            dd.extend((-1.0,1.0))
    return sparse.csr_matrix((dd,(rr,cc)),shape=(len(observed),sec.DIM))


def estimate_long(rows,indices,response,matrix):
    """Centered ridge via the smaller dual positive definite system."""
    groups=defaultdict(list)
    for i in indices:
        if not f.direct(rows[i]):
            groups[(f.region(rows[i]),rows[i][0])].append(i)
    coefficients={}
    for region in ("up","exon","down"):
        blocks=[g for (k,_),g in groups.items() if k==region and len(g)>1]
        positions=[i for block in blocks for i in block]
        sizes=np.array([len(b) for b in blocks])
        ids=np.repeat(np.arange(len(blocks)),sizes)
        averages=sparse.csr_matrix((1./sizes[ids],(ids,np.arange(len(ids)))),
                                  shape=(len(blocks),len(ids)))
        raw=matrix[positions]
        centered=raw-(averages@raw)[ids]
        y=response[positions]
        y=y-(averages@y)[ids]
        gram=(centered@centered.T).toarray()
        gram.flat[::len(y)+1]+=35.
        dual=solve(gram,y,assume_a="pos",overwrite_a=True)
        beta=centered.T@dual
        coefficients[region]=beta.tolist()
    return coefficients


def crossfit_long(rows,idx,response,matrix,observed):
    extra={}
    for train,held in base.divide(rows,idx,"lexical"):
        coef=estimate_long(rows,train,response,matrix)
        for i in held:
            extra[i]=sec.long_effect(rows[i],observed[i],coef)
    assert set(extra)==set(idx)
    return extra


def shared(rows,train,val,response,common,terms,design):
    unique=base.by_reference(rows,train)
    tables=base.estimate_sites(unique)
    enrichment=base.estimate_enrichment(unique)
    ridge=base.estimate_ridge(rows,train,response,design)
    cross=base.crossfit_ridge(rows,train,response,design,terms,enrichment)
    x=[dict(a) for a in common]
    for i,row in enumerate(rows):
        x[i].update(f.mechanism_features(row,tables))
    for i in train:
        x[i].update(cross[i])
    for i in val:
        x[i].update(f.lexical_features(rows[i],terms[i],ridge,enrichment))
    assert len(x[0])==102
    return x,dict(sites=tables,enrichment=enrichment,ridge=ridge)


def run(args):
    t=time.monotonic()
    rows,y,response=base.load_fit(args.fit)
    args.out.mkdir(parents=True,exist_ok=True)
    all_rows=np.arange(len(rows))
    requested=tuple(args.versions)
    common=[f.baseline(row) for row in rows]
    short=[f.affected(row) for row in rows]
    design=base.design(short)
    if "A06" in requested:
        observed=[sec.terms(row) for row in rows]
        long_matrix=sparse_design(observed)
    print("FIT rows",len(rows),"references",len(set(row[0] for row in rows)),flush=True)
    if args.validate:
        splits=base.divide(rows,all_rows,"outer")
        predictions={v:np.full(len(rows),np.nan) for v in requested}
    else:
        splits=[(all_rows,np.array([],dtype=int))]
    for fold,(train,val) in enumerate(splits,1):
        shared_x,params=shared(rows,train,val,response,common,short,design)
        print("fold",fold,"A03 features ready",round(time.monotonic()-t,2),flush=True)
        for version in requested:
            raw=[dict(a) for a in shared_x]
            static=dict(params)
            if version=="A05":
                for i,row in enumerate(rows):
                    raw[i].update(sec.competition(row,params["sites"]))
            if version=="A06":
                coef=estimate_long(rows,train,response,long_matrix)
                static["long_coef"]=coef
                extra=crossfit_long(rows,train,response,long_matrix,observed)
                for i in train:
                    raw[i].update(extra[i])
                for i in val:
                    raw[i].update(sec.long_effect(rows[i],observed[i],coef))
            names=list(raw[0])
            X=base.make_matrix(raw,names)
            if version=="A04":
                ensemble=fit_continuous(X[train],y[train],response[train])
            else:
                ensemble=base.grow(X[train],y[train])
            if args.validate:
                held=X[val]
                preds=[est.predict(held) if version=="A04" else est.predict_proba(held)[:,1]
                       for group in ensemble for est in group.estimators_]
                predictions[version][val]=np.mean(preds,axis=0)
            else:
                trees=export_continuous(ensemble) if version=="A04" else base.export_forest(ensemble)
                model=dict(version=version,names=names,trees=trees,**static)
                base.save(model,args.out/(version+".json.gz"))
            print(version,"features",len(names),"elapsed",round(time.monotonic()-t,2),flush=True)
    if args.validate:
        assert all(np.isfinite(v).all() for v in predictions.values())
        result={v:float(average_precision_score(y,s)) for v,s in predictions.items()}
        (args.out/"fit_ap.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
        print("Grouped FIT OOF AP",result,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(allow_abbrev=False,description=__doc__)
    parser.add_argument("--fit",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--versions",nargs="+",choices=VERSIONS,default=VERSIONS)
    parser.add_argument("--validate",action="store_true")
    with threadpool_limits(limits=1,user_api="blas"):
        run(parser.parse_args())
