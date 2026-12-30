"""A07 to A09. Offline FIT-only fixed two-factor comparisons on the A05 background."""
import components as comp  # In turn, foundation pins BLAS threads before imports.
import foundation as base
import features as f
import second as sec
import argparse
import json
import time
from pathlib import Path
import numpy as np
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits

VERSIONS = ("A07","A08","A09")
LONG = ("A08","A09")
SOFT = ("A07","A09")


def build_common(rows,train,val,response,common,short,design,long_inputs):
    raw,static = comp.shared(rows,train,val,response,common,short,design)
    for i,row in enumerate(rows):
        raw[i].update(sec.competition(row,static["sites"]))
    short_names=list(raw[0])
    assert len(short_names)==130
    matrices={False:(short_names,base.make_matrix(raw,short_names),static)}
    if long_inputs is not None:
        observed,matrix=long_inputs
        coef=comp.estimate_long(rows,train,response,matrix)
        cross=comp.crossfit_long(rows,train,response,matrix,observed)
        for i in train:
            raw[i].update(cross[i])
        for i in val:
            raw[i].update(sec.long_effect(rows[i],observed[i],coef))
        long_names=list(raw[0])
        assert len(long_names)==138 and long_names[:130]==short_names
        matrices[True]=(long_names,base.make_matrix(raw,long_names),dict(static,long_coef=coef))
    return matrices


def conditional_ap(y,scores,mask):
    if len(np.unique(y[mask]))!=2:
        return None
    return float(average_precision_score(y[mask],scores[mask]))


def diagnostics(rows,y,predictions,folds):
    direct=np.array([f.direct(r) for r in rows])
    subgroups={"all":np.ones(len(rows),dtype=bool),"direct":direct,"other":~direct}
    result={}
    for v,scores in predictions.items():
        assert np.isfinite(scores).all()
        result[v]={k:conditional_ap(y,scores,mask) for k,mask in subgroups.items()}
        result[v]["folds"]=[conditional_ap(y,scores,folds==j) for j in range(1,6)]
    for v,m in result.items():
        m["difference_to_A05"]=m["all"]-result["A05"]["all"]
        m["folds_above_A05"]=sum(a>b for a,b in zip(m["folds"],result["A05"]["folds"])
                                 if a is not None and b is not None)
    out={"fit_only":result,
         "group_sizes":{k:int(mask.sum()) for k,mask in subgroups.items()}}
    if set(VERSIONS)<=set(result):
        ap={v:m["all"] for v,m in result.items()}
        out["interaction_on_AP_scale"]=(ap["A09"]-ap["A07"])-(ap["A08"]-ap["A05"])
        out["joint_minus_best_ablation"]=ap["A09"]-max(ap["A05"],ap["A07"],ap["A08"])
    return out


def run(args):
    t=time.monotonic()
    rows,y,response=base.load_fit(args.fit)
    args.out.mkdir(parents=True,exist_ok=True)
    all_rows=np.arange(len(rows))
    requested=tuple(args.versions)
    common=[f.baseline(r) for r in rows]
    short=[f.affected(r) for r in rows]
    design=base.design(short)
    long_inputs=None
    if any(v in LONG for v in requested):
        observed=[sec.terms(r) for r in rows]
        long_inputs=(observed,comp.sparse_design(observed))
    if args.validate:
        splits=base.divide(rows,all_rows,"outer")
        requested=("A05",)+requested
        predictions={v:np.full(len(rows),np.nan) for v in requested}
        folds=np.zeros(len(rows),dtype=int)
    else:
        splits=[(all_rows,np.array([],dtype=int))]
    print("FIT observations",len(rows),"groups",len(set(r[0] for r in rows)),flush=True)
    for fold,(train,val) in enumerate(splits,1):
        matrices=build_common(rows,train,val,response,common,short,design,long_inputs)
        print("fold",fold,"features ready",round(time.monotonic()-t,1),flush=True)
        if args.validate:
            folds[val]=fold
        for v in requested:
            names,X,params=matrices[v in LONG]
            if v in SOFT:
                estimators=comp.fit_continuous(X[train],y[train],response[train])
            else:
                estimators=base.grow(X[train],y[train])
            if args.validate:
                held=X[val]
                pred=[e.predict(held) if v in SOFT else e.predict_proba(held)[:,1]
                      for family in estimators for e in family.estimators_]
                predictions[v][val]=np.mean(pred,axis=0)
            else:
                trees=comp.export_continuous(estimators) if v in SOFT else base.export_forest(estimators)
                base.save(dict(version=v,names=names,trees=trees,**params),args.out/(v+".json.gz"))
            print(v,"features",len(names),"elapsed",round(time.monotonic()-t,1),flush=True)
    if args.validate:
        assert folds.min()==1
        stats=diagnostics(rows,y,predictions,folds)
        (args.out/"diagnostics.json").write_text(json.dumps(stats,indent=2)+"\n",encoding="utf-8")
        print("grouped FIT diagnostics",stats,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(allow_abbrev=False,description=__doc__)
    parser.add_argument("--fit",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--versions",nargs="+",choices=VERSIONS,default=VERSIONS)
    parser.add_argument("--validate",action="store_true")
    with threadpool_limits(limits=1,user_api="blas"):
        run(parser.parse_args())
