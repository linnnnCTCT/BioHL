"""A28–A30. Rebuild FIT-only controls and freeze three final direct-layer comparisons."""
import a21_fit as old
import history
import group
import predict
import features as f
import a25_score
import components as comp
import reference as ref
import foundation as base
from collections import defaultdict
from hashlib import sha256
import argparse
import gzip
import json
import math
from pathlib import Path
import numpy as np
from sklearn.ensemble import ExtraTreesRegressor
from threadpoolctl import threadpool_limits

VERSIONS=("A28","A29","A30")
A25_HASH="9aa407caa4726b0b9e3e9348b87d6327ab9219ac1b0e7635d61e946497251f65"
A26_HASH="94c8cdf691a7824317939b87fc393774eaf9f1aa084a191168f8fe092e3806f2"
A21_HASH="61de61e1aa9cce41254e7f6e8fee9b9c1e5f076ef0f373323bfb7968e023e60f"
A22_HASH="64a02a717f38a760538e5d24ec6005132a7d2eb205eb08e4f80a78a64ad6aedd"


def digest(model):
    data=json.dumps(model,sort_keys=True,separators=(",",":"),allow_nan=False).encode("ascii")
    return sha256(gzip.compress(data,compresslevel=6,mtime=0)).hexdigest()


def totals(rows,indices,values,stratum):
    cells=defaultdict(list)
    for i in indices:
        cells[stratum(rows[i])].append(values[i])
    return {key:(len(vals),math.fsum(vals)) for key,vals in cells.items()}


def pooled(rows,indices,refs,values,stratum,strength,units,parent=None):
    """Expected burden always excludes all training records of the focal reference."""
    members=defaultdict(list)
    for i in indices:
        members[rows[i][0]].append(i)
    global_cells=totals(rows,indices,values,stratum)
    total=math.fsum(values[i] for i in indices)
    mu=total/len(indices)
    result=[]
    for j,(wt,_,_) in enumerate(refs):
        ids=members[wt]
        background=1. if parent is None else parent[j]
        if not ids:
            result.append(background)
            continue
        observed=math.fsum(values[i] for i in ids)
        mu_excluded=(total-observed)/(len(indices)-len(ids))
        local_cells=totals(rows,ids,values,stratum)
        expected=[]
        for key in sorted(local_cells):
            n,z=local_cells[key]
            N,Z=global_cells[key]
            expected.append(n*(Z-z+strength*mu_excluded)/(N-n+strength))
        result.append((observed+units*mu*background)/(math.fsum(expected)+units*mu))
    return result


def design(rows,y,response,train_idx,continuous):
    other=[int(i) for i in train_idx if not f.direct(rows[i])]
    refs=base.by_reference(rows,other)
    profiles=[group.profile(*args) for args in refs]
    names=sorted(profiles[0])
    matrix=base.make_matrix(profiles,names)
    assert np.isfinite(matrix).all() and len(names)==46
    binary=pooled(rows,other,refs,y,old.stratum,40.,8.)
    targets={"A21":binary}
    if continuous:
        soft={i:float(min(1.,max(0.,(response[i]-.05)/.45))) for i in other}
        targets["A22"]=pooled(rows,other,refs,soft,old.stratum,40.,8.)
    return profiles,names,matrix,targets


def normalize(raw):
    target=np.array(raw)/(math.fsum(raw)/len(raw))
    assert min(target)>0 and abs(np.mean(target)-1)<1e-14
    return target


def fit_layer(key,profiles,names,matrix,target):
    # The two historical controls are fitted on one normalized target each.
    # For A30 only, the binary and continuous targets share tree splits.
    joint=key=="A30"
    if joint:
        center=target.mean(axis=0)
        scale=target.std(axis=0,ddof=0)
        if not np.all(scale>0):
            raise ValueError("both historical targets must have variation")
        target=(target-center)/scale
    forest=ExtraTreesRegressor(n_estimators=256,criterion="squared_error",
                               max_depth=6,min_samples_leaf=12,max_features=.55,
                               bootstrap=False,random_state=3319,n_jobs=1)
    forest.fit(matrix,target)
    # export_continuous emits the zeroth output of each leaf only.
    trees=comp.export_continuous([forest])
    expected=forest.predict(matrix)
    if joint:
        expected=expected[:,0]*scale[0]+center[0]
        for tree in trees:
            for j,node in enumerate(tree):
                if not isinstance(node,list):
                    tree[j]=float(node*scale[0]+center[0])
    layer=dict(version=key,names=names,trees=trees)
    manual=np.array([group.a11_score.forest_mean(x,layer) for x in profiles])
    assert np.max(np.abs(manual-expected))<1e-12
    return layer


def estimate(rows,y,response,train_idx,versions,diagnostic=False):
    continuous=diagnostic or "A30" in versions
    profiles,names,matrix,targets=design(rows,y,response,train_idx,continuous)
    args=(profiles,names,matrix)
    binary=normalize(targets["A21"])
    shared=fit_layer("A21",*args,binary)
    models={"A25":dict(version="A25",shared=shared,direct="shared")}
    if continuous:
        soft=normalize(targets["A22"])
        direct=fit_layer("A22",*args,soft)
        models["A26"]=dict(version="A26",shared=shared,direct=direct)
    for v in versions:
        direct="shared"
        if v=="A30":
            direct=fit_layer(v,*args,np.column_stack((binary,soft)))
        models[v]=dict(version=v,shared=shared,direct=direct)
    return models


def evaluate(rows,y,response,versions,control,out):
    ids=np.arange(len(rows))
    direct=np.array([f.direct(r) for r in rows])
    folds=np.zeros(len(rows),dtype=int)
    preds={"A11":control,**{v:np.full(len(rows),np.nan) for v in ("A21","A25","A26",*versions)}}
    for k,(tr,va) in enumerate(base.divide(rows,ids,"outer"),1):
        folds[va]=k
        _,baseline=next(old.estimate(rows,y,response,tr,["A21"]))
        preds["A21"][va]=[group.apply(rows[i],float(control[i]),baseline) for i in va]
        models=estimate(rows,y,response,tr,versions,diagnostic=True)
        for v,param in models.items():
            assert param["shared"]==baseline
            mapper=a25_score.adjust if v in ("A25","A26") else predict.adjust
            preds[v][va]=[mapper(rows[i],float(control[i]),param) for i in va]
            groups=defaultdict(list)
            for i in va:
                if direct[i]:
                    groups[rows[i][0]].append(i)
            for members in groups.values():
                order=sorted(members,key=lambda j:control[j])
                before=np.diff(control[order])
                after=np.diff(preds[v][order])
                assert np.array_equal(np.sign(before),np.sign(after))
        print("evaluated grouped FIT fold",k,flush=True)
    assert np.all(folds>0)
    stats={}
    masks=dict(all=np.ones(len(rows),dtype=bool),direct=direct,other=~direct)
    for v,s in preds.items():
        assert np.isfinite(s).all()
        if v!="A11":
            assert np.array_equal(s[~direct],preds["A25"][~direct])
        m={name:ref.conditional_ap(y,s,mask) for name,mask in masks.items()}
        m["folds"]=[ref.conditional_ap(y,s,folds==k) for k in range(1,6)]
        if v in versions:
            m["difference_to_A25"]=m["all"]-stats["A25"]["all"]
            m["folds_above_A25"]=sum(a>b for a,b in zip(m["folds"],stats["A25"]["folds"]))
            if v=="A30":
                m["difference_to_A26"]=m["all"]-stats["A26"]["all"]
        stats[v]=m
    expected={"A11":0.4179268815849184,"A21":0.41991754800464676,
              "A25":0.42201044762120576,"A26":0.4226382637769643}
    for v,want in expected.items():
        if abs(stats[v]["all"]-want)>=1e-13:
            raise ValueError("failed to reproduce grouped FIT "+v)
    result=dict(fit_only=stats,group_sizes={k:int(mask.sum()) for k,mask in masks.items()},
                other_scores_equal_A25=True,within_multiplier_order=True,A21_fold_forests_matched=True)
    out.mkdir(exist_ok=True,parents=True)
    (out/"diagnostics.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(result)


def run(args):
    if sha256(Path(__file__).with_name("A11.json.gz").read_bytes()).hexdigest()!=old.A11_HASH:
        raise ValueError("frozen A11 checksum mismatch")
    rows,y,response=base.load_fit(args.fit)
    if args.validate:
        control=history.out_of_fold(rows,y,response)
        evaluate(rows,y,response,args.versions,control,args.out)
        return
    args.out.mkdir(parents=True,exist_ok=True)
    models=estimate(rows,y,response,np.arange(len(rows)),args.versions)
    if digest(models["A25"])!=A25_HASH or digest(models["A25"]["shared"])!=A21_HASH:
        raise RuntimeError("failed to reproduce A25")
    if "A26" in models and (digest(models["A26"])!=A26_HASH or digest(models["A26"]["direct"])!=A22_HASH):
        raise RuntimeError("failed to reproduce A26")
    for v in args.versions:
        path=args.out/(v+".json.gz")
        base.save(models[v],path)
        print(v,sha256(path.read_bytes()).hexdigest(),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(allow_abbrev=False,description=__doc__)
    parser.add_argument("--fit",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--versions",nargs="+",choices=VERSIONS,default=VERSIONS)
    parser.add_argument("--validate",action="store_true")
    with threadpool_limits(limits=1,user_api="blas"):
        run(parser.parse_args())
