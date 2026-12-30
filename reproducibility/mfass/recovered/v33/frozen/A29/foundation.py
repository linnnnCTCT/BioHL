"""Offline reproducible FIT-only training and grouped diagnostics for V33 A."""
import os
for variable in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[variable]="1"

import argparse
from collections import defaultdict
import csv
import gzip
from hashlib import sha256
import json
from pathlib import Path
import time

import numpy as np
from sklearn.ensemble import ExtraTreesClassifier, RandomForestClassifier
from sklearn.metrics import average_precision_score
from threadpoolctl import threadpool_limits

import features as f
import prior

FIT_SHA256 = "f98b7bdf49b32fe924a3a9521714eee8e7aa6775bc6801104c6105bc915599f2"
VERSIONS = ("A01","A02","A03")


def load_fit(path):
    if sha256(path.read_bytes()).hexdigest() != FIT_SHA256:
        raise ValueError("expected original authorized FIT-labeled.tsv")
    data = []
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for r in csv.DictReader(stream,delimiter="\t"):
            row = f.checked(r["wt"],r["obs"],int(r["pos"]),int(r["left"]),int(r["right"]))
            y,delta = int(r["sdv"]),float(r["delta"])
            assert y==int(delta<=-0.50)
            data.append((row,y,-delta))
    # Stable training order without using random row identifiers.
    data.sort(key=lambda x:x[0])
    return tuple(x[0] for x in data), np.array([x[1] for x in data]), np.array([x[2] for x in data])


def divide(rows,idx,salt):
    """Split whole reference groups deterministically without labels."""
    refs = {rows[i][0] for i in idx}
    order=sorted(refs,key=lambda w:(sha256((salt+w).encode("ascii")).digest(),w))
    part={w:j%5 for j,w in enumerate(order)}
    fold = np.array([part[rows[i][0]] for i in idx])
    for j in range(5):
        train, val = idx[fold!=j],idx[fold==j]
        assert {rows[i][0] for i in train}.isdisjoint(rows[i][0] for i in val)
        yield train,val


def by_reference(rows,train):
    unique={}
    for i in train:
        w,_,_,l,r=rows[i]
        if w in unique and unique[w]!=(l,r):
            raise ValueError("reference boundary mismatch")
        unique[w]=(l,r)
    return [(w,*lr) for w,lr in sorted(unique.items())]


def estimate_sites(unique):
    result={}
    bg=np.full(4,1.0)
    for w,_,_ in unique:
        for i in range(len(w)):
            bg[prior.base(w,i)]+=1
    bg/=bg.sum()
    for side,offsets in f.SIDE_OFFSETS.items():
        data=np.array([[prior.base(w,(l if side=="acceptor" else r)+t) for t in offsets]
                       for w,l,r in unique],dtype=int)
        assert data.max()<4
        size=len(unique)
        marginal=[]
        probs=[]
        for col in data.T:
            prob=(np.bincount(col,minlength=4)+4*bg)/(size+4)
            probs.append(prob)
            marginal.append(list(np.log2(prob/bg))+[0.])
        pair_values=[]
        # Shrink each two-position table toward its marginal product.
        for j in range(len(offsets)):
            for k in range(j+1,len(offsets)):
                ref=np.outer(probs[j],probs[k])
                counts=np.bincount(data[:,j]*4+data[:,k],minlength=16).reshape(4,4)
                adjustment=np.zeros((5,5))
                adjustment[:4,:4]=np.log2((counts+60*ref)/((size+60)*ref))*2/(len(offsets)-1)
                pair_values.append([j,k,adjustment.flatten().tolist()])
        result[side]={"marginal":marginal,"pairs":pair_values}
    return result


def estimate_enrichment(unique):
    result={}
    for n in range(3,7):
        counts=np.full((2,4**n),4.,dtype=float)
        for w,l,r in unique:
            for side,a,b in ((0,l,r),(1,0,l),(1,r,len(w))):
                for j in range(a,b-n+1):
                    idx=f.word_index(w,j,n)
                    if idx is not None:
                        counts[side,idx]+=1
        freq=counts/counts.sum(axis=1,keepdims=True)
        result[str(n)]=np.log2(freq[0]/freq[1]).tolist()
    return result


def design(terms):
    design_matrix=np.zeros((len(terms),f.NWORDS))
    for i,local in enumerate(terms):
        for n,before,after in local:
            if n<=4:
                design_matrix[i,f.WORD_START[n]+after]+=1.
                design_matrix[i,f.WORD_START[n]+before]-=1.
    return design_matrix


def estimate_ridge(rows,idx,negative_delta,matrix):
    groups=defaultdict(list)
    for i in idx:
        if not f.direct(rows[i]):
            groups[(f.region(rows[i]),rows[i][0])].append(i)
    out={}
    for region in ("up","exon","down"):
        blocks=[]
        for (area,_),positions in groups.items():
            if area==region and len(positions)>1:
                raw=np.column_stack((matrix[positions],negative_delta[positions]))
                blocks.append(raw - raw.mean(axis=0,keepdims=True))
        z=np.vstack(blocks)
        X,y=z[:,:-1],z[:,-1]
        coef=np.linalg.solve(X.T@X + np.eye(f.NWORDS)*20.,X.T@y)
        out[region]=coef.tolist()
    return out


def crossfit_ridge(rows,train,negative_delta,matrix,terms,enrichment):
    """The auxiliary target sent to each tree-training row excludes its reference."""
    result={}
    for sub,held in divide(rows,train,"lexical"):
        ridge=estimate_ridge(rows,sub,negative_delta,matrix)
        for i in held:
            result[i]=f.lexical_features(rows[i],terms[i],ridge,enrichment)
    assert set(result)==set(train)
    return result


def grow(X, y):
    common=dict(n_estimators=192,criterion="gini",max_depth=12,n_jobs=3)
    forest=RandomForestClassifier(random_state=3301,min_samples_leaf=8,max_features=.55,
                                  bootstrap=True,**common)
    extra=ExtraTreesClassifier(random_state=3302,min_samples_leaf=12,max_features=.75,
                               bootstrap=False,**common)
    return [forest.fit(X,y),extra.fit(X,y)]


def export_forest(ensemble):
    """Plain numeric nodes: an interior split or the fraction positive in its leaf."""
    trees=[]
    for group in ensemble:
        for est in group.estimators_:
            t=est.tree_
            nodes=[]
            for j in range(t.node_count):
                if t.children_left[j]<0:
                    probs=t.value[j,0]
                    nodes.append(float(probs[1]/probs.sum()))
                else:
                    nodes.append([int(t.feature[j]),float(t.threshold[j]),
                                  int(t.children_left[j]),int(t.children_right[j])])
            trees.append(nodes)
    return trees


def save(model, target):
    """Store numeric tables only. No sample-level arrays, training rows or IDs."""
    payload=json.dumps(model,sort_keys=True,separators=(",",":"),allow_nan=False).encode("ascii")
    target.write_bytes(gzip.compress(payload,compresslevel=6,mtime=0))


def make_matrix(x,names):
    return np.asarray([[a[k] for k in names] for a in x],dtype=np.float32)


def run(args):
    t=time.monotonic()
    rows,y,negative_delta=load_fit(args.fit)
    print("FIT loaded",len(rows),"groups",len(set(r[0] for r in rows)),flush=True)
    requested=tuple(args.versions)
    need_sites=any(c!="A01" for c in requested)
    need_terms="A03" in requested
    base=[f.baseline(row) for row in rows]
    terms=[f.affected(row) for row in rows] if need_terms else []
    matrix=design(terms) if need_terms else None
    each=np.arange(len(rows))
    args.out.mkdir(exist_ok=True,parents=True)
    if args.validate:
        splits=divide(rows,each,"outer")
        preds={v:np.full(len(rows),np.nan) for v in requested}
    else:
        splits=[(each,np.array([],dtype=int))]
    for fold,(train,val) in enumerate(splits,1):
        print("processing",fold,"elapsed",round(time.monotonic()-t,2),flush=True)
        raw=[dict(x) for x in base]
        fit_parameters={}
        for v in VERSIONS:
            if v=="A02" and need_sites:
                unique=by_reference(rows,train)
                tables=estimate_sites(unique)
                fit_parameters["sites"]=tables
                for i,row in enumerate(rows):
                    raw[i].update(f.mechanism_features(row,tables))
            if v=="A03" and need_terms:
                enrichment=estimate_enrichment(unique)
                ridge=estimate_ridge(rows,train,negative_delta,matrix)
                fit_parameters.update(ridge=ridge,enrichment=enrichment)
                cross=crossfit_ridge(rows,train,negative_delta,matrix,terms,enrichment)
                for i in train:
                    raw[i].update(cross[i])
                for i in val:
                    raw[i].update(f.lexical_features(rows[i],terms[i],ridge,enrichment))
            if v not in requested:
                continue
            names=list(raw[0].keys())
            X=make_matrix(raw,names)
            ensemble=grow(X[train],y[train])
            if args.validate:
                # Deterministic summation in estimator order.
                preds[v][val]=np.mean([est.predict_proba(X[val])[:,1] for group in ensemble
                                      for est in group.estimators_],axis=0)
            else:
                model=dict(version=v,names=names,trees=export_forest(ensemble),**fit_parameters)
                save(model,args.out/(v+".json.gz"))
            print(v,"dimension",len(names),"elapsed",round(time.monotonic()-t,2),flush=True)
    if args.validate:
        scores={"P00":np.array([round(b["P00"],8) for b in base]),**preds}
        assert all(np.isfinite(s).all() for s in scores.values())
        result={v:float(average_precision_score(y,s)) for v,s in scores.items()}
        print("FIT only, grouped out-of-fold average precision",result)
        (args.out/"fit_ap.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    parser=argparse.ArgumentParser(allow_abbrev=False,description=__doc__)
    parser.add_argument("--fit",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--versions",nargs="+",choices=VERSIONS,default=VERSIONS)
    parser.add_argument("--validate",action="store_true")
    with threadpool_limits(limits=1,user_api="blas"):
        run(parser.parse_args())
