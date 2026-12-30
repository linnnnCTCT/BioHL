"""A19–A21. Equal-reference FIT-only regression with a fixed A11 background."""
import history
import foundation as base
import components as comp
import reference as ref
import features as f
import group
import prior
from collections import Counter,defaultdict
from hashlib import sha256
import math
import json
import argparse
from pathlib import Path
import numpy as np
from sklearn.ensemble import ExtraTreesRegressor
from threadpoolctl import threadpool_limits


VERSIONS=("A19","A20","A21")
A11_HASH="dfba5f3f3a271709a4dffe54332f7e20f0b4a701214c6d98a60cdbebb5f50653"


def stratum(row):
    wt,obs,p,left,right=row
    return (f.region(row), min(abs(p-left),abs(p-right))<=12,
            prior.base(wt,p) in prior.PURINE, prior.base(obs,p) in prior.PURINE)


def adjustment(rows,y,indices,members):
    """Composition adjustment inside a training split, omitting the entire focal reference."""
    cell={i:stratum(rows[i]) for i in indices}
    ns=Counter(cell.values())
    pos=Counter(cell[i] for i in indices if y[i])
    total=sum(pos.values())
    expected={}
    for wt,idx in members.items():
        n=Counter(cell[i] for i in idx)
        z=Counter(cell[i] for i in idx if y[i])
        mu=(total-sum(z.values()))/(len(indices)-len(idx))
        expected[wt]=math.fsum(n[k]*(pos[k]-z[k]+40.*mu)/(ns[k]-n[k]+40.)
                               for k in sorted(n))
    return expected


def design(rows,y,response,train_idx,versions):
    tr=[int(i) for i in train_idx if not f.direct(rows[i])]
    refs=base.by_reference(rows,tr)
    members=defaultdict(list)
    for i in tr:
        members[rows[i][0]].append(i)
    profiles=[group.profile(*args) for args in refs]
    names=sorted(profiles[0])
    matrix=base.make_matrix(profiles,names)
    assert np.isfinite(matrix).all() and len(matrix)==len(members)
    targets={}
    for v in versions:
        values=(np.clip((response[tr]-.05)/.45,0.,1.) if v=="A20" else y[tr])
        by_row=dict(zip(tr,map(float,values),strict=True))
        mu=math.fsum(by_row.values())/len(tr)
        expected=adjustment(rows,y,tr,members) if v=="A21" else None
        ratio=[]
        for wt,_,_ in refs:
            indices=members[wt]
            burden=math.fsum(by_row[i] for i in indices)
            numerator=burden+8.*mu
            denominator=(expected[wt]+8.*mu if v=="A21" else (len(indices)+8)*mu)
            ratio.append(numerator/denominator)
        targets[v]=np.array(ratio)/(math.fsum(ratio)/len(ratio))
        assert min(targets[v])>0 and abs(targets[v].mean()-1)<1e-14
    return profiles,names,matrix,targets


def estimate(rows,y,response,train_idx,versions):
    profiles,names,matrix,targets=design(rows,y,response,train_idx,versions)
    for v,target in targets.items():
        forest=ExtraTreesRegressor(n_estimators=256,criterion="squared_error",
                                   max_depth=6,min_samples_leaf=12,max_features=.55,
                                   bootstrap=False,random_state=3319,n_jobs=1)
        forest.fit(matrix,target)
        model=dict(version=v,names=names,trees=comp.export_continuous([forest]))
        actual=np.array([group.a11_score.forest_mean(x,model) for x in profiles])
        assert np.max(np.abs(actual-forest.predict(matrix)))<1e-12
        yield v,model


def evaluate(rows,y,response,versions,control,out):
    ids=np.arange(len(rows))
    direct=np.array([f.direct(r) for r in rows])
    folds=np.zeros(len(rows),dtype=int)
    preds={"A11":control,**{v:np.full(len(rows),np.nan) for v in versions}}
    for k,(tr,va) in enumerate(base.divide(rows,ids,"outer"),1):
        folds[va]=k
        grp=defaultdict(list)
        for i in va:
            if not direct[i]:
                grp[rows[i][0]].append(i)
        for v,param in estimate(rows,y,response,tr,versions):
            preds[v][va]=[group.apply(rows[i],float(control[i]),param) for i in va]
            for members in grp.values():
                order=sorted(members,key=lambda j:control[j])
                before=np.diff(control[order])
                after=np.diff(preds[v][order])
                assert np.array_equal(np.sign(before),np.sign(after))
        print("evaluated grouped FIT fold",k,flush=True)
    assert np.all(folds>0)
    stats={}
    masks=dict(all=np.ones(len(rows),dtype=bool),direct=direct,other=~direct)
    for v,s in preds.items():
        assert np.isfinite(s).all() and np.array_equal(s[direct],control[direct])
        m={name:ref.conditional_ap(y,s,mask) for name,mask in masks.items()}
        m["folds"]=[ref.conditional_ap(y,s,folds==k) for k in range(1,6)]
        if v!="A11":
            m["difference_to_A11"]=m["all"]-stats["A11"]["all"]
            m["folds_above_A11"]=sum(a>b for a,b in zip(m["folds"],stats["A11"]["folds"]))
        stats[v]=m
    assert abs(stats["A11"]["all"]-0.4179268815849184)<1e-13
    result=dict(fit_only=stats,group_sizes={k:int(mask.sum()) for k,mask in masks.items()},
                direct_scores_equal=True,within_reference_order=True)
    out.mkdir(exist_ok=True,parents=True)
    (out/"diagnostics.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(result)


def run(args):
    if sha256(Path(__file__).with_name("A11.json.gz").read_bytes()).hexdigest()!=A11_HASH:
        raise ValueError("frozen A11 checksum mismatch")
    rows,y,response=base.load_fit(args.fit)
    if args.validate:
        control=history.out_of_fold(rows,y,response)
        evaluate(rows,y,response,args.versions,control,args.out)
        return
    args.out.mkdir(parents=True,exist_ok=True)
    for v,model in estimate(rows,y,response,np.arange(len(rows)),args.versions):
        base.save(model,args.out/(v+".json.gz"))
        print(v,len(model["trees"]),"trees",len(model["names"]),"features",flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(allow_abbrev=False,description=__doc__)
    parser.add_argument("--fit",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--versions",nargs="+",choices=VERSIONS,default=VERSIONS)
    parser.add_argument("--validate",action="store_true")
    with threadpool_limits(limits=1,user_api="blas"):
        run(parser.parse_args())
