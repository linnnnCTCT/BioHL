"""Exactly reproduce the original A11 grouped FIT control without using in-fold scores."""
import incumbent as old
import components as comp
import foundation as base
import features as f
import contextual
import reference as ref
import second as sec
import numpy as np
import time


def out_of_fold(rows,y,response):
    start=time.monotonic()
    ids=np.arange(len(rows))
    direct=np.array([f.direct(r) for r in rows])
    common=[f.baseline(r) for r in rows]
    short=[f.affected(r) for r in rows]
    design=base.design(short)
    terms=[sec.terms(r) for r in rows]
    long_inputs=terms,comp.sparse_design(terms)
    ctx=[contextual.context(r) for r in rows]
    local=base.make_matrix(ctx,list(ctx[0]))
    pred=np.full(len(rows),np.nan)
    for fold,(tr,va) in enumerate(base.divide(rows,ids,"outer"),1):
        idx=tr[~direct[tr]]
        held=va[~direct[va]]
        _,X,_=ref.build_common(rows,tr,va,response,common,short,design,long_inputs)[True]
        print("A11 features ready",fold,round(time.monotonic()-start,2),flush=True)
        forest=comp.fit_continuous(X[tr],y[tr],response[tr])
        pred[va]=np.mean([e.predict(X[va]) for family in forest for e in family.estimators_],axis=0)
        Z=np.column_stack((X,local))
        special=old.local_forest(Z[idx],old.adjusted_target(rows,idx,y,response,False))
        pred[held]=.5*(pred[held]+special.predict(Z[held]))
        print("A11 fold completed",fold,round(time.monotonic()-start,2),flush=True)
    score=ref.conditional_ap(y,pred,np.ones(len(rows),dtype=bool))
    if not np.isfinite(pred).all() or abs(score-0.4179268815849184)>1e-13:
        raise RuntimeError("failed to reproduce A11 grouped FIT control")
    return pred
