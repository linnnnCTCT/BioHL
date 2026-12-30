"""Aggregate numeric metrics only. No model, no data I/O."""
import numpy as np
from sklearn.metrics import average_precision_score,precision_recall_curve,auc
def summarize(y,score,chrom):
    y,score,chrom=map(np.asarray,(y,score,chrom))
    if y.ndim!=1 or y.shape!=score.shape or y.shape!=chrom.shape or set(y)!={0,1}:
        raise ValueError('Expected matching vectors, both classes overall')
    if not np.isfinite(score).all():raise ValueError('No imputation or row deletion')
    def pair(mask):
        p,r,_=precision_recall_curve(y[mask],score[mask],pos_label=1,drop_intermediate=False)
        return np.array([average_precision_score(y[mask],score[mask],pos_label=1),auc(r,p)])
    pooled=pair(slice(None))
    folds=[]; weights=[]
    for c in np.unique(chrom):
        m=chrom==c
        if not y[m].any():continue
        folds.append(pair(m));weights.append(m.sum())
    macro=np.mean(folds,axis=0)
    weighted=np.average(folds,axis=0,weights=weights)
    return dict(n=len(y),defined=len(folds),total=len(np.unique(chrom)),
                pooled_ap=float(pooled[0]),macro_ap=float(macro[0]),weighted_ap=float(weighted[0]),
                pooled_trap=float(pooled[1]),macro_trap=float(macro[1]),weighted_trap=float(weighted[1]))
if __name__=='__main__':
    # Non-biological fixtures only. Deliberately contains ties and a group with no positive.
    import math
    q=summarize([0,0,1,1],[.1,.4,.35,.8],[1,1,2,2])
    assert math.isclose(q['pooled_ap'],5/6) and math.isclose(q['pooled_trap'],19/24)
    assert q['macro_ap']==q['weighted_ap']==1 and q['defined']==1 and q['total']==2
    q=summarize([1,0,1,0,0],[.5,.5,.5,.5,.5],[0,0,1,1,1])
    assert math.isclose(q['pooled_ap'],.4) and math.isclose(q['pooled_trap'],.7)
    assert math.isclose(q['macro_ap'],5/12) and math.isclose(q['weighted_ap'],.4)
    try: summarize([1,0],[1,np.nan],[0,1])
    except ValueError: pass
    else: raise AssertionError('invalid score not caught')
    print('Numeric fixture tests passed')
