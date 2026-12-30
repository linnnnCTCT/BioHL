"""Scalar-only evaluation. All comparisons are against measured 1M7 values without clipping."""
from collections import defaultdict,Counter
from itertools import combinations
from statistics import fmean
import json,math
import numpy as np
from scipy.stats import rankdata
from custody import P,O,h,put,dump
from split_gate import blocks,rank
def load_rows(split):
    assert split in ('train','dev','test')
    manifest=json.loads((O/'allocation.json').read_bytes())
    raw=(P/'membership.json').read_bytes()
    assert h(raw)==manifest['membership_sha256']
    ids=json.loads(raw)[split]
    body=(P/(split+'_measurements.json')).read_bytes()
    assert h(body)==json.loads((O/'data_commitments.json').read_bytes())[split]['records']
    a={x['k']:x for x in json.loads(body) if x['split']==split}
    items=[a[k] for k in ids]
    assert len(items)==manifest['flow'][split]['constructs']
    return items
def panel():
    audit=json.loads((O/'allocation.json').read_bytes())
    raw=(P/'panel_map.json').read_bytes()
    assert h(raw)==audit['panel_map_sha256']
    return json.loads(raw)
def project(x):
    return (blocks(x['r']),x['r'],x['i'],x['shape'])
def pair_entries(rows,small=False):
    bykey={x['k']:x for x in rows}
    if small:
        for entry in panel():
            a,b=[bykey[k] for k in entry['keys']]
            assert project(a)==project(b) and a['pos']==b['pos']
            for pos in entry['pos']:
                assert a['seq'][pos]==b['seq'][pos] and pos in a['pos']
                yield a,b,a['pos'].index(pos)
    else:
        groups=defaultdict(list)
        for x in rows:groups[project(x)].append(x)
        for key,g in groups.items():
            for a,b in combinations(g,2):
                assert a['pos']==b['pos']
                for j,pos in enumerate(a['pos']):
                    if a['seq'][pos]==b['seq'][pos]:yield a,b,j
def observable_indices(rows,small):
    if not small: return {x['k']:list(range(len(x['pos']))) for x in rows}
    r={x['k']:x for x in rows}
    return {k:[r[k]['pos'].index(z) for z in v['pos']] for v in panel() for k in v['keys']}
def require_numbers(vals,n,strict=True):
    if not isinstance(vals,(tuple,list)) or len(vals)!=n:raise ValueError('length')
    if not all(type(z) in (int,float) and math.isfinite(z) and (not strict or abs(z)<=10) for z in vals):raise ValueError('non-finite or outside limits')
def corr(y,p):
    y,p=np.asarray(y,float),np.asarray(p,float)
    a,b=y-y.mean(),p-p.mean()
    den=np.linalg.norm(a)*np.linalg.norm(b)
    return float(a@b/den) if den>1.e-12 else 0.
def aggregate(rows,pred,small=False):
    indices=observable_indices(rows,small)
    vals=[];w=[];flags=0;by_construct=defaultdict(list)
    for x in rows:
        k=x['k']
        if k not in indices:continue
        y=[x['y'][j] for j in indices[k]]; p=[pred[k][j] for j in indices[k]]
        require_numbers(p,len(y),False)
        vals.extend(y);w.extend(p)
        if max(y)==min(y) or max(p)==min(p):flags+=1
        by_construct[project(x)].append((float(np.mean(np.abs(np.subtract(y,p)))),corr(y,p),corr(rankdata(y),rankdata(p))))
    vals,w=np.array(vals),np.array(w)
    with np.errstate(divide='ignore', invalid='ignore'):
        slope=float((vals-vals.mean())@(w-w.mean())/np.sum((w-w.mean())**2)) if np.std(w)>1.e-12 else None
    result=dict(constructs=len(indices),observations=len(vals),zero_variance_rows=flags,pooled_pearson=corr(vals,w),
        pooled_spearman=corr(rankdata(vals),rankdata(w)),mae=float(np.abs(vals-w).mean()),rmse=float(np.sqrt(np.mean((vals-w)**2))),
        mean_prediction_bias=float(np.mean(w-vals)),calibration_slope=slope,
        calibration_intercept=float(vals.mean()-slope*w.mean()) if slope is not None else None)
    groups=defaultdict(lambda:np.zeros(9))
    for a,b,j in pair_entries(rows,small):
        dy=a['y'][j]-b['y'][j]; dp=pred[a['k']][j]-pred[b['k']][j]
        match=.5 if abs(dp)<=1.e-12 else float(dy*dp>0)
        informative=abs(dy)>math.hypot(a['err'][j],b['err'][j])
        g=groups[project(a)]
        g[0]+=1
        g[1]+=abs(dp-dy)
        g[2]+=float(dy!=0)
        g[3]+=match*(dy!=0)
        g[4]+=informative
        g[5]+=match*informative
        g[6]+=abs(dy)
        g[7]+=abs(dp)<=1.e-12
        g[8]+=float(dy==0)
    assert set(groups)==set(by_construct)
    total=sum(groups.values())
    result.update(contrasts=int(total[0]),observed_ties=int(total[8]),predicted_ties=int(total[7]),noise_screen_contrasts=int(total[4]),projects=len(groups))
    grouped=defaultdict(list)
    for key,(n,e,c,m,v,t,z,ties,yties) in groups.items():
        assert n>0
        grouped[key[0]].append([e/n,m/c if c else np.nan,t/v if v else np.nan,z/n,*np.mean(by_construct[key],axis=0)])
    # Empty secondary denominators never trigger re-sampling. Record coverage and use only eligible strata.
    def average(matrix):
        v=np.asarray(matrix,dtype=float)
        return np.array([np.mean(t[np.isfinite(t)]) if np.isfinite(t).any() else np.nan for t in v.T])
    perblock=np.array([average(grouped[b]) for b in sorted(grouped)])
    macros=average(perblock)
    result['direction_blocks']=int(np.isfinite(perblock[:,1]).sum())
    result['noise_screen_blocks']=int(np.isfinite(perblock[:,2]).sum())
    result['direction_projects']=sum(int(g[2]>0) for g in groups.values())
    result['noise_screen_projects']=sum(int(g[4]>0) for g in groups.values())
    names=['delta_mae','direction','direction_noise_screen','zero_delta_mae','profile_mae','profile_pearson','profile_spearman']
    result.update({key:float(x) if np.isfinite(x) else None for key,x in zip(names,macros)})
    result['blocks']=len(perblock)
    result['delta_skill']=1.-result['delta_mae']/result['zero_delta_mae'] if result['zero_delta_mae'] else None
    result['absolute_delta_skill_vs_zero']=result['zero_delta_mae']-result['delta_mae']
    return result,perblock
def compare(bp,bq):
    """P minus Q. Positive is favorable in each coordinate after orientation."""
    z=(bp-bq)*np.array([-1,1,1,0,-1,1,1])
    loo=np.array([np.delete(z,i,axis=0).mean(axis=0) for i in range(len(z))])
    return {k:(dict(advantage=float(z[:,i].mean()),loo_min=float(loo[:,i].min()),loo_max=float(loo[:,i].max()),blocks_favor=int((z[:,i]>1.e-12).sum())) if np.isfinite(z[:,i]).all() else None) for i,k in [(0,'delta_mae'),(1,'direction'),(4,'profile_mae'),(5,'profile_pearson')]}
def feedback(rows,pred,seen,round_num,full=None):
    assert set(x['split'] for x in rows)=={'dev'} and 0<=round_num<30
    if full is None:full,_=aggregate(rows,pred)
    out={k:round(full[k],5) for k in ('direction','delta_mae','profile_mae','profile_pearson','mean_prediction_bias')}
    best={}
    for a,b,j in pair_entries(rows):
        ka,kb=a['k'],b['k']
        if ka in seen or kb in seen:continue
        dy=a['y'][j]-b['y'][j]; dp=pred[ka][j]-pred[kb][j]
        if abs(dy)<=math.hypot(a['err'][j],b['err'][j]) or dp*dy>1.e-12:continue
        group=project(a)
        criterion=(abs(dp-dy),rank('feedback',round_num,ka,kb,j))
        if group not in best or criterion>best[group][0]:best[group]=(criterion,a,b,j)
    kept=[]; rows_released=[]
    for _,a,b,j in sorted(best.values(),key=lambda v:v[0],reverse=True)[:4]:
        pair=[]
        for x in (a,b):
            k=x['k'];assert k not in seen
            kept.append(k)
            pair.append(dict(s=x['seq'],site=x['pos'][j]+1,observed=round(x['y'][j],5),predicted=round(pred[k][j],5)))
        rows_released.append(pair)
    assert len(kept)<=8 and len(set(kept))==len(kept)
    return dict(dev_update=round_num,aggregates=out,matched_counterexamples=rows_released),kept
