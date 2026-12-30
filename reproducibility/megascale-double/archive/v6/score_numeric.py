"""Numeric scoring for already observed data only. No predictor, model or study records.

Input is a table of synthetic (or authorized numeric) observations, one per interaction.
Columns are ref, cluster, block, observed, predicted, combined, joint. The last two
are precomputed inclusion flags for direction analyses. Blocks are nested in refs.
For total effects, supply one row per effect and use position or position pair as block.
"""
import numpy as np
import pandas as pd
from scipy.stats import rankdata

def four_cell(double, first, second, reference):
    return (np.asarray(double) - reference) - (np.asarray(first) - reference) - (np.asarray(second) - reference)

def interval_bounds(lo, hi):
    """Worst-case interval in double, single-1, single-2, reference order."""
    lo, hi = np.asarray(lo, float), np.asarray(hi, float)
    if lo.shape != hi.shape or lo.shape[-1] != 4 or not np.isfinite([lo, hi]).all() or np.any(lo > hi):
        raise ValueError('invalid marginal intervals')
    sign = np.array([1., -1., -1., 1.])
    return (np.where(sign > 0,lo,hi) @ sign, np.where(sign > 0,hi,lo) @ sign)

def correlation(x, y, rank=True):
    if len(x)<2 or np.ptp(x)==0 or np.ptp(y)==0:
        return np.nan
    if rank:
        x, y = rankdata(x), rankdata(y)
    return float(np.corrcoef(x,y)[0,1])

def block_stats(z):
    y = z.observed.to_numpy(float)
    p = z.predicted.to_numpy(float)
    if not np.isfinite([y,p]).all():
        raise ValueError('nonfinite value')
    e = p-y
    stats = dict(mae=np.abs(e).mean(), mse=(e**2).mean(), bias=e.mean(),
                 centered_mae=np.abs(e-e.mean()).mean(), block_mean_absolute_error=abs(e.mean()),
                 rho=correlation(y,p), pearson=correlation(y,p,False))
    for k in ['all','combined','joint']:
        use = np.ones(len(y),bool) if k=='all' else z[k].to_numpy(bool)
        for name, mask in [('sign',use & (y!=0)),('positive',use & (y>0)),('negative',use & (y<0))]:
            stats[k+'_'+name] = np.mean(np.sign(p[mask])==np.sign(y[mask])) if mask.any() else np.nan
    return stats

def grouped(z):
    if z.empty or z[['ref','cluster','block']].isna().any().any() or z.groupby('ref').cluster.nunique().max()!=1:
        raise ValueError('incomplete or inconsistent groups')
    blocks = pd.DataFrame([dict(ref=r,cluster=c,block=b,**block_stats(t))
                           for (r,c,b),t in z.groupby(['ref','cluster','block'],sort=True)])
    refs = blocks.drop(columns='block').groupby(['ref','cluster']).mean().reset_index('cluster')
    for k in ['all','combined','joint']:
        refs[k+'_balanced'] = (refs[k+'_positive']+refs[k+'_negative'])/2
    return blocks,refs

def summarize(refs, metric, paired=None):
    """95% descriptive intervals. Paired differences are first minus second."""
    def transform(x):
        return np.sqrt(x) if metric=='rmse' else x
    target = 'mse' if metric=='rmse' else metric
    y = refs[['cluster',target]].copy()
    if paired is not None:
        if set(y.index)!=set(paired.index) or not y.cluster.equals(paired.cluster.reindex(y.index)):
            raise ValueError('unmatched references')
        y['other'] = paired[target]
    y = y.dropna()
    if y.empty:
        return {'mean':None,'references':0,'clusters':0}
    cols = [target] if paired is None else [target,'other']
    def difference(a):
        return transform(a[...,0]) if paired is None else transform(a[...,0])-transform(a[...,1])
    vals = y[cols].to_numpy()
    out = dict(mean=float(difference(vals.mean(axis=0))),references=len(y),clusters=y.cluster.nunique())
    for name in ['ref','cluster']:
        sums, n = vals,np.ones(len(y))
        if name=='cluster':
            grouped_values = y.groupby('cluster')
            sums = grouped_values[cols].sum().to_numpy()
            n = grouped_values.size().to_numpy()
        if len(n)<2:
            continue
        ix = np.random.default_rng(5817203).integers(len(n),size=(10000,len(n)))
        draws = difference(sums[ix].sum(axis=1)/n[ix].sum(axis=1)[:,None])
        out[name+'_ci95'] = np.quantile(draws,[.025,.975]).tolist()
        if name=='cluster':
            loo = difference((sums.sum(axis=0)-sums)/(n.sum()-n)[:,None])
            out['leave_cluster_out_minmax'] = [float(loo.min()),float(loo.max())]
    return out

def self_test():
    z = pd.DataFrame(dict(ref=[1,1,1,1,2,2,3,3],cluster=[1,1,1,1,1,1,2,2],
                          block=[1,1,1,2,3,3,4,4],observed=[1,-1,2,1,1,-1,1,-1],
                          predicted=[1,-1,2,3,1,-1,1,-1],combined=True,joint=True))
    blocks, r = grouped(z)
    _, zero = grouped(z.assign(predicted=0))
    _, plus = grouped(z.assign(predicted=1))
    assert np.isclose(summarize(r,'mae')['mean'],1/3)
    assert np.isclose(summarize(r,'rmse')['mean'],np.sqrt(2/3))
    assert blocks.rho.notna().sum()==3
    assert summarize(zero,'rho')['references']==0
    assert summarize(plus,'joint_balanced')['mean']==.5 and summarize(zero,'all_balanced')['mean']==0
    assert summarize(r,'mae',r)['cluster_ci95']==[0.,0.]
    assert np.isclose(summarize(r,'mae',zero)['mean'],summarize(r,'mae')['mean']-summarize(zero,'mae')['mean'])
    assert four_cell(4,1,2,0)==1
    assert interval_bounds([3,0,1,0],[4,1,2,0])==(0.,3.)
    print('Synthetic nested, direction, interval and paired-bootstrap checks passed.')

if __name__=='__main__':
    self_test()
