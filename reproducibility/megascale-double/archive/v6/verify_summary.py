"""Verify published aggregate arithmetic only. No hidden records are needed."""
from pathlib import Path
import numpy as np
import pandas as pd
import hashlib
here=Path(__file__).resolve().parent
def get(k):
    return pd.read_csv(here/'tables'/(k+'.csv'))
def main():
    assert hashlib.sha256((here/'prereg-S1.md').read_bytes()).hexdigest()=='97597335ccc752069a4f044062c6edbbd5a2ee3e2b533594f9ee539af84cccaf'
    source=pd.read_csv(here/'sources.csv')
    assert len(source)==11 and source.bytes.sum()==1261040671 and source.sha256.str.fullmatch('[a-f0-9]{64}').all()
    dev=get('development')
    for arm,chosen in [('A',29),('B',30)]:
        z=dev[dev.arm==arm]
        assert sorted(z.trial)==list(range(31)) and (z.interaction_blocks==49).all()
        winner=z.sort_values(['interaction_mae','interaction_spearman','double_mae','trial'],ascending=[True,False,True,True]).iloc[0]
        assert winner.trial==chosen
        print(arm, 'selected round',chosen,'development MAE',round(winner.interaction_mae,6))
    metrics=get('metrics')
    assert not metrics.duplicated(['method','outcome','metric']).any()
    m=metrics.set_index(['method','outcome','metric'])
    for row in get('paired').itertuples():
        if row.metric not in ['mae','rmse','centered_mae','block_mean_absolute_error']:
            continue
        x=m.loc[(row.first,row.outcome,row.metric),'mean']
        y=m.loc[(row.second,row.outcome,row.metric),'mean']
        assert np.isclose(row.mean,x-y,rtol=0,atol=2e-10),row
    p=get('paired').set_index(['first','second','outcome','metric'])
    for method in ['A0','A1','B0','B1']:
        rho=m.loc[(method,'I','rho')]
        assert (rho.references,rho.clusters,rho.blocks,rho.defined_blocks)==(28,17,56,56)
        clear=True
        for against in ['zero','reference_median','cal_'+method]:
            z=p.loc[(method,against,'I','mae')]
            clear &= max(z.ref_hi,z.cluster_hi)<0
        clear &= min(rho.ref_lo,rho.cluster_lo)>0
        print(method, 'I MAE',round(m.loc[(method,'I','mae'),'mean'],6),'meets criterion',bool(clear))
        assert not clear
    for control in ['zero','global_median','reference_median']:
        c=m.loc[(control,'I','rho')]
        assert c.defined_blocks==0 and np.isnan(c['mean'])
    n=get('counts')
    assert (n.positive+n.negative+n.zero==n.n).all()
    assert (n.pred_positive+n.pred_negative+n.pred_zero==n.n).all()
    assert (n.tn<=n.negative).all() and (n.tp<=n.positive).all()
    a=n.set_index(['method','view'])
    assert a.loc[('B1','all'),'pred_positive']==11454
    assert a.loc[('B1','concordant'),'negative']==195
    assert [a.loc[(key,'concordant'),'tn'] for key in ['A0','A1','B0','B1']]==[82,46,56,0]
    assert np.isclose(m.loc[('zero','I','mae'),'mean'],m.loc[('measured_single_oracle','D2','mae'),'mean'])
    print('All selected summaries verified.')
if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    main()
