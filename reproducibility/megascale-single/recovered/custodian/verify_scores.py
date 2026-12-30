"""Independent metric checks on the actual locked DEV controls, with no fabricated data."""
from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import mean_absolute_error, root_mean_squared_error
from scorer import score,load_rows,predictions
import audit_release

def check():
    if not __debug__:raise RuntimeError('Checks require enabled assertions')
    audit_release.main()
    d,y=load_rows('DEV')
    d['y']=y
    results=json.loads(Path('reports/controls_DEV.json').read_text())
    results.update(json.loads(Path('reports/auxiliary_DEV.json').read_text()))
    delta=[]
    for model,res in results.items():
        p=Path('private')/(model+'_DEV.csv')
        a=score(p)
        assert a==res and 'development' not in a
        d['p']=pd.read_csv(p,float_precision='round_trip').set_index('id').ddg.reindex(d.id).to_numpy()
        def reference(frame):
            y,p=frame.y,frame.p
            return [mean_absolute_error(y,p),root_mean_squared_error(y,p),
                    pearsonr(y,p).statistic if p.nunique()>1 else np.nan,
                    spearmanr(y,p).statistic if p.nunique()>1 else np.nan]
        table=np.array([reference(z) for _,z in d.groupby('protein_id')])
        for typ,expected in [('pooled',reference(d)),('protein_mean',table.mean(0)),('protein_median',np.median(table,axis=0))]:
            for key,x in zip(['mae','rmse','pearson','spearman'],expected):
                if np.isnan(x):assert a[typ][key] is None
                else:delta.append(abs(a[typ][key]-x))
        assert a['primary']==a['protein_median']['spearman']
    assert max(delta)<1e-12
    real=Path('private/pair_mean_DEV.csv')
    # Check ordering on the same real data, reject the real DEV file against the FIT manifest.
    assert np.array_equal(predictions(real,d.id[::-1]),predictions(real,d.id)[::-1])
    try:predictions(real,pd.read_csv('private/FIT.csv',usecols=['id']).id)
    except ValueError: pass
    else: raise AssertionError('wrong-split rows accepted')
    c=score(real,'DEV','C')['development']
    assert len(c['substitution_class'])==25 and len(c['matched'])==7
    for k,v in json.loads(Path('reports/sealed.json').read_text()).items():
        assert hashlib.sha256((Path('private')/k).read_bytes()).hexdigest()==v
    checks=dict(dev_models=len(results),dev_rows=len(d),common_summaries_checked=len(delta),max_abs_err=max(delta),
        c_bins=len(c['substitution_class']),c_contrasts=len(c['matched']),ids_reordered=True,wrong_split_rejected=True,
        frozen_digests_verified=True,phase='pre-HL',test_scored=False)
    print(checks)
    Path('reports/verification.json').write_text(json.dumps(checks,indent=2)+'\n')
if __name__=='__main__':check()
