"""Prespecified, non-individual DEV summaries for C only."""
import numpy as np
import pandas as pd
CLASSES={'hydrophobic':'AVILMFWY','polar':'STNQC','acid':'DE','basic':'KRH','GP':'GP'}
TYPES={aa:k for k,v in CLASSES.items() for aa in v}
def contrasts(data,y,p):
    d=data.copy()
    d['y']=y; d['p']=p; d['e']=p-y
    d['a']=d.wt.map(TYPES); d['b']=d.mut.map(TYPES)
    d['end']=np.minimum(d.pos-1,d.wt_seq.str.len()-d.pos)
    sites=d[['protein_id','pos','wt_seq']].drop_duplicates().copy()
    def context(w,i):
        flank=w[max(i-4,0):i-1]+w[i:i+3]
        return sum(a in CLASSES['hydrophobic'] for a in flank)/len(flank),int(any(a in 'GP' for a in flank))
    sites[['hyd','gp']]=[context(w,i) for w,i in zip(sites.wt_seq,sites.pos)]
    d=d.merge(sites,on=['protein_id','pos','wt_seq'],validate='m:1')
    categories={}
    for (a,b),sub in d.groupby(['a','b']):
        if len(sub)<100 or sub.protein_id.nunique()<8:continue
        categories[a+'->'+b]=dict(n=len(sub),proteins=sub.protein_id.nunique(),
                                  bias=float(sub.e.mean()),mae=float(sub.e.abs().mean()))
    matched={}
    def compare(name,keys,hi,lo):
        def side(mask):
            return d[mask].groupby(keys,sort=True)[['y','p']].mean()
        z=(side(hi)-side(lo)).dropna()
        if len(z)<50 or z.index.get_level_values('protein_id').nunique()<8:return
        z['bias']=z.p-z.y
        z['mae']=z.bias.abs()
        z['discordance']=(np.sign(z.p)!=np.sign(z.y)).astype(float)
        by=z.groupby(level='protein_id').mean()
        matched[name]=dict(strata=len(z),proteins=len(by),**{k:float(v) for k,v in by.mean().items()})
    k=['protein_id','wt','mut']
    compare('terminal_minus_interior',k,d.end<=4,d.end>=10)
    compare('hydrophobic_minus_polar_flanks',k,d.hyd>=2/3,d.hyd<=1/3)
    compare('GP_flank_minus_no_GP',k,d.gp==1,d.gp==0)
    for cls in ('GP','acid','basic','polar'):
        compare(cls+'_minus_hydrophobic_in_site',['protein_id','pos'],d.b==cls,d.b=='hydrophobic')
    return {'substitution_class':categories,'matched':matched}
