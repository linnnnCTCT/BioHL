from pathlib import Path
import json,hashlib
import pyarrow.parquet as pq
import pandas as pd
import numpy as np

root=Path("source")
def hf_load():
    files=json.loads(Path('reports/sources.json').read_text())
    stats={}
    for k in ('val','test','train'):
        tables=[]
        for name in sorted(files):
            if not name.startswith(k+'-'): continue
            dst=root/name
            a=pq.read_table(dst,columns=['WT_name','mut_type','aa_seq','ddG_ML','split_name']).to_pandas()
            tables.append(a)
        y=pd.concat(tables,ignore_index=True)
        sizes={str(l):int(n) for l,n in y.split_name.value_counts().to_dict().items()}
        u=y.loc[y.split_name.eq(k)].copy()
        assert len(u)==len(y.drop_duplicates(['WT_name','mut_type','aa_seq','ddG_ML']))
        u['ddG_ML']=u.ddG_ML.astype(float)
        x=pd.read_csv(root/f'mega_{k}.csv',usecols=['WT_name','mut_type','aa_seq','ddG_ML'],keep_default_na=False, float_precision='round_trip')
        x=x.loc[x.mut_type!='wt']
        print(k,len(y),len(u),len(x),sizes,flush=True)
        m=x.merge(u,on=['WT_name','mut_type','aa_seq'],validate='1:1',how='outer',indicator=True)
        stats[k]=dict(rows=len(y),unique=len(u),split_counts=sizes,unmatched=int((m._merge!='both').sum()),
                      max_abs_label_delta=float((m.ddG_ML_x-m.ddG_ML_y).abs().max()),
                      mismatched_float32=int((m.ddG_ML_x.astype(np.float32)!=m.ddG_ML_y.astype(np.float32)).sum()))
        print(stats[k],flush=True)
        assert stats[k]['unmatched']==0 and stats[k]['mismatched_float32']==0
    return stats
if __name__=='__main__':
    Path('reports/hf_check.json').write_text(json.dumps(hf_load(),indent=2,sort_keys=True)+'\n')
