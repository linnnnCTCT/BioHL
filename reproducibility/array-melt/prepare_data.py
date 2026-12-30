#!/usr/bin/env python3
"""Reconstruct the historical Array Melt V7 assay endpoints and official splits."""
import argparse, hashlib, json, urllib.request
from pathlib import Path
import pandas as pd
import numpy as np
REV='3c1a7d86988c4fd040e210496f940f56aae883cc'
URL=f'https://raw.githubusercontent.com/GreenleafLab/nnn_paper/{REV}/'
SOURCES={
'data/models/processed/arr_v1_adjusted_n=27732.csv':'7eaf5f5170010435cebf9c6f9f11cd2570b333f791fe9b102121aae9e61803f4',
'data/models/raw/combined_dataset.csv':'f4f5e9bba8c50e3656792921dca59b961a02bb294b0d3af4b49aa187a4a594c8',
'data/models/raw/data_split.json':'c925b008c311d7e2486fd82d0a0ef0a458f70d2108fe461710a2c13c904b54fd',
'data/models/raw/combined_data_split.json':'729d0cac3b8aa597edd69ee356cff9cfcb65a1388b01298be2dc78287d8e8319'}
KEYS={'fit':'train_ind','dev':'val_ind','test':'test_ind'}
COUNTS={'fit':24979,'dev':1315,'test':1438}
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def prepare(cache,out):
 cache.mkdir(parents=True,exist_ok=True);out.mkdir(parents=True,exist_ok=True)
 for f,h in SOURCES.items():
  p=cache/Path(f).name
  if not p.exists():
   with urllib.request.urlopen(URL+f,timeout=120) as stream: b=stream.read()
   if hashlib.sha256(b).hexdigest()!=h:raise ValueError('upstream digest mismatch: '+f)
   p.write_bytes(b)
  if sha(p)!=h:raise ValueError('upstream digest mismatch: '+f)
 d=pd.read_csv(cache/'arr_v1_adjusted_n=27732.csv').set_index('SEQID',verify_integrity=True)
 c=pd.read_csv(cache/'combined_dataset.csv').query('dataset=="arr"').set_index('SEQID',verify_integrity=True)
 sp=json.loads((cache/'data_split.json').read_text()); cmb=json.loads((cache/'combined_data_split.json').read_text())
 assert len(d)==len(c)==27732 and set(d.index)==set(c.index)
 assert d.RefSeq.str.upper().equals(c.RefSeq.reindex(d.index).str.upper())
 assert d.TargetStruct.equals(c.TargetStruct.reindex(d.index))
 allids=[]
 for name,k in KEYS.items():
  ids=sp[k];assert len(ids)==COUNTS[name]
  assert [u for u in cmb[k] if u in d.index]==ids
  assert len(set(ids))==len(ids);allids+=ids
 assert len(set(allids))==27732 and set(allids)==set(d.index)
 assert d.RefSeq.str.upper().nunique()==27732
 # GNN input dataset normalization and float32 storage; double precision restoration.
 for col,new in [('dH','dh'),('Tm','tm')]:
  train=d.loc[sp['train_ind'],col]; lo=float(train.min()); scale=float(train.max()-lo)
  d[new]=((d[col]-lo)/scale).astype(np.float32).astype(np.float64)*scale+lo
 d['dg37']=d.dh*(1.-310.15/(273.15+d.tm))
 split_rows=[]
 for name,k in KEYS.items():
  x=d.loc[sp[k]].copy()
  inp=pd.DataFrame(dict(id=x.index,sequence=x.RefSeq.str.upper().values,structure=x.TargetStruct.values))
  labels=x[['dg37','dh','tm']].rename_axis('id').reset_index()
  inp.to_csv(out/f'{name}.csv',index=False,lineterminator='\n')
  labels.to_csv(out/f'{name}_labels.csv',index=False,lineterminator='\n')
  split_rows.extend((u,name,i) for i,u in enumerate(x.index))
 pd.DataFrame(split_rows,columns=['id','partition','order_in_original_split']).to_csv(out/'split.csv',index=False,lineterminator='\n')
 test=d.loc[sp['test_ind']]
 v={k:float(test[k].var(ddof=0)) for k in ('dh','tm','dg37')}
 assert abs(v['dg37']-1.0995323110511024)<1e-12
 report=dict(revision=REV,counts=COUNTS,labels='FIT min/max normalization of dH and Tm; cast normalized values to float32; restore double precision; dG*=dH*(1-310.15/(273.15+Tm))',test_variance=v,source_sha256=SOURCES)
 (out/'data-reconstruction.json').write_text(json.dumps(report,indent=2)+'\n')
 print(json.dumps(report,indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--cache',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();prepare(a.cache,a.output)
